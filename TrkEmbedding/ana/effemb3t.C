// [emb-v2l] effemb3w.C with the truth V0 list read from the V0DecayGen side file (3rd argument) instead of G4TruthInfo;
// efficiencies are for V0s with true L_xy <= the generation limit (multiply by P(L_xy<=max | pT) =
// 1-exp(-Lmax*m/(pT*c*tau)) for the full efficiency).
#include <sstream>
// [pkg 20261209] no efficiency vs event activity (nTracksOfVertex, nSiSeeds class): no NSiSeed table input.
// [emb-eff2] effemb.C + decayTime / decayLength_xy (true for den, KFP reco for num) and pT x var 2D maps; selection
//   unchanged.
// num_*: data cuts without the crossing window (tracks in crossings 1..359); numw_*: full data cuts including the
//   window.
// [emb-kfp] efficiencies from the embedding: KFParticle candidates (production selection) passing the DATA analysis cut
// strings (config/cuts.h, data_* settings, fiducial pT/eta/y/phi), truth-matched to the embedded V0 of the paired sim
// event.
// eps = matched candidates (reco variable) / generated V0 in the charged channel within the fiducial region (true
// variable), same definition as the slim-MC direct efficiency (geo module 'all' truth: correct channel, |z_vtx|<=10,
// pT/eta/phi/y fiducial).
#include "EmbTruthMatch.h"  // [emb-truthC] candidate matching by clusters (EMBTRUTH)
#include "cuts.h"  // config/cuts.h: run/job_emb.sh puts config/ on ROOT_INCLUDE_PATH
R__LOAD_LIBRARY(libg4dst.so)
struct Tru
{
  int sp;
  double pt, eta, phi, y;
  int q[2];
  double dpt[2], deta[2], dphi[2];
  double lxy = 0, tau = 0;
  int dtrk[2] = {0, 0};  // [emb-truthC] G4 track ids of the daughters in the truth table (0: not found)
};
static const HistogramInfo PTW("pT", "pT", {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9,  1.0, 1.1,  1.2, 1.3, 1.4, 1.5,
                                            1.8, 2.1, 2.4, 2.6, 2.8, 3.0, 3.25, 3.5, 3.75, 4.0, 4.5, 5.0, 5.99999},
                               "pT [GeV/c]");  // [emb-2v] 0.3-6 GeV/c
void effemb3t(const char* kpipi, const char* kppi, const char* simf, const char* pairf, const char* vf,
              const char* outf, int verbose = 0, const char* truf = "", int src = 0)
{
  // [emb-truthC] truf = truth file of EMBTRUTH (ptruth, struth, tassign), src = simulation input of the V0s (0 = crossing 0,
  //   1 = crossings 1-359): numc_* histograms and an EFFEMBC line with the candidates matched by clusters
  EmbTruthMatch TM;
  if (truf && truf[0] && !TM.load(truf)) printf("EFFEMBC cannot read the truth file %s (ptruth, tassign)\n", truf);
  const std::vector<HistogramInfo> vars4 = {PTW, BinInfo::final_eta_bins, BinInfo::final_rapidity_bins,
                                            BinInfo::final_phi_bins};  // cut strings: unchanged selection
  std::vector<HistogramInfo> vars = vars4;
  vars.push_back(BinInfo::final_decaytime_bins);
  vars.push_back(BinInfo::final_decaylength_bins);
  const char* spn[3] = {"K_S0", "Lambda0", "Lambda0bar"};
  const int pdg[3] = {310, 3122, -3122};
  const CutSettings cs[3] = {StandardCuts::data_K_S0_cuts, StandardCuts::data_Lambda0_pos_cuts,
                             StandardCuts::data_Lambda0_neg_cuts};
  TFile* fo = new TFile(outf, "RECREATE");
  std::map<std::string, TH1D*> H;
  for (int s = 0; s < 3; s++)
    for (auto& v : vars)
      for (std::string w : TM.ok ? std::vector<std::string>{"num", "numw", "den", "numc"} : std::vector<std::string>{"num", "numw", "den"})
        for (std::string sub : {"", "_vtx"})
        {
          std::string n = w + "_" + spn[s] + "_vs" + v.name + sub;
          H[n] = new TH1D(n.c_str(), n.c_str(), v.bins.size() - 1, v.bins.data());
          H[n]->Sumw2();
        }
  // [emb-eff2] pT x var maps (events with data vertex) for re-weighting the flat-pT embedding to the data pT spectrum
  std::map<std::string, TH2D*> H2;
  for (int s = 0; s < 3; s++)
    for (size_t iv = 1; iv < vars.size(); iv++)
      for (std::string w : {"num2", "den2"})
      {
        std::string n = w + "_" + spn[s] + "_pTvs" + vars[iv].name + "_vtx";
        const auto& v = vars[iv];
        const auto& pb = vars[0];
        H2[n] = new TH2D(n.c_str(), n.c_str(), pb.bins.size() - 1, pb.bins.data(), v.bins.size() - 1, v.bins.data());
        H2[n]->Sumw2();
      }
  std::map<int, int> pmap;
  {
    TFile* pf = TFile::Open(pairf);
    TTree* P = (TTree*) pf->Get("pairs");
    int sq, is;
    P->SetBranchAddress("seq", &sq);
    P->SetBranchAddress("isim", &is);
    for (Long64_t i = 0; i < P->GetEntries(); i++)
    {
      P->GetEntry(i);
      pmap[sq] = is;
    }
  }
  std::set<int> vok;
  {
    std::ifstream in(vf);
    int i, s2, nt, ok;
    double x, y, z;
    while (in >> i >> s2 >> x >> y >> z >> nt >> ok)
      if (ok == 1) vok.insert(s2);
  }
  // [emb-v2l] truth from the V0DecayGen side file (argument simf): the V0 is not a Geant4 particle; daughters as
  //   generated
  // [pkg 20261209] a side file may hold several V0s per sim event (one line each; PYTHIA truth from g4side.C)
  std::map<int, std::vector<std::vector<double>>> side;
  long nline = 0;
  {
    std::ifstream in(simf);
    std::string l;
    while (std::getline(in, l))
    {
      std::istringstream ss(l);
      std::vector<double> v;
      double x;
      while (ss >> x) v.push_back(x);
      if (v.size() >= 23)
      {
        side[(int) v[0]].push_back(v);
        nline++;
      }
    }
    printf("EFFEMB3T side file %s: %zu events, %ld V0s\n", simf, side.size(), nline);
  }
  std::map<int, std::vector<Tru>> truth;  // seq -> generated V0s (charged channel, fiducial)
  long nden[3] = {0, 0, 0}, nnotev = 0;
  double ptrsum[3] = {0, 0, 0};
  for (auto& [seq, is] : pmap)
  {
    auto sit = side.find(is);
    if (sit == side.end()) continue;
    std::vector<Tru>& vt = truth[seq];
    if (!vok.count(seq))
    {
      nnotev++;
      continue;
    }  // [emb-fix] no target vertex -> nothing merged, not in the denominator
    for (const auto& v : sit->second)
    {
      if (fabs(v[5]) > 10.) continue;
      int s = -1;
      for (int k = 0; k < 3; k++)
        if ((int) v[1] == pdg[k]) s = k;
      if (s < 0) continue;
      TLorentzVector L;
      L.SetXYZM(v[6], v[7], v[8], s ? 1.115683 : 0.497611);
      Tru t{s, L.Pt(), L.Eta(), L.Phi(), L.Rapidity()};
      t.lxy = v[13];
      t.tau = v[12];
      for (int k = 0; k < 2; k++)
      {
        int o = 15 + 4 * k;
        double px = v[o + 1], py = v[o + 2], pz = v[o + 3], pt = std::hypot(px, py);
        int pid = (int) v[o];
        t.q[k] = (pid == 211 || pid == 2212) ? 1 : -1;
        t.dpt[k] = pt;
        t.deta[k] = asinh(pz / pt);
        t.dphi[k] = atan2(py, px);
        if (TM.ok) t.dtrk[k] = TM.find(seq, src, pid, px, py, pz);  // [emb-truthC]
      }
      if (t.pt < 0.3 || t.pt > 6. || fabs(t.eta) > 1. || fabs(t.y) > 0.5) continue;
      vt.push_back(t);
      nden[s]++;
      ptrsum[s] += v[14];
      double xv[6] = {t.pt, t.eta, t.y, t.phi, t.tau, t.lxy};
      if (vok.count(seq))
        for (size_t iv = 1; iv < vars.size(); iv++)
          H2[std::string("den2_") + spn[s] + "_pTvs" + vars[iv].name + "_vtx"]->Fill(xv[0], xv[iv]);
      for (size_t iv = 0; iv < vars.size(); iv++)
      {
        H[std::string("den_") + spn[s] + "_vs" + vars[iv].name]->Fill(xv[iv]);
        if (vok.count(seq)) H[std::string("den_") + spn[s] + "_vs" + vars[iv].name + "_vtx"]->Fill(xv[iv]);
      }
    }
  }
  for (int k = 0; k < 3; k++)
    if (nden[k])
      printf("EFFEMB3T %s generated (fiducial) %ld mean truncation probability P(L_xy<=max) %.4f\n", spn[k], nden[k],
             ptrsum[k] / nden[k]);
  long nnumw[3] = {0, 0, 0}, nnum[3] = {0, 0, 0}, ncand[3] = {0, 0, 0}, nev_match = 0;
  std::set<std::pair<int, int>> usedk, usedc;  // [emb-truthC] (seq, truth index) matched kinematically / by clusters
  std::set<int> kseq;
  for (int fidx = 0; fidx < 2; fidx++)
  {
    TFile* kf = TFile::Open(fidx ? kppi : kpipi);
    if (!kf || kf->IsZombie())
    {
      printf("EFFEMB cannot open %s\n", fidx ? kppi : kpipi);
      continue;
    }
    TTree* K = (TTree*) kf->Get("DecayTree");
    if (!K)
    {
      printf("EFFEMB no DecayTree in %s\n", kf->GetName());
      continue;
    }
    const char* mn = fidx ? "Lambda0" : "K_S0";
    std::vector<int> sps = fidx ? std::vector<int>{1, 2} : std::vector<int>{0};
    auto F = [&](const std::string& e)
    {
      auto* f = new TTreeFormula(e.c_str(), e.c_str(), K);
      return f;
    };
    TTreeFormula *fev = F("eventNumber"), *fpt = F(std::string(mn) + "_pT"),
                 *feta = F(std::string(mn) + "_pseudorapidity"), *fy = F(std::string(mn) + "_rapidity"),
                 *fph = F(std::string(mn) + "_phi"), *fdt = F(std::string(mn) + "_decayTime"),
                 *fdl = F(std::string(mn) + "_decayLength_xy");
    TTreeFormula* tk[2][4];
    for (int k = 0; k < 2; k++)
    {
      std::string p = "track_" + std::to_string(k + 1) + "_";
      tk[k][0] = F(p + "pT");
      tk[k][1] = F(p + "pseudorapidity");
      tk[k][2] = F(p + "phi");
      tk[k][3] = F(p + "charge");
    }
    TTreeFormula* tkid[2] = {TM.ok ? F("track_1_track_ID") : nullptr, TM.ok ? F("track_2_track_ID") : nullptr};  // [emb-truthC]
    std::map<int, TTreeFormula*> fcut, fcutw;
    for (int s : sps)
    {
      std::string c = generate_selection_cutstring(cs[s], vars4);
      const std::string xc =
          "track_1_bunch_crossing>0 && track_1_bunch_crossing<360 && track_2_bunch_crossing>0 && track_2_bunch_crossing<360 && ";
      size_t px = c.find(xc);
      if (px != std::string::npos && true)
        c.erase(px, xc.size()); /* embedded V0s sit in the triggered crossing (0): drop the data crossing window */
      fcutw[s] = F(generate_selection_cutstring(cs[s], vars4));
      fcut[s] = F(c);
      if (verbose) printf("EFFEMB cut %s: %s\n", spn[s], c.c_str());
    }
    std::set<std::pair<int, int>> used;  // (seq, truth index)
    // [emb-kfp] EFFSTEPS: cumulative production (U02) + data cuts on truth-matched candidates of a loose KFP run
    const char* mm = mn;
    std::vector<std::pair<std::string, std::string>> steps = {
        {"MVTX>=1, INTT>=1, TPC>=20 (both)",
         "track_1_MVTX_nHits>=1&&track_2_MVTX_nHits>=1&&track_1_INTT_nHits>=1&&track_2_INTT_nHits>=1&&track_1_TPC_nHits>=20&&track_2_TPC_nHits>=20"},
        {"|DCA_xy(PV)|>=0.02 (both)", "abs(track_1_PV_DCA_xy)>=0.02&&abs(track_2_PV_DCA_xy)>=0.02"},
        {"daughter DCA<=0.025", "track_1_track_2_DCA<=0.025"},
        {"daughter DCA_xy<=1.25", "track_1_track_2_DCA_xy<=1.25"},
        {"DIRA>=0.99", std::string(mm) + "_DIRA>=0.99"},
        {"vertex volume<=1e-7", std::string(mm) + "_vertex_volume<=1e-7"}};
    std::vector<TTreeFormula*> fst;
    std::vector<std::vector<long>> nst(3, std::vector<long>(steps.size() + 2, 0));
    if (getenv("EFFSTEPS"))
      for (auto& st : steps) fst.push_back(F(st.second));
    for (Long64_t i = 0; i < K->GetEntries(); i++)
    {
      K->GetEntry(i);
      int seq = (int) fev->EvalInstance();
      kseq.insert(seq);
      auto it = truth.find(seq);
      if (it == truth.end()) continue;
      for (int s : sps)
      {
        if (!getenv("EFFNOCUT") && !getenv("EFFSTEPS") && fcut[s]->EvalInstance() == 0) continue;
        ncand[s]++;
        if (TM.ok)
        {  // [emb-truthC] by clusters: both tracks are majority tracks of the two daughters of one generated V0
          const std::vector<unsigned> tids = {(unsigned) lround(tkid[0]->EvalInstance()), (unsigned) lround(tkid[1]->EvalInstance())};
          for (size_t j = 0; j < it->second.size(); j++)
          {
            const Tru& t = it->second[j];
            if (t.sp != s || usedc.count({seq, (int) j})) continue;
            if (!TM.match(seq, src, {t.dtrk[0], t.dtrk[1]}, tids)) continue;
            usedc.insert({seq, (int) j});
            double xv[6] = {fpt->EvalInstance(), feta->EvalInstance(), fy->EvalInstance(), fph->EvalInstance(), fdt->EvalInstance(), fdl->EvalInstance()};
            for (size_t iv = 0; iv < vars.size(); iv++)
            {
              H[std::string("numc_") + spn[s] + "_vs" + vars[iv].name]->Fill(xv[iv]);
              if (vok.count(seq)) H[std::string("numc_") + spn[s] + "_vs" + vars[iv].name + "_vtx"]->Fill(xv[iv]);
            }
            break;
          }
        }
        for (size_t j = 0; j < it->second.size(); j++)
        {
          const Tru& t = it->second[j];
          if (t.sp != s || used.count({seq, (int) j})) continue;
          bool m[2] = {false, false};
          for (int k = 0; k < 2; k++)
          {
            double pt = tk[k][0]->EvalInstance(), eta = tk[k][1]->EvalInstance(), ph = tk[k][2]->EvalInstance();
            int q = (int) lround(tk[k][3]->EvalInstance());
            for (int d = 0; d < 2; d++)
              if (q == t.q[d] && fabs(TVector2::Phi_mpi_pi(ph - t.dphi[d])) < 0.03 && fabs(eta - t.deta[d]) < 0.03 &&
                  fabs(pt / t.dpt[d] - 1) < 0.15)
                m[k] = true;
          }
          if (!(m[0] && m[1])) continue;
          if (getenv("EFFSTEPS"))
          {
            bool ok = true;
            nst[s][0]++;
            for (size_t q = 0; q < fst.size(); q++)
            {
              ok = ok && fst[q]->EvalInstance() != 0;
              nst[s][q + 1] += ok;
            }
            nst[s][fst.size() + 1] += ok && fcut[s]->EvalInstance() != 0;
          }
          used.insert({seq, (int) j});
          usedk.insert({seq, (int) j});
          nnum[s]++;
          bool inw = fcutw[s]->EvalInstance() != 0;
          nnumw[s] += inw;
          double xv[6] = {fpt->EvalInstance(), feta->EvalInstance(), fy->EvalInstance(),
                          fph->EvalInstance(), fdt->EvalInstance(),  fdl->EvalInstance()};
          if (vok.count(seq))
            for (size_t iv = 1; iv < vars.size(); iv++)
              H2[std::string("num2_") + spn[s] + "_pTvs" + vars[iv].name + "_vtx"]->Fill(xv[0], xv[iv]);
          for (size_t iv = 0; iv < vars.size(); iv++)
          {
            H[std::string("num_") + spn[s] + "_vs" + vars[iv].name]->Fill(xv[iv]);
            if (vok.count(seq)) H[std::string("num_") + spn[s] + "_vs" + vars[iv].name + "_vtx"]->Fill(xv[iv]);
            if (inw)
            {
              H[std::string("numw_") + spn[s] + "_vs" + vars[iv].name]->Fill(xv[iv]);
              if (vok.count(seq)) H[std::string("numw_") + spn[s] + "_vs" + vars[iv].name + "_vtx"]->Fill(xv[iv]);
            }
          }
          break;
        }
      }
    }
    if (getenv("EFFSTEPS"))
      for (int s : sps)
      {
        printf("EFFSTEPS %-10s matched (loose KFP) %ld", spn[s], nst[s][0]);
        for (size_t q = 0; q < steps.size(); q++) printf(" | %s %ld", steps[q].first.c_str(), nst[s][q + 1]);
        printf(" | + data cuts (no crossing window) %ld\n", nst[s][steps.size() + 1]);
      }
  }
  printf("EFFEMB events not embedded (no target vertex, skipped) %ld\n", nnotev);
  for (int s = 0; s < 3; s++)
    printf(
        "EFFEMB %-10s generated (fiducial, charged channel) %6ld | candidates passing data cuts %6ld | truth-matched %5ld | eps %.4f | with data crossing window %5ld\n",
        spn[s], nden[s], ncand[s], nnum[s], nden[s] ? double(nnum[s]) / nden[s] : 0., nnumw[s]);
  if (TM.ok)
  {  // [emb-truthC]
    for (int s = 0; s < 3; s++)
    {
      long ndt = 0, nc = 0, nb = 0;
      for (auto& [sq, vt] : truth)
        for (size_t j = 0; j < vt.size(); j++)
        {
          if (vt[j].sp != s) continue;
          ndt += vt[j].dtrk[0] && vt[j].dtrk[1];
          const bool c = usedc.count({sq, (int) j}), k = usedk.count({sq, (int) j});
          nc += c;
          nb += c && k;
        }
      printf("EFFEMBC %-10s generated %6ld | both daughters in the truth table %6ld | matched by clusters %5ld (eps %.4f) | kinematically %5ld | both %5ld\n",
             spn[s], nden[s], ndt, nc, nden[s] ? double(nc) / nden[s] : 0., nnum[s], nb);
    }
  }
  int nmk = 0;
  for (int q : kseq) nmk += truth.count(q);
  printf("EFFEMB KFP event numbers seen %zu, found in pairs %d\n", kseq.size(), nmk);
  fo->Write();
  fo->Close();
}
