// [emb-hf] copy of ana591_p007/code/ks/effKs.C of the heavy-flavour chain (md5 b8aae23b0264), formatted; code unchanged.
// [hf-p007 ks] effKs.C (2026-12-26) = effD2.C for K0S -> pi+ pi- (side files of KsGen.h, env EFFD_TRK=track_1_,track_2_). Only change: the truth
// phi of a daughter is compared at three reference points, because the K0S decays centimetres from the vertex: at the decay point (as effD2.C)
// and at the closest approach of its helix to the K0S production vertex for either sense of rotation (B = 1.4 T). A daughter matches if any of
// the three is inside the window. cand.mref = (daughters matching at the decay point) + 10 x (sense +) + 100 x (sense -); extra summary line.
// [hf-emb-dch] effD2 = effD.C generalised to 2- and 3-prong decays (D0 -> K pi, D(s) -> phi pi -> K K pi). Daughters with pid 0 in the
// side file are absent; track branch prefixes from env EFFD_TRK (comma list, default track_1_,track_2_,track_3_); track charge from
// <prefix>charge if the branch exists, else from the sign of <prefix>PDG_ID.
// Original header (effD.C, D+- -> K pi pi):
// truth matching for the D+- embedding. Inputs: KFParticle D+ output of the embedded chunk (dongxs charm2 macro,
// prod cuts), the two DDecayGen side files (crossing-0 and crossing-1..359 D), the pairs file (data seq -> sim event) and the
// two data-vertex lists (vtx0/vtxx: "i seq x y z ntrk ok"). Output (one file per chunk):
//   gen  : one entry per generated D (both crossing modes): seq, mode (0 = crossing 0, 1 = crossing 1..359), vok (data vertex
//          found), pid, true pT/y/eta/phi, decay time (ps), L_xy (cm), vertex z, daughters (charge, pT, eta, phi) K, pi1, pi2
//   cand : one entry per KFP DecayTree entry (same order; use as a friend tree): seq, matched, mode and gen index of the match,
//          true pT / y of the matched D. A candidate is matched if each of its three tracks matches a different daughter of the
//          same generated D: same charge, |dphi| < WPHI, |deta| < WETA, |pT/pT_true - 1| < WPT (defaults 0.03, 0.03, 0.15 as in
//          the V0 embedding; override with env EFFD_WPHI/EFFD_WETA/EFFD_WPT).
// Prints EFFD summary lines (generated, candidates, matched).
#include <TFile.h>
#include <TTree.h>
#include <TTreeFormula.h>
#include <TLorentzVector.h>
#include <TVector2.h>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <vector>
#include <cmath>
#include <algorithm>
#include "EmbTruthMatch.h"  // [emb-truthC] candidate matching by clusters (EMBTRUTH)
struct GenD
{
  int nd;
  int seq, mode, vok, pid;
  double pt, y, eta, phi, t, lxy, z;
  int q[3];
  int dtrk[3];  // [emb-truthC] G4 track ids of the daughters in the truth table (0: absent or not found)
  double dpt[3], deta[3], dphi[3], pa[3], pb[3];
};
void effKs(const char* kfp, const char* side0, const char* sidex, const char* pairf, const char* v0f, const char* vxf,
           const char* outf, const char* truf = "")
{
  // [emb-truthC] truf = truth file of EMBTRUTH (ptruth, struth, tassign): gen.dtrk, cand.cmatched / cand.cgen and an EFFDC line
  //   (candidates whose tracks are majority tracks of the daughters of one generated decay, by clusters; simulation input =
  //   the crossing mode of the decay)
  EmbTruthMatch TM;
  if (truf && truf[0] && !TM.load(truf)) printf("EFFDC cannot read the truth file %s (ptruth, tassign)\n", truf);
  const double WPHI = getenv("EFFD_WPHI") ? atof(getenv("EFFD_WPHI")) : 0.03,
               WETA = getenv("EFFD_WETA") ? atof(getenv("EFFD_WETA")) : 0.03,
               WPT = getenv("EFFD_WPT") ? atof(getenv("EFFD_WPT")) : 0.15;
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
    pf->Close();
  }
  auto readv = [](const char* f)
  {
    std::set<int> ok;
    std::ifstream in(f);
    int i, s, nt, o;
    double x, y, z;
    while (in >> i >> s >> x >> y >> z >> nt >> o)
      if (o == 1) ok.insert(s);
    return ok;
  };
  std::set<int> vok[2] = {readv(v0f), readv(vxf)};
  auto reads = [](const char* f)
  {
    std::map<int, std::vector<double>> m;
    std::ifstream in(f);
    std::string l;
    while (std::getline(in, l))
    {
      std::istringstream ss(l);
      std::vector<double> v;
      double x;
      while (ss >> x) v.push_back(x);
      if (v.size() >= 28) m[(int) v[0]] = v;
    }
    return m;
  };
  std::vector<std::string> pre;
  {
    std::string e = getenv("EFFD_TRK") ? getenv("EFFD_TRK") : "track_1_,track_2_,track_3_";
    std::stringstream ss(e);
    std::string t;
    while (std::getline(ss, t, ',')) pre.push_back(t);
  }
  std::map<int, std::vector<double>> side[2] = {reads(side0), reads(sidex)};
  printf("EFFD side files: %zu (crossing 0) %zu (crossing 1-359) events; pairs %zu; data vertices ok %zu %zu\n",
         side[0].size(), side[1].size(), pmap.size(), vok[0].size(), vok[1].size());
  TFile* fo = new TFile(outf, "RECREATE");
  GenD g;
  TTree* tg = new TTree("gen", "generated D+- (both crossing modes)");
  tg->Branch("nd", &g.nd);
  tg->Branch("seq", &g.seq);
  tg->Branch("mode", &g.mode);
  tg->Branch("vok", &g.vok);
  tg->Branch("pid", &g.pid);
  tg->Branch("pt", &g.pt);
  tg->Branch("y", &g.y);
  tg->Branch("eta", &g.eta);
  tg->Branch("phi", &g.phi);
  tg->Branch("t", &g.t);
  tg->Branch("lxy", &g.lxy);
  tg->Branch("z", &g.z);
  tg->Branch("q", g.q, "q[3]/I");
  tg->Branch("dpt", g.dpt, "dpt[3]/D");
  tg->Branch("deta", g.deta, "deta[3]/D");
  tg->Branch("dphi", g.dphi, "dphi[3]/D");
  if (TM.ok) tg->Branch("dtrk", g.dtrk, "dtrk[3]/I");  // [emb-truthC]
  std::map<int, std::vector<std::pair<int, GenD>>> truth;  // seq -> (gen entry, D)
  long ngen = 0;
  for (auto& [seq, is] : pmap)
    for (int md = 0; md < 2; md++)
    {
      auto it = side[md].find(is);
      if (it == side[md].end()) continue;
      const auto& v = it->second;
      g.seq = seq;
      g.mode = md;
      g.vok = vok[md].count(seq) ? 1 : 0;
      g.pid = (int) v[1];
      TLorentzVector D;
      D.SetXYZM(v[6], v[7], v[8], 0.497611);
      g.pt = D.Pt();
      g.y = v[15];
      g.eta = v[14];
      g.phi = D.Phi();
      g.t = v[12];
      g.lxy = v[13];
      g.z = v[5];
      g.nd = 0;
      for (int k = 0; k < 3; k++)
      {
        int o = 16 + 4 * k;
        int pid = (int) v[o];
        double px = v[o + 1], py = v[o + 2], pz = v[o + 3], pt = std::hypot(px, py);
        g.q[k] = pid > 0 ? 1 : (pid < 0 ? -1 : 0);
        g.dpt[k] = pid ? pt : 0;
        g.deta[k] = pt > 0 ? asinh(pz / pt) : 0;
        g.dphi[k] = atan2(py, px);
        g.pa[k] = g.pb[k] = g.dphi[k];
        if (pid && pt > 0)
        {
          const double R = pt / 0.0042, ux = px / pt, uy = py / pt, rx = v[9] - v[3],
                       ry = v[10] - v[4];  // helix radius (cm) at 1.4 T; r = decay point - production vertex
          for (int s = -1; s <= 1; s += 2)
          {
            const double cx = rx - s * R * uy, cy = ry + s * R * ux, cn = std::hypot(cx, cy);
            (s > 0 ? g.pa[k] : g.pb[k]) = atan2(-s * cx / cn, s * cy / cn);
          }
        }
        if (pid) g.nd++;
        g.dtrk[k] = (TM.ok && pid) ? TM.find(seq, md, pid, px, py, pz) : 0;  // [emb-truthC]
      }
      tg->Fill();
      truth[seq].push_back({(int) tg->GetEntries() - 1, g});
      ngen++;
    }
  int seqc, matched, mmode, mgen, mref = 0;
  long nref[3] = {0, 0, 0};
  double mpt, my;
  TTree* tc = new TTree("cand", "per KFP D+ candidate truth match (friend of DecayTree)");
  tc->Branch("seq", &seqc);
  tc->Branch("matched", &matched);
  tc->Branch("mmode", &mmode);
  tc->Branch("mgen", &mgen);
  tc->Branch("mpt", &mpt);
  tc->Branch("my", &my);
  int cmatched = 0, cgen = -1;  // [emb-truthC]
  long ncm = 0, nboth = 0;
  std::set<int> gotc;
  if (TM.ok)
  {
    tc->Branch("cmatched", &cmatched);
    tc->Branch("cgen", &cgen);
  }
  tc->Branch("mref", &mref);
  long ncand = 0, nmatch = 0;
  std::set<int> gotgen;
  TFile* kf = TFile::Open(kfp);
  TTree* K = kf ? (TTree*) kf->Get("DecayTree") : nullptr;
  if (!K)
    printf("EFFD no DecayTree in %s (no candidates)\n", kfp);
  else
  {
    auto F = [&](const std::string& e) { return new TTreeFormula(e.c_str(), e.c_str(), K); };
    TTreeFormula* fev = F("eventNumber");
    const int NT = pre.size();
    TTreeFormula* tk[3][4];
    bool qpdg[3] = {false, false, false};
    for (int k = 0; k < NT; k++)
    {
      const std::string& p = pre[k];
      tk[k][0] = F(p + "pT");
      tk[k][1] = F(p + "pseudorapidity");
      tk[k][2] = F(p + "phi");
      if (K->GetBranch((p + "charge").c_str()))
        tk[k][3] = F(p + "charge");
      else
      {
        tk[k][3] = F(p + "PDG_ID");
        qpdg[k] = true;
      }
    }
    printf("EFFD tracks %d:", NT);
    for (int k = 0; k < NT; k++) printf(" %s(%s)", pre[k].c_str(), qpdg[k] ? "q from PDG_ID" : "charge");
    TTreeFormula* tkid[3] = {nullptr, nullptr, nullptr};  // [emb-truthC]
    if (TM.ok)
      for (int k = 0; k < NT; k++) tkid[k] = F(pre[k] + "track_ID");
    printf("\n");
    for (Long64_t i = 0; i < K->GetEntries(); i++)
    {
      K->GetEntry(i);
      ncand++;
      seqc = (int) fev->EvalInstance();
      matched = 0;
      mmode = -1;
      mgen = -1;
      mpt = -1;
      my = -99;
      mref = 0;
      double rpt[3], reta[3], rph[3];
      int rq[3];
      for (int k = 0; k < NT; k++)
      {
        rpt[k] = tk[k][0]->EvalInstance();
        reta[k] = tk[k][1]->EvalInstance();
        rph[k] = tk[k][2]->EvalInstance();
        const double qq = tk[k][3]->EvalInstance();
        rq[k] = qq > 0 ? 1 : (qq < 0 ? -1 : 0);
      }
      auto it = truth.find(seqc);
      if (it != truth.end())
        for (auto& [gi, t] : it->second)
        {
          // assign each reco track to a distinct truth daughter (3! permutations)
          if (t.nd != NT) continue;
          int perm[3] = {0, 1, 2};
          bool ok = false;
          do
          {
            bool all = true;
            for (int k = 0; k < NT && all; k++)
            {
              int d = perm[k];
              all = rq[k] == t.q[d] && t.dpt[d] > 0 &&
                    (fabs(TVector2::Phi_mpi_pi(rph[k] - t.dphi[d])) < WPHI ||
                     fabs(TVector2::Phi_mpi_pi(rph[k] - t.pa[d])) < WPHI ||
                     fabs(TVector2::Phi_mpi_pi(rph[k] - t.pb[d])) < WPHI) &&
                    fabs(reta[k] - t.deta[d]) < WETA && fabs(rpt[k] / t.dpt[d] - 1) < WPT;
            }
            if (all)
            {
              ok = true;
              break;
            }
          } while (std::next_permutation(perm, perm + NT));
          if (ok)
          {
            matched = 1;
            mmode = t.mode;
            mgen = gi;
            mpt = t.pt;
            my = t.y;
            for (int k = 0; k < NT; k++)
            {
              int d = perm[k];
              if (fabs(TVector2::Phi_mpi_pi(rph[k] - t.dphi[d])) < WPHI) mref += 1;
              if (fabs(TVector2::Phi_mpi_pi(rph[k] - t.pa[d])) < WPHI) mref += 10;
              if (fabs(TVector2::Phi_mpi_pi(rph[k] - t.pb[d])) < WPHI) mref += 100;
            }
            if (mref % 10 == NT) nref[0]++;
            if (mref / 10 % 10 == NT) nref[1]++;
            if (mref / 100 == NT) nref[2]++;
            break;
          }
        }
      cmatched = 0;
      cgen = -1;
      if (TM.ok && it != truth.end())
      {  // [emb-truthC] by clusters
        std::vector<unsigned> tids;
        for (int k = 0; k < NT; k++) tids.push_back((unsigned) lround(tkid[k]->EvalInstance()));
        for (auto& [gi, t] : it->second)
        {
          if (t.nd != NT) continue;
          std::vector<int> dv;
          for (int k = 0; k < 3; k++)
            if (t.q[k] != 0) dv.push_back(t.dtrk[k]);
          if (TM.match(seqc, t.mode, dv, tids))
          {
            cmatched = 1;
            cgen = gi;
            break;
          }
        }
        if (cmatched)
        {
          ncm++;
          gotc.insert(cgen);
          if (matched && mgen == cgen) nboth++;
        }
      }
      if (matched)
      {
        nmatch++;
        gotgen.insert(mgen);
      }
      tc->Fill();
    }
  }
  printf(
      "EFFD generated %ld | KFP candidates %ld | matched candidates %ld | generated D with >=1 matched candidate %zu (%.4f) | windows dphi %.3f deta %.3f dpT/pT %.2f\n",
      ngen, ncand, nmatch, gotgen.size(), ngen ? double(gotgen.size()) / ngen : 0., WPHI, WETA, WPT);
  printf(
      "EFFD phi reference, matched candidates with all daughters inside the window at: decay point %ld | closest approach, sense + %ld | sense - %ld\n",
      nref[0], nref[1], nref[2]);
  if (TM.ok)
  {  // [emb-truthC]
    long ndt = 0;
    for (auto& [sq, v] : truth)
      for (auto& [gi, t] : v)
      {
        bool all = t.nd > 0;
        for (int k = 0; k < 3; k++)
          if (t.q[k] != 0 && !t.dtrk[k]) all = false;
        ndt += all;
      }
    printf("EFFDC generated %ld | all daughters in the truth table %ld | candidates matched by clusters %ld (kinematically %ld, both with the same decay %ld) | generated with >=1 candidate matched by clusters %zu (%.4f)\n",
           ngen, ndt, ncm, nmatch, nboth, gotc.size(), ngen ? double(gotc.size()) / ngen : 0.);
  }
  fo->cd();
  tg->Write();
  tc->Write();
  fo->Close();
}
