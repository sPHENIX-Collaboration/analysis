// embeff.C - V0 reconstruction efficiency from the saved outputs of the embedding chunks (TrkEmbedding run/job_emb.sh), computed in this
// package with the candidate selection of the data: CV::Eval of cutvars.h (mode 2: all selection cuts, no crossing requirement), so that
// every cut of the set (daughter |eta| CV_ETADAU, daughter pT CV_PTDAU ...) is one code for data and efficiency. The PID cut is NOT applied
// here (its efficiency is taken from data, pideff7.C): CV_PID7 is removed from the environment.
// Replaces the efficiency files of TrkEmbedding ana/effemb3t.C (string cuts of its config/cuts.h); histogram names as effemb3w.C / effemb3t.C.
//
//   embeff(list, kx, out, nssfmt)     kx = 0: V0 embedded at the crossing-0 vertex, 1: at a vertex of crossings 1-359
// list: one chunk directory D per line (tag = directory name), optional 2nd column = directory of the truth files (default D).
//   from D:      <kfp>_pipi_<tag>.root, <kfp>_ppi_<tag>.root   KFParticle candidates of the embedded event (<kfp> = env EMBEFF_KFP, default kfp)
//   truth files: pairs_<tag>.root (event number -> simulated event), side{0,x}_<tag>.txt (generated V0 and daughters),
//                vtx{0,x}_<tag>.txt (target data vertex; last column 1 = embedded)
// Definition: eps(bin) = N(candidates passing the selection and matched to the generated V0 by both daughters, RECONSTRUCTED variable in the
//   bin) / N(generated V0 with |z_vtx| <= 10 cm, |y| <= 0.5, |eta| <= EMBEFF_DENETA [unset = 1; <= 0 = no eta requirement], TRUE variable in the bin). A matched candidate counts whatever the
//   true pT and y of its V0: migration across the pT and y edges is included (the generation is wider than the measurement: pT from 0
//   GeV/c, |y| < 1.1). env EMBEFF_TRUFID=1 gives the effemb3t.C definition instead (only V0s generated with pT 0.3-6, |eta| <= 1, |y| <= 0.5
//   can be matched). Efficiencies are for V0s with true L_xy <= the generation limit, as before.
// numw_*: as num_* with the crossing requirement of the data in addition (kx = 1: both tracks in crossings 1-359; kx = 0: both in crossing 0).
// Event-level variables (nTracksOfVertex, nSiClass of the data vertex the V0 was placed at): from the seed table of the data segment
//   (data stage), file name pattern nssfmt with {R8} (run, 8 digits) and {S5} (segment, 5 digits); class edges env EMBEFF_CLS
//   (default "5 7 9 11 14 17"). Without a table the value is -99 (underflow of the class axis).
// num2_<sp>_pTvsminDaughterpT_vtx: reconstructed pT vs the smaller daughter pT of the matched candidates (N-1 view of the daughter pT cut
//   when run with CV_PTDAU=0).
#include "cutvars.h"
#include <TH2D.h>
#include <TLorentzVector.h>
#include <TSystem.h>
#include <sstream>
namespace EE {
struct Tru { int sp; double pt, eta, phi, y, lxy, tau; int q[2]; double dpt[2], deta[2], dphi[2]; bool fid; };
static const HistogramInfo PTA("pT", "pT", {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.4, 2.6, 2.8, 3.0, 3.25, 3.5, 3.75, 4.0, 4.5, 5.0, 5.99999}, "pT [GeV/c]");
inline std::string sub(std::string s, const std::string& a, const std::string& b) { size_t p = s.find(a); while (p != std::string::npos) { s.replace(p, a.size(), b); p = s.find(a, p + b.size()); } return s; }
}  // namespace EE
void embeff(const char* list, int kx, const char* outf, const char* nssfmt = "") {
  gSystem->Unsetenv("CV_PID7");
  const bool TF = getenv("EMBEFF_TRUFID") && atoi(getenv("EMBEFF_TRUFID")); const std::string KP = getenv("EMBEFF_KFP") ? getenv("EMBEFF_KFP") : "kfp", X = kx ? "x" : "0";
  std::vector<int> th; { std::istringstream s(getenv("EMBEFF_CLS") ? getenv("EMBEFF_CLS") : "5 7 9 11 14 17"); int v; while (s >> v) th.push_back(v); }
  const std::vector<HistogramInfo> vars = {EE::PTA, BinInfo::final_eta_bins, BinInfo::final_rapidity_bins, BinInfo::final_phi_bins, BinInfo::final_decaytime_bins, BinInfo::final_decaylength_bins, BinInfo::final_nvtxtracks_bins, BinInfo::final_nsiclass_bins};
  const int NV = vars.size(); const int pdg[3] = {310, 3122, -3122}; const char* wn[3] = {"num", "numw", "den"}; const double ptlo = TF ? 0.3 : EE::PTA.bins.front();
  // [lfv0-deneta] |eta| requirement on the generated V0 of the denominator: env EMBEFF_DENETA (unset = 1.0; <= 0 = none, so that the efficiency
  // corrects for the loss of the candidate cut |eta| <= 1 inside |y| <= 0.5: K0S below pT 0.25, Lambda below 0.55 GeV/c)
  const double DE = TF || !getenv("EMBEFF_DENETA") || !*getenv("EMBEFF_DENETA") ? 1.0 : atof(getenv("EMBEFF_DENETA"));
  printf("EMBEFF config: list %s kx %d (V0 at %s) candidates %s_* definition %s denominator V0 |eta| %s daughter |eta| cut %s daughter pT cut %s class edges", list, kx, kx ? "crossings 1-359" : "crossing 0", KP.c_str(), TF ? "effemb3t (EMBEFF_TRUFID=1)" : "with migration", DE > 0 ? Form("<= %.1f", DE) : "no cut",
         getenv("CV_ETADAU") ? getenv("CV_ETADAU") : "none", getenv("CV_PTDAU") ? getenv("CV_PTDAU") : "0.2 (default)"); for (int v : th) printf(" %d", v); printf("\n");
  TFile* fo = new TFile(outf, "RECREATE"); TH1D* H[3][3][8][2]; TH2D* H2[2][3][8]; TH2D* HD[3];
  for (int s = 0; s < 3; s++) { for (int v = 0; v < NV; v++) { std::string vn = std::string("") + vars[v].name; const auto& b = vars[v].bins; const auto& pb = vars[0].bins;
      for (int w = 0; w < 3; w++) for (int u = 0; u < 2; u++) { std::string n = std::string(wn[w]) + "_" + CV::SPN[s] + "_vs" + vn + (u ? "_vtx" : ""); H[w][s][v][u] = new TH1D(n.c_str(), n.c_str(), b.size() - 1, b.data()); H[w][s][v][u]->Sumw2(); }
      if (v) for (int w = 0; w < 2; w++) { std::string n = std::string(w ? "den2_" : "num2_") + CV::SPN[s] + "_pTvs" + vn + "_vtx"; H2[w][s][v] = new TH2D(n.c_str(), n.c_str(), pb.size() - 1, pb.data(), b.size() - 1, b.data()); H2[w][s][v]->Sumw2(); } }
    std::string n = std::string("num2_") + CV::SPN[s] + "_pTvsminDaughterpT_vtx"; std::vector<double> yb; for (int i = 0; i <= 50; i++) yb.push_back(0.01 * i); HD[s] = new TH2D(n.c_str(), n.c_str(), vars[0].bins.size() - 1, vars[0].bins.data(), 50, yb.data()); HD[s]->Sumw2(); }
  long nch = 0, nbad = 0, nnotree = 0, nnotev = 0, nvm = 0, nvt = 0, nnss = 0, nden[3] = {0, 0, 0}, ncand[3] = {0, 0, 0}, nnum[3] = {0, 0, 0}, nnumw[3] = {0, 0, 0}, nout[3] = {0, 0, 0};
  std::ifstream in(list); std::string line;
  while (std::getline(in, line)) { std::istringstream ls(line); std::string d1, d2; ls >> d1 >> d2; if (d1.empty() || d1[0] == '#') continue;
    while (d1.size() > 1 && d1.back() == '/') d1.pop_back(); if (d2.empty()) d2 = d1; while (d2.size() > 1 && d2.back() == '/') d2.pop_back();
    const std::string tag = d1.substr(d1.rfind('/') + 1), fk[2] = {d1 + "/" + KP + "_pipi_" + tag + ".root", d1 + "/" + KP + "_ppi_" + tag + ".root"};
    const std::string fs = d2 + "/side" + X + "_" + tag + ".txt", fp = d2 + "/pairs_" + tag + ".root", fv = d2 + "/vtx" + X + "_" + tag + ".txt";
    { bool ok = true; for (const std::string* f : {&fk[0], &fk[1], &fs, &fp, &fv}) if (gSystem->AccessPathName(f->c_str())) ok = false; if (!ok) { if (nbad++ < 5) printf("EMBEFF incomplete chunk (not used) %s\n", d1.c_str()); continue; } }
    nch++;
    std::map<int, int> pmap; { TFile* pf = TFile::Open(fp.c_str()); TTree* P = pf ? (TTree*) pf->Get("pairs") : nullptr; if (P) { int sq, is; P->SetBranchAddress("seq", &sq); P->SetBranchAddress("isim", &is); for (Long64_t i = 0; i < P->GetEntries(); i++) { P->GetEntry(i); pmap[sq] = is; } } delete pf; }
    std::set<int> vok; std::map<int, double> vz; std::map<int, int> vnt; { std::ifstream iv(fv); int i, s2, nt, ok; double x, y, z; while (iv >> i >> s2 >> x >> y >> z >> nt >> ok) if (ok == 1) { vok.insert(s2); vz[s2] = z; vnt[s2] = nt; } }
    std::map<int, std::vector<std::vector<double>>> side; { std::ifstream is(fs); std::string l; while (std::getline(is, l)) { std::istringstream ss(l); std::vector<double> v; double x; while (ss >> x) v.push_back(x); if (v.size() >= 23) side[(int) v[0]].push_back(v); } }
    // event-level variables of the data vertex (seed table of the data segment; vertex matched by event number, z and track count / crossing)
    std::map<int, std::pair<int, int>> evv;
    if (nssfmt && *nssfmt) { size_t p = tag.rfind("_s"); if (p != std::string::npos && p >= 5) { int run = atoi(tag.substr(p - 5, 5).c_str()), seg = atoi(tag.c_str() + p + 2);
        std::string fn = EE::sub(EE::sub(nssfmt, "{R8}", Form("%08d", run)), "{S5}", Form("%05d", seg)); TFile* nf = gSystem->AccessPathName(fn.c_str()) ? nullptr : TFile::Open(fn.c_str()); TTree* V = nf ? (TTree*) nf->Get("vtx") : nullptr;
        if (V) { nnss++; int evt, ntrk, dd, cr; float z; V->SetBranchAddress("evt", &evt); V->SetBranchAddress("ntrk", &ntrk); V->SetBranchAddress("na_dd", &dd); V->SetBranchAddress("z", &z); V->SetBranchAddress("cross", &cr);
          for (Long64_t i = 0; i < V->GetEntries(); i++) { V->GetEntry(i); auto it = vz.find(evt); if (it == vz.end() || fabs(z - it->second) > 0.002) continue; int nt = vnt[evt]; if (!((cr == 0 && ntrk == nt) || (cr > 0 && cr == nt))) continue;
            int c = 0; for (size_t k = 0; k < th.size(); k++) if (dd >= th[k]) c = k + 1; if (!evv.count(evt)) nvm++; evv[evt] = {ntrk, c}; } }
        else if (nnss == 0 && nch <= 3) printf("EMBEFF no seed table %s\n", fn.c_str());
        delete nf; } }
    nvt += vz.size(); auto evx = [&](int seq, int k) -> double { auto it = evv.find(seq); return it == evv.end() ? -99. : (k ? it->second.second : it->second.first); };
    // generated V0s
    std::map<int, std::vector<EE::Tru>> truth;
    for (auto& [seq, is] : pmap) { auto sit = side.find(is); if (sit == side.end()) continue; std::vector<EE::Tru>& vt = truth[seq]; if (!vok.count(seq)) { nnotev++; continue; }  // no target vertex: nothing embedded, not in the denominator
      for (const auto& v : sit->second) { if (fabs(v[5]) > 10.) continue; int s = -1; for (int k = 0; k < 3; k++) if ((int) v[1] == pdg[k]) s = k; if (s < 0) continue;
        TLorentzVector L; L.SetXYZM(v[6], v[7], v[8], s ? 1.115683 : 0.497611); EE::Tru t; t.sp = s; t.pt = L.Pt(); t.eta = L.Eta(); t.phi = L.Phi(); t.y = L.Rapidity(); t.lxy = v[13]; t.tau = v[12];
        for (int k = 0; k < 2; k++) { int o = 15 + 4 * k; double px = v[o + 1], py = v[o + 2], pz = v[o + 3], pt = std::hypot(px, py); int pid = (int) v[o]; t.q[k] = (pid == 211 || pid == 2212) ? 1 : -1; t.dpt[k] = pt; t.deta[k] = asinh(pz / pt); t.dphi[k] = atan2(py, px); }
        t.fid = t.pt >= ptlo && t.pt <= 6. && (DE <= 0 || fabs(t.eta) <= DE) && fabs(t.y) <= 0.5; if (TF && !t.fid) continue; vt.push_back(t); if (!t.fid) continue;
        nden[s]++; double xv[8] = {t.pt, t.eta, t.y, t.phi, t.tau, t.lxy, evx(seq, 0), evx(seq, 1)};
        for (int v2 = 0; v2 < NV; v2++) { H[2][s][v2][0]->Fill(xv[v2]); H[2][s][v2][1]->Fill(xv[v2]); if (v2) H2[1][s][v2]->Fill(xv[0], xv[v2]); } } }
    // candidates
    for (int fi = 0; fi < 2; fi++) { TFile* kf = TFile::Open(fk[fi].c_str()); TTree* K = kf && !kf->IsZombie() ? (TTree*) kf->Get("DecayTree") : nullptr; if (!K) { nnotree++; delete kf; continue; }
      { CV::Eval e(K, fi ? "Lambda0" : "K_S0", 2); TTreeFormula fev("fev", "eventNumber", K); std::set<std::pair<int, int>> used; auto ev = [&](int q) { return e.f[q]->EvalInstance(); };
        for (Long64_t i = 0; i < K->GetEntries(); i++) { K->LoadTree(i); if (e.f[0]->GetNdata() <= 0 || fev.GetNdata() <= 0) continue; int seq = (int) fev.EvalInstance(); auto it = truth.find(seq); if (it == truth.end()) continue;
          double pt, y, m; int s = e.allpass(pt, y, m); if (s < 0) continue; ncand[s]++;
          const double tp[2] = {ev(CV::Eval::P1), ev(CV::Eval::P2)}, te[2] = {ev(CV::Eval::E1), ev(CV::Eval::E2)}, tf[2] = {ev(CV::Eval::F1), ev(CV::Eval::F2)}; const int tq[2] = {(int) lround(ev(CV::Eval::Q1)), (int) lround(ev(CV::Eval::Q2))};
          for (size_t j = 0; j < it->second.size(); j++) { const EE::Tru& t = it->second[j]; if (t.sp != s || used.count({seq, (int) j})) continue; bool mt[2] = {false, false};
            for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++) if (tq[k] == t.q[d] && fabs(TVector2::Phi_mpi_pi(tf[k] - t.dphi[d])) < 0.03 && fabs(te[k] - t.deta[d]) < 0.03 && fabs(tp[k] / t.dpt[d] - 1) < 0.15) mt[k] = true;
            if (!(mt[0] && mt[1])) continue;
            used.insert({seq, (int) j}); nnum[s]++; if (!t.fid) nout[s]++; const int c1 = (int) ev(CV::Eval::CR1), c2 = (int) ev(CV::Eval::CR2); const bool inw = kx ? (c1 > 0 && c1 < 360 && c2 > 0 && c2 < 360) : (c1 == 0 && c2 == 0); nnumw[s] += inw;
            double xv[8] = {pt, ev(CV::Eval::ETA), y, ev(CV::Eval::PHI), ev(CV::Eval::TAU), ev(CV::Eval::LXY), evx(seq, 0), evx(seq, 1)}; HD[s]->Fill(pt, std::min(tp[0], tp[1]));
            for (int v2 = 0; v2 < NV; v2++) { H[0][s][v2][0]->Fill(xv[v2]); H[0][s][v2][1]->Fill(xv[v2]); if (inw) { H[1][s][v2][0]->Fill(xv[v2]); H[1][s][v2][1]->Fill(xv[v2]); } if (v2) H2[0][s][v2]->Fill(xv[0], xv[v2]); }
            break; } }
        for (auto* q : e.f) delete q; }
      delete kf; }
    if (nch % 1000 == 0) { printf("EMBEFF ... %ld chunks\n", nch); fflush(stdout); } }
  printf("EMBEFF chunks used %ld, incomplete (not used) %ld, candidate files without tree %ld; events without target vertex (not embedded) %ld; seed tables %ld, data vertices matched %ld of %ld\n", nch, nbad, nnotree, nnotev, nnss, nvm, nvt);
  for (int s = 0; s < 3; s++) printf("EMBEFF %-10s generated (fiducial) %7ld | candidates passing the selection %7ld | matched %6ld (of them generated outside the fiducial region %ld) | eps %.4f | with crossing requirement %6ld\n", CV::SPN[s], nden[s], ncand[s], nnum[s], nout[s], nden[s] ? double(nnum[s]) / nden[s] : 0., nnumw[s]);
  for (int s = 0; s < 3; s++) { printf("EMBEFFPT %-10s", CV::SPN[s]); for (int b = 1; b <= 9; b++) { double n = H[0][s][0][1]->GetBinContent(b), d = H[2][s][0][1]->GetBinContent(b); printf(" [%.1f,%.1f) %.0f/%.0f=%.4f", H[0][s][0][1]->GetXaxis()->GetBinLowEdge(b), H[0][s][0][1]->GetXaxis()->GetBinUpEdge(b), n, d, d > 0 ? n / d : 0.); } printf("\n"); }
  fo->Write(); fo->Close(); }
