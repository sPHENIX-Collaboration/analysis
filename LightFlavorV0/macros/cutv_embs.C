// [emb-cutvs] two-V0 embedding (truth from the V0DecayGen side file): N-1 cut-quantity histograms (cutvars.h, mode 2) for KFP (U02 production) candidates truth-matched to the embedded V0
// (matching and truth definition as effemb10.C; events with a data vertex only). args: kfp pipi, kfp ppi, sim, pairs, vtx txt, output
// [lfv0-in3] copy of LightFlavorRatios hermes_tmp/emb/note/scripts/cutv_embs.C (ana581_2026p005); changed: generated-V0 range = lowest spectrum edge
// of the set (CV_PTKMIN / CV_PTLMIN) to 4 GeV/c, |eta| requirement from EMBEFF_DENETA. "sim" = side{0,x}_<chunk>.txt, vtx = vtx{0,x}_<chunk>.txt.
// Optional pT weight: env CVWFILE = file with TF1 ptw_K_S0, ptw_Lambda0 (normalised at 1 GeV/c).
R__LOAD_LIBRARY(libg4dst.so)
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4VtxPoint.h>
#include <TLorentzVector.h>
#include <fstream>
#include <sstream>
#include "cutvars.h"
struct Tru { int sp; double pt, eta, phi, y; int q[2]; double dpt[2], deta[2], dphi[2]; double lxy = 0, tau = 0; double pv[3] = {0, 0, 0}, dv[3] = {0, 0, 0}, dpx[2] = {0, 0}, dpy[2] = {0, 0}; };
void cutv_embs(const char* kpipi, const char* kppi, const char* simf, const char* pairf, const char* vf, const char* outf) {
  const int pdg[3] = {310, 3122, -3122}; const char* spn[3] = {"K_S0", "Lambda0", "Lambda0bar"}; TFile* fo = new TFile(outf, "RECREATE"); CV::Store S;
  std::vector<HistogramInfo> vars; std::map<std::string, TH1D*> H; std::map<std::string, TH2D*> H2;
  auto evx = [&](int, int) -> double { return 0.; };
  std::map<int, int> pmap; { TFile* pf = TFile::Open(pairf); TTree* P = (TTree*) pf->Get("pairs"); int sq, is; P->SetBranchAddress("seq", &sq); P->SetBranchAddress("isim", &is); for (Long64_t i = 0; i < P->GetEntries(); i++) { P->GetEntry(i); pmap[sq] = is; } }
  std::set<int> vok; std::map<int, double> vz; std::map<int, int> vnt; { std::ifstream in(vf); int i, s2, nt, ok; double x, y, z; while (in >> i >> s2 >> x >> y >> z >> nt >> ok) if (ok == 1) { vok.insert(s2); vz[s2] = z; vnt[s2] = nt; } }
  // [emb-cutvs] truth from the V0DecayGen side file (argument simf; the V0 is not a Geant4 particle), as effemb3t.C; fiducial as cutv_emb.C
  std::map<int, std::vector<double>> side; { std::ifstream in(simf); std::string l; while (std::getline(in, l)) { std::istringstream ss(l); std::vector<double> v; double x; while (ss >> x) v.push_back(x); if (v.size() >= 23) side[(int) v[0]] = v; } }
  const double DE = getenv("EMBEFF_DENETA") ? atof(getenv("EMBEFF_DENETA")) : 1.0;  // [lfv0-in3] |eta| requirement on the generated V0 as macros/embeff.C (DENETA of the set; <= 0: none)
  std::map<int, std::vector<Tru>> truth; long nden[3] = {0, 0, 0};
  for (auto& [seq, is] : pmap) {
    auto sit = side.find(is); if (sit == side.end()) continue; const auto& v = sit->second; if (fabs(v[5]) > 10.) continue;
    std::vector<Tru> vt; int s = -1; for (int k = 0; k < 3; k++) if ((int) v[1] == pdg[k]) s = k; if (s < 0) { truth[seq] = vt; continue; }
    TLorentzVector L; L.SetXYZM(v[6], v[7], v[8], s ? 1.115683 : 0.497611);
    Tru t{s, L.Pt(), L.Eta(), L.Phi(), L.Rapidity()}; t.lxy = v[13]; t.tau = v[12];
    for (int k = 0; k < 2; k++) { int o = 15 + 4 * k; double px = v[o + 1], py = v[o + 2], pz = v[o + 3], pt = std::hypot(px, py); int pid = (int) v[o]; t.q[k] = (pid == 211 || pid == 2212) ? 1 : -1; t.dpt[k] = pt; t.deta[k] = asinh(pz / pt); t.dphi[k] = atan2(py, px); }
    if (t.pt < (s ? CV::ptl_min() : CV::ptk_min()) || t.pt > 4. || (DE > 0 && fabs(t.eta) > DE) || fabs(t.y) > 0.5) { truth[seq] = vt; continue; }  // [lfv0-in3] was: pT 0.6-4, |eta| <= 1
    vt.push_back(t); if (vok.count(seq)) nden[s]++; truth[seq] = vt; }
  long nm[3] = {0, 0, 0};
  TF1* fw[2] = {nullptr, nullptr}; if (getenv("CVWFILE")) { TFile* wf = TFile::Open(getenv("CVWFILE")); fw[0] = (TF1*) wf->Get("ptw_K_S0"); fw[1] = (TF1*) wf->Get("ptw_Lambda0"); printf("CUTVEMB pT weights from %s\n", getenv("CVWFILE")); }
  for (int fidx = 0; fidx < 2; fidx++) { TFile* kf = TFile::Open(fidx ? kppi : kpipi); if (!kf || kf->IsZombie()) continue; TTree* K = (TTree*) kf->Get("DecayTree"); if (!K) continue;
    const char* mn = fidx ? "Lambda0" : "K_S0"; std::vector<int> sps = fidx ? std::vector<int>{1, 2} : std::vector<int>{0};
    CV::Eval E(K, mn, 2); E.update(); auto F = [&](const std::string& x) { return new TTreeFormula(x.c_str(), x.c_str(), K); };
    TTreeFormula* fev = F("eventNumber"); TTreeFormula* tk[2][4]; for (int k = 0; k < 2; k++) { std::string p = "track_" + std::to_string(k + 1) + "_"; tk[k][0] = F(p + "pT"); tk[k][1] = F(p + "pseudorapidity"); tk[k][2] = F(p + "phi"); tk[k][3] = F(p + "charge"); }
    std::set<std::pair<int, int>> used;
    for (Long64_t i = 0; i < K->GetEntries(); i++) { K->GetEntry(i); int seq = (int) fev->EvalInstance(); if (!vok.count(seq)) continue; auto it = truth.find(seq); if (it == truth.end()) continue;
      for (int s : sps) { bool done = false;
        for (size_t j = 0; j < it->second.size() && !done; j++) { const Tru& t = it->second[j]; if (t.sp != s || used.count({seq, (int) j})) continue; bool m[2] = {false, false};
          for (int k = 0; k < 2; k++) { double pt = tk[k][0]->EvalInstance(), eta = tk[k][1]->EvalInstance(), ph = tk[k][2]->EvalInstance(); int q = (int) lround(tk[k][3]->EvalInstance());
            for (int d = 0; d < 2; d++) if (q == t.q[d] && fabs(TVector2::Phi_mpi_pi(ph - t.dphi[d])) < 0.03 && fabs(eta - t.deta[d]) < 0.03 && fabs(pt / t.dpt[d] - 1) < 0.15) m[k] = true; }
          if (!(m[0] && m[1])) continue; used.insert({seq, (int) j}); done = true; CV::gw = fw[0] ? fw[s ? 1 : 0]->Eval(t.pt) / fw[s ? 1 : 0]->Eval(1.0) : 1.; if (E.fill(S, 0, s)) nm[s]++; } } } kf->Close(); }
  printf("CUTVEMB matched in fiducial K %ld L %ld Lbar %ld | generated (data vertex) %ld %ld %ld\n", nm[0], nm[1], nm[2], nden[0], nden[1], nden[2]); fo->cd(); fo->Write(); fo->Close(); }
