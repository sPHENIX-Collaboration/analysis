// [hf-p007] ksmslim.C (user 2026-12-23 "plot K0S mean and sigma from data and embedding"): K0S mass histograms from one of X. Dong's merged
// ana.591/2026p007 KFP_Ks files, in bins of K0S pT, eta and phi (phi separately for eta < 0 and eta > 0). Mass recomputed from the two daughters
// (pion mass): "raw" = stored track pT, "corr" = track pT times the NN momentum-scale (kappa) map of the run period.
// Selection: skim (DIRA > 0.995, Lxy > 0.5 cm, ...) + both tracks in one crossing 1-359, |z_PV| < 10 cm, vertex chi2/ndf < 10, pair DCA < 0.015 cm.
// Output: TH2D h_<raw|corr>_<pt|eta|phis|phin> (x = bin index, y = mass 0.40-0.60 GeV in 1 MeV bins). Usage: ksmslim.C+("KFP_Ks_run000<run>_p<k>.root", "out.root")
#include "c9.h"
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <TParameter.h>
static std::string nnmap7(int r) { const std::string M = getenv("HFC_NNMAP7") ? getenv("HFC_NNMAP7") : "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana591privateKFP_2026p007_v001_";
  const std::string p = r <= 80915 ? "run80904to80915" : (r <= 81566 ? "run81556to81566" : (r <= 81586 ? "run81575to81586" : "run81600to81609")); return M + p + "_20261215/kappa_lookup.csv"; }
static const int NPT = 10; static const double EPT[NPT + 1] = {0.3, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 6};
void ksmslim(const char* f, const char* out) {
  const std::string fs(f); const int run = atoi(fs.substr(fs.find("_run") + 4, 8).c_str()); c6::Kappa K; if (!K.load(nnmap7(run).c_str())) { printf("KSM STOP cannot load %s\n", nnmap7(run).c_str()); return; }
  TFile F(f); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) { printf("KSM STOP no DecayTree in %s\n", f); return; } t->SetBranchStatus("*", 0);
  int npv, x1, x2; unsigned ndf; float chi2, pdca, pvz, kpt, keta, kphi, p[2], e[2], h[2]; Char_t q[2];
  auto B = [&](const char* n, void* a) { t->SetBranchStatus(n, 1); t->SetBranchAddress(n, a); };
  B("K_S0_pT", &kpt); B("K_S0_pseudorapidity", &keta); B("K_S0_phi", &kphi); B("K_S0_chi2", &chi2); B("K_S0_nDoF", &ndf); B("track_1_track_2_DCA", &pdca); B("primary_vertex_z", &pvz); B("nPrimaryVerticesOfBC", &npv);
  B("track_1_bunch_crossing", &x1); B("track_2_bunch_crossing", &x2); B("track_1_pT", &p[0]); B("track_2_pT", &p[1]); B("track_1_pseudorapidity", &e[0]); B("track_2_pseudorapidity", &e[1]);
  B("track_1_phi", &h[0]); B("track_2_phi", &h[1]); B("track_1_charge", &q[0]); B("track_2_charge", &q[1]);
  TFile O(out, "recreate"); const char* KN[2] = {"raw", "corr"}; TH2D* H[2][4];
  for (int k = 0; k < 2; k++) { H[k][0] = new TH2D(Form("h_%s_pt", KN[k]), "", NPT, 0, NPT, 200, 0.40, 0.60); H[k][1] = new TH2D(Form("h_%s_eta", KN[k]), "", 8, -1.1, 1.1, 200, 0.40, 0.60);
    H[k][2] = new TH2D(Form("h_%s_phis", KN[k]), "", 12, -M_PI, M_PI, 200, 0.40, 0.60); H[k][3] = new TH2D(Form("h_%s_phin", KN[k]), "", 12, -M_PI, M_PI, 200, 0.40, 0.60); }
  const double MP = 0.13957039; const Long64_t n = t->GetEntries(); Long64_t nsel = 0, nss = 0;
  for (Long64_t i = 0; i < n; i++) { t->GetEntry(i); if (x1 != x2 || x1 < 1 || x1 > 359 || fabs(pvz) >= 10 || kpt < 0.3 || kpt >= 6 || fabs(keta) >= 1.1) continue; if (chi2 / std::max(ndf, 1u) >= 10 || pdca >= 0.015) continue;
    if (q[0] == q[1]) { nss++; continue; } nsel++; int ib = 0; while (ib < NPT - 1 && kpt >= EPT[ib + 1]) ib++;
    for (int k = 0; k < 2; k++) { double s[4] = {0, 0, 0, 0}; for (int d = 0; d < 2; d++) { const double pt = p[d] * (k ? K(q[d] > 0 ? 1 : -1, p[d], e[d], h[d]) : 1.), px = pt * cos(h[d]), py = pt * sin(h[d]), pz = pt * sinh(e[d]); s[0] += px; s[1] += py; s[2] += pz; s[3] += sqrt(px * px + py * py + pz * pz + MP * MP); }
      const double m = sqrt(std::max(s[3] * s[3] - s[0] * s[0] - s[1] * s[1] - s[2] * s[2], 0.)); H[k][0]->Fill(ib + 0.5, m); H[k][1]->Fill(keta, m); H[k][keta < 0 ? 2 : 3]->Fill(kphi, m); } }
  O.cd(); for (int k = 0; k < 2; k++) for (int v = 0; v < 4; v++) H[k][v]->Write(); TParameter<Long64_t>("run", run).Write(); O.Close();
  printf("KSM run %d entries %lld selected %lld sameSign %lld\n", run, n, nsel, nss); }
