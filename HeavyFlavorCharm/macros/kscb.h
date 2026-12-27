// [hf-p007 ks] kscb.h (2026-12-26; user "compare K0S data and embedding from the two runs"): selection, variables and histograms shared by
// kscd.C (data) and ksce.C (embedding), so both use the same code.
// Selection = event class E1 + cut set L of ksrate2.C = level L of kseff.C: K0S pT 0.5-3 GeV/c, both tracks in the same crossing 1-359, |z_PV| < 10 cm,
// mass 0.40-0.60 GeV, X. Dong's skim (DIRA > 0.995, L_xy > 0.5 cm, pair DCA < 0.2 cm, |DCA_xy| > 0.02 cm for both tracks).
// Mass = K_S0_mass of KFParticle, no momentum-scale correction, in data and embedding.
// Histograms: TH2D <pre>_<var> (x = variable in fine bins, values outside the range go into the first / last bin; y = mass, 200 bins 0.40-0.60 GeV)
// and TH1D <pre>_m. Coarse bins are formed in kscf.C.
#ifndef KSCB_H
#define KSCB_H
#include <TTree.h>
#include <TLeaf.h>
#include <TBranch.h>
#include <TH1D.h>
#include <TH2D.h>
#include <cmath>
#include <algorithm>
namespace kc {
const int NV = 9; const char* VN[NV] = {"pt", "lxy", "pdca", "chi2n", "ldira", "dcaxy", "aeta", "ptmin", "npv"};
const int NF[NV] = {50, 100, 40, 40, 47, 100, 15, 30, 6}; const double LO[NV] = {0.5, 0.5, 0, 0, -7, 0.02, 0, 0, 0.5}, HI[NV] = {3, 10.5, 0.2, 20, -2.3, 1.02, 1.5, 1.5, 6.5};
const int NLEAF = 17; const char* LEAF[NLEAF] = {"K_S0_mass", "K_S0_pT", "K_S0_decayLength_xy", "track_1_track_2_DCA", "K_S0_chi2", "K_S0_nDoF", "K_S0_DIRA", "track_1_PV_DCA_xy", "track_2_PV_DCA_xy",
  "K_S0_pseudorapidity", "primary_vertex_z", "track_1_pT", "track_2_pT", "track_1_bunch_crossing", "track_2_bunch_crossing", "nPrimaryVerticesOfBC", "eventNumber"};
struct Rd { TLeaf* l[NLEAF];
  bool init(TTree* t) { t->SetBranchStatus("*", 0); for (int i = 0; i < NLEAF; i++) { l[i] = t->GetLeaf(LEAF[i]); if (!l[i]) { printf("KSC STOP no leaf %s\n", LEAF[i]); return false; } t->SetBranchStatus(l[i]->GetBranch()->GetName(), 1); } return true; }
  double v(int i) const { return l[i]->GetValue(); } };
struct KV { double m, pt, x[NV]; bool sel; };
inline KV eval(const Rd& r) { KV k; k.m = r.v(0); k.pt = r.v(1); const double lxy = r.v(2), pd = r.v(3), c2 = r.v(4) / std::max(r.v(5), 1.), dira = r.v(6), d1 = fabs(r.v(7)), d2 = fabs(r.v(8)), pvz = r.v(10);
  const int x1 = (int) r.v(13), x2 = (int) r.v(14);
  k.sel = k.pt >= 0.5 && k.pt < 3 && x1 == x2 && x1 >= 1 && x1 <= 359 && fabs(pvz) < 10 && k.m >= 0.40 && k.m < 0.60 && dira > 0.995 && lxy > 0.5 && pd < 0.2 && d1 > 0.02 && d2 > 0.02;
  k.x[0] = k.pt; k.x[1] = lxy; k.x[2] = pd; k.x[3] = c2; k.x[4] = log10(std::max(1 - dira, 1e-7)); k.x[5] = std::min(d1, d2); k.x[6] = fabs(r.v(9)); k.x[7] = std::min(r.v(11), r.v(12)); k.x[8] = r.v(15); return k; }
struct Hs { TH2D* h[NV]; TH1D* m;
  void book(const char* pre) { for (int i = 0; i < NV; i++) h[i] = new TH2D(Form("%s_%s", pre, VN[i]), "", NF[i], LO[i], HI[i], 200, 0.40, 0.60); m = new TH1D(Form("%s_m", pre), "", 200, 0.40, 0.60); }
  void fill(const KV& k) { for (int i = 0; i < NV; i++) { const double w = (HI[i] - LO[i]) / NF[i]; h[i]->Fill(std::min(std::max(k.x[i], LO[i] + 0.5 * w), HI[i] - 0.5 * w), k.m); } m->Fill(k.m); } };
}
#endif
