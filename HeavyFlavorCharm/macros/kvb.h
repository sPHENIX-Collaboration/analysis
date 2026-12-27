// [hf-p007 ks] kvb.h (2026-12-26; user "compare the K0S kinematic, tracking and analysis cut variable distributions among data, pT-reweighted single K0S
// embedding, pythia K0S embedding"): the variables of the distribution comparison, shared by kvd.C (data), kve.C (embedding) and kvf.C (comparison).
// The candidate selection is that of kscb.h (class E1 + cut set L), used unchanged through kc::eval.
// Every variable is one number per candidate (ne = 1) or one per daughter track (ne = 2: a = track 1, b = track 2). Values outside the range go into the
// first / last bin (kvf.C). Hit counts (MVTX, INTT, TPC, TPOT), dE/dx and the silicon-seed multiplicity are NOT here: they are 0 / -1 in X. Dong's data trees.
#ifndef KVB_H
#define KVB_H
#include "kscb.h"
#include <TMath.h>
namespace kv {
const int NV = 30;
struct Var { const char* n; const char* t; int nb; double lo, hi; int ne; };
const Var V[NV] = {
  {"pt", "K^{0}_{S} p_{T} (GeV/c)", 20, 0.5, 3, 1}, {"eta", "K^{0}_{S} #eta", 15, -1.5, 1.5, 1}, {"phi", "K^{0}_{S} #phi", 16, -TMath::Pi(), TMath::Pi(), 1},
  {"ptmin", "lower daughter p_{T} (GeV/c)", 15, 0, 1.5, 1}, {"ptmax", "higher daughter p_{T} (GeV/c)", 20, 0, 2.5, 1}, {"teta", "daughter #eta", 15, -1.5, 1.5, 2},
  {"tchi2", "log_{10}(track #chi^{2}/ndf)", 30, -0.4, 2.6, 2}, {"tndf", "track ndf", 21, 28, 112, 2}, {"tpterr", "log_{10}(track #sigma(p_{T})/p_{T})", 20, -3, -1, 2},
  {"kpterr", "log_{10}(K^{0}_{S} #sigma(p_{T})/p_{T})", 16, -3, -1.4, 1}, {"kmerr", "K^{0}_{S} mass error (MeV)", 25, 0, 5, 1}, {"ntv", "tracks of the primary vertex", 20, 1.5, 41.5, 1},
  {"pvndf", "primary-vertex ndf", 15, 0, 90, 1}, {"pvz", "primary-vertex z (cm)", 20, -10, 10, 1}, {"npv", "vertices in the crossing", 6, 0.5, 6.5, 1},
  {"lxy", "L_{xy} (cm)", 20, 0.5, 4.5, 1}, {"l3d", "decay length (cm)", 20, 0.5, 8.5, 1}, {"ctau", "KFParticle decay time", 25, 0, 150, 1},
  {"lpdca", "log_{10}(pair DCA / cm)", 19, -4.5, -0.7, 1}, {"lchi2", "log_{10}(vertex #chi^{2}/ndf)", 22, -3, 1.4, 1}, {"ldira", "log_{10}(1 - DIRA)", 24, -7.1, -2.3, 1},
  {"kip", "log_{10}(K^{0}_{S} DCA to PV / cm)", 22, -3.4, 1, 1}, {"fdchi2", "log_{10}(flight-distance #chi^{2})", 18, 3.4, 7, 1}, {"lerr", "log_{10}(#sigma(L_{xy}) / cm)", 20, -3, -1, 1},
  {"dcamin", "log_{10}(min |DCA_{xy}| / cm)", 20, -1.7, 0.3, 1}, {"dcamax", "log_{10}(max |DCA_{xy}| / cm)", 24, -1.7, 0.7, 1}, {"dcasig", "log_{10}(min |DCA_{xy}| / #sigma)", 28, 0.5, 3.3, 1},
  {"kipxy", "log_{10}(|K^{0}_{S} DCA_{xy} to PV| / cm)", 22, -4.4, 0, 1}, {"ldiraxy", "log_{10}(1 - DIRA_{xy})", 26, -7.1, -1.9, 1}, {"lpdcaxy", "log_{10}(pair DCA_{xy} / cm)", 24, -5.5, -0.7, 1}};
const int NX = 23; const char* XL[NX] = {"K_S0_phi", "track_1_pseudorapidity", "track_2_pseudorapidity", "track_1_chi2", "track_2_chi2", "track_1_nDoF", "track_2_nDoF", "track_1_pTErr", "track_2_pTErr",
  "K_S0_pTErr", "K_S0_massErr", "nTracksOfVertex", "primary_vertex_nDoF", "K_S0_decayLength", "K_S0_decayTime", "K_S0_PV_DCA", "K_S0_FDchi2", "K_S0_decayLengthErr_xy",
  "track_1_PV_DCA_sig_xy", "track_2_PV_DCA_sig_xy", "K_S0_PV_DCA_xy", "K_S0_DIRA_xy", "track_1_track_2_DCA_xy"};
struct Rx { TLeaf* l[NX];  // call after kc::Rd::init (which switches all branches off first)
  bool init(TTree* t) { for (int i = 0; i < NX; i++) { l[i] = t->GetLeaf(XL[i]); if (!l[i]) { printf("KV STOP no leaf %s\n", XL[i]); return false; } t->SetBranchStatus(l[i]->GetBranch()->GetName(), 1); } return true; }
  double v(int i) const { return l[i]->GetValue(); } };
inline double lg(double x) { return (std::isfinite(x) && x > 1e-12) ? log10(x) : -12; }  // non-positive -> first bin
inline void vals(const kc::Rd& r, const Rx& e, float* a, float* b) {
  for (int i = 0; i < NV; i++) { a[i] = -9999; b[i] = -9999; }
  const double pt = r.v(1), p1 = r.v(11), p2 = r.v(12), d1 = fabs(r.v(7)), d2 = fabs(r.v(8));
  a[0] = pt; a[1] = r.v(9); a[2] = e.v(0); a[3] = std::min(p1, p2); a[4] = std::max(p1, p2); a[5] = e.v(1); b[5] = e.v(2);
  a[6] = lg(e.v(3) / std::max(e.v(5), 1.)); b[6] = lg(e.v(4) / std::max(e.v(6), 1.)); a[7] = e.v(5); b[7] = e.v(6);
  a[8] = p1 > 0 ? lg(e.v(7) / p1) : 12; b[8] = p2 > 0 ? lg(e.v(8) / p2) : 12; a[9] = pt > 0 ? lg(e.v(9) / pt) : 12; a[10] = 1000 * e.v(10);
  a[11] = e.v(11); a[12] = e.v(12); a[13] = r.v(10); a[14] = r.v(15); a[15] = r.v(2); a[16] = e.v(13); a[17] = e.v(14);
  a[18] = lg(r.v(3)); a[19] = lg(r.v(4) / std::max(r.v(5), 1.)); a[20] = log10(std::max(1 - r.v(6), 1e-7)); a[21] = lg(e.v(15)); a[22] = lg(e.v(16)); a[23] = lg(e.v(17));
  a[24] = lg(std::min(d1, d2)); a[25] = lg(std::max(d1, d2)); a[26] = lg(std::min(fabs(e.v(18)), fabs(e.v(19)))); a[27] = lg(fabs(e.v(20))); a[28] = log10(std::max(1 - e.v(21), 1e-7)); a[29] = lg(e.v(22));
  for (int i = 0; i < NV; i++) { if (!std::isfinite(a[i])) a[i] = 1e30; if (!std::isfinite(b[i])) b[i] = 1e30; } }
}
#endif
