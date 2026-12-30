// [hf-v2x] ksrate3.C (2026-12-29, user: K0S figure like the D+- yield against vertices per event): ksrate2.C for X. Dong's second production,
// whose K0S files hold the events with eventNumber % 10 = 0 and no skim: the skim of the first production (DIRA > 0.995, Lxy > 0.5 cm, pair DCA
// < 0.2 cm, |DCAxy| > 0.02 cm both) is applied here. Nothing else changed; the prescale is corrected in the denominators (evfrac.C).
// [hf-p007] ksrate2.C (user 2026-12-22) = ksrate.C split in transverse decay length: A = all (Lxy > 0.5 skim), S = Lxy < 2 cm, G = Lxy >= 2 cm;
// output lines KSR run E? <cut><A|S|G>. From:
// [hf-p007] ksrate.C (user 2026-12-22): K0S yield per vertex vs rate as a data-driven probe of rate-dependent track/vertex losses.
// X. Dong's merged ana591 KFP_Ks trees (skim: DIRA>0.995, Lxy>0.5 cm, pair DCA<0.2, |DCAxy|>0.02 both), only events in the dvs sample
// segments (seg = eventNumber/1000; denominators from dvtxsplit DVS lines). Classes: E1 = same crossing 1-359, |zPV|<10; E0 = E1 && nPV(BC)==1.
// Cut sets: L = skim only; D = D-like (vertex chi2/ndf<10, pair DCA<0.015, both pT>0.5, 3D PV-DCA>0.01); Q = D + both track chi2/ndf<5;
//           P = vertex chi2/ndf<10, pair DCA<0.015, both pT>0.3; QP = P + both track chi2/ndf<5. pT(K0S) 0.5-3. (hit counts are 0 in the Ks trees)
// Output: KSR run class cut | hist (100 bins 0.40-0.60) -> fit offline. usage ksrate("seglist run seg", "file list")
#include <TFile.h>
#include <TTree.h>
#include <fstream>
#include <set>
#include <cmath>
#include <algorithm>
void ksrate3(const char* seglist, const char* files) {
  std::set<long> segs; int run = 0; { std::ifstream in(seglist); int r, s; while (in >> r >> s) { segs.insert(s); run = r; } }
  long h[2][15][100] = {}; long nsel = 0, nread = 0; std::ifstream L(files); std::string f;
  while (L >> f) { TFile F(f.c_str()); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) continue; t->SetBranchStatus("*", 0);
    int evt, npv, x1, x2; unsigned ndf, n1, n2, t1, t2, mv1, mv2; float dira, dxy1, dxy2, lxy, m, pt, chi2, pdca, p1, p2, d1, d2, c1, c2, pvz;
    auto B = [&](const char* n, void* a) { t->SetBranchStatus(n, 1); t->SetBranchAddress(n, a); };
    // types: check with leaf type at runtime
    B("eventNumber", &evt); TBranch* be = t->GetBranch("eventNumber");
    B("K_S0_DIRA", &dira); B("track_1_PV_DCA_xy", &dxy1); B("track_2_PV_DCA_xy", &dxy2); B("K_S0_mass", &m); B("K_S0_decayLength_xy", &lxy); B("K_S0_pT", &pt); B("K_S0_chi2", &chi2); B("K_S0_nDoF", &ndf); B("track_1_track_2_DCA", &pdca);
    B("track_1_pT", &p1); B("track_2_pT", &p2); B("track_1_PV_DCA", &d1); B("track_2_PV_DCA", &d2); B("track_1_chi2", &c1); B("track_2_chi2", &c2); B("track_1_nDoF", &n1); B("track_2_nDoF", &n2);
    B("primary_vertex_z", &pvz); B("nPrimaryVerticesOfBC", &npv); B("track_1_bunch_crossing", &x1); B("track_2_bunch_crossing", &x2);
    B("track_1_TPC_nHits", &t1); B("track_2_TPC_nHits", &t2); B("track_1_MVTX_nHits", &mv1); B("track_2_MVTX_nHits", &mv2);
    const Long64_t N = t->GetEntries();
    for (Long64_t i = 0; i < N; i++) { be->GetEntry(i); if (!segs.count(evt / 1000)) continue; t->GetEntry(i); nread++;
      if (!(dira > 0.995 && lxy > 0.5 && pdca < 0.2 && fabs(dxy1) > 0.02 && fabs(dxy2) > 0.02)) continue;   // the skim of the first production
      if (pt < 0.5 || pt > 3 || x1 != x2 || x1 < 1 || x1 > 359 || fabs(pvz) >= 10 || m < 0.40 || m >= 0.60) continue; nsel++;
      const int b = (int) ((m - 0.40) / 0.002); const bool e0 = npv == 1;
      const bool D = chi2 / std::max(ndf, 1u) < 10 && pdca < 0.015 && p1 > 0.5 && p2 > 0.5 && fabs(d1) > 0.01 && fabs(d2) > 0.01 ; const bool P = chi2 / std::max(ndf, 1u) < 10 && pdca < 0.015 && p1 > 0.3 && p2 > 0.3;
      const bool Q = D && c1 / std::max(n1, 1u) < 5 && c2 / std::max(n2, 1u) < 5, QP = P && c1 / std::max(n1, 1u) < 5 && c2 / std::max(n2, 1u) < 5; const bool cs[5] = {true, D, Q, P, QP};
      const int lc = lxy < 2 ? 1 : 2; for (int c = 0; c < 5; c++) if (cs[c]) for (int q : {0, lc}) { h[1][3 * c + q][b]++; if (e0) h[0][3 * c + q][b]++; } }
    printf("KSRFILE %s read %ld sel %ld\n", f.c_str(), nread, nsel); fflush(stdout); }
  const char* CN[5] = {"L", "D", "Q", "P", "QP"};
  const char* LN[3] = {"A", "S", "G"}; for (int e = 0; e < 2; e++) for (int c = 0; c < 15; c++) { printf("KSR %d E%d %s%s |", run, e, CN[c / 3], LN[c % 3]); for (int b = 0; b < 100; b++) printf(" %ld", h[e][c][b]); printf("\n"); } }
