// [hf-p007] bphi2.C (user 2026-12-23, "3"): bias table of embedded D+- daughters for embmass3.C: b = pT_reco/pT_true - 1 of matched daughters
// (window as biassplit2.C) per charge x pT (0.5-1, 1-2, 2-10) x eta (edges -1.1 -0.7 -0.4 0 0.4 0.7 1.1): mean m, S = 2<(b-m) sin(phi)>, C = 2<(b-m) cos(phi)>.
// Line: BPT tag charge(0 neg, 1 pos) ipT ieta N m S C err(S). Usage: bphi2.C("tree file", "tag")
#include <TFile.h>
#include <TTree.h>
#include <cmath>
void bphi2(const char* f, const char* tag) { TFile F(f); TTree* d = (TTree*) F.Get("d"); if (d == nullptr) { printf("BPT STOP no tree in %s\n", f); return; }
  const char* base = "abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3"; const char* PC[3] = {"pt>=0.5&&pt<1", "pt>=1&&pt<2", "pt>=2&&pt<10"}; const double E[7] = {-1.1, -0.7, -0.4, 0, 0.4, 0.7, 1.1};
  for (int iq = 0; iq < 2; iq++) for (int ip = 0; ip < 3; ip++) for (int ie = 0; ie < 6; ie++) { d->Draw("rat-1:phi", Form("%s&&%s&&eta>=%g&&eta<%g&&q%s0", base, PC[ip], E[ie], E[ie + 1], iq ? ">" : "<"), "goff"); const int n = d->GetSelectedRows(); if (n < 10) continue;
    double m = 0; for (int i = 0; i < n; i++) m += d->GetV1()[i]; m /= n; double sx = 0, sxx = 0, sy = 0; for (int i = 0; i < n; i++) { const double b = d->GetV1()[i] - m, x = b * sin(d->GetV2()[i]); sx += x; sxx += x * x; sy += b * cos(d->GetV2()[i]); }
    sx /= n; printf("BPT %s %d %d %d %d %+.5f %+.5f %+.5f %.5f\n", tag, iq, ip, ie, n, m, 2 * sx, 2 * sy / n, 2 * sqrt(std::max(sxx / n - sx * sx, 0.) / n)); } }
