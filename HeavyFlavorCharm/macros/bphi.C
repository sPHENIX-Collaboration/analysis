// [hf-p007] bphi.C (user 2026-12-23, "3"): azimuthal dependence of the momentum bias of embedded D+- daughters (tree d of trkdiag3/4).
// b = pT_reco/pT_true - 1 of matched daughters (window as biassplit2.C). Per charge: mean, sin and cos amplitudes S = 2<b sin(phi)>, C = 2<b cos(phi)>
// (phi = generated azimuth; assumes a flat phi distribution). Printed: charge-odd part (positive - negative)/2 and charge-even part (sum/2),
// in eta and pT bins. A TPC displaced or tilted with respect to the field of the reconstruction gives a charge-odd sin/cos(phi) term.
// Usage: bphi.C("tree file", "tag")
#include <TFile.h>
#include <TTree.h>
#include <cmath>
void bphi(const char* f, const char* tag) { TFile F(f); TTree* d = (TTree*) F.Get("d"); if (d == nullptr) { printf("BPH STOP no tree in %s\n", f); return; }
  const char* base = "abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3";
  const char* PC[3] = {"pt>=0.5&&pt<1", "pt>=1&&pt<2", "pt>=2&&pt<10"}; const char* PN[3] = {"pT 0.5-1", "pT 1-2", "pT 2-10"};
  const char* EC[4] = {"abs(eta)<1.1", "eta<-0.4", "abs(eta)<=0.4", "eta>0.4"}; const char* EN[4] = {"all eta", "eta<-0.4", "|eta|<0.4", "eta>0.4"};
  for (int ip = 0; ip < 3; ip++) for (int ie = 0; ie < 4; ie++) { double m[2], em[2], s[2], es[2], c[2], ec[2]; int n[2];
    for (int iq = 0; iq < 2; iq++) { d->Draw("rat-1:phi", Form("%s&&%s&&%s&&q%s0", base, PC[ip], EC[ie], iq ? ">" : "<"), "goff"); n[iq] = d->GetSelectedRows(); double a[6] = {0, 0, 0, 0, 0, 0};
      for (int i = 0; i < n[iq]; i++) { const double b = d->GetV1()[i], x = b * sin(d->GetV2()[i]), y = b * cos(d->GetV2()[i]); a[0] += b; a[1] += b * b; a[2] += x; a[3] += x * x; a[4] += y; a[5] += y * y; }
      const double N = std::max(n[iq], 1); m[iq] = a[0] / N; em[iq] = sqrt(std::max(a[1] / N - m[iq] * m[iq], 0.) / N); const double sx = a[2] / N, sy = a[4] / N;
      s[iq] = 2 * sx; es[iq] = 2 * sqrt(std::max(a[3] / N - sx * sx, 0.) / N); c[iq] = 2 * sy; ec[iq] = 2 * sqrt(std::max(a[5] / N - sy * sy, 0.) / N); }
    printf("BPH %-8s %-8s %-9s N+ %5d N- %5d | odd: mean %+.4f +- %.4f sin %+.4f +- %.4f cos %+.4f +- %.4f | even: mean %+.4f +- %.4f sin %+.4f +- %.4f cos %+.4f +- %.4f\n", tag, PN[ip], EN[ie], n[1], n[0],
           0.5 * (m[1] - m[0]), 0.5 * hypot(em[0], em[1]), 0.5 * (s[1] - s[0]), 0.5 * hypot(es[0], es[1]), 0.5 * (c[1] - c[0]), 0.5 * hypot(ec[0], ec[1]),
           0.5 * (m[1] + m[0]), 0.5 * hypot(em[0], em[1]), 0.5 * (s[1] + s[0]), 0.5 * hypot(es[0], es[1]), 0.5 * (c[1] + c[0]), 0.5 * hypot(ec[0], ec[1])); } }
