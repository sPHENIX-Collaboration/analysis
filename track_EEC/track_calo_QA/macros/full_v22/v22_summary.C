// v22 quick summary of a merged trackJetEEC file (data or one sim sample), optionally against a second file
// (e.g. the _mbdVtx cross-check or another production):
//   root -b -q 'v22_summary.C("a.root")'   or   root -b -q 'v22_summary.C("a.root", "b.root")'
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>

#include <cstdio>
#include <iostream>
#include <string>

namespace
{
  const char *kCal[7] = {"5-10", "10-15", "15-20", "20-30", "30-40", "40-60", ">60"};
  // in-cone tracks per variant y (v * 3 + r) in calibrated bin cb, from h22_nTrkCal
  double nTrk(TH3D *h, int y, int cb)
  {
    double s = 0;
    for (int x = 1; x <= h->GetNbinsX(); x++) s += h->GetXaxis()->GetBinCenter(x) * h->GetBinContent(x, y + 1, cb + 1);
    return s;
  }
  // sum of a variant's EEC over an R_L range (bins xlo..xhi), calibrated bin cb
  double eecSum(TH3D *h, int y, int cb, int xlo, int xhi)
  {
    double s = 0;
    for (int x = xlo; x <= xhi; x++) s += h->GetBinContent(x, y + 1, cb + 1);
    return s;
  }
  void one(const char *fn)
  {
    TFile f(fn);
    auto *ev = (TH1D *) f.Get("h22_evtCutflow");
    auto *tc = (TH1D *) f.Get("h22_trkCutflow");
    auto *nj = (TH2D *) f.Get("h22_nJetCal");
    auto *nt = (TH3D *) f.Get("h22_nTrkCal");
    auto *ee = (TH3D *) f.Get("h22_eecCal");
    if (!ev || !tc || !nj || !nt || !ee)
    {
      std::cout << fn << ": missing histograms" << std::endl;
      return;
    }
    std::cout << "==== " << fn << std::endl;
    std::cout << "events: sample " << ev->GetBinContent(1) << ", MBD " << ev->GetBinContent(2) << ", vertex " << ev->GetBinContent(3)
              << ", |z| " << ev->GetBinContent(4) << ", >= 1 jet " << ev->GetBinContent(5) << ", timing " << ev->GetBinContent(6) << std::endl;
    std::printf("tracks: C0 %.4g, T1 removes %.2f%% event-wide\n", tc->GetBinContent(9), 100 * (1 - tc->GetBinContent(10) / tc->GetBinContent(9)));
    std::printf("%-6s %10s %8s %8s %9s %9s %10s %10s %10s\n", "cal", "jets r0", "r1/r0", "r2/r0", "T1 rm r1", "trk/jet", "T1/T0 eec", "T1/T0 eec", "T1/T0 eec");
    std::printf("%-6s %10s %8s %8s %9s %9s %10s %10s %10s\n", "", "", "", "", "in-cone", "r1 T1", "RL<0.02", "0.02-0.1", "0.1-0.4");
    // R_L bins: edges 0.01 * 80^(i/30); 0.02 -> i ~ 4.7, 0.1 -> 15.8, 0.4 -> 26.5
    for (int cb = 0; cb < 7; cb++)
    {
      const double j0 = nj->GetBinContent(cb + 1, 1), j1 = nj->GetBinContent(cb + 1, 2), j2 = nj->GetBinContent(cb + 1, 3);
      if (j0 <= 0) continue;
      const double t0 = nTrk(nt, 0 * 3 + 1, cb), t1 = nTrk(nt, 1 * 3 + 1, cb);
      auto rat = [&](int xlo, int xhi) { const double a = eecSum(ee, (0 * 3 + 1) * 2 + 1, cb, xlo, xhi); return a > 0 ? eecSum(ee, (1 * 3 + 1) * 2 + 1, cb, xlo, xhi) / a : 0.; };
      std::printf("%-6s %10.4g %8.3f %8.3f %8.2f%% %9.2f %10.3f %10.3f %10.3f\n", kCal[cb], j0, j1 / j0, j2 / j0, t0 > 0 ? 100 * (1 - t1 / t0) : 0., j1 > 0 ? t1 / j1 : 0., rat(1, 5), rat(6, 16), rat(17, 27));
    }
  }
}  // namespace

void v22_summary(const char *a, const char *b = "")
{
  one(a);
  if (std::string(b).size()) one(b);
}
