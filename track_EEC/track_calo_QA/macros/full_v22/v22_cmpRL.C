// per-jet EEC (r = 1, calibrated 10-30 GeV) of file b over file a, per R_L bin, for T0 and T1, weighted and unweighted
//   root -b -q 'v22_cmpRL.C("a.root","b.root")'
#include <TFile.h>
#include <TH2.h>
#include <TH3.h>
#include <cmath>
#include <cstdio>
void v22_cmpRL(const char *fa, const char *fb, int r = 1)
{
  TFile A(fa), B(fb);
  auto *ea = (TH3D *) A.Get("h22_eecCal"), *eb = (TH3D *) B.Get("h22_eecCal");
  auto *na = (TH2D *) A.Get("h22_nJetCal"), *nb = (TH2D *) B.Get("h22_nJetCal");
  const int zlo = 2, zhi = 4;  // calibrated bins 10-15, 15-20, 20-30
  double ja = 0, jb = 0;
  for (int z = zlo; z <= zhi; z++) { ja += na->GetBinContent(z, r + 1); jb += nb->GetBinContent(z, r + 1); }
  std::printf("jets r=%d cal 10-30: a %.0f, b %.0f\n", r, ja, jb);
  std::printf("%8s %8s | %16s %16s | %16s %16s | %9s %9s\n", "R_L lo", "R_L hi", "T0 pairs b/a", "T0 EEC b/a", "T1 pairs b/a", "T1 EEC b/a", "T0 a/jet", "T1/T0 a");
  for (int x = 1; x <= ea->GetNbinsX(); x++)
  {
    double v[2][2][2] = {};  // file, variant, weighted
    double e2[2][2][2] = {};
    for (int f = 0; f < 2; f++)
      for (int t = 0; t < 2; t++)
        for (int w = 0; w < 2; w++)
          for (int z = zlo; z <= zhi; z++)
          {
            TH3D *h = f ? eb : ea;
            const int y = (t * 3 + r) * 2 + w + 1;
            v[f][t][w] += h->GetBinContent(x, y, z);
            e2[f][t][w] += std::pow(h->GetBinError(x, y, z), 2);
          }
    auto rat = [&](int t, int w, double &err) {
      const double a = v[0][t][w] / ja, b = v[1][t][w] / jb;
      if (a <= 0 || b <= 0) { err = 0; return 0.; }
      const double q = b / a;
      err = q * std::sqrt(e2[0][t][w] / (v[0][t][w] * v[0][t][w]) + e2[1][t][w] / (v[1][t][w] * v[1][t][w]));
      return q; };
    double s[4];
    const double q0 = rat(0, 0, s[0]), q1 = rat(0, 1, s[1]), q2 = rat(1, 0, s[2]), q3 = rat(1, 1, s[3]);
    std::printf("%8.4f %8.4f | %7.3f +- %5.3f %7.3f +- %5.3f | %7.3f +- %5.3f %7.3f +- %5.3f | %9.4f %9.3f\n", ea->GetXaxis()->GetBinLowEdge(x), ea->GetXaxis()->GetBinUpEdge(x),
                q0, s[0], q1, s[1], q2, s[2], q3, s[3], v[0][0][0] / ja, v[0][0][1] > 0 ? v[0][1][1] / v[0][0][1] : 0.);
  }
}
