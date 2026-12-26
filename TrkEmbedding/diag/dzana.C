// [note] summary of cldat.C ntuples: median TPC - silicon z per TPC side for data tracks and embedded pions.
//   seed:  stored TPC-seed z0 - silicon-seed z0 (seeding step, does not depend on the bias of this job)
//   clus:  TPC clusters (at the job's bias) - silicon-seed line
// selection: pT > 1, >= 3 MVTX hits, crossing as given (0 = triggered crossing), side from the TPC clusters.
#include <TFile.h>
#include <TNtuple.h>
#include <algorithm>
#include <cmath>
#include <vector>
void med(TNtuple* d, const char* expr, const char* cut, double& m, double& e, long& n)
{
  n = d->Draw(expr, cut, "goff");
  m = e = 0;
  if (n < 5) return;
  std::vector<double> a(d->GetV1(), d->GetV1() + n);
  std::sort(a.begin(), a.end());
  m = a[n / 2];
  e = 1.2533 * 0.5 * (a[int(0.8413 * n)] - a[int(0.1587 * n)]) / std::sqrt((double) n);
}
void dzana(const char* f, const char* tag)
{
  TFile F(f);
  auto* d = (TNtuple*) F.Get("d");
  if (!d)
  {
    printf("DZD %s no ntuple\n", tag);
    return;
  }
  for (int emb = 0; emb < 2; emb++)
    for (int s = 0; s < 2; s++)
    {
      double m1, e1, m2, e2;
      long n1, n2;
      TString c = Form("emb==%d&&side==%d&&pt>1&&nm>=3&&xc==0", emb, s);
      med(d, "tz-sz", c + "&&abs(tz-sz)<8", m1, e1, n1);
      med(d, "dzc", c, m2, e2, n2);
      printf(
          "DZD %s %-8s %s crossing 0 | N %6ld | seed z0 TPC-Si %+.4f+-%.4f cm | clusters-Si line %+.4f+-%.4f cm (N %ld)\n",
          tag, emb ? "embedded" : "data", s ? "north" : "south", n1, m1, e1, m2, e2, n2);
    }
  for (int s = 0; s < 2; s++)
    for (int x = 0; x < 2; x++)
    {
      double m2, e2;
      long n2;
      med(d, "dzc", Form("emb==0&&side==%d&&pt>1&&nm>=3&&%s", s, x ? "xc>0&&xc<360" : "xc==0&&abs(zmean)<40"), m2, e2,
          n2);
      printf("DZX %s data %s %s | clusters-Si line %+.4f+-%.4f cm (N %ld)\n", tag, s ? "north" : "south",
             x ? "crossings 1-359 (crossing-corrected)" : "crossing 0, |z|<40 cm", m2, e2, n2);
    }
  for (int emb = 0; emb < 2; emb++)
    for (int s = 0; s < 2; s++)
      for (int iz = 0; iz < 3; iz++)
      {
        const double z0[4] = {0, 30, 60, 105};
        double m1, e1, m2, e2;
        long n1, n2;
        TString c =
            Form("emb==%d&&side==%d&&pt>1&&nm>=3&&xc==0&&abs(zmean)>=%g&&abs(zmean)<%g", emb, s, z0[iz], z0[iz + 1]);
        med(d, "tz-sz", c + "&&abs(tz-sz)<8", m1, e1, n1);
        med(d, "dzc", c, m2, e2, n2);
        printf(
            "DZZ %s %-8s %s crossing 0 mean cluster |z| %3.0f-%3.0f | seed z0 TPC-Si %+.4f+-%.4f cm | clusters-Si line %+.4f+-%.4f cm (N %ld)\n",
            tag, emb ? "embedded" : "data", s ? "north" : "south", z0[iz], z0[iz + 1], m1, e1, m2, e2, n2);
      }
  for (int s = 0; s < 2; s++)
  {
    double m2, e2;
    long n2;
    med(d, "dzc", Form("emb==0&&side==%d&&pt>2&&nm>=3&&ni>=1&&xc==0", s), m2, e2, n2);
    printf("DZX %s data %s pT>2, INTT>=1, crossing 0 | clusters-Si line %+.4f+-%.4f cm (N %ld)\n", tag,
           s ? "north" : "south", m2, e2, n2);
  }
}
