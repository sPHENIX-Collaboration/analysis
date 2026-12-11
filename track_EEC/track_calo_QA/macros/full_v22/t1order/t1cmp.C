// T1-order test: v1 = T1 among C0 (nominal), v2 = T1 over all tracks then C0 (min chi2/ndf), v3 = same, C0-passing ranked first
//   root -b -q 't1cmp.C("data.root","sim20.root","sim30.root")'
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TTree.h>
#include <cstdio>
#include <vector>
namespace
{
  const char *kCal[7] = {"5-10", "10-15", "15-20", "20-30", "30-40", "40-60", ">60"};
  double pairs(TH3 *h, int v, int cb, int xlo, int xhi, bool w)
  {
    double s = 0;
    for (int x = xlo; x <= xhi; x++) s += h->GetBinContent(x, (v * 3 + 1) * 2 + (w ? 1 : 0) + 1, cb + 1);
    return s;
  }
  double ntrk(TH3 *h, int v, int cb)
  {
    double s = 0;
    for (int x = 1; x <= h->GetNbinsX(); x++) s += h->GetXaxis()->GetBinCenter(x) * h->GetBinContent(x, v * 3 + 1 + 1, cb + 1);
    return s;
  }
  void one(const char *fn)
  {
    TFile f(fn);
    auto *o = (TH1 *) f.Get("h22_t1Order");
    auto *wf = (TH1 *) f.Get("h22_t1WinFail");
    auto *nj = (TH2 *) f.Get("h22_nJetCal");
    auto *nt = (TH3 *) f.Get("h22_nTrkCal");
    auto *ee = (TH3 *) f.Get("h22_eecCal");
    const double c0 = o->GetBinContent(1);
    std::printf("==== %s\nC0 tracks %.0f; removed: v1 %.3f%%  v2 %.3f%%  v3 %.3f%%\n", fn, c0, 100 * o->GetBinContent(2) / c0, 100 * o->GetBinContent(3) / c0, 100 * o->GetBinContent(4) / c0);
    std::printf("kept by v1 but removed by v2: %.0f (%.3f%% of C0; pT>5: %.0f)   removed by v1 but kept by v2: %.0f\n", o->GetBinContent(5), 100 * o->GetBinContent(5) / c0, o->GetBinContent(9), o->GetBinContent(6));
    std::printf("kept by v1 but removed by v3: %.0f (%.3f%%; pT>5: %.0f)   removed by v1 but kept by v3: %.0f\n", o->GetBinContent(7), 100 * o->GetBinContent(7) / c0, o->GetBinContent(10), o->GetBinContent(8));
    std::printf("all-track groups with a C0 member: %.0f, with a crossing!=0 member: %.0f, bridging >=2 C0 groups: %.0f\n", o->GetBinContent(11), o->GetBinContent(12), o->GetBinContent(13));
    const char *st[9] = {"", "crossing", "vtx list", "DCA", "INTT", "MVTX", "TPC", "quality", "pT"};
    std::printf("v2 winner fails C0 at:");
    for (int i = 2; i <= 9; i++) std::printf(" %s %.0f", st[i - 1], wf->GetBinContent(i));
    std::printf("\n%-6s %8s | %-23s | %-23s | %-23s\n", "cal", "jets r1", "trk/jet v1 v2 v3", "pairs RL<0.02 v1 v2 v3", "wEEC all v2/v1 v3/v1");
    for (int cb = 1; cb < 6; cb++)
    {
      const double j = nj->GetBinContent(cb + 1, 2);
      if (j <= 0) continue;
      const double a = pairs(ee, 1, cb, 1, 30, true);
      std::printf("%-6s %8.4g | %6.3f %6.3f %6.3f    | %6.4f %6.4f %6.4f    | %7.4f %7.4f\n", kCal[cb], j, ntrk(nt, 1, cb) / j, ntrk(nt, 2, cb) / j, ntrk(nt, 3, cb) / j,
                  pairs(ee, 1, cb, 1, 5, false) / j, pairs(ee, 2, cb, 1, 5, false) / j, pairs(ee, 3, cb, 1, 5, false) / j, a > 0 ? pairs(ee, 2, cb, 1, 30, true) / a : 0, a > 0 ? pairs(ee, 3, cb, 1, 30, true) / a : 0);
    }
    // high-pT charge in r1 jets cal > 15, per variant
    auto *t = (TTree *) f.Get("jet22");
    if (!t) return;
    std::vector<float> *tp = nullptr;
    std::vector<int> *q = nullptr, *k = nullptr, *ka = nullptr;
    float cal;
    int req;
    t->SetBranchAddress("trkPt", &tp);
    t->SetBranchAddress("trkQ", &q);
    t->SetBranchAddress("trkKeep", &k);
    t->SetBranchAddress("trkKeepAlt", &ka);
    t->SetBranchAddress("calPt", &cal);
    t->SetBranchAddress("req", &req);
    double n[3][2][2] = {};  // variant, pT bin (5-10, >10), charge
    for (Long64_t i = 0; i < t->GetEntries(); i++)
    {
      t->GetEntry(i);
      if (!(req & 1) || cal < 15) continue;
      for (size_t j = 0; j < tp->size(); j++)
      {
        const float p = (*tp)[j];
        if (p < 5) continue;
        const int b = p >= 10, c = (*q)[j] > 0;
        const bool kk[3] = {(*k)[j] != 0, ((*ka)[j] & 1) != 0, ((*ka)[j] & 2) != 0};
        for (int v = 0; v < 3; v++)
          if (kk[v]) n[v][b][c]++;
      }
    }
    for (int v = 0; v < 3; v++) std::printf("v%d in-jet N-/N+ (cal>15): pT 5-10 %.3f (%.0f/%.0f), >10 %.3f (%.0f/%.0f)\n", v + 1, n[v][0][0] / n[v][0][1], n[v][0][0], n[v][0][1], n[v][1][0] / n[v][1][1], n[v][1][0], n[v][1][1]);
  }
}  // namespace
void t1cmp(const char *a, const char *b = "", const char *c = "")
{
  for (const char *x : {a, b, c})
    if (std::string(x).size()) one(x);
}
