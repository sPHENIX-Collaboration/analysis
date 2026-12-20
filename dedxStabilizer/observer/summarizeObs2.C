// summarizeObs2.C - per-segment peaks of r = dE/dx / expected in momentum bins, for pions, kaons and protons (2026-12-16).
// Input to the gain + offset test: per segment, r = g + delta / expected  (dE/dx = g * expected + delta).
//
// Seeds with >= 30 TPC clusters, |eta| < 1. Species windows: halfway between the expected peaks of neighbouring species
// in THIS segment (golden peak positions x the segment's pion gain, from a first pass), so the peak finder does not
// lock onto pions or kaons, nor lose a low-gain segment's protons:
//   pions   p bins 0.25-0.30-0.35-0.40-0.50-0.60
//   kaons   p bins 0.25-0.35-0.45
//   protons p bins 0.40-0.45-0.50-0.55-0.60-0.70-0.80
// Output tree "pts": one entry per (segment, species, bin) with peak r, its error, sigma, entries, <p>, <expected>.
//
// root -b -q -l -e 'gSystem->Load("summarizeObs2_C.so"); summarizeObs2("/path/<run>/obs_*.root","<run>","work/sum2")'

#include <TChain.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace obs2
{
  std::vector<double> fitPeak(TH1D *h, double s0)
  {
    if (h->GetEntries() < 100) return {NAN, NAN, NAN};
    double m = h->GetBinCenter(h->GetMaximumBin());
    double s = s0;
    TF1 g("g", "gaus");
    for (int it = 0; it < 5; ++it)
    {
      g.SetRange(m - s, m + s);
      g.SetParameters(h->GetMaximum(), m, s);
      h->Fit(&g, "QRN0");
      m = g.GetParameter(1);
      s = std::abs(g.GetParameter(2));
      if (!(s > 0) || s > 5 * s0) return {NAN, NAN, NAN};
    }
    return {m, g.GetParError(1), s};
  }

  const std::vector<std::vector<double>> kEdges = {
      {0.25, 0.30, 0.35, 0.40, 0.50, 0.60},              // pions
      {0.25, 0.35, 0.45},                                // kaons
      {0.40, 0.45, 0.50, 0.55, 0.60, 0.70, 0.80}};       // protons

  int binOf(int sp, double p)
  {
    const auto &e = kEdges[sp];
    if (p < e.front() || p >= e.back()) return -1;
    return int(std::upper_bound(e.begin(), e.end(), p) - e.begin()) - 1;
  }

  struct Acc
  {
    std::unique_ptr<TH1D> h;
    double sp = 0, se = 0;
    long n = 0;
  };
}  // namespace obs2
using namespace obs2;

// corrected: use dedxc (cluster map x track factor, observer run with corrWithTrack, the calibration pass) and only the
// seeds it was applied to (corrst == 2: valid crossing); false = raw dedx of every seed.
void summarizeObs2(const char *pattern, const char *tag, const char *outdir, bool corrected = false, const char *refCurves = "dedxReferenceCurves.root")
{
  TFile fg(refCurves);  // expected dE/dx curves g_<sp>_center vs p
  TGraph *G[3] = {(TGraph *) fg.Get("g_pi_center"), (TGraph *) fg.Get("g_K_center"), (TGraph *) fg.Get("g_p_center")};

  TChain ch("seeds");
  ch.Add(pattern);
  ch.SetBranchStatus("*", false);
  int seg;
  float p, eta, dedx;
  short ntpc, corrst = 2;
  const char *dvar = corrected ? "dedxc" : "dedx";
  for (const char *b : {"seg", "p", "eta", "ntpc", dvar}) ch.SetBranchStatus(b, true);
  ch.SetBranchAddress("seg", &seg);
  ch.SetBranchAddress("p", &p);
  ch.SetBranchAddress("eta", &eta);
  ch.SetBranchAddress("ntpc", &ntpc);
  ch.SetBranchAddress(dvar, &dedx);
  if (corrected)
  {
    ch.SetBranchStatus("corrst", true);
    ch.SetBranchAddress("corrst", &corrst);
  }

  // pass 1: keep the selected seeds in memory and fit each segment's pion peak (0.3<p<0.6), which gives the
  // segment's gain k = r_pi / r_pi(golden). The species windows below follow k, so a low-gain segment (O+O, 808xx)
  // does not push its proton peak out of the proton window.
  struct Trk
  {
    int seg;
    float p, dedx;
  };
  std::vector<Trk> T;
  std::map<int, std::unique_ptr<TH1D>> HP;
  const long n = ch.GetEntries();
  for (long i = 0; i < n; ++i)
  {
    ch.GetEntry(i);
    if (ntpc < 30 || std::abs(eta) > 1 || !(dedx > 0) || p < 0.25 || p > 0.8) continue;
    if (corrected && corrst != 2) continue;
    T.push_back({seg, p, dedx});
    if (p > 0.3 && p < 0.6)
    {
      auto &h = HP[seg];
      if (!h)
      {
        h = std::make_unique<TH1D>(Form("hp%d", seg), "", 250, 0, 2.5);
        h->SetDirectory(nullptr);
      }
      h->Fill(dedx / G[0]->Eval(p));
    }
  }
  // golden (79509-16) peak positions of r for pi, K, p
  const double kGold[3] = {0.769, 0.84, 0.927};
  std::map<int, double> K;
  for (auto &[sg, h] : HP)
  {
    auto f = fitPeak(h.get(), 0.15);
    K[sg] = std::isfinite(f[0]) ? f[0] / kGold[0] : 1.;
  }

  // pass 2: peaks per species and p bin; species boundaries halfway between the expected peaks of this segment
  std::map<long, Acc> A;  // key = seg*100 + sp*10 + bin
  for (const auto &t : T)
  {
    const double k = K.count(t.seg) ? K[t.seg] : 1.;
    const double e[3] = {G[0]->Eval(t.p), G[1]->Eval(t.p), G[2]->Eval(t.p)};
    const double pk[3] = {k * kGold[0] * e[0], k * kGold[1] * e[1], k * kGold[2] * e[2]};  // expected peak dE/dx
    const double bPiK = 0.5 * (pk[0] + pk[1]), bKP = 0.5 * (pk[1] + pk[2]), bPiP = 0.5 * (pk[0] + pk[2]);
    for (int sp = 0; sp < 3; ++sp)
    {
      const int b = binOf(sp, t.p);
      if (b < 0) continue;
      if (sp == 0 && t.dedx > bPiK) continue;
      if (sp == 1 && (t.dedx < bPiK || t.dedx > bKP)) continue;
      if (sp == 2 && t.dedx < std::max(bKP, bPiP)) continue;
      auto &a = A[t.seg * 100L + sp * 10 + b];
      if (!a.h)
      {
        a.h = std::make_unique<TH1D>(Form("h%ld", t.seg * 100L + sp * 10 + b), "", 250, 0, 2.5);
        a.h->SetDirectory(nullptr);
      }
      a.h->Fill(t.dedx / e[sp]);
      a.sp += t.p;
      a.se += 1. / e[sp];
      ++a.n;
    }
  }

  gSystem->mkdir(outdir, true);
  TFile fo(Form("%s/sum2_%s.root", outdir, tag), "RECREATE");
  TTree t("pts", "per segment, species, p bin: peak of dE/dx / expected");
  int run = std::atoi(tag), oseg, sp, bin;
  double r, er, sig, pm, em;
  long nent;
  t.Branch("run", &run);
  t.Branch("seg", &oseg);
  t.Branch("sp", &sp);  // 0 pi, 1 K, 2 p
  t.Branch("bin", &bin);
  t.Branch("r", &r);
  t.Branch("er", &er);
  t.Branch("sig", &sig);
  t.Branch("n", &nent);
  t.Branch("pmean", &pm);
  t.Branch("emean", &em);  // 1/<1/expected> of the entries
  int nfit = 0;
  for (auto &[k, a] : A)
  {
    oseg = int(k / 100);
    sp = int(k / 10 % 10);
    bin = int(k % 10);
    auto f = fitPeak(a.h.get(), sp == 2 ? 0.12 : 0.15);
    r = f[0];
    er = f[1];
    sig = f[2];
    nent = a.n;
    pm = a.sp / a.n;
    em = a.n / a.se;  // harmonic mean: r = g + delta/E averages to g + delta <1/E>
    if (std::isfinite(r)) ++nfit;
    t.Fill();
  }
  t.Write();
  fo.Close();
  std::printf("SUM2 %s seeds %ld kept %zu points %zu fitted %d\n", tag, n, T.size(), A.size(), nfit);
}
