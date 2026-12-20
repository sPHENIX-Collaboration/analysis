// trackResid.C: second, track-level stage of the dE/dx z/angle correction (one run).
// After the cluster map (observer apply mode, branch dedxc), the truncated mean still depends on the track's |eta|:
// the map equalizes cluster MEDIANS per cell, but the 70% truncated mean also responds to the shape of the cluster
// distribution, which changes with dip angle. This measures one factor per |eta| bin from pions:
//   R(|eta|) = peak(all |eta|) / peak(|eta| bin),  peak of dedxc / mu_pi(p) (two-sided Gaussian), 0.30 < p < 0.50 GeV/c.
// R is measured in nb (10) |eta| bins with a windowed-mean peak estimator (~0.15% per bin at 3k events; the two-sided
// Gaussian fit gave ~1.2%). A straight-line fit is printed for reference.
// Output: TH1F <key>_trk (x |eta| 0-1, content R, error = stat), interpolated linearly between bin centres when applied;
// <key>_trk_meas = the measured points. Also prints the signed-eta (south/north) peaks as a symmetry check.
//   root -b -q -l 'trackResid.C+("<residual pass>/81585/obs_*.root","trk_81585.root","corr_81585","<gates file>")'
// gates: any dE/dx gates file with a pion band pi_band (only the pion selection uses it; R is a ratio in |eta|).
#include <TChain.h>
#include <TError.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TVirtualFitter.h>

#include <cmath>
#include <cstdio>
#include <vector>

namespace trkres
{
  double bifur(double *x, double *a)
  {
    const double s = x[0] < a[1] ? a[2] : a[3];
    return a[0] * std::exp(-0.5 * std::pow((x[0] - a[1]) / s, 2));
  }
  bool peak(TH1D &h, double &mu, double &emu)
  {
    mu = h.GetBinCenter(h.GetMaximumBin());
    double sl = 0.17 * mu, sh = 0.25 * mu;
    TF1 f("ftr", bifur, 0, h.GetXaxis()->GetXmax(), 4);
    for (int i = 0; i < 10; ++i)
    {
      f.SetParameters(h.GetMaximum(), mu, sl, sh);
      f.SetParLimits(2, 0.03 * mu, 0.6 * mu);
      f.SetParLimits(3, 0.03 * mu, 0.6 * mu);
      if (h.Integral(h.FindBin(mu - 1.5 * sl), h.FindBin(mu + 1.5 * sh)) < 300) return false;
      if (h.Fit(&f, "QN0L", "", mu - 1.5 * sl, mu + 1.5 * sh) != 0) return false;
      mu = f.GetParameter(1);
      emu = f.GetParError(1);
      sl = std::abs(f.GetParameter(2));
      sh = std::abs(f.GetParameter(3));
    }
    return true;
  }
  // peak position without a fit: iterative mean of the values within +-w (relative) of the current estimate; start at
  // the fitted peak. Error = rms in window / sqrt(N in window). Shifts of the distribution move it like the peak.
  bool wmean(const std::vector<float> &v, double start, double w, double &mu, double &emu)
  {
    mu = start;
    for (int it = 0; it < 50; ++it)
    {
      double s = 0, s2 = 0, n = 0;
      for (float x : v)
        if (std::abs(x - mu) < w * mu)
        {
          s += x;
          s2 += x * x;
          ++n;
        }
      if (n < 300) return false;
      const double m = s / n;
      emu = std::sqrt(std::max(0., s2 / n - m * m) / n);
      const bool conv = std::abs(m - mu) < 1e-5 * mu;
      mu = m;
      if (conv) break;
    }
    return true;
  }
}  // namespace trkres

void trackResid(const char *pattern, const char *out, const char *key = "corr",
                const char *gates = "", int nb = 10,
                bool useFit = false, bool useLine = false)  // peak estimator: windowed mean (default) or two-sided Gaussian fit
{
  using namespace trkres;
  gErrorIgnoreLevel = kError;
  TFile fg(gates);
  auto *band = (TF1 *) fg.Get("pi_band");
  if (!band)
  {
    std::printf("trackResid: no pi_band in %s\n", gates);
    return;
  }
  TChain ch("seeds");
  ch.Add(pattern);
  const Long64_t n = ch.Draw("dedxc:p:eta", "clean==1&&corrst==2&&ntpc>=30&&abs(eta)<1&&p>0.30&&p<0.50", "goff");
  std::vector<std::vector<float>> vb(nb), vs(2 * nb);
  std::vector<float> vAll;
  std::vector<TH1D> hb, hs;
  TH1D hAll("hAll", "", 300, 0, 3);
  for (int i = 0; i < nb; ++i) hb.emplace_back(Form("hb%d", i), "", 300, 0, 3);
  for (int i = 0; i < 2 * nb; ++i) hs.emplace_back(Form("hs%d", i), "", 300, 0, 3);  // signed eta, 2 x nb bins
  for (Long64_t i = 0; i < n; ++i)
  {
    const double r = ch.GetV1()[i] / band->Eval(ch.GetV2()[i]), eta = ch.GetV3()[i];
    const int ib = std::min(nb - 1, int(std::abs(eta) * nb)), is = std::min(2 * nb - 1, int((eta + 1) * nb));
    hAll.Fill(r);
    hb[ib].Fill(r);
    hs[is].Fill(r);
    vAll.push_back(r);
    vb[ib].push_back(r);
    vs[is].push_back(r);
  }
  double m0, e0;
  const double wW = 0.15;  // window half-width relative to the peak (inside the pion peak, ~1 sigma_lo)
  auto est = [&](TH1D &h, const std::vector<float> &v, double &m, double &e)
  {
    if (!peak(h, m, e)) return false;
    return useFit || wmean(v, m, wW, m, e);
  };
  if (!est(hAll, vAll, m0, e0))
  {
    std::printf("trackResid: no pion peak (%lld seeds)\n", n);
    return;
  }
  TFile fo(out, "UPDATE");
  TH1F hR(Form("%s_trk_meas", key), "track-level residual factor, measured;|#eta|;R", nb, 0, 1);
  hR.SetDirectory(nullptr);
  std::printf("trackResid %s: %lld pion seeds; peak estimator %s; peak(all) %.4f\n  |eta| bin   N      peak/all   R = all/peak\n", key, n, useFit ? "two-sided Gaussian fit" : "windowed mean (+-15%)", m0);
  for (int i = 0; i < nb; ++i)
  {
    double m, e;
    if (!est(hb[i], vb[i], m, e))
    {
      std::printf("trackResid: |eta| bin %d: no peak (N %.0f) - refusing to write an incomplete factor\n", i, hb[i].GetEntries());
      return;
    }
    hR.SetBinContent(i + 1, m0 / m);
    hR.SetBinError(i + 1, m0 / m * std::hypot(e / m, e0 / m0));
    std::printf("  %.1f-%.1f  %7.0f   %.4f    %.4f +- %.4f\n", 1.0 / nb * i, 1.0 / nb * (i + 1), hb[i].GetEntries(), m / m0, m0 / m, hR.GetBinError(i + 1));
  }
  TF1 lin("lin", "pol1", 0, 1);
  hR.Fit(&lin, "QN0");
  // stored factor: the measured bins (structure is real at the windowed-mean precision; a line fits poorly), or the
  // line when useLine
  TH1F hF(Form("%s_trk", key), "track-level residual factor;|#eta|;R", nb, 0, 1);
  hF.SetDirectory(nullptr);
  std::vector<double> ci(nb), xc(nb);
  for (int i = 0; i < nb; ++i) xc[i] = hR.GetBinCenter(i + 1);
  TVirtualFitter::GetFitter()->GetConfidenceIntervals(nb, 1, xc.data(), ci.data(), 0.683);
  for (int i = 0; i < nb; ++i)
  {
    hF.SetBinContent(i + 1, useLine ? lin.Eval(xc[i]) : hR.GetBinContent(i + 1));
    hF.SetBinError(i + 1, useLine ? ci[i] : hR.GetBinError(i + 1));
  }
  std::printf("  line fit: R = %.4f %+.4f |eta| (+- %.4f, %.4f), chi2/ndf %.1f/%d\n", lin.GetParameter(0), lin.GetParameter(1), lin.GetParError(0), lin.GetParError(1),
              lin.GetChisquare(), lin.GetNDF());
  std::printf("  signed eta (south -1..0 | north 0..1), peak / all:\n  ");
  for (int i = 0; i < 2 * nb; ++i)
  {
    double m, e;
    std::printf("%s%.3f", i == nb ? " | " : " ", est(hs[i], vs[i], m, e) ? m / m0 : 0.);
  }
  std::printf("\n");
  fo.cd();
  hR.Write("", TObject::kOverwrite);
  hF.Write("", TObject::kOverwrite);
  std::printf("trackResid: wrote %s_trk to %s\n", key, out);
}
