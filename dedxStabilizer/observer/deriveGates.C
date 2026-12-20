// deriveGates.C: smooth KFParticle dE/dx gates on the stabilized dE/dx, from one curve shape in beta*gamma.
//
//   1. Measure peaks per p bin where a species is separated from the others, with a TWO-SIDED Gaussian (sigma_lo,
//      sigma_hi): the truncated-mean dE/dx is skewed (high side wider), so a symmetric width is wrong on both sides.
//   2. Centre: mu_s(p) = c_s * ALEPH(p/m_s) * (1 - d exp(-p/p0)): one ALEPH-type curve in beta*gamma for all species,
//      fixed by pions and protons (c_pi = c_p = 1; c_K = 1 unless freeCK), times a common low-momentum factor (low-p
//      tracks curl: fewer clusters, other path lengths). A pi+K+p fit in the region where the bands overlap extends
//      the proton measurement to higher p (overlapMask).
//   3. Widths: sigma_lo/mu and sigma_hi/mu = a * (mu/mu_mip)^b each, fitted to pion and proton peaks; kaons = check.
//   4. Gates: lo = mu_s (1 - n_lo sigma_lo/mu), hi = mu_s (1 + n_hi sigma_hi/mu), written as formula TF1s (smooth).
//      nSig = "pi_lo,pi_hi,K_lo,K_hi,p_lo,p_hi" (ana591: "4,4,2,3,3,3").
//
// Input: gateHists.C output summed over runs (hStab = stabilized dE/dx vs p). rPi, rK, rP: start values of the peak
// position relative to the reference curves (refCurves) - p+p defaults; O+O 0.6756, 0.738, 0.812.
// Output: KFP local PID file with explicit gates (pi/K/p _band, _lo, _hi), measured points, settings; plus a check PDF
// (gates on the data, D = dE/dx - mu_X vs p, centre vs beta*gamma, widths, p slices, composition and purity of each gate,
// n-sigma scan). compareGates (optional): an older gates file drawn for comparison on pages 1 and 6-7.
//   root -b -q -l 'deriveGates.C+("gh_sum_pp.root","dedxGates_stabilized_ana591_pp.root","p+p","4,4,2,3,3,3")'
//   O+O: ...,"O+O","4,4,2,3,3,3",0.6756,0.738,0.812)
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPave.h>
#include <TPaletteAxis.h>
#include <TLine.h>
#include <TNamed.h>
#include <TError.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace gates2
{
  const double kMass[3] = {0.13957, 0.49368, 0.93827};
  const char *kSp[3] = {"pi", "K", "p"};
  const char *kSpTex[3] = {"#pi", "K", "p"};
  const int kCol[3] = {kBlack, kBlue + 1, kRed + 1};

  struct Pt
  {
    double p, mu, emu, sl, sh;
  };

  double bifur(double *x, double *a)
  {
    const double s = x[0] < a[1] ? a[2] : a[3];
    return a[0] * std::exp(-0.5 * std::pow((x[0] - a[1]) / s, 2));
  }

  // iterative fit, window mu - w*sl .. mu + w*sh; twoSided false: symmetric Gaussian (sl = sh), single-width method
  bool fitPeak(TH1D &h, double start, double w, bool twoSided, Pt &pt)
  {
    double mu = start, sl = 0.17 * start, sh = 0.17 * start;
    TF1 f("fb", bifur, 0, h.GetXaxis()->GetXmax(), 4);
    for (int i = 0; i < 10; ++i)
    {
      const double x0 = mu - w * sl, x1 = mu + w * sh;
      if (x1 > h.GetXaxis()->GetXmax()) return false;  // truncated window (low-p peaks near the top of the histogram)
      if (h.Integral(h.FindBin(x0), h.FindBin(x1)) < 300) return false;
      f.SetParameters(h.GetBinContent(h.FindBin(mu)), mu, sl, sh);
      f.ReleaseParameter(3);
      if (!twoSided)
      {
        f.FixParameter(3, sl);  // overwritten below: symmetric fit uses one sigma
        f.SetParameter(3, sl);
      }
      TF1 g("g", "gaus", 0, h.GetXaxis()->GetXmax());
      int st;
      if (twoSided) st = h.Fit(&f, "QN0", "", x0, x1);
      else
      {
        g.SetParameters(h.GetBinContent(h.FindBin(mu)), mu, sl);
        st = h.Fit(&g, "QN0", "", x0, x1);
      }
      if (st != 0) return false;
      if (twoSided)
      {
        mu = f.GetParameter(1);
        pt.emu = f.GetParError(1);
        sl = std::abs(f.GetParameter(2));
        sh = std::abs(f.GetParameter(3));
      }
      else
      {
        mu = g.GetParameter(1);
        pt.emu = g.GetParError(1);
        sl = sh = std::abs(g.GetParameter(2));
      }
      if (!(sl > 0) || !(sh > 0) || std::abs(mu / start - 1) > 0.15) return false;
    }
    pt.mu = mu;
    pt.sl = sl;
    pt.sh = sh;
    return true;
  }

  // ALEPH parameterization, x = beta*gamma
  double aleph(double bg, const double *q)
  {
    const double b = bg / std::sqrt(1 + bg * bg);
    return q[0] / std::pow(b, q[3]) * (q[1] - std::pow(b, q[3]) - std::log(q[2] + std::pow(1 / bg, q[4])));
  }
  // low-momentum factor common to all species (low-p tracks curl: fewer clusters, other path lengths)
  double lowp(double p, const double *a) { return 1 - a[7] * std::exp(-p / a[8]); }
  // combined fit: x = 1000*species + beta*gamma; par 0-4 ALEPH, 5 c_K, 6 c_p, 7-8 low-p factor (d, p0)
  double combF(double *x, double *a)
  {
    const int s = int(x[0] / 1000);
    const double bg = x[0] - 1000 * s;
    return (s == 0 ? 1 : a[4 + s]) * aleph(bg, a) * lowp(bg * kMass[s], a);
  }
  std::string alephStr(const double *q, double m, double c)
  {
    const std::string lp = Form("(1-%.8g*exp(-x/%.8g))", q[7], q[8]);
    const std::string bg = Form("(x/%.6f)", m), b = Form("(%s/sqrt(1+%s*%s))", bg.c_str(), bg.c_str(), bg.c_str());
    return lp + Form("*%.8g*%.8g/pow(%s,%.8g)*(%.8g-pow(%s,%.8g)-log(%.8g+pow(1/%s,%.8g)))", c, q[0], b.c_str(), q[3], q[1], b.c_str(), q[3], q[2],
                bg.c_str(), q[4]);
  }
}  // namespace gates2

void deriveGates(const char *in, const char *out, const char *sysLabel = "p+p", const char *nSig = "4,4,3,3,3,3", double rPi = 0.769,
                  double rK = 0.84, double rP = 0.927, bool freeCK = false, bool useLowP = true, int overlapMask = 4, double p0max = 1.0, double minSep = 0.5,
                  double minSepPi = 0.3, const char *runRange = "", const char *refCurves = "dedxReferenceCurves.root",
                  const char *compareGates = "")
{
  using namespace gates2;
  gErrorIgnoreLevel = kError;
  // n sigma per gate edge: pi_lo, pi_hi, K_lo, K_hi, p_lo, p_hi (KFP tests a daughter only against its own hypothesis' gate)
  double nLo[3], nHi[3];
  if (std::sscanf(nSig, "%lf,%lf,%lf,%lf,%lf,%lf", &nLo[0], &nHi[0], &nLo[1], &nHi[1], &nLo[2], &nHi[2]) != 6)
  {
    std::printf("deriveGates: nSig must be \"pi_lo,pi_hi,K_lo,K_hi,p_lo,p_hi\"\n");
    return;
  }
  TFile fg(refCurves);  // expected dE/dx curves g_<sp>_center vs p (start values only)
  const char *gname[3] = {"g_pi_center", "g_K_center", "g_p_center"};
  const double r0[3] = {rPi, rK, rP};
  std::array<TGraph *, 3> cen{};
  for (int s = 0; s < 3; ++s)
    if (!(cen[s] = (TGraph *) fg.Get(gname[s])))
    {
      std::printf("deriveGates: no %s\n", gname[s]);
      return;
    }
  TFile fi(in);
  auto *h = (TH2F *) fi.Get("hStab");
  if (!h) return;
  auto start = [&](int s, double p) { return r0[s] * cen[s]->Eval(p); };

  // ---- 1. measure: two-sided (primary) and symmetric +-1.3 sigma (single-width method, for comparison)
  std::array<std::vector<Pt>, 3> P, Psym;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib)
  {
    const double p = h->GetXaxis()->GetBinCenter(ib);
    std::unique_ptr<TH1D> pr(h->ProjectionY("pr", ib, ib));
    pr->SetDirectory(nullptr);
    for (int s = 0; s < 3; ++s)
    {
      const double es = start(s, p);
      bool sep = true;
      for (int o = 0; o < 3; ++o)
        if (o != s && std::abs(start(o, p) / es - 1) < (s == 0 ? minSepPi : minSep)) sep = false;
      if (!sep) continue;
      Pt pt{p, 0, 0, 0, 0};
      if (fitPeak(*pr, es, 1.5, true, pt)) P[s].push_back(pt);
      if (fitPeak(*pr, es, 1.3, false, pt)) Psym[s].push_back(pt);
    }
  }
  for (int s = 0; s < 3; ++s)
    std::printf("deriveGates: %-2s %zu p bins measured%s\n", kSp[s], P[s].size(),
                P[s].empty() ? "" : Form(", p %.3f-%.3f GeV/c", P[s].front().p, P[s].back().p));
  if (P[0].size() < 5 || P[1].size() < 3 || P[2].size() < 5) return;

  // ---- 2. centre: c_s * ALEPH(p/m_s) * low-p factor, 0.5% systematic per point
  double q[9] = {0.0762, 10.632, 1.33e-5, 1.863, 1.948, 1, 1, 0, 0.1};  // ALICE-like shape; scale set to the pion level below
  q[0] *= start(0, 0.5) / aleph(0.5 / kMass[0], q);
  double cS[3] = {1, 1, 1};
  double chi2ndf = 0;
  auto fitCentre = [&](const std::array<std::vector<Pt>, 3> &A, const std::array<std::vector<Pt>, 3> &B)
  {
    TGraphErrors gfit;
    for (auto *pts : {&A, &B})
      for (int s = 0; s < 3; ++s)
        for (auto &pt : (*pts)[s])
        {
          const int n = gfit.GetN();
          gfit.SetPoint(n, 1000 * s + pt.p / kMass[s], pt.mu);
          gfit.SetPointError(n, 0, std::hypot(pt.emu, 0.005 * pt.mu));
        }
    TF1 fA("fA", combF, 0, 3000, 9);
    fA.SetParameters(q);
    fA.SetParLimits(2, 0, 10);
    fA.SetParLimits(3, 0.3, 8);
    fA.SetParLimits(4, 0.3, 8);
    if (freeCK) fA.SetParLimits(5, 0.8, 1.2);
    else fA.FixParameter(5, 1);
    fA.FixParameter(6, 1);  // pions (bg > 1.1) and protons (bg < 0.8) barely overlap: c_p would trade off against the shape
    if (useLowP)
    {
      if (q[7] == 0) fA.SetParameter(7, 0.2);
      fA.SetParLimits(7, 0, 1);
      fA.SetParLimits(8, 0.02, p0max);
    }
    else
    {
      fA.FixParameter(7, 0);
      fA.FixParameter(8, 0.1);
    }
    for (int it = 0; it < 4; ++it) gfit.Fit(&fA, "QN0");
    gfit.Fit(&fA, "QN0M");
    for (int i = 0; i < 9; ++i) q[i] = fA.GetParameter(i);
    cS[1] = q[5];
    cS[2] = q[6];
    chi2ndf = fA.GetChisquare() / std::max(1, fA.GetNDF());
    std::printf("deriveGates: ALEPH %.5g %.5g %.5g %.5g %.5g, c_K %.4f, low-p d %.4f p0 %.4f, chi2/ndf %.2f (%d points)\n", q[0], q[1], q[2], q[3], q[4], q[5],
                q[7], q[8], chi2ndf, gfit.GetN());
  };
  const std::array<std::vector<Pt>, 3> none;
  fitCentre(P, none);
  const double muMip = aleph(3.5, q);  // width-model reference level (fixed after the first centre fit)
  auto muS = [&](int s, double p) { return cS[s] * aleph(p / kMass[s], q) * lowp(p, q); };

  // ---- 3. widths: sigma_lo/mu, sigma_hi/mu = a (mu/mu_mip)^b, pions + protons
  double wa[2], wb[2];
  for (int side = 0; side < 2; ++side)
  {
    TGraphErrors gw;
    for (int s : {0, 2})
      for (auto &pt : P[s])
      {
        const int n = gw.GetN();
        gw.SetPoint(n, pt.mu / muMip, (side == 0 ? pt.sl : pt.sh) / pt.mu);
        gw.SetPointError(n, 0, 0.003);
      }
    TF1 fW("fW", "[0]*pow(x,[1])", 0.3, 20);
    fW.SetParameters(0.2, -0.1);
    gw.Fit(&fW, "QN0");
    wa[side] = fW.GetParameter(0);
    wb[side] = fW.GetParameter(1);
    std::printf("deriveGates: sigma_%s/mu = %.4f * (mu/%.1f)^%.4f\n", side == 0 ? "lo" : "hi", wa[side], muMip, wb[side]);
  }
  auto wS = [&](int side, double mu) { return wa[side] * std::pow(mu / muMip, wb[side]); };

  // ---- 3b. overlap region: pi + K + p two-sided Gaussians per p slice, widths from the model, centres and amplitudes
  // free (+-8% of the model): extends the measured peaks (protons above 0.66 GeV/c) where species merge. Refit centre.
  std::array<std::vector<Pt>, 3> Pm;
  {
    TF1 f3(
        "f3",
        [&](double *x, double *a)
        {
          double v = 0;
          for (int k = 0; k < 3; ++k)
          {
            const double m = a[2 * k + 1], sg = (x[0] < m ? wS(0, m) : wS(1, m)) * m;
            v += a[2 * k] * std::exp(-0.5 * std::pow((x[0] - m) / sg, 2));
          }
          return v;
        },
        0, h->GetYaxis()->GetXmax(), 6);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib)
    {
      const double p = h->GetXaxis()->GetBinCenter(ib);
      if (p < 0.3 || p > 1.6) continue;
      std::unique_ptr<TH1D> pr(h->ProjectionY("prm", ib, ib));
      pr->SetDirectory(nullptr);
      const double x0 = muS(0, p) * (1 - 2.5 * wS(0, muS(0, p))), x1 = std::min(h->GetYaxis()->GetXmax() - 10, muS(2, p) * (1 + 2.5 * wS(1, muS(2, p))));
      for (int k = 0; k < 3; ++k)
      {
        const double m = muS(k, p);
        f3.SetParameter(2 * k, std::max(1., pr->GetBinContent(pr->FindBin(m))));
        f3.SetParLimits(2 * k, 0, 1e9);
        f3.SetParameter(2 * k + 1, m);
        f3.SetParLimits(2 * k + 1, 0.92 * m, 1.08 * m);
      }
      if (pr->Fit(&f3, "QN0", "", x0, x1) != 0) continue;
      for (int k = 0; k < 3; ++k)
      {
        const double m = f3.GetParameter(2 * k + 1), em = f3.GetParError(2 * k + 1), A = f3.GetParameter(2 * k), eA = f3.GetParError(2 * k);
        bool clean = false;
        for (auto &pt : P[k]) clean |= std::abs(pt.p - p) < 1e-6;
        if (clean || !(overlapMask & (1 << k))) continue;  // single-species fit exists / species not used from the overlap fit
        const double m0 = muS(k, p);
        bool ok = em < 0.015 * m && A > 5 * eA && std::abs(m / m0 - 1) < 0.075;
        for (int o = 0; o < 3; ++o)
          if (o != k && std::abs(f3.GetParameter(2 * o + 1) / m - 1) < 0.12) ok = false;  // components too close: degenerate
        if (ok) Pm[k].push_back({p, m, em, wS(0, m) * m, wS(1, m) * m});
      }
    }
    for (int s = 0; s < 3; ++s)
      std::printf("deriveGates: overlap fit %-2s %zu p bins%s\n", kSp[s], Pm[s].size(),
                  Pm[s].empty() ? "" : Form(", p %.3f-%.3f GeV/c", Pm[s].front().p, Pm[s].back().p));
    const double qOld[9] = {q[0], q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8]};
    fitCentre(P, Pm);
    std::printf("deriveGates: centre change from overlap points: p at 0.9 GeV/c %.3f, K at 0.6 %.3f\n",
                aleph(0.9 / kMass[2], q) * lowp(0.9, q) / (aleph(0.9 / kMass[2], qOld) * lowp(0.9, qOld)),
                aleph(0.6 / kMass[1], q) * lowp(0.6, q) / (aleph(0.6 / kMass[1], qOld) * lowp(0.6, qOld)));
  }

  // ---- 4. gates
  TFile fo(out, "RECREATE");
  std::array<std::array<TF1 *, 3>, 3> G{};
  for (int s = 0; s < 3; ++s)
  {
    const std::string c = alephStr(q, kMass[s], cS[s]);
    const std::string wl = Form("(%.6g*pow((%s)/%.6g,%.6g))", wa[0], c.c_str(), muMip, wb[0]);
    const std::string wh = Form("(%.6g*pow((%s)/%.6g,%.6g))", wa[1], c.c_str(), muMip, wb[1]);
    const std::string expr[3] = {c, Form("(%s)*(1-%.3f*%s)", c.c_str(), nLo[s], wl.c_str()), Form("(%s)*(1+%.3f*%s)", c.c_str(), nHi[s], wh.c_str())};
    const char *suf[3] = {"_band", "_lo", "_hi"};
    for (int k = 0; k < 3; ++k)
    {
      G[s][k] = new TF1((std::string(kSp[s]) + suf[k]).c_str(), expr[k].c_str(), 0.05, 10);
      G[s][k]->SetNpx(2000);
      G[s][k]->Write();
    }
    TGraphErrors gm, gl, gh;
    for (auto &pt : P[s])
    {
      gm.SetPoint(gm.GetN(), pt.p, pt.mu);
      gm.SetPointError(gm.GetN() - 1, 0, pt.emu);
      gl.SetPoint(gl.GetN(), pt.p, pt.sl / pt.mu);
      gh.SetPoint(gh.GetN(), pt.p, pt.sh / pt.mu);
    }
    gm.Write(Form("meas_mu_%s", kSp[s]));
    gl.Write(Form("meas_sigmalo_over_mu_%s", kSp[s]));
    gh.Write(Form("meas_sigmahi_over_mu_%s", kSp[s]));
  }
  const std::string settings =
      Form("stabilized dE/dx (%s, %s); centre c_s*ALEPH(p/m_s)*(1-d*exp(-p/p0)): %.6g %.6g %.6g %.6g %.6g, c_K %.5f, c_p %.5f, d %.5f, p0 %.5f (chi2/ndf %.2f); "
           "lo = centre*(1-n_lo*sigma_lo/mu), hi = centre*(1+n_hi*sigma_hi/mu), n lo/hi pi %.2f/%.2f K %.2f/%.2f p %.2f/%.2f; sigma_lo/mu = %.5f*(centre/%.3f)^%.5f, sigma_hi/mu = %.5f*(centre/%.3f)^%.5f; "
           "two-sided Gaussian peaks; start r pi/K/p %.4f/%.4f/%.4f",
           in, sysLabel, q[0], q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8], chi2ndf, nLo[0], nHi[0], nLo[1], nHi[1], nLo[2], nHi[2], wa[0], muMip, wb[0], wa[1], muMip, wb[1], rPi, rK, rP);
  TNamed("settings", settings.c_str()).Write();
  fo.Close();
  std::printf("deriveGates: wrote %s\n", out);

  // ---- 5. purity from the data: per p slice pi + K + p + e two-sided Gaussians (widths from the model, centres
  // +-6% of the model below 0.9 GeV/c, fixed above; amplitudes free). Purity of gate X = component X in the gate / DATA
  // in the gate: non-Gaussian tails the model does not describe count as impurity.
  // component 3 = electrons: plateau, centre free in 1.2-1.8 x mu_mip, pion-like width.
  auto gint = [](double A, double m, double sl, double sh, double a, double b)
  {
    // integral of the two-sided Gaussian over [a,b] (in x units)
    auto part = [](double s, double m0, double x0, double x1) { return s * std::sqrt(M_PI / 2) * (std::erf((x1 - m0) / (std::sqrt(2.) * s)) - std::erf((x0 - m0) / (std::sqrt(2.) * s))); };
    double v = 0;
    if (a < m) v += part(sl, m, a, std::min(b, m));
    if (b > m) v += part(sh, m, std::max(a, m), b);
    return A * v;
  };
  struct Slice
  {
    double p;
    int ib;
    double A[4], m[4], sl[4], sh[4];
    bool ok;
  };
  std::vector<Slice> SL;
  const double ymaxH = h->GetYaxis()->GetXmax(), bw = h->GetYaxis()->GetBinWidth(1);
  {
    TF1 f4(
        "f4",
        [&](double *x, double *a)
        {
          double v = 0;
          for (int k = 0; k < 4; ++k)
          {
            const double m = a[2 * k + 1], sg = (x[0] < m ? wS(0, m) : wS(1, m)) * m;
            v += a[2 * k] * std::exp(-0.5 * std::pow((x[0] - m) / sg, 2));
          }
          return v;
        },
        0, ymaxH, 8);
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib)
    {
      const double p = h->GetXaxis()->GetBinCenter(ib);
      if (p < 0.19 || p > 1.6) continue;
      std::unique_ptr<TH1D> pr(h->ProjectionY("prp", ib, ib));
      pr->SetDirectory(nullptr);
      for (int k = 0; k < 3; ++k)
      {
        const double m = muS(k, p);
        f4.SetParameter(2 * k, std::max(1., pr->GetBinContent(pr->FindBin(std::min(m, ymaxH - 1)))));
        f4.SetParLimits(2 * k, 0, 1e9);
        f4.ReleaseParameter(2 * k + 1);
        if (p < 0.9 && m < ymaxH)
        {
          f4.SetParameter(2 * k + 1, m);
          f4.SetParLimits(2 * k + 1, 0.94 * m, 1.06 * m);
        }
        else f4.FixParameter(2 * k + 1, m);
      }
      f4.SetParameter(6, 0.01 * f4.GetParameter(0));
      f4.SetParLimits(6, 0, 1e9);
      f4.SetParameter(7, 1.45 * muMip);
      f4.SetParLimits(7, 1.2 * muMip, 1.8 * muMip);
      const double x0 = std::max(2., 0.4 * muS(0, p)), x1 = ymaxH - 2;
      Slice sl{p, ib, {}, {}, {}, {}, pr->Fit(&f4, "QN0L", "", x0, x1) == 0};
      for (int k = 0; k < 4; ++k)
      {
        sl.A[k] = f4.GetParameter(2 * k);
        sl.m[k] = f4.GetParameter(2 * k + 1);
        sl.sl[k] = wS(0, sl.m[k]) * sl.m[k];
        sl.sh[k] = wS(1, sl.m[k]) * sl.m[k];
      }
      SL.push_back(sl);
    }
  }
  // composition of gate X at a slice for edges nl[3], nh[3]; exclusive: X's gate minus the other species' gates (Corral,
  // KFP useExclusiveDedxGates). out: comp[0..3] (pi K p e counts in the region), comp[4] = data - model, nData, totX
  auto gateComp = [&](const Slice &sl, int X, const double *nl, const double *nh, bool excl, double *comp, double &nData, double &totX)
  {
    std::vector<std::pair<double, double>> reg;
    auto edge = [&](int s, int side) { const double mu = muS(s, sl.p); return side == 0 ? mu * (1 - nl[s] * wS(0, mu)) : mu * (1 + nh[s] * wS(1, mu)); };
    reg.push_back({edge(X, 0), std::min(ymaxH, edge(X, 1))});
    if (excl)
      for (int o = 0; o < 3; ++o)
      {
        if (o == X) continue;
        const double a = edge(o, 0), b = edge(o, 1);
        std::vector<std::pair<double, double>> nr;
        for (auto &r : reg)
        {
          if (b <= r.first || a >= r.second) { nr.push_back(r); continue; }
          if (a > r.first) nr.push_back({r.first, a});
          if (b < r.second) nr.push_back({b, r.second});
        }
        reg = nr;
      }
    std::unique_ptr<TH1D> pr(h->ProjectionY("prg", sl.ib, sl.ib));
    pr->SetDirectory(nullptr);
    nData = 0;
    for (int k = 0; k < 5; ++k) comp[k] = 0;
    for (auto &r : reg)
    {
      for (int jb = 1; jb <= pr->GetNbinsX(); ++jb)
        if (const double y = pr->GetBinCenter(jb); y >= r.first && y < r.second) nData += pr->GetBinContent(jb);
      for (int k = 0; k < 4; ++k) comp[k] += gint(sl.A[k], sl.m[k], sl.sl[k], sl.sh[k], r.first, r.second) / bw;
    }
    comp[4] = nData - (comp[0] + comp[1] + comp[2] + comp[3]);
    totX = gint(sl.A[X], sl.m[X], sl.sl[X], sl.sh[X], -1e9, 1e9) / bw;
  };
  // p ranges where each gate is judged (fit identifiable, gates below the histogram top): pi, K, p
  const double pJudge[3][2] = {{0.21, 0.9}, {0.21, 0.6}, {0.3, 0.9}};
  auto integrated = [&](int X, const double *nl, const double *nh, bool excl, double &pur, double &eff)
  {
    double sx = 0, sd = 0, st = 0;
    for (auto &sl : SL)
    {
      if (!sl.ok || sl.p < pJudge[X][0] || sl.p > pJudge[X][1]) continue;
      double c5[5], nd, tx;
      gateComp(sl, X, nl, nh, excl, c5, nd, tx);
      sx += c5[X];
      sd += nd;
      st += tx;
    }
    pur = sd > 0 ? sx / sd : 0;
    eff = st > 0 ? sx / st : 0;
  };
  for (bool excl : {false, true})
  {
    std::printf("deriveGates: %s gates, integrated purity / efficiency (p ranges pi %.2f-%.2f, K %.2f-%.2f, p %.2f-%.2f):", excl ? "EXCLUSIVE" : "own-gate",
                pJudge[0][0], pJudge[0][1], pJudge[1][0], pJudge[1][1], pJudge[2][0], pJudge[2][1]);
    for (int X = 0; X < 3; ++X)
    {
      double pu, ef;
      integrated(X, nLo, nHi, excl, pu, ef);
      std::printf("  %s %.3f/%.3f", kSp[X], pu, ef);
    }
    std::printf("\n");
  }

  // ================= check PDF
  gStyle->SetOptStat(0);
  const std::string base = std::string(out).substr(0, std::string(out).size() - 5);
  std::vector<std::string> pages;
  auto page = [&](TCanvas &c)
  {
    const std::string e = Form("%s_p%zu.eps", base.c_str(), pages.size() + 1);
    c.Print(e.c_str());
    pages.push_back(e);
  };
  TLatex tl;
  tl.SetNDC();
  tl.SetTextSize(0.035);
  std::vector<TObject *> keep;
  auto mkGraph = [&](const std::vector<Pt> &v, int s, int mk, int col, auto fx, auto fy)
  {
    auto *g = new TGraph();
    for (auto &pt : v) g->SetPoint(g->GetN(), fx(pt, s), fy(pt, s));
    g->SetMarkerStyle(mk);
    g->SetMarkerSize(0.8);
    g->SetMarkerColor(col);
    g->SetLineColor(col);
    keep.push_back(g);
    return g;
  };

  std::unique_ptr<TFile> f1(*compareGates ? TFile::Open(compareGates) : nullptr);  // optional older gates, for comparison
  auto get1 = [&](const char *name) -> TF1 * { return f1 && !f1->IsZombie() ? (TF1 *) f1->Get(name) : nullptr; };

  // p1+p2 twice: log-x (pages 1-2), then linear-x (pages 3-4); x to 2 GeV/c, titles just above the frame
  for (int linX = 0; linX < 2; ++linX)
  {
  const double pLo = linX ? 0.1 : 0.15, pHi = 2.0;
  auto titleAbove = [](double l, double r, double t)
  {
    gStyle->SetTitleBorderSize(0);
    gStyle->SetTitleFillColor(0);
    gStyle->SetTitleStyle(0);
    gStyle->SetTitleAlign(21);
    gStyle->SetTitleX(l + 0.5 * (1 - l - r));
    gStyle->SetTitleY(1 - t + 0.008);
    gStyle->SetTitleFontSize(0.045);
  };
  auto narrowPalette = [](TH1 *hp, double r)  // palette inside the narrower right margin, labels not clipped
  {
    gPad->Update();
    if (auto *pal = (TPaletteAxis *) hp->GetListOfFunctions()->FindObject("palette"))
    {
      pal->SetX1NDC(1 - r + 0.005);
      pal->SetX2NDC(1 - r + 0.022);
      pal->SetLabelSize(0.03);
    }
    gPad->Modified();
  };
  // p1: the gates on the stabilized dE/dx (with compareGates: comparison gates left, these gates right)
  {
    TCanvas c("c1", "", f1 ? 1600 : 900, 700);
    if (f1) c.Divide(2, 1);
    for (int k = f1 ? 0 : 1; k < 2; ++k)
    {
      c.cd(f1 ? k + 1 : 0);
      gPad->SetLogx(!linX);
      gPad->SetLogz();
      gPad->SetRightMargin(0.084);
      gPad->SetLeftMargin(0.1);
      gPad->SetTopMargin(0.08);
      titleAbove(0.1, 0.084, 0.08);
      auto *hh = (TH2F *) h->Clone(Form("hh%d_%d", k, linX));
      hh->SetTitle(Form("%s stabilized dE/dx, %s gates;p (GeV/c);dE/dx", sysLabel, k == 0 ? "comparison" : (f1 ? "these" : "its")));
      hh->GetYaxis()->SetRangeUser(0, 1500);
      hh->GetXaxis()->SetRangeUser(pLo, pHi);
      hh->GetYaxis()->SetTitleOffset(1.0);
      hh->GetXaxis()->SetMoreLogLabels();
      hh->GetXaxis()->SetNoExponent();
      hh->Draw("colz");
      narrowPalette(hh, 0.084);
      for (int s = 0; s < 3; ++s)
        for (int j = 0; j < 3; ++j)
        {
          TF1 *f = k == 0 ? get1(Form("%s%s", kSp[s], j == 0 ? "_band" : j == 1 ? "_lo" : "_hi")) : G[s][j];
          if (!f) continue;
          f->SetLineColor(kCol[s]);
          f->SetLineWidth(j == 0 ? 1 : 2);
          f->SetLineStyle(j == 0 ? 2 : 1);
          f->SetRange(pLo, pHi);
          f->DrawCopy("same");
        }
      tl.DrawLatex(0.15, 0.85, k == 0 ? (f1 ? compareGates : "") : Form("n#sigma lo/hi #pi %.1f/%.1f K %.1f/%.1f p %.1f/%.1f", nLo[0], nHi[0], nLo[1], nHi[1], nLo[2], nHi[2]));
    }
    page(c);
  }
  // p2: D_X = dE/dx - mu_X(p) vs p for X = pi, K, p; own band flat at 0,
  // all three species' centres (dashed) and gates (solid) drawn as (line - mu_X)
  {
    TCanvas c("cD", "", 1800, 650);
    c.Divide(3, 1);
    const double ylo[3] = {-300, -600, -1000}, yhi[3] = {900, 900, 900};
    for (int x = 0; x < 3; ++x)
    {
      c.cd(x + 1);
      gPad->SetLogx(!linX);
      gPad->SetLogz();
      gPad->SetRightMargin(0.084);
      gPad->SetLeftMargin(0.13);
      gPad->SetTopMargin(0.08);
      titleAbove(0.13, 0.084, 0.08);
      const int ny = 600;
      auto *hd = new TH2F(Form("hD%d_%d", x, linX), Form("%s: D(%s) = dE/dx - #mu_{%s}(p)   (#pi black, K blue, p red);p (GeV/c);D(%s)", sysLabel, kSpTex[x], kSpTex[x], kSpTex[x]),
                          h->GetNbinsX(), h->GetXaxis()->GetXbins()->GetArray(), ny, ylo[x], yhi[x]);
      keep.push_back(hd);
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib)
      {
        const double p = h->GetXaxis()->GetBinCenter(ib), m = G[x][0]->Eval(p);
        for (int jb = 1; jb <= h->GetNbinsY(); ++jb)
          if (const double w = h->GetBinContent(ib, jb); w > 0) hd->Fill(p, h->GetYaxis()->GetBinCenter(jb) - m, w);
      }
      hd->GetXaxis()->SetRangeUser(pLo, pHi);
      hd->GetYaxis()->SetTitleOffset(1.25);
      hd->GetXaxis()->SetMoreLogLabels();
      hd->GetXaxis()->SetNoExponent();
      hd->Draw("colz");
      narrowPalette(hd, 0.084);
      for (int s = 0; s < 3; ++s)
        for (int j = 0; j < 3; ++j)
        {
          auto *fl = new TF1(Form("fD%d%d%d_%d", x, s, j, linX), [=](double *xx, double *) { return G[s][j]->Eval(xx[0]) - G[x][0]->Eval(xx[0]); }, pLo, pHi, 0);
          fl->SetNpx(800);
          fl->SetLineColor(kCol[s]);
          fl->SetLineWidth(j == 0 ? 1 : 2);
          fl->SetLineStyle(j == 0 ? 2 : 1);
          fl->Draw("same");
          keep.push_back(fl);
        }
    }
    page(c);
  }
  }
  gStyle->SetTitleAlign(13);  // back to ROOT defaults for the remaining pages
  gStyle->SetTitleX(0.01);
  gStyle->SetTitleY(0.995);
  gStyle->SetTitleFontSize(0);
  gStyle->SetTitleBorderSize(2);
  // p2: centre vs beta*gamma + ratio; beta*gamma 0.2-9, log-x with more labels
  {
    TCanvas c("c2", "", 1000, 850);
    TPad up("up", "", 0, 0.35, 1, 1), dn("dn", "", 0, 0, 1, 0.35);
    up.SetBottomMargin(0.01);
    dn.SetTopMargin(0.01);
    dn.SetBottomMargin(0.25);
    up.SetLogx();
    dn.SetLogx();
    up.Draw();
    dn.Draw();
    up.cd();
    const double bgLo = 0.2, bgHi = 9;
    TH1D fr("fr", Form("%s: peak positions vs #beta#gamma;#beta#gamma;dE/dx peak", sysLabel), 100, bgLo, bgHi);
    fr.SetMinimum(0);
    double yTop = 0;  // every point shown in the ratio frame also fits in this one
    for (int s = 0; s < 3; ++s)
      for (const auto *V : {&P[s], &Pm[s]})
        for (const auto &pt : *V)
          if (pt.p / kMass[s] >= bgLo) yTop = std::max(yTop, pt.mu);
    fr.SetMaximum(1.05 * yTop);
    fr.GetXaxis()->SetLabelSize(0);
    fr.GetXaxis()->SetMoreLogLabels();
    fr.GetYaxis()->SetTitleSize(0.08 * 0.35 / 0.65);  // same on-screen size as the lower frame's
    fr.GetYaxis()->SetTitleOffset(0.9);
    fr.Draw();
    const double lgT = 0.045, lgRow = 1.3 * lgT;  // row pitch ~ normal paragraph line spacing
    {  // data set label inside the frame, above the legend
      TLatex dl;
      dl.SetNDC();
      dl.SetTextSize(lgT);
      dl.SetTextAlign(13);
      dl.SetTextFont(42);
      dl.DrawLatex(0.31, 0.885, Form("Run 3 %s, runs %s, ana591", sysLabel, runRange));
    }
    TLegend lg(0.30, 0.80 - 6 * lgRow - 0.02, 0.90, 0.80);
    // frame drawn separately, with room above the first line (it has a superscript)
    auto *lgBox = new TPave(0.30, 0.80 - 6 * lgRow - 0.02, 0.90, 0.80 + 0.035, 1, "NDC");
    lgBox->SetFillStyle(0);
    lgBox->SetLineColor(kBlack);
    lgBox->SetLineWidth(1);
    lgBox->Draw();
    keep.push_back(lgBox);
    lg.SetBorderSize(0);
    lg.SetLineColor(kBlack);
    lg.SetLineWidth(1);
    lg.SetFillStyle(0);
    lg.SetTextSize(lgT);
    lg.SetMargin(0.1);
    lg.AddEntry((TObject *) nullptr, Form("fit: f = c_{s} ALEPH(#beta#gamma) (1-%.3f e^{-p/%.3f}),  #chi^{2}/ndf %.1f", q[7], q[8], chi2ndf), "");
    lg.AddEntry((TObject *) nullptr, "ALEPH = P_{1} #beta^{-P_{4}} (P_{2} - #beta^{P_{4}} - ln(P_{3} + (#beta#gamma)^{-P_{5}}))", "");
    lg.AddEntry((TObject *) nullptr, Form("P_{1-5} = %.2f, %.3f, %.4f, %.3f, %.3f", q[0], q[1], q[2], q[3], q[4]), "");
    for (int s = 0; s < 3; ++s)
    {
      auto *fd = new TF1(Form("fd%d", s), [=](double *x, double *) { return cS[s] * aleph(x[0], q) * lowp(x[0] * kMass[s], q); }, 0.12, 30, 0);
      fd->SetLineColor(kCol[s]);
      fd->SetLineWidth(1);
      fd->SetNpx(500);
      fd->Draw("same");
      keep.push_back(fd);
      auto *g = mkGraph(P[s], s, 20, kCol[s], [](const Pt &pt, int ss) { return pt.p / kMass[ss]; }, [](const Pt &pt, int) { return pt.mu; });
      g->Draw("P same");
      lg.AddEntry(g, Form("%s, c_{%s} = %.3f", kSpTex[s], kSpTex[s], cS[s]), "p");
      mkGraph(Pm[s], s, 24, kCol[s], [](const Pt &pt, int ss) { return pt.p / kMass[ss]; }, [](const Pt &pt, int) { return pt.mu; })->Draw("P same");
    }
    lg.Draw();
    {  // inset: the low-momentum factor alone, vs p (it depends on p, not beta*gamma); above ~0.25 GeV/c the centre is pure ALEPH
      auto *ins = new TPad("ins", "", 0.53, 0.11, 0.895, 0.425);
      keep.push_back(ins);
      ins->SetLeftMargin(0.17);
      ins->SetRightMargin(0.04);
      ins->SetTopMargin(0.06);
      ins->SetBottomMargin(0.24);
      ins->SetFillColor(kWhite);
      ins->SetFillStyle(1001);
      ins->SetBorderMode(0);
      ins->Draw();
      ins->cd();
      auto *fi = new TH1D("fins", ";p (GeV/c);1 - d e^{-p/p_{0}}", 100, 0, 0.6);
      keep.push_back(fi);
      fi->SetMinimum(0.7);
      fi->SetMaximum(1.03);
      for (auto *ax : {fi->GetXaxis(), fi->GetYaxis()})
      {
        ax->SetLabelSize(0.09);
        ax->SetTitleSize(0.09);
        ax->SetNdivisions(505);
      }
      fi->GetXaxis()->SetTitleOffset(1.05);
      fi->GetYaxis()->SetTitleOffset(0.8);
      fi->GetYaxis()->CenterTitle();
      fi->Draw();
      auto *one = new TLine(0, 1, 0.6, 1);
      one->SetLineColor(kGray + 1);
      one->Draw();
      keep.push_back(one);
      auto *flp = new TF1("flp", [=](double *x, double *) { return lowp(x[0], q); }, 0.01, 0.6, 0);
      flp->SetLineColor(kBlack);
      flp->SetLineWidth(2);
      flp->SetNpx(300);
      flp->Draw("same");
      keep.push_back(flp);
      TLatex il;
      il.SetNDC();
      il.SetTextFont(42);
      il.SetTextSize(0.09);
      il.SetTextAlign(31);
      double p99 = 0;  // where the factor reaches 0.99
      for (double p = 0.01; p < 0.6; p += 0.001)
        if (lowp(p, q) >= 0.99) { p99 = p; break; }
      il.DrawLatex(0.93, 0.33, Form("> 0.99 above p = %.2f GeV/c", p99));
      up.cd();
    }
    dn.cd();
    TH1D fr2("fr2", ";#beta#gamma;peak / f", 100, bgLo, bgHi);
    fr2.GetXaxis()->SetMoreLogLabels();
    fr2.GetXaxis()->SetNoExponent();
    fr2.SetMinimum(0.962);
    fr2.SetMaximum(1.038);
    fr2.GetXaxis()->SetTitleSize(0.1);
    fr2.GetXaxis()->SetLabelSize(0.09);
    fr2.GetYaxis()->SetTitleSize(0.08);
    fr2.GetYaxis()->SetTitleOffset(0.5);
    fr2.GetYaxis()->SetLabelSize(0.08);
    fr2.Draw();
    TLine l1(bgLo, 1, bgHi, 1);
    l1.SetLineStyle(2);
    l1.Draw();
    for (int s = 0; s < 3; ++s)
      mkGraph(P[s], s, 20, kCol[s], [](const Pt &pt, int ss) { return pt.p / kMass[ss]; }, [&](const Pt &pt, int ss) { return pt.mu / muS(ss, pt.p); })
          ->Draw("P same");
    for (int s = 0; s < 3; ++s)
      mkGraph(Pm[s], s, 24, kCol[s], [](const Pt &pt, int ss) { return pt.p / kMass[ss]; }, [&](const Pt &pt, int ss) { return pt.mu / muS(ss, pt.p); })
          ->Draw("P same");
    tl.DrawLatex(0.15, 0.32, "full: single-species fits; open: #pi+K+p fit in overlap region");
    page(c);
  }
  // p3: widths, low and high side, vs peak level; symmetric kaon widths for comparison
  {
    TCanvas c("c3", "", 1600, 700);
    c.Divide(2, 1);
    for (int side = 0; side < 2; ++side)
    {
      c.cd(side + 1);
      gPad->SetLogx();
      auto *fr = new TH1D(Form("fw%d", side), Form("%s: #sigma_{%s}/#mu vs peak level;#mu / f(#beta#gamma=3.5);#sigma_{%s}/#mu", sysLabel, side ? "hi" : "lo", side ? "hi" : "lo"),
                          100, 0.7, 12);
      keep.push_back(fr);
      fr->SetMinimum(0.0);
      fr->SetMaximum(0.35);
      fr->Draw();
      auto *fw = new TF1(Form("fwm%d", side), "[0]*pow(x,[1])", 0.7, 12);
      fw->SetParameters(wa[side], wb[side]);
      fw->SetLineColor(kGreen + 2);
      fw->Draw("same");
      keep.push_back(fw);
      auto *lg = new TLegend(0.45, 0.68, 0.88, 0.88);
      keep.push_back(lg);
      lg->SetBorderSize(0);
      for (int s = 0; s < 3; ++s)
      {
        auto *g = mkGraph(P[s], s, s == 1 ? 24 : 20, kCol[s], [&](const Pt &pt, int) { return pt.mu / muMip; },
                          [=](const Pt &pt, int) { return (side ? pt.sh : pt.sl) / pt.mu; });
        g->Draw("P same");
        lg->AddEntry(g, Form("%s%s", kSpTex[s], s == 1 ? " (not in fit)" : ""), "p");
      }
      auto *gk = mkGraph(Psym[1], 1, 26, kAzure + 7, [&](const Pt &pt, int) { return pt.mu / muMip; }, [](const Pt &pt, int) { return pt.sl / pt.mu; });
      gk->Draw("P same");
      lg->AddEntry(gk, "K, symmetric #pm1.3#sigma", "p");
      lg->AddEntry(fw, Form("%.3f (#mu/#mu_{mip})^{%.3f}", wa[side], wb[side]), "l");
      lg->Draw();
    }
    page(c);
  }
  // p slices: these gates solid, comparison gates dashed
  {
    const double ps[12] = {0.2, 0.25, 0.28, 0.3, 0.33, 0.36, 0.4, 0.45, 0.5, 0.6, 0.7, 0.85};
    for (int pg = 0; pg < 2; ++pg)
    {
      TCanvas c(Form("c4%d", pg), "", 1500, 950);
      c.Divide(3, 2);
      for (int i = 0; i < 6; ++i)
      {
        c.cd(i + 1);
        gPad->SetLogy();
        const double p = ps[6 * pg + i];
        const int ib = h->GetXaxis()->FindBin(p);
        auto *pr = h->ProjectionY(Form("sl%d", 6 * pg + i), ib, ib);
        pr->SetTitle(Form("%s, p %.3f-%.3f GeV/c;dE/dx;seeds", sysLabel, h->GetXaxis()->GetBinLowEdge(ib), h->GetXaxis()->GetBinUpEdge(ib)));
        pr->Rebin(4);
        pr->GetXaxis()->SetRangeUser(0, std::min(h->GetYaxis()->GetXmax(), 1.5 * G[2][2]->Eval(p)));
        pr->SetLineColor(kGray + 2);
        pr->SetMinimum(0.5);
        pr->Draw("hist");
        const double ymax = pr->GetMaximum() * 2, ymin = 0.5;
        for (int s = 0; s < 3; ++s)
          for (int j = 1; j < 3; ++j)
          {
            auto *l = new TLine(G[s][j]->Eval(p), ymin, G[s][j]->Eval(p), ymax);
            l->SetLineColor(kCol[s]);
            l->SetLineWidth(2);
            l->Draw();
            if (auto *f = get1(Form("%s%s", kSp[s], j == 1 ? "_lo" : "_hi")))
            {
              auto *l2 = new TLine(f->Eval(p), ymin, f->Eval(p), ymax * 0.3);
              l2->SetLineColor(kCol[s]);
              l2->SetLineStyle(2);
              l2->Draw();
            }
          }
        if (i == 0) tl.DrawLatex(0.35, 0.83, "solid: these gates, dashed: comparison (#pi black, K blue, p red)");
      }
      page(c);
    }
  }
  // purity pages: (a) example slice fits, (b) composition of each gate at the chosen n sigma, (c,d) n_lo and n_hi scans
  {
    const double ps[6] = {0.25, 0.3, 0.36, 0.45, 0.6, 0.8};
    TCanvas c("cS", "", 1500, 950);
    c.Divide(3, 2);
    for (int i = 0; i < 6; ++i)
    {
      c.cd(i + 1);
      gPad->SetLogy();
      const Slice *best = nullptr;
      for (auto &sl : SL)
        if (!best || std::abs(sl.p - ps[i]) < std::abs(best->p - ps[i])) best = &sl;
      if (!best) continue;
      auto *pr = h->ProjectionY(Form("sfp%d", i), best->ib, best->ib);
      pr->SetTitle(Form("%s, p %.3f-%.3f GeV/c: #pi+K+p+e fit;dE/dx;seeds", sysLabel, h->GetXaxis()->GetBinLowEdge(best->ib), h->GetXaxis()->GetBinUpEdge(best->ib)));
      pr->GetXaxis()->SetRangeUser(0, std::min(ymaxH, 1.6 * muS(2, best->p)));
      pr->SetMinimum(0.5);
      pr->SetLineColor(kGray + 2);
      pr->Draw("hist");
      const int cc[4] = {kBlack, kBlue + 1, kRed + 1, kMagenta + 1};
      auto *ft = new TF1(Form("ft%d", i), [=](double *x, double *) {
        double v = 0;
        for (int k = 0; k < 4; ++k) v += best->A[k] * std::exp(-0.5 * std::pow((x[0] - best->m[k]) / (x[0] < best->m[k] ? best->sl[k] : best->sh[k]), 2));
        return v; }, 0, ymaxH, 0);
      ft->SetNpx(1000);
      ft->SetLineColor(kGreen + 2);
      ft->Draw("same");
      keep.push_back(ft);
      for (int k = 0; k < 4; ++k)
      {
        auto *fk = new TF1(Form("fc%d%d", i, k), [=](double *x, double *) { return best->A[k] * std::exp(-0.5 * std::pow((x[0] - best->m[k]) / (x[0] < best->m[k] ? best->sl[k] : best->sh[k]), 2)); }, 0, ymaxH, 0);
        fk->SetNpx(1000);
        fk->SetLineColor(cc[k]);
        fk->SetLineStyle(2);
        fk->Draw("same");
        keep.push_back(fk);
      }
      for (int s = 0; s < 3; ++s)
        for (int j = 1; j < 3; ++j)
        {
          auto *l = new TLine(G[s][j]->Eval(best->p), 0.5, G[s][j]->Eval(best->p), pr->GetMaximum());
          l->SetLineColor(kCol[s]);
          l->SetLineWidth(2);
          l->Draw();
          keep.push_back(l);
        }
      if (i == 0) tl.DrawLatex(0.3, 0.83, "green: sum; dashed: #pi K p e(magenta); lines: gates");
    }
    page(c);
  }
  {
    // composition vs p, exclusive gates (solid) with own-gate purity of the species for reference (dashed)
    TCanvas c("cP", "", 1800, 650);
    c.Divide(3, 1);
    const int cc[5] = {kBlack, kBlue + 1, kRed + 1, kMagenta + 1, kOrange + 1};
    const char *nm[5] = {"#pi", "K", "p", "e", "data - model"};
    for (int X = 0; X < 3; ++X)
    {
      c.cd(X + 1);
      auto *fr = new TH1D(Form("fP%d", X), Form("%s: exclusive %s gate (n#sigma %.1f/%.1f);p (GeV/c);fraction of data in gate", sysLabel, kSpTex[X], nLo[X], nHi[X]), 100,
                          pJudge[X][0], pJudge[X][1]);
      fr->SetMinimum(-0.05);
      fr->SetMaximum(1.05);
      fr->Draw();
      keep.push_back(fr);
      auto *lg = new TLegend(0.6, 0.35, 0.88, 0.65);
      lg->SetBorderSize(0);
      keep.push_back(lg);
      for (int k = 0; k < 7; ++k)
      {
        // k 0-4: components (exclusive); 5: own-gate purity of X; 6: exclusive efficiency of X
        auto *g = new TGraph();
        for (auto &sl : SL)
        {
          if (!sl.ok || sl.p < pJudge[X][0] || sl.p > pJudge[X][1]) continue;
          double c5[5], nd, tx;
          gateComp(sl, X, nLo, nHi, k != 5, c5, nd, tx);
          if (nd < 100 && k != 6) continue;
          g->SetPoint(g->GetN(), sl.p, k == 6 ? (tx > 0 ? c5[X] / tx : 0) : k == 5 ? c5[X] / nd : c5[k] / nd);
        }
        g->SetMarkerStyle(k < 5 ? 20 : 24);
        g->SetMarkerSize(0.6);
        g->SetMarkerColor(k < 5 ? cc[k] : k == 5 ? kGray + 1 : kGreen + 2);
        g->SetLineColor(g->GetMarkerColor());
        g->SetLineStyle(k < 5 ? 1 : 2);
        g->Draw("PL same");
        keep.push_back(g);
        lg->AddEntry(g, k < 5 ? nm[k] : k == 5 ? Form("%s purity, own gate only", kSpTex[X]) : Form("%s efficiency (excl.)", kSpTex[X]), "lp");
      }
      lg->Draw();
    }
    page(c);
  }
  {
    // n sigma scans, exclusive gates: one panel per gate edge, integrated purity (solid) and efficiency (dashed) of all
    // three species' gates vs the scanned n sigma (others as set)
    TCanvas c("cN", "", 1800, 1100);
    c.Divide(3, 2);
    const char *edgeName[6] = {"#pi lo", "#pi hi", "K lo", "K hi", "p lo", "p hi"};
    for (int e = 0; e < 6; ++e)
    {
      c.cd(e + 1);
      const int X = e / 2, side = e % 2;
      auto *fr = new TH1D(Form("fN%d", e), Form("%s exclusive gates: scan n#sigma %s;n#sigma (%s);integrated purity / efficiency", sysLabel, edgeName[e], edgeName[e]), 100, 1.5, 5);
      fr->SetMinimum(0.0);
      fr->SetMaximum(1.02);
      fr->Draw();
      keep.push_back(fr);
      auto *lg = new TLegend(0.5, 0.15, 0.88, 0.45);
      lg->SetBorderSize(0);
      keep.push_back(lg);
      for (int Y = 0; Y < 3; ++Y)
        for (int k = 0; k < 2; ++k)
        {
          auto *g = new TGraph();
          for (double n = 1.5; n <= 5.01; n += 0.25)
          {
            double nl[3] = {nLo[0], nLo[1], nLo[2]}, nh[3] = {nHi[0], nHi[1], nHi[2]};
            (side ? nh : nl)[X] = n;
            double pu, ef;
            integrated(Y, nl, nh, true, pu, ef);
            g->SetPoint(g->GetN(), n, k == 0 ? pu : ef);
          }
          g->SetLineColor(kCol[Y]);
          g->SetLineStyle(k == 0 ? 1 : 2);
          g->SetLineWidth(2);
          g->Draw("L same");
          keep.push_back(g);
          lg->AddEntry(g, Form("%s %s", kSpTex[Y], k == 0 ? "purity" : "efficiency"), "l");
        }
      auto *l = new TLine((side ? nHi : nLo)[X], 0, (side ? nHi : nLo)[X], 1.02);
      l->SetLineStyle(3);
      l->Draw();
      keep.push_back(l);
      if (e == 0) lg->Draw();
    }
    page(c);
  }
  std::string cmd = "gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=" + base + ".pdf";
  for (auto &e : pages) cmd += " " + e;
  for (auto &e : pages) cmd += " && rm -f " + e;
  gSystem->Exec(cmd.c_str());
  std::printf("deriveGates: wrote %s.pdf (%zu pages)\n", base.c_str(), pages.size());
}
