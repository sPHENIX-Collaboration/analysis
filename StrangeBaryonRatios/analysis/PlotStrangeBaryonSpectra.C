
#include <TCanvas.h>
#include <TFitResult.h>
#include <TKey.h>
#include <TMatrixDSym.h>
#include <TROOT.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TString.h>
#include <TStyle.h>
#include <TError.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>


namespace psbm
{
  using Range = std::pair<double, double>;

  struct PlotChannel
  {
    std::string key;
    std::string particleCat, antiCat, combinedCat;     // QA-file category directories
    std::string particleTitle, antiTitle, combinedTitle;
    std::string massTitle;
    double pdgMass = 0.;
    std::string pdgLabel;
    double fitMin = 0., fitMax = 0.;           // plotted range (and the range of the template fits)
    double peakFitMin = 0., peakFitMax = 0.;   // "fit" mode: range of the peak fit (default: fitMin/fitMax)
    double sigmaInit = 0.003, sigmaMin = 0.0005, sigmaMax = 0.03;
    double meanWindow = 0.015;  // allowed |mean - PDG| in the fit
    int rebin = 1;
    bool hasWrongSign = false;
    // "fit" mode: background = pol2 x erf turn-on (acceptance edge of the pair cuts at low pT),
    // fitted next to plain pol2; used only where it describes the data much better (see fitPeak)
    bool edgeBackground = false;
    // pT bins with a lower edge below this value are left out of the yield spectrum and the ratio
    // (their peak panels are still drawn); 0 = all bins
    double minSpectrumPt = 0.;

    // rotated-background mode
    bool hasRotated = false;          // h_mass_rotated exists (channels with a bachelor)
    bool breitWigner = false;         // signal shape: BW (sigma1385, all modes) or Gaussian
    double pdgWidth = 0.;             // BW width Gamma [GeV/c^2]
    double widthMin = 0., widthMax = 0.;
    std::vector<Range> normRanges;    // signal-free regions where rotated is scaled to data
    std::vector<Range> exclRanges;    // left out of normalisation and fit (Xi veto notch / Xi peak)
  };

  bool makePlotChannel(const std::string& key, const std::string& sigmaState, PlotChannel& c)
  {
    c.key = key;
    if (key == "lambda")
    {
      c.particleCat = "Lambda";
      c.antiCat = "AntiLambda";
      c.combinedCat = "all";
      c.particleTitle = "#Lambda";
      c.antiTitle = "#bar{#Lambda}";
      c.combinedTitle = "#Lambda + #bar{#Lambda}";
      c.massTitle = "m_{p#pi} [GeV/c^{2}]";
      c.pdgMass = 1.115683;
      c.fitMin = 1.080;
      c.fitMax = 1.160;
      c.sigmaInit = 0.002;
      c.sigmaMax = 0.007;    // Lambda sigma is 2-5 MeV; a wider "peak" is the acceptance edge
      c.meanWindow = 0.006;  // a mass at +-6 MeV from PDG is not the Lambda (e.g. a fit on the acceptance edge)
      c.edgeBackground = true;
      c.minSpectrumPt = 1.0;  // below 1 GeV/c the pair cuts cut into the Lambda peak (acceptance edge)
      c.rebin = 1;
      return true;
    }
    if (key == "xi" || key == "omega")
    {
      const bool xi = (key == "xi");
      const std::string m = xi ? "#Xi" : "#Omega";
      c.particleCat = "RS_particle";
      c.antiCat = "RS_antiparticle";
      c.combinedCat = "RS";
      c.particleTitle = m + "^{-}";
      c.antiTitle = "#bar{" + m + "}^{+}";
      c.combinedTitle = m + "^{-} + #bar{" + m + "}^{+}";
      c.massTitle = xi ? "m_{#Lambda#pi} [GeV/c^{2}]" : "m_{#LambdaK} [GeV/c^{2}]";
      c.pdgMass = xi ? 1.32171 : 1.67245;
      c.fitMin = xi ? 1.285 : 1.635;
      c.fitMax = xi ? 1.360 : 1.715;
      c.sigmaInit = xi ? 0.0035 : 0.004;
      c.rebin = xi ? 1 : 2;
      c.hasWrongSign = true;
      c.hasRotated = true;
      c.normRanges = xi ? std::vector<Range>{{1.285, 1.305}, {1.340, 1.360}}
                        : std::vector<Range>{{1.635, 1.655}, {1.690, 1.715}};
      return true;
    }
    if (key == "sigma1385")
    {
      const bool plus = (sigmaState == "plus");
      c.particleCat = plus ? "Lambda_piplus" : "Lambda_piminus";
      c.antiCat = plus ? "AntiLambda_piminus" : "AntiLambda_piplus";
      c.combinedCat = plus ? "SigmaPlus_cc" : "SigmaMinus_cc";
      c.particleTitle = plus ? "#Sigma(1385)^{+}" : "#Sigma(1385)^{-}";
      c.antiTitle = plus ? "#bar{#Sigma}(1385)^{-}" : "#bar{#Sigma}(1385)^{+}";
      c.combinedTitle = c.particleTitle + " + " + c.antiTitle;
      c.massTitle = "m_{#Lambda#pi} [GeV/c^{2}]";
      c.pdgMass = plus ? 1.38283 : 1.3872;
      c.fitMin = 1.27;
      c.fitMax = 1.55;
      // "fit" mode: BW + pol2 around the peak only. The full range has the steep rise from
      // threshold and the plateau, which a pol2 cannot follow; the Lambda pi- spectra also
      // have the Xi- at 1.32, so the fit starts above it.
      c.peakFitMin = plus ? 1.325 : 1.335;
      c.peakFitMax = 1.475;
      c.sigmaInit = 0.015;
      c.sigmaMin = 0.003;
      c.sigmaMax = 0.06;
      c.meanWindow = 0.040;
      c.rebin = 2;
      c.hasRotated = true;
      c.breitWigner = true;
      c.pdgWidth = plus ? 0.0360 : 0.0394;
      c.widthMin = 0.010;
      c.widthMax = 0.100;
      c.normRanges = {{1.47, 1.55}};
      // Lambda pi- / AntiLambda pi+: real Xi peak (low cut levels) or the Xi veto notch (from cut09)
      if (!plus) c.exclRanges = {{1.3117, 1.3317}};
      return true;
    }
    return false;
  }

  // "best" / "" / "last" -> the last cutXX_ directory in the file (all cuts applied)
  std::string resolveCutLevel(TFile* f, const std::string& requested)
  {
    if (!requested.empty() && requested != "best" && requested != "last")
    {
      return requested;
    }
    std::string best;
    TIter next(f->GetListOfKeys());
    while (TKey* key = static_cast<TKey*>(next()))
    {
      const std::string name = key->GetName();
      if (name.rfind("cut", 0) == 0 && std::string(key->GetClassName()).find("TDirectory") == 0)
      {
        if (name > best) best = name;  // cut00_ ... cutNN_ sort lexicographically
      }
    }
    return best;
  }

  // bin of x clamped to [1, nbins]: x at the upper edge (fitMax = 1.55 for Sigma*) must not
  // return the overflow bin, which for h_mass_rotated holds every rotated mass above the range
  int binOf(const TH1* h, double x)
  {
    const int b = h->GetXaxis()->FindFixBin(x);
    return std::max(1, std::min(h->GetNbinsX(), b));
  }

  bool inRanges(double x, const std::vector<Range>& rs)
  {
    for (const Range& r : rs)
      if (x > r.first && x < r.second) return true;
    return false;
  }

  struct FitSummary
  {
    bool ok = false;
    double mean = 0., meanErr = 0.;
    double sigma = 0., sigmaErr = 0.;  // Gaussian sigma, or BW Gamma in rotated mode for sigma1385
    bool widthFixed = false;
    bool widthAtLimit = false;         // fitted width ran into its limit -> fit not trustworthy
    double yield = 0., yieldErr = 0.;
    double sInWindow = 0., bInWindow = 0.;
    double chi2ndf = 0.;
    double rotScale = 0.;              // rotated mode: normalisation factor of h_mass_rotated
    bool meanAtLimit = false;          // fitted mass ran into its limit (|m - PDG| = meanWindow) -> not this peak
    bool onEdge = false;               // edge background: a steep turn-on sits right under the peak (edge at its limit)
    double edgeAcc = 1.;               // edge background: turn-on value at mean - 2 sigma (information)
    std::string bkgName = "pol2";      // background model of the fit
  };

  // why a fit is not used for the yield ("" = used)
  std::string rejectReason(const FitSummary& s)
  {
    if (!s.ok) return "fit failed";
    if (s.meanAtLimit) return "mass at the fit limit";
    if (s.widthAtLimit) return "width at the fit limit";
    if (s.onEdge) return "peak on the acceptance edge";
    if (s.yield <= 0. || s.yieldErr >= s.yield) return "no significant peak";
    return "";
  }

  // ---------------------------------------------------------------------------------------------
  // default mode: Gaussian + 2nd-order polynomial (background centred on the PDG mass for stability)
  // ---------------------------------------------------------------------------------------------
  FitSummary fitPeakBW(TH1* h, const PlotChannel& c, bool useLikelihood, bool fixWidth, TF1*& total, TF1*& background);

  // Gaussian + pol2
  FitSummary fitPeakGausPol2(TH1* h, const PlotChannel& c, bool useLikelihood, TF1*& total, TF1*& background)
  {
    FitSummary s;
    const double m0 = c.pdgMass;
    const std::string fname = std::string("f_total_") + h->GetName();
    total = new TF1(fname.c_str(),
                    TString::Format("gaus(0) + [3] + [4]*(x-%.6f) + [5]*(x-%.6f)*(x-%.6f)", m0, m0, m0),
                    c.peakFitMin, c.peakFitMax);
    total->SetNpx(500);

    // starting values: peak height near the PDG mass, background from the window edges
    const int bLo = binOf(h, c.peakFitMin), bHi = binOf(h, c.peakFitMax);
    const double edge = 0.5 * (h->GetBinContent(bLo) + h->GetBinContent(bHi));
    double peak = 0., peakX = m0;
    for (int b = binOf(h, m0 - c.meanWindow); b <= binOf(h, m0 + c.meanWindow); ++b)
    {
      if (h->GetBinContent(b) > peak)
      {
        peak = h->GetBinContent(b);
        peakX = h->GetBinCenter(b);
      }
    }
    const double start[6] = {std::max(peak - edge, 1.), peakX, c.sigmaInit, std::max(edge, 0.1), 0., 0.};
    total->SetParameters(start);
    total->SetParNames("A", "mean", "sigma", "p0", "p1", "p2");
    total->SetParLimits(0, 0., 10. * std::max(peak, 1.) + 10.);
    total->SetParLimits(1, m0 - c.meanWindow, m0 + c.meanWindow);
    total->SetParLimits(2, c.sigmaMin, c.sigmaMax);
    total->SetLineColor(kRed + 1);
    total->SetLineWidth(2);

    if (h->Integral(bLo, bHi) < 5)
    {
      return s;
    }

    TFitResultPtr r = h->Fit(total, useLikelihood ? "SQRL0" : "SQR0");
    if (!r.Get() || !r->IsValid())
    {
      // second attempt with chi2 if the likelihood fit failed (or vice versa), from the same start values
      total->SetParameters(start);
      r = h->Fit(total, useLikelihood ? "SQR0" : "SQRL0");
      if (!r.Get() || !r->IsValid()) return s;
    }

    const double bw = h->GetBinWidth(h->FindBin(m0));
    s.ok = true;
    s.mean = total->GetParameter(1);
    s.meanErr = total->GetParError(1);
    s.sigma = std::abs(total->GetParameter(2));
    s.sigmaErr = total->GetParError(2);
    s.chi2ndf = total->GetNDF() > 0 ? total->GetChisquare() / total->GetNDF() : 0.;
    s.meanAtLimit = std::abs(s.mean - m0) > 0.98 * c.meanWindow;
    s.widthAtLimit = (s.sigma < c.sigmaMin * 1.01 || s.sigma > c.sigmaMax * 0.99);

    // yield = Gaussian integral / bin width, error from the (A, mean, sigma) covariance
    TF1 g("g_tmp", "gaus", c.peakFitMin, c.peakFitMax);
    g.SetParameters(total->GetParameter(0), s.mean, s.sigma);
    const TMatrixDSym cov = r->GetCovarianceMatrix();
    TMatrixDSym covG(3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) covG(i, j) = cov(i, j);
    s.yield = total->GetParameter(0) * s.sigma * std::sqrt(2. * TMath::Pi()) / bw;
    s.yieldErr = g.IntegralError(s.mean - 6. * s.sigma, s.mean + 6. * s.sigma, g.GetParameters(), covG.GetMatrixArray()) / bw;

    background = new TF1((std::string("f_bkg_") + h->GetName()).c_str(),
                         TString::Format("[0] + [1]*(x-%.6f) + [2]*(x-%.6f)*(x-%.6f)", m0, m0, m0),
                         c.peakFitMin, c.peakFitMax);
    background->SetParameters(total->GetParameter(3), total->GetParameter(4), total->GetParameter(5));
    background->SetLineColor(kBlue + 1);
    background->SetLineStyle(2);
    background->SetLineWidth(2);
    background->SetNpx(500);

    // S and B in mean +- 2 sigma
    const double lo = s.mean - 2. * s.sigma, hi = s.mean + 2. * s.sigma;
    s.sInWindow = g.Integral(lo, hi) / bw;
    s.bInWindow = std::max(0., background->Integral(lo, hi) / bw);
    return s;
  }

  // Gaussian + pol2 x erf turn-on: [3] = edge position, [4] = edge width, [5..7] = pol2.
  // A free Minuit fit of all 8 parameters lands in bad local minima (the Gaussian takes the edge),
  // so the non-linear parameters are found first by a GRID SCAN: for every (mean, sigma, edge, width)
  // the 4 amplitudes (Gaussian height, pol2) are linear and solved exactly by weighted least squares
  // (weights 1/N). The best grid point is then refined by Minuit with the edge position and width
  // FIXED (chi2 first, then likelihood); the yield error therefore does not include the edge-shape
  // uncertainty.
  namespace edgefit
  {
    // solve the n x n system A x = b (n <= 4) by Gaussian elimination with pivoting; false if singular
    bool solve(int n, double A[4][4], double b[4], double x[4])
    {
      for (int col = 0; col < n; ++col)
      {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
          if (std::abs(A[r][col]) > std::abs(A[piv][col])) piv = r;
        if (std::abs(A[piv][col]) < 1e-300) return false;
        if (piv != col)
        {
          for (int k = 0; k < n; ++k) std::swap(A[col][k], A[piv][k]);
          std::swap(b[col], b[piv]);
        }
        for (int r = col + 1; r < n; ++r)
        {
          const double f = A[r][col] / A[col][col];
          for (int k = col; k < n; ++k) A[r][k] -= f * A[col][k];
          b[r] -= f * b[col];
        }
      }
      for (int r = n - 1; r >= 0; --r)
      {
        double s = b[r];
        for (int k = r + 1; k < n; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
      }
      return true;
    }
  }  // namespace edgefit

  FitSummary fitPeakGausEdge(TH1* h, const PlotChannel& c, bool useLikelihood, TF1*& total, TF1*& background)
  {
    FitSummary s;
    const double m0 = c.pdgMass;
    const int bLo = binOf(h, c.peakFitMin), bHi = binOf(h, c.peakFitMax);
    if (h->Integral(bLo, bHi) < 5) return s;
    const double bw = h->GetBinWidth(binOf(h, m0));
    // the turn-on is BELOW the peak (edge <= PDG - 3 MeV): a turn-on above it cannot hide the peak
    const double edgeMax = m0 - 0.003;

    // ---- data in the fit range
    std::vector<double> xs, ys, ws;
    for (int b = bLo; b <= bHi; ++b)
    {
      xs.push_back(h->GetBinCenter(b));
      ys.push_back(h->GetBinContent(b));
      ws.push_back(1. / std::max(h->GetBinContent(b), 1.));
    }
    const int nb = static_cast<int>(xs.size());

    // ---- grid
    std::vector<double> gMean, gSigma, gEdge, gWidth = {0.001, 0.002, 0.003, 0.005, 0.007, 0.010, 0.015, 0.020, 0.030};
    for (double m = m0 - 0.9 * c.meanWindow; m <= m0 + 0.9 * c.meanWindow + 1e-9; m += 0.00025) gMean.push_back(m);
    for (double sg = std::max(c.sigmaMin, 0.0008); sg <= 0.98 * c.sigmaMax + 1e-9; sg += 0.0002) gSigma.push_back(sg);
    for (double e = c.peakFitMin - 0.01; e <= edgeMax + 1e-9; e += 0.001) gEdge.push_back(e);

    double bestChi = 1e300, bestMean = m0, bestSigma = c.sigmaInit, bestEdge = edgeMax, bestWidth = 0.005;
    double bestAmp[4] = {0., 0., 0., 0.};
    // precomputed pieces of the weighted normal equations: Gaussian part per (mean, sigma), turn-on
    // part per (edge, width); only the Gaussian x turn-on cross terms are summed inside the scan.
    // chi2 = y'Wy - amp'rhs (least-squares identity), no extra loop.
    double yWy = 0.;
    for (int i = 0; i < nb; ++i) yWy += ws[i] * ys[i] * ys[i];
    const int nG = static_cast<int>(gMean.size() * gSigma.size());
    std::vector<std::vector<double>> Gw(nG, std::vector<double>(nb));  // w_i G_i
    std::vector<double> GG(nG), Gy(nG);
    for (std::size_t im = 0; im < gMean.size(); ++im)
      for (std::size_t is = 0; is < gSigma.size(); ++is)
      {
        const int k = static_cast<int>(im * gSigma.size() + is);
        double gg = 0., gy = 0.;
        for (int i = 0; i < nb; ++i)
        {
          const double z = (xs[i] - gMean[im]) / gSigma[is];
          const double gi = std::exp(-0.5 * z * z);
          Gw[k][i] = ws[i] * gi;
          gg += ws[i] * gi * gi;
          gy += ws[i] * gi * ys[i];
        }
        GG[k] = gg;
        Gy[k] = gy;
      }
    std::vector<double> f1(nb), f2(nb), f3(nb);
    for (double e : gEdge)
      for (double w : gWidth)
      {
        double BB[3][3] = {{0.}}, By[3] = {0., 0., 0.};
        for (int i = 0; i < nb; ++i)
        {
          const double t = 0.5 * (1. + TMath::Erf((xs[i] - e) / w)), dx = xs[i] - m0;
          f1[i] = t;
          f2[i] = t * dx;
          f3[i] = t * dx * dx;
          const double f[3] = {f1[i], f2[i], f3[i]};
          for (int a = 0; a < 3; ++a)
          {
            By[a] += ws[i] * f[a] * ys[i];
            for (int b2 = 0; b2 < 3; ++b2) BB[a][b2] += ws[i] * f[a] * f[b2];
          }
        }
        for (int k = 0; k < nG; ++k)
        {
          double c1 = 0., c2 = 0., c3 = 0.;
          const std::vector<double>& gw = Gw[k];
          for (int i = 0; i < nb; ++i)
          {
            c1 += gw[i] * f1[i];
            c2 += gw[i] * f2[i];
            c3 += gw[i] * f3[i];
          }
          double A[4][4] = {{GG[k], c1, c2, c3}, {c1, BB[0][0], BB[0][1], BB[0][2]}, {c2, BB[1][0], BB[1][1], BB[1][2]}, {c3, BB[2][0], BB[2][1], BB[2][2]}};
          double rhs[4] = {Gy[k], By[0], By[1], By[2]};
          const double rhs0[4] = {Gy[k], By[0], By[1], By[2]};
          double amp[4];
          if (!edgefit::solve(4, A, rhs, amp)) continue;
          if (amp[0] < 0.) continue;
          const double chi = yWy - (amp[0] * rhs0[0] + amp[1] * rhs0[1] + amp[2] * rhs0[2] + amp[3] * rhs0[3]);
          if (chi < bestChi)
          {
            bestChi = chi;
            bestMean = gMean[k / gSigma.size()];
            bestSigma = gSigma[k % gSigma.size()];
            bestEdge = e;
            bestWidth = w;
            for (int a = 0; a < 4; ++a) bestAmp[a] = amp[a];
          }
        }
      }
    if (bestChi >= 1e299) return s;

    // ---- Minuit refinement, edge position and width fixed at the grid values
    const std::string bkgFormula = TString::Format("0.5*(1.+TMath::Erf((x-[0])/[1]))*([2] + [3]*(x-%.6f) + [4]*(x-%.6f)*(x-%.6f))", m0, m0, m0).Data();
    const std::string totFormula = TString::Format("gaus(0) + 0.5*(1.+TMath::Erf((x-[3])/[4]))*([5] + [6]*(x-%.6f) + [7]*(x-%.6f)*(x-%.6f))", m0, m0, m0).Data();
    total = new TF1((std::string("f_totalE_") + h->GetName()).c_str(), totFormula.c_str(), c.peakFitMin, c.peakFitMax);
    total->SetNpx(500);
    total->SetLineColor(kRed + 1);
    total->SetLineWidth(2);
    total->SetParNames("A", "mean", "sigma", "edge", "edgeWidth", "p0", "p1", "p2");
    const double start[8] = {bestAmp[0], bestMean, bestSigma, bestEdge, bestWidth, bestAmp[1], bestAmp[2], bestAmp[3]};
    total->SetParameters(start);
    total->SetParLimits(0, 0., 10. * std::max(bestAmp[0], 1.) + 10.);
    total->SetParLimits(1, m0 - c.meanWindow, m0 + c.meanWindow);
    total->SetParLimits(2, c.sigmaMin, c.sigmaMax);
    total->FixParameter(3, bestEdge);
    total->FixParameter(4, bestWidth);
    TFitResultPtr r = h->Fit(total, "SQR0");
    if (useLikelihood && r.Get() && r->IsValid()) r = h->Fit(total, "SQRL0");
    if (!r.Get() || !r->IsValid())
    {
      total->SetParameters(start);
      r = h->Fit(total, "SQR0");
      if (!r.Get() || !r->IsValid()) return s;
    }

    s.ok = true;
    s.bkgName = "erf #times pol2";
    s.mean = total->GetParameter(1);
    s.meanErr = total->GetParError(1);
    s.sigma = std::abs(total->GetParameter(2));
    s.sigmaErr = total->GetParError(2);
    s.chi2ndf = total->GetNDF() > 0 ? total->GetChisquare() / total->GetNDF() : 0.;
    s.meanAtLimit = std::abs(s.mean - m0) > 0.98 * c.meanWindow;
    s.widthAtLimit = (s.sigma < c.sigmaMin * 1.01 || s.sigma > c.sigmaMax * 0.99);
    s.edgeAcc = 0.5 * (1. + TMath::Erf((s.mean - 2. * s.sigma - bestEdge) / bestWidth));
    // a steep turn-on at its upper limit: the real edge is at or above the peak, the cuts remove part
    // of the signal -> not a usable yield
    s.onEdge = (bestEdge > edgeMax - 0.0011) && (bestWidth <= 0.005);

    // yield = Gaussian integral / bin width, error from the (A, mean, sigma) covariance
    TF1 g("g_tmpE", "gaus", c.peakFitMin, c.peakFitMax);
    g.SetParameters(total->GetParameter(0), s.mean, s.sigma);
    const TMatrixDSym cov = r->GetCovarianceMatrix();
    TMatrixDSym covG(3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) covG(i, j) = cov(i, j);
    s.yield = total->GetParameter(0) * s.sigma * std::sqrt(2. * TMath::Pi()) / bw;
    s.yieldErr = g.IntegralError(s.mean - 6. * s.sigma, s.mean + 6. * s.sigma, g.GetParameters(), covG.GetMatrixArray()) / bw;

    background = new TF1((std::string("f_bkgE_") + h->GetName()).c_str(), bkgFormula.c_str(), c.peakFitMin, c.peakFitMax);
    for (int i = 0; i < 5; ++i) background->SetParameter(i, total->GetParameter(3 + i));
    background->SetLineColor(kBlue + 1);
    background->SetLineStyle(2);
    background->SetLineWidth(2);
    background->SetNpx(500);
    const double lo = s.mean - 2. * s.sigma, hi = s.mean + 2. * s.sigma;
    s.sInWindow = g.Integral(lo, hi) / bw;
    s.bInWindow = std::max(0., background->Integral(lo, hi) / bw);
    return s;
  }

  // "fit" mode: BW + pol2 (sigma1385), Gaussian + pol2, or for channels with edgeBackground
  // Gaussian + pol2 x erf turn-on where it describes the data MUCH better than pol2
  // (chi2/ndf at least 2x smaller, or pol2 failed / at its mass limit): the low-pT bins with the
  // acceptance edge. Elsewhere pol2 is kept: a broad erf adds nothing there but can take signal.
  FitSummary fitPeak(TH1* h, const PlotChannel& c, bool useLikelihood, bool fixWidth, TF1*& total, TF1*& background)
  {
    if (c.breitWigner) return fitPeakBW(h, c, useLikelihood, fixWidth, total, background);
    TF1 *t1 = nullptr, *b1 = nullptr;
    const FitSummary s1 = fitPeakGausPol2(h, c, useLikelihood, t1, b1);
    total = t1;
    background = b1;
    if (!c.edgeBackground) return s1;
    TF1 *t2 = nullptr, *b2 = nullptr;
    const FitSummary s2 = fitPeakGausEdge(h, c, useLikelihood, t2, b2);
    if (s2.ok && (!s1.ok || s1.meanAtLimit || s2.chi2ndf < 0.5 * s1.chi2ndf))
    {
      total = t2;
      background = b2;
      return s2;
    }
    return s1;
  }

  // ---------------------------------------------------------------------------------------------
  // default mode for sigma1385: Breit-Wigner + pol2 in the peak fit range. [0] = yield (counts),
  // [1] = mass, [2] = Gamma (fixed to PDG if fixWidth); the yield error comes from the fit.
  // ---------------------------------------------------------------------------------------------
  FitSummary fitPeakBW(TH1* h, const PlotChannel& c, bool useLikelihood, bool fixWidth, TF1*& total, TF1*& background)
  {
    FitSummary s;
    const double m0 = c.pdgMass;
    const double bw = h->GetBinWidth(binOf(h, m0));
    total = new TF1((std::string("f_total_") + h->GetName()).c_str(),
                    TString::Format("[0]*%.8g*[2]/(2.*TMath::Pi())/((x-[1])*(x-[1])+0.25*[2]*[2]) + [3] + [4]*(x-%.6f) + [5]*(x-%.6f)*(x-%.6f)",
                                    bw, m0, m0, m0),
                    c.peakFitMin, c.peakFitMax);
    total->SetParNames("yield", "mass", "Gamma", "p0", "p1", "p2");
    total->SetNpx(500);
    total->SetLineColor(kRed + 1);
    total->SetLineWidth(2);

    const int bLo = binOf(h, c.peakFitMin), bHi = binOf(h, c.peakFitMax);
    if (h->Integral(bLo, bHi) < 5) return s;
    // start: background = straight line between the window edges, yield = excess within +-Gamma
    const double yLo = h->GetBinContent(bLo), yHi = h->GetBinContent(bHi);
    const double xLo = h->GetBinCenter(bLo), xHi = h->GetBinCenter(bHi);
    const double slope = (xHi > xLo) ? (yHi - yLo) / (xHi - xLo) : 0.;
    const double p0 = yLo + slope * (m0 - xLo);
    double excess = 0.;
    for (int b = binOf(h, m0 - c.pdgWidth); b <= binOf(h, m0 + c.pdgWidth); ++b)
      excess += h->GetBinContent(b) - (p0 + slope * (h->GetBinCenter(b) - m0));
    double total0 = 0.;
    for (int b = bLo; b <= bHi; ++b) total0 += std::abs(h->GetBinContent(b));
    const double start[6] = {std::max(2. * excess, 1.), m0, c.pdgWidth, std::max(p0, 0.1), slope, 0.};
    total->SetParameters(start);
    total->SetParLimits(0, 0., 10. * std::max(total0, 10.));
    total->SetParLimits(1, m0 - c.meanWindow, m0 + c.meanWindow);
    if (fixWidth)
    {
      total->FixParameter(2, c.pdgWidth);
      s.widthFixed = true;
    }
    else
    {
      total->SetParLimits(2, c.widthMin, c.widthMax);
    }

    TFitResultPtr r = h->Fit(total, useLikelihood ? "SQRL0" : "SQR0");
    if (!r.Get() || !r->IsValid())
    {
      total->SetParameters(start);
      if (fixWidth) total->FixParameter(2, c.pdgWidth);
      r = h->Fit(total, useLikelihood ? "SQR0" : "SQRL0");
      if (!r.Get() || !r->IsValid()) return s;
    }

    s.ok = true;
    s.yield = total->GetParameter(0);
    s.yieldErr = total->GetParError(0);
    s.mean = total->GetParameter(1);
    s.meanErr = total->GetParError(1);
    s.sigma = std::abs(total->GetParameter(2));
    s.sigmaErr = s.widthFixed ? 0. : total->GetParError(2);
    if (!s.widthFixed) s.widthAtLimit = (s.sigma < c.widthMin * 1.01 || s.sigma > c.widthMax * 0.99);
    s.meanAtLimit = std::abs(s.mean - m0) > 0.98 * c.meanWindow;
    s.chi2ndf = total->GetNDF() > 0 ? total->GetChisquare() / total->GetNDF() : 0.;

    background = new TF1((std::string("f_bkg_") + h->GetName()).c_str(),
                         TString::Format("[0] + [1]*(x-%.6f) + [2]*(x-%.6f)*(x-%.6f)", m0, m0, m0), c.peakFitMin, c.peakFitMax);
    background->SetParameters(total->GetParameter(3), total->GetParameter(4), total->GetParameter(5));
    background->SetLineColor(kBlue + 1);
    background->SetLineStyle(2);
    background->SetLineWidth(2);
    background->SetNpx(500);

    // S and B in mass +- Gamma
    const double lo = s.mean - s.sigma, hi = s.mean + s.sigma;
    const double tot = total->Integral(lo, hi) / bw, b = background->Integral(lo, hi) / bw;
    s.sInWindow = tot - b;
    s.bInWindow = std::max(0., b);
    return s;
  }

  // ---------------------------------------------------------------------------------------------
  // rotated mode: scale h_mass_rotated to the data in the normalisation ranges, subtract it, and fit
  // the remainder with signal (BW for sigma1385, Gaussian otherwise) + pol1 residual background.
  // The yield is a fit parameter (counts), so its error comes straight from the fit.
  // ---------------------------------------------------------------------------------------------
  double rotatedScale(const TH1* h, const TH1* hRot, const PlotChannel& c)
  {
    double nData = 0., nRot = 0.;
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double x = h->GetBinCenter(b);
      if (!inRanges(x, c.normRanges) || inRanges(x, c.exclRanges)) continue;
      nData += h->GetBinContent(b);
      nRot += hRot->GetBinContent(b);
    }
    return nRot > 0. ? nData / nRot : 0.;
  }

  FitSummary fitSubtracted(TH1* hSub, const PlotChannel& c, bool fixWidth, TH1* hRotScaled, TF1*& total, TF1*& residual)
  {
    FitSummary s;
    const double m0 = c.pdgMass;
    const double bw = hSub->GetBinWidth(1);

    // fit copy: excluded bins get content 0 and error 0, which the chi2 fit skips
    std::unique_ptr<TH1> hFit(static_cast<TH1*>(hSub->Clone((std::string(hSub->GetName()) + "_fit").c_str())));
    for (int b = 1; b <= hFit->GetNbinsX(); ++b)
    {
      if (inRanges(hFit->GetBinCenter(b), c.exclRanges))
      {
        hFit->SetBinContent(b, 0.);
        hFit->SetBinError(b, 0.);
      }
    }

    const std::string fname = std::string("f_total_") + hSub->GetName();
    if (c.breitWigner)
    {
      // [0] = yield (counts), [1] = mass, [2] = Gamma
      total = new TF1(fname.c_str(),
                      TString::Format("[0]*%.8g*[2]/(2.*TMath::Pi())/((x-[1])*(x-[1])+0.25*[2]*[2]) + [3] + [4]*(x-%.6f)", bw, m0),
                      c.fitMin, c.fitMax);
      total->SetParNames("yield", "mass", "Gamma", "p0", "p1");
    }
    else
    {
      // [0] = yield (counts), [1] = mean, [2] = sigma
      total = new TF1(fname.c_str(),
                      TString::Format("[0]*%.8g/(sqrt(2.*TMath::Pi())*[2])*exp(-0.5*((x-[1])/[2])^2) + [3] + [4]*(x-%.6f)", bw, m0),
                      c.fitMin, c.fitMax);
      total->SetParNames("yield", "mean", "sigma", "p0", "p1");
    }
    total->SetNpx(500);
    total->SetLineColor(kRed + 1);
    total->SetLineWidth(2);

    // start: yield from the excess in a window around the PDG mass
    const double w0 = c.breitWigner ? c.pdgWidth : c.sigmaInit;
    double excess = 0.;
    for (int b = binOf(hFit.get(), m0 - 2. * w0); b <= binOf(hFit.get(), m0 + 2. * w0); ++b) excess += hFit->GetBinContent(b);
    double totalAbs = 0.;
    for (int b = binOf(hFit.get(), c.fitMin); b <= binOf(hFit.get(), c.fitMax); ++b) totalAbs += std::abs(hFit->GetBinContent(b));
    const double yMax = 10. * std::max(totalAbs, 10.);

    total->SetParameters(std::max(excess, 1.), m0, w0, 0., 0.);
    total->SetParLimits(0, -yMax, yMax);  // allow negative: an honest "no signal" result
    total->SetParLimits(1, m0 - c.meanWindow, m0 + c.meanWindow);
    if (c.breitWigner && fixWidth)
    {
      total->FixParameter(2, c.pdgWidth);
      s.widthFixed = true;
    }
    else if (c.breitWigner)
    {
      total->SetParLimits(2, c.widthMin, c.widthMax);
    }
    else
    {
      total->SetParLimits(2, c.sigmaMin, c.sigmaMax);
    }

    if (hFit->Integral(binOf(hFit.get(), c.fitMin), binOf(hFit.get(), c.fitMax)) == 0. && totalAbs == 0.) return s;

    // subtracted spectrum can be negative -> chi2 fit only
    TFitResultPtr r = hFit->Fit(total, "SQR0");
    if (!r.Get() || !r->IsValid()) return s;

    s.ok = true;
    s.yield = total->GetParameter(0);
    s.yieldErr = total->GetParError(0);
    s.mean = total->GetParameter(1);
    s.meanErr = total->GetParError(1);
    s.sigma = std::abs(total->GetParameter(2));
    s.sigmaErr = s.widthFixed ? 0. : total->GetParError(2);
    if (!s.widthFixed)
    {
      const double wLo = c.breitWigner ? c.widthMin : c.sigmaMin, wHi = c.breitWigner ? c.widthMax : c.sigmaMax;
      s.widthAtLimit = (s.sigma < wLo * 1.01 || s.sigma > wHi * 0.99);
    }
    s.meanAtLimit = std::abs(s.mean - m0) > 0.98 * c.meanWindow;
    s.bkgName = "pol1";
    s.chi2ndf = total->GetNDF() > 0 ? total->GetChisquare() / total->GetNDF() : 0.;

    residual = new TF1((std::string("f_res_") + hSub->GetName()).c_str(), TString::Format("[0] + [1]*(x-%.6f)", m0),
                       c.fitMin, c.fitMax);
    residual->SetParameters(total->GetParameter(3), total->GetParameter(4));
    residual->SetLineColor(kBlue + 1);
    residual->SetLineStyle(2);
    residual->SetLineWidth(2);

    // S and B in a window: mean +- Gamma (BW) or mean +- 2 sigma; B = scaled rotated + residual
    const double half = c.breitWigner ? s.sigma : 2. * s.sigma;
    const double lo = s.mean - half, hi = s.mean + half;
    std::unique_ptr<TF1> sig(static_cast<TF1*>(total->Clone("sig_tmp")));
    sig->SetParameter(3, 0.);
    sig->SetParameter(4, 0.);
    s.sInWindow = sig->Integral(lo, hi) / bw;
    double bRot = 0.;
    for (int b = binOf(hRotScaled, lo); b <= binOf(hRotScaled, hi); ++b) bRot += hRotScaled->GetBinContent(b);
    s.bInWindow = std::max(0., bRot + residual->Integral(lo, hi) / bw);
    return s;
  }

  void styleData(TH1* h, const PlotChannel& c)
  {
    h->SetTitle("");
    h->SetLineColor(kBlack);
    h->SetMarkerStyle(20);
    h->SetMarkerSize(0.8);
    h->GetXaxis()->SetRangeUser(c.fitMin, c.fitMax);
    h->GetXaxis()->SetTitle(c.massTitle.c_str());
    h->GetYaxis()->SetTitle(TString::Format("candidates / %.1f MeV/c^{2}", 1000. * h->GetBinWidth(1)));
    h->GetYaxis()->SetTitleOffset(1.75);
    h->GetYaxis()->SetMaxDigits(3);  // large counts as x10^{n}, keeps the title clear of the labels
  }

  double maxInRange(TH1* h, const PlotChannel& c, bool withErr = true)
  {
    double m = 0.;
    for (int b = binOf(h, c.fitMin); b <= binOf(h, c.fitMax); ++b)
      m = std::max(m, h->GetBinContent(b) + (withErr ? h->GetBinError(b) : 0.));
    return m;
  }

  void printSummary(const std::string& title, const FitSummary& s, const PlotChannel& c, bool rotated)
  {
    std::cout << "  " << title << ": ";
    if (!s.ok)
    {
      std::cout << "fit failed" << std::endl;
      return;
    }
    const char* wName = c.breitWigner ? "Gamma" : "sigma";
    (void) rotated;
    std::cout << "m = " << 1000. * s.mean << " +- " << 1000. * s.meanErr << " MeV (PDG " << 1000. * c.pdgMass << "), "
              << wName << " = " << 1000. * s.sigma << " +- " << 1000. * s.sigmaErr << " MeV" << (s.widthFixed ? " (fixed)" : "")
              << (s.widthAtLimit ? " (AT LIMIT: fit not reliable)" : "")
              << ", yield = " << s.yield << " +- " << s.yieldErr
              << " (" << (s.yieldErr > 0. ? s.yield / s.yieldErr : 0.) << " sigma)"
              << ", S/B = " << (s.bInWindow > 0. ? s.sInWindow / s.bInWindow : 0.);
    if (rotated) std::cout << ", bkg scale = " << s.rotScale;
    std::cout << ", background " << s.bkgName;
    const std::string why = rejectReason(s);
    if (!why.empty()) std::cout << "  -> NOT USED: " << why;
    std::cout << std::endl;
  }

  void drawFitText(const FitSummary& s, const PlotChannel& c, bool rotated, bool useLikelihood, double x, double y,
                   double dy, double size)
  {
    TLatex tl;
    tl.SetNDC();
    tl.SetTextFont(42);
    tl.SetTextSize(size);
    if (!s.ok)
    {
      tl.DrawLatex(x, y, "fit failed / too few entries");
      return;
    }
    const bool bw = c.breitWigner;
    tl.DrawLatex(x, y, TString::Format("m = %.2f #pm %.2f MeV/c^{2}", 1000. * s.mean, 1000. * s.meanErr));
    y -= dy;
    tl.DrawLatex(x, y, TString::Format("m - m_{PDG} = %+.2f MeV/c^{2}", 1000. * (s.mean - c.pdgMass)));
    y -= dy;
    if (s.widthFixed)
      tl.DrawLatex(x, y, TString::Format("#Gamma = %.1f MeV/c^{2} (fixed, PDG)", 1000. * s.sigma));
    else
      tl.DrawLatex(x, y, TString::Format("%s = %.2f #pm %.2f MeV/c^{2}%s", bw ? "#Gamma" : "#sigma", 1000. * s.sigma, 1000. * s.sigmaErr,
                                         s.widthAtLimit ? " #color[2]{(at limit!)}" : ""));
    y -= dy;
    tl.DrawLatex(x, y, TString::Format("yield = %.0f #pm %.0f", s.yield, s.yieldErr));
    y -= dy;
    const char* win = bw ? "#pm#Gamma" : "#pm2#sigma";
    tl.DrawLatex(x, y, TString::Format("S/B (%s) = %.3g", win, s.bInWindow > 0. ? s.sInWindow / s.bInWindow : 0.));
    y -= dy;
    tl.DrawLatex(x, y, TString::Format("S/#sqrt{S+B} (%s) = %.1f", win, s.sInWindow / std::sqrt(std::max(s.sInWindow + s.bInWindow, 1e-9))));
    y -= dy;
    tl.SetTextSize(0.82 * size);
    if (rotated)
      tl.DrawLatex(x, y, TString::Format("#chi^{2} fit, #chi^{2}/ndf = %.2f", s.chi2ndf));
    else
      tl.DrawLatex(x, y, TString::Format("%s fit, #chi^{2}/ndf = %.2f", useLikelihood ? "likelihood" : "#chi^{2}", s.chi2ndf));
  }

  TLine* drawPdgLine(const PlotChannel& c, double y0, double y1)
  {
    TLine* pdg = new TLine(c.pdgMass, y0, c.pdgMass, y1);
    pdg->SetLineColor(kGreen + 2);
    pdg->SetLineStyle(7);
    pdg->SetLineWidth(2);
    pdg->Draw();
    return pdg;
  }

  FitSummary drawPanel(TH1* h, TH1* hWS, const PlotChannel& c, const std::string& title, const std::string& cutLevel,
                       bool useLikelihood, const std::string& dataLabel, bool fixWidth,
                       const std::string& overlayLabel = "wrong sign")
  {
    styleData(h, c);
    h->SetMinimum(0.);
    const double dataMax = std::max(maxInRange(h, c), hWS ? maxInRange(hWS, c, false) : 0.);
    h->SetMaximum(1.9 * dataMax + 1.);  // head room for the text
    h->Draw("E1");

    if (hWS)
    {
      hWS->SetLineColor(kGray + 2);
      hWS->SetFillColor(kGray);
      hWS->SetFillStyle(1001);
      hWS->Draw("HIST SAME");
      h->Draw("E1 SAME");
    }

    TF1* total = nullptr;
    TF1* background = nullptr;
    const FitSummary s = fitPeak(h, c, useLikelihood, fixWidth, total, background);
    if (s.ok)
    {
      background->Draw("SAME");
      total->Draw("SAME");
    }

    TLine* pdg = drawPdgLine(c, 0., 1.05 * dataMax);

    TLatex tl;
    tl.SetNDC();
    tl.SetTextFont(42);
    tl.SetTextSize(0.050);
    tl.DrawLatex(0.18, 0.85, title.c_str());
    tl.SetTextSize(0.030);
    tl.DrawLatex(0.18, 0.80, cutLevel.c_str());

    drawFitText(s, c, false, useLikelihood, 0.55, 0.86, 0.046, 0.034);
    if (s.ok && !rejectReason(s).empty())
    {
      TLatex tw;
      tw.SetNDC();
      tw.SetTextFont(62);
      tw.SetTextSize(0.036);
      tw.SetTextColor(kRed + 1);
      tw.DrawLatex(0.18, 0.46, ("not used: " + rejectReason(s)).c_str());
    }
    if (s.ok && (c.peakFitMin > c.fitMin || c.peakFitMax < c.fitMax))
    {
      tl.SetTextSize(0.028);
      tl.DrawLatex(0.18, 0.76, TString::Format("fit range %.3f-%.3f GeV/c^{2}", c.peakFitMin, c.peakFitMax));
    }

    TLegend* leg = new TLegend(0.17, 0.52, 0.50, 0.74);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);
    leg->AddEntry(h, dataLabel.c_str(), "lep");
    if (hWS) leg->AddEntry(hWS, overlayLabel.c_str(), "f");
    if (s.ok)
    {
      leg->AddEntry(total, ((c.breitWigner ? "BW + " : "gaus + ") + s.bkgName).c_str(), "l");
      leg->AddEntry(background, (s.bkgName + " background").c_str(), "l");
    }
    leg->AddEntry(pdg, TString::Format("PDG %.2f MeV/c^{2}", 1000. * c.pdgMass), "l");
    leg->Draw();

    printSummary(title, s, c, false);
    return s;
  }

  // rotated mode: one column = top pad (data + scaled rotated background) and bottom pad (subtracted + fit)
  FitSummary drawRotatedColumn(TH1* h, TH1* hRot, TPad* top, TPad* bot, const PlotChannel& c, const std::string& title,
                               const std::string& cutLevel, bool fixWidth, const std::string& bkgLabel)
  {
    const double k = rotatedScale(h, hRot, c);
    hRot->Scale(k);  // bin errors scale with k (rotated stats are ~5x the data)

    TH1* hSub = static_cast<TH1*>(h->Clone((std::string(h->GetName()) + "_sub").c_str()));
    hSub->Add(hRot, -1.);

    // ---- top: data and normalised rotated background
    top->cd();
    styleData(h, c);
    h->GetXaxis()->SetTitle("");
    h->GetXaxis()->SetLabelSize(0.);
    h->GetYaxis()->SetTitleSize(0.055);
    h->GetYaxis()->SetLabelSize(0.050);
    h->GetYaxis()->SetTitleOffset(1.35);
    const double dataMax = std::max(maxInRange(h, c), maxInRange(hRot, c, false));
    h->SetMinimum(0.);
    h->SetMaximum(1.75 * dataMax + 1.);
    h->Draw("E1");
    hRot->SetLineColor(kAzure + 2);
    hRot->SetFillColorAlpha(kAzure - 9, 0.6);
    hRot->SetFillStyle(1001);
    hRot->Draw("HIST SAME");
    h->Draw("E1 SAME");

    // shade the normalisation ranges and the excluded ranges along the x axis
    for (const Range& r : c.normRanges)
    {
      TLine* l = new TLine(r.first, 0.02 * dataMax, r.second, 0.02 * dataMax);
      l->SetLineColor(kOrange + 7);
      l->SetLineWidth(6);
      l->Draw();
    }
    for (const Range& r : c.exclRanges)
    {
      TLine* l = new TLine(r.first, 0.02 * dataMax, r.second, 0.02 * dataMax);
      l->SetLineColor(kMagenta + 1);
      l->SetLineWidth(6);
      l->Draw();
    }
    TLine* pdgTop = drawPdgLine(c, 0., 1.05 * dataMax);

    TLatex tl;
    tl.SetNDC();
    tl.SetTextFont(42);
    tl.SetTextSize(0.065);
    tl.DrawLatex(0.18, 0.86, title.c_str());
    tl.SetTextSize(0.040);
    tl.DrawLatex(0.18, 0.79, cutLevel.c_str());

    TLegend* legTop = new TLegend(0.63, 0.56, 0.97, 0.92);
    legTop->SetBorderSize(0);
    legTop->SetFillStyle(0);
    legTop->SetTextSize(0.038);
    legTop->AddEntry(h, "data", "lep");
    legTop->AddEntry(hRot, TString::Format("%s bkg (#times%.3g)", bkgLabel.c_str(), k), "f");
    TLine* dNorm = new TLine();
    dNorm->SetLineColor(kOrange + 7);
    dNorm->SetLineWidth(6);
    legTop->AddEntry(dNorm, "normalisation region", "l");
    if (!c.exclRanges.empty())
    {
      TLine* dEx = new TLine();
      dEx->SetLineColor(kMagenta + 1);
      dEx->SetLineWidth(6);
      legTop->AddEntry(dEx, "excluded (#Xi)", "l");
    }
    legTop->AddEntry(pdgTop, TString::Format("PDG %.2f MeV/c^{2}", 1000. * c.pdgMass), "l");
    legTop->Draw();

    // ---- bottom: subtracted spectrum and signal + pol1 residual fit
    bot->cd();
    TF1* total = nullptr;
    TF1* residual = nullptr;
    FitSummary s = fitSubtracted(hSub, c, fixWidth, hRot, total, residual);
    s.rotScale = k;

    styleData(hSub, c);
    hSub->GetYaxis()->SetTitle(TString::Format("data - bkg / %.1f MeV/c^{2}", 1000. * hSub->GetBinWidth(1)));
    hSub->GetYaxis()->SetTitleSize(0.045);
    hSub->GetYaxis()->SetLabelSize(0.040);
    hSub->GetXaxis()->SetTitleSize(0.045);
    hSub->GetXaxis()->SetLabelSize(0.040);
    hSub->GetYaxis()->SetTitleOffset(1.65);
    double lo = 0., hi = 0.;
    for (int b = binOf(hSub, c.fitMin); b <= binOf(hSub, c.fitMax); ++b)
    {
      if (inRanges(hSub->GetBinCenter(b), c.exclRanges)) continue;  // Xi points may run off the top
      lo = std::min(lo, hSub->GetBinContent(b) - hSub->GetBinError(b));
      hi = std::max(hi, hSub->GetBinContent(b) + hSub->GetBinError(b));
    }
    hSub->SetMinimum(lo - 0.1 * (hi - lo));
    hSub->SetMaximum(hi + 0.9 * (hi - lo));  // head room for the text
    hSub->Draw("E1");

    TLine* zero = new TLine(c.fitMin, 0., c.fitMax, 0.);
    zero->SetLineColor(kGray + 2);
    zero->SetLineStyle(3);
    zero->Draw();
    drawPdgLine(c, lo, hi);
    if (s.ok)
    {
      residual->Draw("SAME");
      total->Draw("SAME");
    }

    drawFitText(s, c, true, false, 0.55, 0.88, 0.050, 0.038);
    if (s.ok && !rejectReason(s).empty())
    {
      TLatex tw;
      tw.SetNDC();
      tw.SetTextFont(62);
      tw.SetTextSize(0.040);
      tw.SetTextColor(kRed + 1);
      tw.DrawLatex(0.18, 0.58, ("not used: " + rejectReason(s)).c_str());
    }

    TLegend* legBot = new TLegend(0.17, 0.66, 0.50, 0.90);
    legBot->SetBorderSize(0);
    legBot->SetFillStyle(0);
    legBot->SetTextSize(0.036);
    legBot->AddEntry(hSub, ("data - " + bkgLabel).c_str(), "lep");
    if (s.ok)
    {
      legBot->AddEntry(total, c.breitWigner ? "BW + pol1" : "gaus + pol1", "l");
      legBot->AddEntry(residual, "pol1 residual", "l");
    }
    legBot->Draw();

    printSummary(title, s, c, true);
    return s;
  }
}  // namespace psbm


namespace pss
{
  std::vector<double> parseEdges(const std::string& s)
  {
    std::vector<double> v;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ','))
    {
      if (tok.find_first_not_of(" \t") == std::string::npos) continue;
      v.push_back(std::stod(tok));
    }
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    return v;
  }

  // pT bins excluded by hand: "lo-hi[:p|:a],..."; mask bit 0 = particle, bit 1 = antiparticle
  struct Exclusion
  {
    double lo = 0., hi = 0.;
    int mask = 3;
    bool used = false;
  };
  std::vector<Exclusion> parseExclusions(const std::string& s)
  {
    std::vector<Exclusion> v;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ','))
    {
      tok.erase(std::remove_if(tok.begin(), tok.end(), [](char c) { return c == ' ' || c == '\t'; }), tok.end());
      if (tok.empty()) continue;
      Exclusion e;
      const size_t colon = tok.find(':');
      if (colon != std::string::npos)
      {
        const std::string who = tok.substr(colon + 1);
        tok = tok.substr(0, colon);
        if (who == "p" || who == "particle")
          e.mask = 1;
        else if (who == "a" || who == "anti" || who == "antiparticle")
          e.mask = 2;
        else if (who != "pa" && who != "both")
        {
          std::cout << "excludePt: unknown species '" << who << "' (p, a), entry ignored" << std::endl;
          continue;
        }
      }
      const size_t dash = tok.find('-', 1);
      if (dash == std::string::npos)
      {
        std::cout << "excludePt: '" << tok << "' is not lo-hi, entry ignored" << std::endl;
        continue;
      }
      try
      {
        e.lo = std::stod(tok.substr(0, dash));
        e.hi = std::stod(tok.substr(dash + 1));
      }
      catch (...)
      {
        std::cout << "excludePt: cannot read '" << tok << "', entry ignored" << std::endl;
        continue;
      }
      v.push_back(e);
    }
    return v;
  }
  // is bin [lo,hi] of species s (0 particle, 1 antiparticle) excluded by hand
  bool isExcluded(std::vector<Exclusion>& ex, double lo, double hi, int s)
  {
    for (auto& e : ex)
      if (std::fabs(e.lo - lo) < 1e-3 && std::fabs(e.hi - hi) < 1e-3)
      {
        e.used = true;
        if (e.mask & (1 << s)) return true;
      }
    return false;
  }
  void markExcluded(TVirtualPad* pad, double y)
  {
    if (!pad) return;
    pad->cd();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(62);
    t.SetTextSize(0.055);
    t.SetTextColor(kGray + 2);
    t.DrawLatex(0.18, y, "not used: excluded");
    pad->Modified();
  }

  std::vector<double> edgesOf(const TH1* h)
  {
    std::vector<double> v;
    for (int b = 1; b <= h->GetNbinsX() + 1; ++b) v.push_back(h->GetXaxis()->GetBinLowEdge(b));
    return v;
  }

  // default binning for the mixed-event files (0.2 GeV/c pT bins up to 5 GeV/c)
  std::vector<double> defaultMEEdges(const std::string& ch)
  {
    if (ch == "xi") return {0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0, 2.4, 3.0, 4.0, 5.0};
    if (ch == "omega") return {0.8, 1.2, 1.6, 2.0, 2.4, 3.0, 5.0};
    return {0.6, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 4.0, 5.0};  // sigma1385
  }

  // mass projection of a TH2 (x = mass, y = pT) for lo <= pT < hi
  TH1D* project(TFile& f, const std::string& name, double lo, double hi, const std::string& newName)
  {
    auto* h2 = dynamic_cast<TH2*>(f.Get(name.c_str()));
    if (!h2)
    {
      std::cout << "missing " << name << std::endl;
      return nullptr;
    }
    const TAxis* ay = h2->GetYaxis();
    const int b1 = std::max(1, ay->FindFixBin(lo + 1e-6));
    const int b2 = std::min(h2->GetNbinsY(), ay->FindFixBin(hi - 1e-6));
    if (std::abs(ay->GetBinLowEdge(b1) - lo) > 1e-4 || std::abs(ay->GetBinUpEdge(b2) - hi) > 1e-4)
      std::cout << "WARNING: bin " << lo << "-" << hi << " of " << name << " is taken as " << ay->GetBinLowEdge(b1) << "-"
                << ay->GetBinUpEdge(b2) << " (histogram bin edges)" << std::endl;
    TH1D* h = h2->ProjectionX(newName.c_str(), b1, b2, "e");
    h->SetDirectory(nullptr);
    return h;
  }

  TH1D* get1(TFile& f, const std::string& name, const std::string& newName)
  {
    auto* h = dynamic_cast<TH1*>(f.Get(name.c_str()));
    if (!h)
    {
      std::cout << "missing " << name << std::endl;
      return nullptr;
    }
    TH1D* c = static_cast<TH1D*>(h->Clone(newName.c_str()));
    c->SetDirectory(nullptr);
    return c;
  }

  void rebinQuiet(TH1* h, int n)
  {
    if (!h || n <= 1) return;
    const int lvl = gErrorIgnoreLevel;
    gErrorIgnoreLevel = kError;  // a last incomplete bin is dropped
    h->Rebin(n);
    gErrorIgnoreLevel = lvl;
  }

  void styleSpectrum(TH1* h, int color, int marker, double size = 1.1)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(size);
    h->SetLineWidth(2);
  }
}  // namespace pss


void PlotStrangeBaryonSpectra(const std::string channel = "xi",
                              const char* file = "spectra_xi_all.root",
                              const std::string state = "",    // sigma1385: "minus" (default) or "plus"
                              const std::string ptEdges = "",  // "" = stored / default binning, or "0.6,1,1.5,2,3"
                              const char* outDir = "plots_spectra",
                              const bool fixWidth = true,
                              const int nCols = 4,
                              const std::string label = "",
                              const std::string etaEdges = "0,0.35,0.7,1.1",  // |eta| ranges, "" = none
                              const std::string excludePt = "")  // pT bins left out by hand, "lo-hi[:p|:a],..."
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetOptTitle(0);

  TFile f(file, "READ");
  if (f.IsZombie())
  {
    std::cout << "cannot open " << file << std::endl;
    return;
  }

  // ---------------- channel and file type ----------------
  const std::string sigmaState = (state == "plus") ? "plus" : "minus";
  psbm::PlotChannel pc;
  if (!psbm::makePlotChannel(channel, sigmaState, pc))
  {
    std::cout << "unknown channel " << channel << " (lambda, xi, omega, sigma1385)" << std::endl;
    return;
  }
  if (pc.peakFitMax <= pc.peakFitMin)  // as in PlotStrangeBaryonMass: peak fit over the plotted range
  {
    pc.peakFitMin = pc.fitMin;
    pc.peakFitMax = pc.fitMax;
  }
  const bool casc = (channel == "xi" || channel == "omega");
  const bool isSpec = f.Get("h_pt_edges") != nullptr;
  const bool isME = !isSpec && f.Get("h_sideband_scale") != nullptr;
  if (!isSpec && !isME)
  {
    std::cout << file << " is neither a StrangeBaryonSpectra.C nor a MixedEventStrangeBaryon.C output" << std::endl;
    return;
  }
  if (isME && channel == "lambda")
  {
    std::cout << "lambda: use the StrangeBaryonSpectra.C output" << std::endl;
    return;
  }
  // categories: [0] particle, [1] antiparticle
  std::vector<std::string> cats = isME && casc ? std::vector<std::string>{"Particle", "AntiParticle"}
                                               : std::vector<std::string>{pc.particleCat, pc.antiCat};
  const std::vector<std::string> titles = {pc.particleTitle, pc.antiTitle};
  const std::vector<std::string> species = {"particle", "antiparticle"};

  // the Lambda pools store only a narrow m(p pi) window (1.09-1.14 or 1.100-1.132): keep the fit
  // and plot ranges inside the stored mass axis, or the empty bins outside bias the background fit
  if (isSpec)
    if (auto* h2 = dynamic_cast<TH2*>(f.Get(("h_mass_vs_pt_" + pc.particleCat).c_str())))
    {
      const double lo = h2->GetXaxis()->GetXmin(), hi = h2->GetXaxis()->GetXmax();
      pc.fitMin = std::max(pc.fitMin, lo);
      pc.fitMax = std::min(pc.fitMax, hi);
      pc.peakFitMin = std::max(pc.peakFitMin, lo);
      pc.peakFitMax = std::min(pc.peakFitMax, hi);
      if (channel == "lambda" && hi - lo < 0.06) pc.sigmaInit = 0.004;  // pool file: TPC-only Lambda is wider
    }

  double kSB = 9. / 7.;  // mixed-event files: Lambda peak width / sideband width
  if (isME)
    if (auto* hs = dynamic_cast<TH1*>(f.Get("h_sideband_scale")))
      if (hs->GetBinContent(2) > 0.) kSB = hs->GetBinContent(1) / hs->GetBinContent(2);

  const std::string mode = isSpec ? "KFP" : "ME";
  const std::string tag = (channel == "sigma1385" ? channel + "_" + sigmaState : channel) + "_" + mode + (label.empty() ? "" : "_" + label);
  gSystem->mkdir(outDir, kTRUE);
  std::vector<pss::Exclusion> exclusions = pss::parseExclusions(excludePt);

  // =============================================================================================
  // one differential variable: pT ("pt") or |eta| ("eta"); peaks per bin, yield, ratio
  // =============================================================================================
  auto runVariable = [&](const std::string& var, const std::vector<double>& edges, bool storedBins)
  {
    const bool isPt = (var == "pt");
    const int nB = static_cast<int>(edges.size()) - 1;
    const std::string axis = isPt ? "p_{T} [GeV/c]" : "|#eta|";
    const std::string dAxis = isPt ? "#Deltap_{T} [(GeV/c)^{-1}]" : "#Delta|#eta|";
    const std::string vtag = isPt ? tag : "eta_" + tag;  // file name part
    std::cout << "PlotStrangeBaryonSpectra: " << channel << " (" << (isSpec ? "StrangeBaryonSpectra" : "mixed-event") << " file), " << nB
              << (isPt ? " pT" : " |eta|") << " bins, tag " << vtag << std::endl;

    // mass spectrum of one category in one bin
    // spectra file: stored h_mass_<cat>_pt<i>, or a projection of h_mass_vs_pt_<cat> / h_mass_vs_abseta_<cat>
    // mixed-event file: Lambda-peak minus k x Lambda-sideband spectrum (same or mixed)
    auto massHist = [&](const std::string& cat, int i, const std::string& type, const std::string& nm) -> TH1D*
    {
      TH1D* h = nullptr;
      if (isSpec)
      {
        if (isPt && storedBins)
          h = pss::get1(f, TString::Format("h_mass_%s_pt%d", cat.c_str(), i).Data(), nm);
        else
          h = pss::project(f, (isPt ? "h_mass_vs_pt_" : "h_mass_vs_abseta_") + cat, edges[i], edges[i + 1], nm);
      }
      else
      {
        const std::string sfx = isPt ? "" : "_abseta";
        TH1D* pk = pss::project(f, "h_" + type + "_" + cat + "_peak" + sfx, edges[i], edges[i + 1], nm);
        std::unique_ptr<TH1D> sb(pss::project(f, "h_" + type + "_" + cat + "_side" + sfx, edges[i], edges[i + 1], nm + "_sb"));
        if (pk && sb) pk->Add(sb.get(), -kSB);
        h = pk;
      }
      pss::rebinQuiet(h, pc.rebin);
      return h;
    };
    auto binText = [&](int i) -> std::string
    {
      if (isPt) return TString::Format("%.1f < p_{T} < %.1f GeV/c", edges[i], edges[i + 1]).Data();
      return TString::Format("%.2f < |#eta| < %.2f", edges[i], edges[i + 1]).Data();
    };

    // ---------------- peaks per bin ----------------
    std::vector<std::vector<psbm::FitSummary>> fits(2, std::vector<psbm::FitSummary>(nB));
    const int nc = std::max(1, std::min(nCols, nB));
    const int nr = (nB + nc - 1) / nc;
    for (int s = 0; s < 2; ++s)
    {
      std::cout << "--- " << titles[s] << (isPt ? "" : ", |eta| ranges") << " ---" << std::endl;
      const double cellH = isSpec ? 560. : 900.;
      TCanvas* cv = new TCanvas(("c_peaks_" + vtag + "_" + species[s]).c_str(), ("peaks " + vtag + " " + species[s]).c_str(), 600 * nc,
                                static_cast<int>(cellH * nr));
      for (int i = 0; i < nB; ++i)
      {
        const int ix = i % nc, iy = i / nc;
        const double x0 = static_cast<double>(ix) / nc, x1 = static_cast<double>(ix + 1) / nc;
        const double y0 = 1. - static_cast<double>(iy + 1) / nr, y1 = 1. - static_cast<double>(iy) / nr;
        const std::string bText = binText(i);
        const std::string nm = TString::Format("m_%s_%s_%d", var.c_str(), species[s].c_str(), i).Data();

        if (isSpec)
        {
          TH1D* h = massHist(cats[s], i, "", nm);
          TH1D* ws = casc ? massHist("WS", i, "", nm + "_ws") : nullptr;
          if (!h) continue;
          cv->cd();
          TPad* pad = new TPad(TString::Format("pad_%s_%s_%d", var.c_str(), species[s].c_str(), i), "", x0, y0, x1, y1);
          pad->SetLeftMargin(0.15);
          pad->SetRightMargin(0.03);
          pad->SetBottomMargin(0.13);
          pad->SetTopMargin(0.06);
          pad->SetTicks(1, 1);
          pad->Draw();
          pad->cd();
          fits[s][i] = psbm::drawPanel(h, ws, pc, titles[s], bText, true, "data", fixWidth, "wrong sign");
          if (isPt && pss::isExcluded(exclusions, edges[i], edges[i + 1], s) && psbm::rejectReason(fits[s][i]).empty())
            pss::markExcluded(pad, 0.46);
        }
        else
        {
          TH1D* d = massHist(cats[s], i, "same", nm);
          TH1D* m = massHist(cats[s], i, "mixed", nm + "_mixed");
          if (!d || !m) continue;
          const double ySplit = y0 + 0.55 * (y1 - y0);
          cv->cd();
          TPad* top = new TPad(TString::Format("pad_top_%s_%s_%d", var.c_str(), species[s].c_str(), i), "", x0, ySplit, x1, y1);
          top->SetLeftMargin(0.15);
          top->SetRightMargin(0.03);
          top->SetBottomMargin(0.01);
          top->SetTopMargin(0.06);
          top->SetTicks(1, 1);
          top->Draw();
          cv->cd();
          TPad* bot = new TPad(TString::Format("pad_bot_%s_%s_%d", var.c_str(), species[s].c_str(), i), "", x0, y0, x1, ySplit);
          bot->SetLeftMargin(0.15);
          bot->SetRightMargin(0.03);
          bot->SetTopMargin(0.07);
          bot->SetBottomMargin(0.13);
          bot->SetTicks(1, 1);
          bot->Draw();
          fits[s][i] = psbm::drawRotatedColumn(d, m, top, bot, pc, titles[s], bText + ", #Lambda SB subtr.", fixWidth, "mixed-event");
          if (isPt && pss::isExcluded(exclusions, edges[i], edges[i + 1], s) && psbm::rejectReason(fits[s][i]).empty())
            pss::markExcluded(bot, 0.58);
        }
      }
      const TString base = TString::Format("%s/peaks_%s_%s", outDir, vtag.c_str(), species[s].c_str());
      cv->SaveAs(base + ".pdf");
      cv->SaveAs(base + ".png");
    }

    // ---------------- yields ----------------
    std::vector<TH1D*> hY(2), hMean(2), hWidth(2), hCnt(2, nullptr);
    const char* wName = pc.breitWigner ? "#Gamma" : "#sigma";
    for (int s = 0; s < 2; ++s)
    {
      hY[s] = new TH1D(("h_yield_" + species[s]).c_str(), (titles[s] + ";" + axis + ";raw yield / " + dAxis).c_str(), nB, edges.data());
      hMean[s] = new TH1D(("h_mean_" + species[s]).c_str(), (titles[s] + ";" + axis + ";fitted mass [GeV/c^{2}]").c_str(), nB, edges.data());
      hWidth[s] = new TH1D(("h_width_" + species[s]).c_str(), (titles[s] + ";" + axis + ";fitted " + wName + " [GeV/c^{2}]").c_str(), nB,
                           edges.data());
      for (TH1D* h : {hY[s], hMean[s], hWidth[s]}) h->SetDirectory(nullptr);
      for (int i = 0; i < nB; ++i)
      {
        const psbm::FitSummary& r = fits[s][i];
        if (isPt && edges[i] < pc.minSpectrumPt - 1e-9)
        {
          std::cout << "  " << titles[s] << ", bin " << edges[i] << "-" << edges[i + 1] << ": below " << pc.minSpectrumPt
                    << " GeV/c -> left out of the spectrum and ratio" << std::endl;
          continue;
        }
        if (isPt && pss::isExcluded(exclusions, edges[i], edges[i + 1], s))
        {
          std::cout << "  " << titles[s] << ", bin " << edges[i] << "-" << edges[i + 1]
                    << ": excluded by hand (excludePt) -> left out of the spectrum and ratio" << std::endl;
          continue;
        }
        // failed / unreliable fits are left out of the spectrum and the ratio (reason on the peak panel)
        const std::string why = psbm::rejectReason(r);
        if (!why.empty())
        {
          std::cout << "  " << titles[s] << ", bin " << edges[i] << "-" << edges[i + 1] << ": " << why
                    << " -> left out of the spectrum and ratio" << std::endl;
          continue;
        }
        const double dx = edges[i + 1] - edges[i];
        hY[s]->SetBinContent(i + 1, r.yield / dx);
        hY[s]->SetBinError(i + 1, r.yieldErr / dx);
        hMean[s]->SetBinContent(i + 1, r.mean);
        hMean[s]->SetBinError(i + 1, r.meanErr);
        hWidth[s]->SetBinContent(i + 1, r.sigma);
        hWidth[s]->SetBinError(i + 1, r.sigmaErr);
      }
      // bin-counting spectrum of StrangeBaryonSpectra.C (pT, stored binning only)
      if (isPt && isSpec && storedBins)
      {
        hCnt[s] = pss::get1(f, "h_spectrum_count_" + cats[s], "h_count_" + species[s]);
        if (hCnt[s]) hCnt[s]->Scale(1., "width");
      }
    }
    TH1D* hR = static_cast<TH1D*>(hY[1]->Clone("h_ratio"));
    hR->SetDirectory(nullptr);
    hR->Reset();
    hR->SetTitle((";" + axis + ";" + pc.antiTitle + " / " + pc.particleTitle).c_str());
    for (int i = 1; i <= nB; ++i)
    {
      const double a = hY[1]->GetBinContent(i), p = hY[0]->GetBinContent(i);
      if (a <= 0. || p <= 0.) continue;
      const double r = a / p;
      hR->SetBinContent(i, r);
      hR->SetBinError(i, r * std::sqrt(std::pow(hY[1]->GetBinError(i) / a, 2) + std::pow(hY[0]->GetBinError(i) / p, 2)));
    }

    // ---------------- yield + ratio canvas ----------------
    TCanvas* cs = new TCanvas(("c_spectrum_" + vtag).c_str(), ("spectrum " + vtag).c_str(), 900, 1000);
    TPad* pTop = new TPad(("pTop_" + var).c_str(), "", 0., 0.33, 1., 1.);
    pTop->SetLeftMargin(0.14);
    pTop->SetRightMargin(0.04);
    pTop->SetBottomMargin(0.02);
    pTop->SetTopMargin(0.06);
    if (isPt) pTop->SetLogy();
    pTop->SetTicks(1, 1);
    pTop->Draw();
    cs->cd();
    TPad* pBot = new TPad(("pBot_" + var).c_str(), "", 0., 0., 1., 0.33);
    pBot->SetLeftMargin(0.14);
    pBot->SetRightMargin(0.04);
    pBot->SetTopMargin(0.03);
    pBot->SetBottomMargin(0.30);
    pBot->SetTicks(1, 1);
    pBot->Draw();

    pTop->cd();
    pss::styleSpectrum(hY[0], kBlack, 20);
    pss::styleSpectrum(hY[1], kRed + 1, 25);
    double yMax = 0., yMin = 1e30;
    for (int s = 0; s < 2; ++s)
      for (int i = 1; i <= nB; ++i)
        if (hY[s]->GetBinContent(i) > 0.)
        {
          yMax = std::max(yMax, hY[s]->GetBinContent(i) + hY[s]->GetBinError(i));
          yMin = std::min(yMin, std::max(hY[s]->GetBinContent(i) - hY[s]->GetBinError(i), 0.2 * hY[s]->GetBinContent(i)));
        }
    if (yMax <= 0.)
    {
      yMax = 10.;
      yMin = 1.;
    }
    if (isPt)
    {
      // log scale: the data fill the lower ~55% of the pad, the upper part is left for the title,
      // the text and the legend
      const double lo = 0.3 * yMin, decades = std::log10(std::max(yMax / lo, 10.));
      hY[0]->SetMinimum(lo);
      hY[0]->SetMaximum(lo * std::pow(10., decades / 0.55));
    }
    else
    {
      hY[0]->SetMaximum(yMax / 0.55);  // linear: the data in the lower ~55%, legend and text above
      hY[0]->SetMinimum(0.);
    }
    hY[0]->GetXaxis()->SetLabelSize(0.);
    hY[0]->GetYaxis()->SetTitleSize(0.045);
    hY[0]->GetYaxis()->SetLabelSize(0.040);
    hY[0]->GetYaxis()->SetTitleOffset(1.35);
    hY[0]->GetYaxis()->SetMaxDigits(3);
    hY[0]->Draw("E1");
    TLegend* lg = new TLegend(0.52, 0.66, 0.94, 0.90);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.036);
    for (int s = 0; s < 2; ++s)
    {
      if (hCnt[s])
      {
        pss::styleSpectrum(hCnt[s], s == 0 ? kGray + 1 : kOrange + 1, s == 0 ? 24 : 26, 0.9);
        hCnt[s]->SetLineStyle(2);
        hCnt[s]->Draw("E1 SAME");
      }
    }
    hY[0]->Draw("E1 SAME");
    hY[1]->Draw("E1 SAME");
    lg->AddEntry(hY[0], (pc.particleTitle + " (fit)").c_str(), "lep");
    lg->AddEntry(hY[1], (pc.antiTitle + " (fit)").c_str(), "lep");
    for (int s = 0; s < 2; ++s)
      if (hCnt[s]) lg->AddEntry(hCnt[s], ((s == 0 ? pc.particleTitle : pc.antiTitle) + " (bin counting)").c_str(), "lep");
    lg->Draw();
    TLatex tl;
    tl.SetNDC();
    tl.SetTextFont(42);
    tl.SetTextSize(0.045);
    tl.DrawLatex(0.18, 0.86, pc.combinedTitle.c_str());
    tl.SetTextSize(0.032);
    tl.DrawLatex(0.18, 0.80, isSpec ? "KFParticle, best cuts, fit: signal + pol2" : "#Lambda SB subtr., data - mixed event, fit: signal + pol1");
    tl.DrawLatex(0.18, 0.75, isPt ? "raw yield, no efficiency correction" : "raw yield, all p_{T}, no efficiency correction");

    pBot->cd();
    pss::styleSpectrum(hR, kBlue + 1, 21);
    hR->SetMinimum(0.);  // fixed ratio range 0-2
    hR->SetMaximum(2.);
    hR->GetXaxis()->SetTitleSize(0.10);
    hR->GetXaxis()->SetLabelSize(0.085);
    hR->GetYaxis()->SetTitleSize(0.085);
    hR->GetYaxis()->SetLabelSize(0.075);
    hR->GetYaxis()->SetTitleOffset(0.65);
    hR->GetYaxis()->SetNdivisions(505);
    hR->Draw("E1");
    TLine* one = new TLine(edges.front(), 1., edges.back(), 1.);
    one->SetLineStyle(2);
    one->SetLineColor(kGray + 2);
    one->Draw();
    int nRatio = 0;
    for (int i = 1; i <= nB; ++i)
      if (hR->GetBinError(i) > 0.) ++nRatio;
    TF1* f0 = new TF1(("f_ratio_" + vtag).c_str(), "pol0", edges.front(), edges.back());
    f0->SetLineColor(kBlue + 1);
    f0->SetLineStyle(7);
    if (nRatio >= 1)
    {
      hR->Fit(f0, "Q0");
      f0->Draw("SAME");
      TLatex tr;
      tr.SetNDC();
      tr.SetTextFont(42);
      tr.SetTextSize(0.085);
      tr.DrawLatex(0.18, 0.82, TString::Format("constant fit: %.3f #pm %.3f  (#chi^{2}/ndf = %.1f/%d)", f0->GetParameter(0), f0->GetParError(0),
                                               f0->GetChisquare(), f0->GetNDF()));
      std::cout << "ratio " << pc.antiTitle << " / " << pc.particleTitle << (isPt ? "" : " (|eta| ranges)") << ", constant fit: "
                << f0->GetParameter(0) << " +- " << f0->GetParError(0) << std::endl;
    }

    const TString sbase = TString::Format("%s/spectrum_%s", outDir, vtag.c_str());
    cs->SaveAs(sbase + ".pdf");
    cs->SaveAs(sbase + ".png");

    // ---------------- table and ROOT file ----------------
    std::cout << "\n " << (isPt ? "pT bin   " : "|eta| bin") << "     " << pc.particleTitle << " yield      " << pc.antiTitle
              << " yield      ratio" << std::endl;
    for (int i = 0; i < nB; ++i)
    {
      const double dx = edges[i + 1] - edges[i];
      std::cout << TString::Format(" %4.2f-%4.2f   %9.1f +- %7.1f   %9.1f +- %7.1f   %6.3f +- %5.3f", edges[i], edges[i + 1],
                                   hY[0]->GetBinContent(i + 1) * dx, hY[0]->GetBinError(i + 1) * dx, hY[1]->GetBinContent(i + 1) * dx,
                                   hY[1]->GetBinError(i + 1) * dx, hR->GetBinContent(i + 1), hR->GetBinError(i + 1))
                << std::endl;
    }
    TFile fo(sbase + ".root", "RECREATE");
    for (int s = 0; s < 2; ++s)
    {
      hY[s]->Write();
      hMean[s]->Write();
      hWidth[s]->Write();
      if (hCnt[s]) hCnt[s]->Write();
    }
    hR->Write();
    f0->Write();
    fo.Close();
    std::cout << "-> " << sbase << ".pdf/.png/.root and " << outDir << "/peaks_" << vtag << "_*.pdf\n" << std::endl;
  };

  // ---------------- pT ----------------
  {
    std::vector<double> edges;
    bool storedBins = false;
    if (!ptEdges.empty())
      edges = pss::parseEdges(ptEdges);
    else if (isSpec)
    {
      edges = pss::edgesOf(static_cast<TH1*>(f.Get("h_pt_edges")));
      storedBins = true;
    }
    else
      edges = pss::defaultMEEdges(channel);
    if (edges.size() < 2)
      std::cout << "need at least two pT edges" << std::endl;
    else
      runVariable("pt", edges, storedBins);
    for (const auto& e : exclusions)
      if (!e.used)
        std::cout << "excludePt: no pT bin " << e.lo << "-" << e.hi << " in the binning, entry ignored" << std::endl;
  }

  // ---------------- |eta| ----------------
  if (!etaEdges.empty())
  {
    const std::vector<double> edges = pss::parseEdges(etaEdges);
    const std::string probe = isSpec ? "h_mass_vs_abseta_" + cats[0] : "h_same_" + cats[0] + "_peak_abseta";
    if (edges.size() < 2)
      std::cout << "need at least two |eta| edges" << std::endl;
    else if (!f.Get(probe.c_str()))
      std::cout << "no " << probe << " in " << file << ": |eta| ranges skipped (rerun " << (isSpec ? "StrangeBaryonSpectra.C" : "MixedEventStrangeBaryon.C")
                << " with the |eta| histograms)" << std::endl;
    else
      runVariable("eta", edges, false);
  }
}