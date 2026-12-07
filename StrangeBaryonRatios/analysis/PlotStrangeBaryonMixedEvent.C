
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

#include <cmath>
#include <iostream>
#include <memory>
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
  };

  // ---------------------------------------------------------------------------------------------
  // default mode: Gaussian + 2nd-order polynomial (background centred on the PDG mass for stability)
  // ---------------------------------------------------------------------------------------------
  FitSummary fitPeakBW(TH1* h, const PlotChannel& c, bool useLikelihood, bool fixWidth, TF1*& total, TF1*& background);

  FitSummary fitPeak(TH1* h, const PlotChannel& c, bool useLikelihood, bool fixWidth, TF1*& total, TF1*& background)
  {
    if (c.breitWigner) return fitPeakBW(h, c, useLikelihood, fixWidth, total, background);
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
      leg->AddEntry(total, c.breitWigner ? "BW + pol2" : "gaus + pol2", "l");
      leg->AddEntry(background, "pol2 background", "l");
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
  // ---------------------------------------------------------------------------------------------
  // the full canvas: particle, antiparticle and combined panels + the raw antiparticle/particle
  // yield ratio. Used by PlotStrangeBaryonMass and by PlotStrangeBaryonMixedEvent.
  //   rotated = false: "fit" mode panels; overlays[i] (may be null) is drawn under the data of
  //                    panel i with the legend label overlayLabel (wrong sign / mixed event)
  //   rotated = true : template mode; bkgs[i] is normalised in c.normRanges and subtracted
  // levelText is printed on the panels, fileLevel goes into the file name.
  // ---------------------------------------------------------------------------------------------
  void drawMassCanvas(const PlotChannel& c, const std::vector<std::pair<TH1*, std::string>>& panels,
                      const std::vector<TH1*>& overlays, const std::string& overlayLabel, bool rotated,
                      const std::vector<TH1*>& bkgs, const std::string& bkgLabel, const std::string& levelText,
                      const std::string& fileLevel, bool useLikelihood, const std::string& dataLabel, bool fixWidth,
                      const std::string& tag, const std::string& outputDir)
  {
    std::vector<FitSummary> fits;
    TCanvas* cv = nullptr;
    double yRatio = 0.10;  // bottom strip for the antiparticle / particle ratio

    if (!rotated)
    {
      cv = new TCanvas(("c_mass_" + tag).c_str(), ("mass " + tag).c_str(), 1800, 680);
      for (std::size_t i = 0; i < panels.size(); ++i)
      {
        cv->cd();
        TPad* pad = new TPad(TString::Format("pad_%s_%zu", tag.c_str(), i), "", i / 3., yRatio, (i + 1) / 3., 1.);
        pad->SetLeftMargin(0.15);
        pad->SetRightMargin(0.03);
        pad->SetBottomMargin(0.13);
        pad->SetTopMargin(0.06);
        pad->SetTicks(1, 1);
        pad->Draw();
        pad->cd();
        fits.push_back(drawPanel(panels[i].first, i < overlays.size() ? overlays[i] : nullptr, c, panels[i].second, levelText,
                                 useLikelihood, dataLabel, fixWidth, overlayLabel));
      }
    }
    else
    {
      yRatio = 0.06;
      cv = new TCanvas(("c_mass_" + tag).c_str(), ("mass " + tag).c_str(), 1800, 1150);
      const double ySplit = yRatio + 0.55 * (1. - yRatio);  // top pad (data) above, subtracted below
      for (std::size_t i = 0; i < panels.size(); ++i)
      {
        cv->cd();
        TPad* top = new TPad(TString::Format("pad_top_%s_%zu", tag.c_str(), i), "", i / 3., ySplit, (i + 1) / 3., 1.);
        top->SetLeftMargin(0.15);
        top->SetRightMargin(0.03);
        top->SetBottomMargin(0.01);
        top->SetTopMargin(0.06);
        top->SetTicks(1, 1);
        top->Draw();
        cv->cd();
        TPad* bot = new TPad(TString::Format("pad_bot_%s_%zu", tag.c_str(), i), "", i / 3., yRatio, (i + 1) / 3., ySplit);
        bot->SetLeftMargin(0.15);
        bot->SetRightMargin(0.03);
        bot->SetTopMargin(0.07);  // room for the x10^n exponent
        bot->SetBottomMargin(0.13);
        bot->SetTicks(1, 1);
        bot->Draw();
        fits.push_back(drawRotatedColumn(panels[i].first, bkgs[i], top, bot, c, panels[i].second, levelText, fixWidth, bkgLabel));
      }
    }

    // antiparticle / particle yield ratio (raw: no efficiency correction; errors treated as uncorrelated)
    cv->cd();
    TPad* bottom = new TPad(TString::Format("pad_ratio_%s", tag.c_str()), "", 0., 0., 1., yRatio);
    bottom->SetFillColor(kWhite);
    bottom->Draw();
    bottom->cd();
    TLatex tr;
    tr.SetNDC();
    tr.SetTextFont(42);
    tr.SetTextAlign(22);
    tr.SetTextSize(0.42);
    const FitSummary& fp = fits[0];
    const FitSummary& fa = fits[1];
    if (fp.ok && fa.ok && fp.yield > 0. && fa.yield > 0.)
    {
      const double ratio = fa.yield / fp.yield;
      const double err = ratio * std::sqrt(std::pow(fa.yieldErr / fa.yield, 2) + std::pow(fp.yieldErr / fp.yield, 2));
      tr.DrawLatex(0.5, 0.5, TString::Format("%s / %s = %.3f #pm %.3f   (raw yield ratio, no efficiency correction)",
                                             c.antiTitle.c_str(), c.particleTitle.c_str(), ratio, err));
      std::cout << "  ratio antiparticle/particle = " << ratio << " +- " << err << std::endl;
    }
    else
    {
      tr.DrawLatex(0.5, 0.5, TString::Format("%s / %s: not available (fit failed or yield <= 0)", c.antiTitle.c_str(), c.particleTitle.c_str()));
    }

    gSystem->mkdir(outputDir.c_str(), kTRUE);
    const TString base = TString::Format("%s/mass_%s_%s", outputDir.c_str(), tag.c_str(), fileLevel.c_str());
    cv->SaveAs(base + ".pdf");
    cv->SaveAs(base + ".png");
  }
}  // namespace psbm


namespace psme
{
  constexpr double kXiMass = 1.3217;
  constexpr double kXiExclHalf = 0.010;

  TH1D* gTemplate = nullptr;
  bool gGauss = false;      // signal: Gaussian (cascades) or Breit-Wigner (Sigma*)
  bool gExcludeXi = false;  // bwPol1 fit: reject the Xi region (Sigma(1385)-)
  double gRef = 1.385;      // reference mass of the linear terms

  double signal(double m, double m0, double w, double bwidth)
  {
    if (gGauss) return bwidth / (std::sqrt(2. * TMath::Pi()) * w) * std::exp(-0.5 * std::pow((m - m0) / w, 2));
    return bwidth * (w / (2. * TMath::Pi())) / ((m - m0) * (m - m0) + 0.25 * w * w);
  }
  double templ(double m)
  {
    if (!gTemplate) return 0.;
    const int b = gTemplate->GetXaxis()->FindFixBin(m);
    if (b < 1 || b > gTemplate->GetNbinsX()) return 0.;
    return gTemplate->Interpolate(m);
  }
  // [0] yield [1] m0 [2] width [3] a [4] b [5] Xi yield [6] Xi sigma [7] bin width
  double fullModel(double* x, double* p)
  {
    const double m = x[0];
    double v = p[0] * signal(m, p[1], p[2], p[7]) + p[3] * templ(m) * (1. + p[4] * (m - gRef));
    if (p[5] != 0.) v += p[5] * p[7] / (std::sqrt(2. * TMath::Pi()) * p[6]) * std::exp(-0.5 * std::pow((m - kXiMass) / p[6], 2));
    return v;
  }
  // [0] yield [1] m0 [2] width [3] c0 [4] c1 [5] bin width
  double sigPol1(double* x, double* p)
  {
    if (gExcludeXi && std::abs(x[0] - kXiMass) < kXiExclHalf)
    {
      TF1::RejectPoint();
      return 0.;
    }
    return p[0] * signal(x[0], p[1], p[2], p[5]) + p[3] + p[4] * (x[0] - gRef);
  }

  TH1D* project(TFile& f, const std::string& name, double ptMin, double ptMax, int rebin, const char* newName)
  {
    auto* h2 = dynamic_cast<TH2*>(f.Get(name.c_str()));
    if (!h2)
    {
      std::cout << "missing " << name << std::endl;
      return nullptr;
    }
    const int b1 = std::max(1, h2->GetYaxis()->FindFixBin(ptMin + 1e-6));
    const int b2 = std::min(h2->GetNbinsY(), h2->GetYaxis()->FindFixBin(ptMax - 1e-6));
    TH1D* h = h2->ProjectionX(newName, b1, b2, "e");
    h->SetDirectory(nullptr);
    if (rebin > 1) h->Rebin(rebin);
    return h;
  }
  TH1D* clone(const TH1* h, const char* n)
  {
    TH1D* c = static_cast<TH1D*>(h->Clone(n));
    c->SetDirectory(nullptr);
    return c;
  }
  double integralIn(const TH1* h, const std::vector<std::pair<double, double>>& r)
  {
    double s = 0.;
    for (const auto& x : r) s += h->Integral(h->FindFixBin(x.first + 1e-6), h->FindFixBin(x.second - 1e-6));
    return s;
  }
  void style(TH1* h, int color, int marker = 20)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.7);
  }
}  // namespace psme

void PlotStrangeBaryonMixedEvent(const std::string channel = "xi",
                                 const char* file = "mixed_event_xi_all.root",
                                 const std::string state = "",  // "" = minus (sigma1385) / RS (xi, omega)
                                 const double ptMin = 0.,
                                 const double ptMax = 99.,
                                 int rebin = -1,          // -1: sigma1385 5 (10 MeV), xi/omega 2 (2 MeV)
                                 double fitLo = -1.,
                                 double fitHi = -1.,
                                 const bool fixWidth = true,  // sigma1385: Gamma fixed to PDG
                                 const bool lambdaSidebandSub = true,
                                 const char* outDir = "plots",
                                 const bool massStyle = true)  // also the two PlotStrangeBaryonMass-style canvases
{
  using namespace psme;
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // ---------------- channel ----------------
  std::string cat;
  std::string title, xTitle;
  double pdgMass = 0., width0 = 0.;
  std::vector<std::pair<double, double>> norm;
  bool isMinus = false;
  if (channel == "sigma1385")
  {
    const std::string st = state.empty() ? "minus" : state;
    cat = st == "minus" ? "SigmaMinus_cc" : st == "plus" ? "SigmaPlus_cc" : st;
    isMinus = (cat == "SigmaMinus_cc" || cat == "Lambda_piminus" || cat == "AntiLambda_piplus");
    pdgMass = isMinus ? 1.3872 : 1.3828;
    width0 = isMinus ? 0.0394 : 0.0360;
    gGauss = false;
    gRef = 1.385;
    norm = {{1.55, 1.70}};
    if (rebin < 0) rebin = 5;
    if (fitLo < 0.) fitLo = 1.28;
    if (fitHi < 0.) fitHi = 1.62;
    title = isMinus ? "#Lambda#pi^{-} + #bar{#Lambda}#pi^{+}" : "#Lambda#pi^{+} + #bar{#Lambda}#pi^{-}";
    xTitle = "m(#Lambda#pi) [GeV/c^{2}]";
  }
  else if (channel == "xi" || channel == "omega")
  {
    const bool xi = (channel == "xi");
    cat = state.empty() ? "RS" : state;
    pdgMass = xi ? 1.3217 : 1.6725;
    width0 = 0.003;
    gGauss = true;
    gRef = pdgMass;
    norm = xi ? std::vector<std::pair<double, double>>{{1.28, 1.305}, {1.34, 1.40}}
              : std::vector<std::pair<double, double>>{{1.62, 1.655}, {1.69, 1.75}};
    if (rebin < 0) rebin = 2;
    if (fitLo < 0.) fitLo = xi ? 1.28 : 1.62;
    if (fitHi < 0.) fitHi = xi ? 1.40 : 1.75;
    title = TString::Format("%s %s", xi ? "#Xi" : "#Omega", cat.c_str()).Data();
    xTitle = xi ? "m(#Lambda#pi) [GeV/c^{2}]" : "m(#LambdaK) [GeV/c^{2}]";
  }
  else
  {
    std::cout << "unknown channel " << channel << " (sigma1385, xi, omega)" << std::endl;
    return;
  }

  TFile f(file, "READ");
  if (f.IsZombie()) return;
  double k = 9. / 7.;
  if (auto* hs = dynamic_cast<TH1*>(f.Get("h_sideband_scale")))
    if (hs->GetBinContent(2) > 0.) k = hs->GetBinContent(1) / hs->GetBinContent(2);

  std::unique_ptr<TH1D> sp(project(f, "h_same_" + cat + "_peak", ptMin, ptMax, rebin, "sp"));
  std::unique_ptr<TH1D> ss(project(f, "h_same_" + cat + "_side", ptMin, ptMax, rebin, "ss"));
  std::unique_ptr<TH1D> mp(project(f, "h_mixed_" + cat + "_peak", ptMin, ptMax, rebin, "mp"));
  std::unique_ptr<TH1D> ms(project(f, "h_mixed_" + cat + "_side", ptMin, ptMax, rebin, "ms"));
  if (!sp || !ss || !mp || !ms) return;

  std::unique_ptr<TH1D> S(clone(sp.get(), "S")), M(clone(mp.get(), "M"));
  if (lambdaSidebandSub)
  {
    S->Add(ss.get(), -k);
    M->Add(ms.get(), -k);
  }
  const double iS = integralIn(S.get(), norm), iM = integralIn(M.get(), norm);
  if (iM <= 0.)
  {
    std::cout << "empty mixed-event spectrum in the normalisation region" << std::endl;
    return;
  }
  const double alpha = iS / iM;
  std::unique_ptr<TH1D> Mn(clone(M.get(), "Mn"));
  Mn->Scale(alpha);
  const double bwidth = S->GetBinWidth(1);
  const double win = gGauss ? 3. * width0 : width0;
  const double peakGuess = std::max(1., S->Integral(S->FindFixBin(pdgMass - win), S->FindFixBin(pdgMass + win)) -
                                            Mn->Integral(Mn->FindFixBin(pdgMass - win), Mn->FindFixBin(pdgMass + win)));
  const double mWin = gGauss ? 0.010 : 0.030;

  auto setWidth = [&](TF1& fn)
  {
    if (!gGauss && fixWidth)
      fn.FixParameter(2, width0);
    else if (gGauss)
      fn.SetParLimits(2, 0.0005, 0.010);
    else
      fn.SetParLimits(2, 0.005, 0.12);
  };

  // ---------------- full fit ----------------
  gTemplate = Mn.get();
  TF1 fFull("fFull", fullModel, fitLo, fitHi, 8);
  fFull.SetNpx(600);
  fFull.SetParameters(peakGuess, pdgMass, width0, 1., 0., 0., 0.004, bwidth);
  fFull.SetParLimits(1, pdgMass - mWin, pdgMass + mWin);
  setWidth(fFull);
  fFull.FixParameter(7, bwidth);
  const bool xiInRange = (channel == "sigma1385") && isMinus && fitLo < kXiMass && fitHi > kXiMass;
  if (xiInRange)
  {
    fFull.SetParameter(5, 10.);
    fFull.SetParLimits(5, 0., 1e9);
    fFull.SetParLimits(6, 0.001, 0.010);
  }
  else
  {
    fFull.FixParameter(5, 0.);
    fFull.FixParameter(6, 0.004);
  }
  S->Fit(&fFull, "RQ0");
  S->Fit(&fFull, "RQ0");

  // ---------------- subtracted ----------------
  std::unique_ptr<TH1D> D(clone(S.get(), "D"));
  D->Add(Mn.get(), -1.);
  gExcludeXi = xiInRange;
  TF1 fSub("fSub", sigPol1, fitLo, fitHi, 6);
  fSub.SetNpx(600);
  fSub.SetParameters(peakGuess, pdgMass, width0, 0., 0., bwidth);
  fSub.SetParLimits(1, pdgMass - mWin, pdgMass + mWin);
  setWidth(fSub);
  fSub.FixParameter(5, bwidth);
  D->Fit(&fSub, "RQ0");
  D->Fit(&fSub, "RQ0");
  gExcludeXi = false;

  std::unique_ptr<TH1D> R(clone(S.get(), "R"));
  R->Divide(M.get());
  R->Scale(1. / alpha);

  // ---------------- draw ----------------
  const TString ptTag = ptMax < 50. ? TString::Format("%.1f < p_{T} < %.1f GeV/c", ptMin, ptMax) : TString("all p_{T}");
  const char* wName = gGauss ? "#sigma" : "#Gamma";
  TCanvas c("c", "c", 1400, 1000);
  c.Divide(2, 2);
  TLatex tx;
  tx.SetNDC();
  tx.SetTextSize(0.035);
  std::vector<std::unique_ptr<TLine>> lines;
  auto band = [&](TH1* h)
  {
    for (const auto& r : norm)
      for (double xv : {r.first, r.second})
      {
        lines.emplace_back(new TLine(xv, h->GetMinimum(), xv, h->GetMaximum()));
        lines.back()->SetLineStyle(2);
        lines.back()->SetLineColor(kGray + 2);
        lines.back()->Draw();
      }
  };

  c.cd(1);
  gPad->SetLeftMargin(0.13);
  style(S.get(), kBlack);
  S->SetTitle(TString::Format("%s, %s;%s;pairs / %.0f MeV", title.c_str(), ptTag.Data(), xTitle.c_str(), 1000. * bwidth));
  S->SetMinimum(0.);
  S->SetMaximum(1.35 * S->GetMaximum());
  S->Draw("E");
  Mn->SetLineColor(kAzure + 1);
  Mn->SetFillColorAlpha(kAzure + 1, 0.35);
  Mn->Draw("HIST SAME");
  S->Draw("E SAME");
  fFull.SetLineColor(kRed + 1);
  fFull.Draw("SAME");
  band(S.get());
  TLegend la(0.50, 0.70, 0.89, 0.89);
  la.SetBorderSize(0);
  la.AddEntry(S.get(), lambdaSidebandSub ? "same event (#Lambda-sideband subtracted)" : "same event", "pe");
  la.AddEntry(Mn.get(), "mixed event, normalised", "f");
  la.AddEntry(&fFull, gGauss ? "Gauss + a#upointME(1+b#Deltam)" : "BW + a#upointME(1+b#Deltam)", "l");
  la.Draw();
  tx.DrawLatex(0.16, 0.85, TString::Format("Y = %.0f #pm %.0f", fFull.GetParameter(0), fFull.GetParError(0)));
  tx.DrawLatex(0.16, 0.80, TString::Format("m = %.1f #pm %.1f MeV", 1000. * fFull.GetParameter(1), 1000. * fFull.GetParError(1)));
  tx.DrawLatex(0.16, 0.75, TString::Format("%s = %.1f MeV%s", wName, 1000. * fFull.GetParameter(2), (!gGauss && fixWidth) ? " (fixed)" : ""));
  tx.DrawLatex(0.16, 0.70, TString::Format("#chi^{2}/ndf = %.1f/%d", fFull.GetChisquare(), fFull.GetNDF()));

  c.cd(2);
  gPad->SetLeftMargin(0.13);
  style(D.get(), kBlack);
  D->SetTitle(TString::Format("same - mixed, %s;%s;pairs / %.0f MeV", ptTag.Data(), xTitle.c_str(), 1000. * bwidth));
  D->Draw("E");
  fSub.SetLineColor(kRed + 1);
  fSub.Draw("SAME");
  TLine zero(D->GetXaxis()->GetXmin(), 0., D->GetXaxis()->GetXmax(), 0.);
  zero.SetLineStyle(3);
  zero.Draw();
  tx.DrawLatex(0.16, 0.85, TString::Format("Y = %.0f #pm %.0f  (%.1f #sigma)", fSub.GetParameter(0), fSub.GetParError(0),
                                           fSub.GetParError(0) > 0. ? fSub.GetParameter(0) / fSub.GetParError(0) : 0.));
  tx.DrawLatex(0.16, 0.80, TString::Format("m = %.1f #pm %.1f MeV, %s = %.1f MeV", 1000. * fSub.GetParameter(1), 1000. * fSub.GetParError(1), wName,
                                           1000. * fSub.GetParameter(2)));
  tx.DrawLatex(0.16, 0.75, TString::Format("#chi^{2}/ndf = %.1f/%d%s", fSub.GetChisquare(), fSub.GetNDF(), xiInRange ? "  (#Xi excluded)" : ""));

  c.cd(3);
  gPad->SetLeftMargin(0.13);
  style(R.get(), kBlack);
  R->SetTitle(TString::Format("same / (#alpha #times mixed), #alpha = %.3g;%s;ratio", alpha, xTitle.c_str()));
  R->SetMinimum(0.5);
  R->SetMaximum(gGauss ? 3.0 : 1.6);
  R->Draw("E");
  TLine one(R->GetXaxis()->GetXmin(), 1., R->GetXaxis()->GetXmax(), 1.);
  one.SetLineStyle(2);
  one.Draw();
  band(R.get());

  c.cd(4);
  gPad->SetLeftMargin(0.13);
  std::unique_ptr<TH1D> ssk(clone(ss.get(), "ssk")), S2(clone(S.get(), "S2"));
  ssk->Scale(k);
  style(sp.get(), kBlack);
  style(ssk.get(), kOrange + 7, 24);
  style(S2.get(), kGreen + 2, 21);
  sp->SetTitle(TString::Format("same event: #Lambda peak and sidebands (k = %.3f);%s;pairs", k, xTitle.c_str()));
  sp->SetMinimum(std::min(0., S2->GetMinimum()));
  sp->Draw("E");
  ssk->Draw("E SAME");
  S2->Draw("E SAME");
  TLegend ld(0.50, 0.70, 0.89, 0.89);
  ld.SetBorderSize(0);
  ld.AddEntry(sp.get(), "#Lambda peak", "pe");
  ld.AddEntry(ssk.get(), "k #times #Lambda sidebands (fake #Lambda)", "pe");
  ld.AddEntry(S2.get(), "difference (real #Lambda)", "pe");
  ld.Draw();

  gSystem->mkdir(outDir, kTRUE);
  const TString pdf = TString::Format("%s/%s_%s_mixed_pt%.1f_%.1f.pdf", outDir, channel.c_str(), cat.c_str(), ptMin, std::min(ptMax, 99.));
  c.SaveAs(pdf);

  std::cout << "\n=== " << channel << " " << cat << ", " << ptTag << " ===\n"
            << "sideband scale k = " << k << ", mixed normalisation alpha = " << alpha << "\n"
            << "full fit   : Y = " << fFull.GetParameter(0) << " +- " << fFull.GetParError(0) << ", m = " << 1000. * fFull.GetParameter(1)
            << " MeV, " << (gGauss ? "sigma" : "Gamma") << " = " << 1000. * fFull.GetParameter(2) << " MeV, a = " << fFull.GetParameter(3)
            << ", b = " << fFull.GetParameter(4) << ", chi2/ndf = " << fFull.GetChisquare() << "/" << fFull.GetNDF() << "\n"
            << "subtracted : Y = " << fSub.GetParameter(0) << " +- " << fSub.GetParError(0) << ", m = " << 1000. * fSub.GetParameter(1)
            << " MeV, chi2/ndf = " << fSub.GetChisquare() << "/" << fSub.GetNDF() << std::endl;
  gTemplate = nullptr;

  // ---------------- PlotStrangeBaryonMass-style canvases ----------------
  if (!massStyle) return;
  const std::string sigmaState = (channel == "sigma1385" && cat == "SigmaPlus_cc") ? "plus" : "minus";
  if (channel == "sigma1385" && cat != "SigmaMinus_cc" && cat != "SigmaPlus_cc")
  {
    std::cout << "PlotStrangeBaryonMass-style canvases need state minus or plus" << std::endl;
    return;
  }
  psbm::PlotChannel pc;
  if (!psbm::makePlotChannel(channel, sigmaState, pc)) return;
  if (pc.peakFitMax <= pc.peakFitMin)  // as in PlotStrangeBaryonMass: peak fit over the plotted range
  {
    pc.peakFitMin = pc.fitMin;
    pc.peakFitMax = pc.fitMax;
  }
  // mixed-event category names: Sigma* as in the Study QA, cascades Particle / AntiParticle / RS
  const bool casc = (channel != "sigma1385");
  const std::string catP = casc ? "Particle" : pc.particleCat;
  const std::string catA = casc ? "AntiParticle" : pc.antiCat;
  const std::string catC = casc ? "RS" : pc.combinedCat;

  // same-event and mixed-event spectra, Lambda-sideband subtracted, binned as PlotStrangeBaryonMass
  auto build = [&](const std::string& c0, const std::string& type, const char* nm) -> TH1D*
  {
    std::unique_ptr<TH1D> pk(project(f, "h_" + type + "_" + c0 + "_peak", ptMin, ptMax, 1, (std::string(nm) + "_pk").c_str()));
    std::unique_ptr<TH1D> sb(project(f, "h_" + type + "_" + c0 + "_side", ptMin, ptMax, 1, (std::string(nm) + "_sb").c_str()));
    if (!pk || !sb) return nullptr;
    TH1D* h = clone(pk.get(), nm);
    if (lambdaSidebandSub) h->Add(sb.get(), -k);
    // PlotStrangeBaryonMass bin width = (Study QA bin width) x pc.rebin; the mixed-event files have
    // 2 MeV (Sigma*) / 1 MeV (cascades) bins, the same as the Study QA
    if (pc.rebin > 1)
    {
      const int lvl = gErrorIgnoreLevel;
      gErrorIgnoreLevel = kError;  // Sigma*: 275 bins, the last (1.798-1.800) is dropped
      h->Rebin(pc.rebin);
      gErrorIgnoreLevel = lvl;
    }
    return h;
  };
  const std::string tagBase = (channel == "sigma1385") ? channel + "_" + sigmaState : channel;
  const std::string ptFile = ptMax < 50. ? TString::Format("pt%.1f_%.1f", ptMin, ptMax).Data() : std::string("allpt");
  const std::string levelText = std::string("same event") + (lambdaSidebandSub ? ", #Lambda SB subtr." : "") + ", " + ptTag.Data();
  const std::string dataLabel = lambdaSidebandSub ? "data (#Lambda SB subtr.)" : "data";
  std::vector<std::string> cats = {catP, catA, catC};
  std::vector<std::string> titles = {pc.particleTitle, pc.antiTitle, pc.combinedTitle};

  // (1) fit mode, mixed event drawn under the data (normalised as in the template mode)
  {
    std::vector<std::pair<TH1*, std::string>> panels;
    std::vector<TH1*> overlays;
    for (int i = 0; i < 3; ++i)
    {
      TH1D* d = build(cats[i], "same", TString::Format("me_ov_same_%d", i));
      TH1D* m = build(cats[i], "mixed", TString::Format("me_ov_mixed_%d", i));
      if (!d || !m) return;
      m->Scale(psbm::rotatedScale(d, m, pc));
      panels.push_back({d, titles[i]});
      overlays.push_back(m);
    }
    psbm::drawMassCanvas(pc, panels, overlays, "mixed event (normalised)", false, {}, "", levelText, ptFile,
                   false, dataLabel, fixWidth, tagBase + "_ME_overlay", outDir);
  }
  // (2) template mode: data - mixed event
  {
    std::vector<std::pair<TH1*, std::string>> panels;
    std::vector<TH1*> bkgs;
    for (int i = 0; i < 3; ++i)
    {
      TH1D* d = build(cats[i], "same", TString::Format("me_sub_same_%d", i));
      TH1D* m = build(cats[i], "mixed", TString::Format("me_sub_mixed_%d", i));
      if (!d || !m) return;
      panels.push_back({d, titles[i]});
      bkgs.push_back(m);
    }
    psbm::drawMassCanvas(pc, panels, {}, "", true, bkgs, "mixed-event", levelText, ptFile, false, dataLabel, fixWidth,
                   tagBase + "_ME_subtracted", outDir);
  }
}