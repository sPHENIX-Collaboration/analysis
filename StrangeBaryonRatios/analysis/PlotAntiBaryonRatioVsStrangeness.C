

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH1F.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace pabr
{
  struct Point
  {
    bool ok = false;
    double value = 0., error = 0.;
    std::string how;
  };

  // STAR, Fig. 10a of PRC 75, 064901 (2007): index = strangeness content 0..3
  const double kStarPP[4] = {0.80, 0.88, 0.92, 1.05};
  const double kStarPPErr[4] = {0.01, 0.03, 0.06, 0.30};
  // Au+Au 200 GeV points of the same figure, read off the figure (approximate)
  const double kStarAuAu[4] = {0.80, 0.82, 0.90, 1.00};
  const double kStarAuAuErr[4] = {0.0, 0.0, 0.05, 0.10};  // error bars of the first two are smaller than the marker

  // x layout: slot of point k (0 pbar/p, 1 Lambda, 2 Xi, 3 Omega, 4 Sigma(1385)) and offsets inside a slot
  const int kSlot[5] = {0, 1, 3, 4, 2};
  const int kNSlots = 5;
  const double kDxSet1 = -0.27, kDxSet2 = -0.09, kDxStarPP = 0.09, kDxStarAuAu = 0.27;

  // ratio from a spectrum_<tag>.root of PlotStrangeBaryonSpectra.C
  Point fromSpectrumFile(const std::string& name)
  {
    Point p;
    if (name.empty()) return p;
    TFile f(name.c_str(), "READ");
    if (f.IsZombie())
    {
      std::cout << "cannot open " << name << std::endl;
      return p;
    }
    // constant fit stored by PlotStrangeBaryonSpectra.C
    TIter next(f.GetListOfKeys());
    while (TKey* key = static_cast<TKey*>(next()))
    {
      const std::string kn = key->GetName();
      if (kn.rfind("f_ratio_", 0) != 0) continue;
      if (auto* fit = dynamic_cast<TF1*>(key->ReadObj()))
      {
        p.value = fit->GetParameter(0);
        p.error = fit->GetParError(0);
        const double chi2 = fit->GetChisquare();
        const int ndf = fit->GetNDF();
        p.how = TString::Format("constant fit (%s), chi2/ndf = %.1f/%d", kn.c_str(), chi2, ndf).Data();
        if (ndf > 0 && chi2 / ndf > 1.)
        {
          p.error *= std::sqrt(chi2 / ndf);
          p.how += ", error x sqrt(chi2/ndf)";
        }
        p.ok = p.error > 0.;
        break;
      }
    }
    // fallback: weighted mean of h_ratio
    if (!p.ok)
    {
      if (auto* h = dynamic_cast<TH1*>(f.Get("h_ratio")))
      {
        double sw = 0., swx = 0.;
        for (int i = 1; i <= h->GetNbinsX(); ++i)
        {
          const double e = h->GetBinError(i);
          if (e <= 0.) continue;
          sw += 1. / (e * e);
          swx += h->GetBinContent(i) / (e * e);
        }
        if (sw > 0.)
        {
          p.value = swx / sw;
          p.error = 1. / std::sqrt(sw);
          p.ok = true;
          p.how = "weighted mean of h_ratio";
        }
      }
    }
    if (!p.ok) std::cout << "no ratio in " << name << std::endl;
    return p;
  }

  // pbar / p from the merged ProtonAntiprotonRatio.C output
  Point fromPPbarFile(const std::string& name, int dcaIndex, double ptMin, double ptMax)
  {
    Point p;
    if (name.empty()) return p;
    TFile f(name.c_str(), "READ");
    if (f.IsZombie())
    {
      std::cout << "cannot open " << name << std::endl;
      return p;
    }
    auto* hp = dynamic_cast<TH1*>(f.Get(TString::Format("h_pt_proton_dca%d", dcaIndex)));
    auto* ha = dynamic_cast<TH1*>(f.Get(TString::Format("h_pt_antiproton_dca%d", dcaIndex)));
    if (!hp || !ha)
    {
      std::cout << "no h_pt_{proton,antiproton}_dca" << dcaIndex << " in " << name << std::endl;
      return p;
    }
    const int b1 = hp->GetXaxis()->FindFixBin(ptMin + 1e-6), b2 = hp->GetXaxis()->FindFixBin(ptMax - 1e-6);
    const double np = hp->Integral(b1, b2), na = ha->Integral(b1, b2);
    if (np <= 0. || na <= 0.) return p;
    p.value = na / np;
    p.error = p.value * std::sqrt(1. / na + 1. / np);
    p.ok = true;
    // h_dca_cuts holds the cut values, but hadd sums them over the merged files: only the index is reliable
    p.how = TString::Format("N(pbar)/N(p), %.2f < pT < %.2f GeV/c, h_pt_*_dca%d", ptMin, ptMax, dcaIndex).Data();
    return p;
  }

  TGraphErrors* graph(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& ey, int marker, int color,
                      double size)
  {
    TGraphErrors* g = new TGraphErrors(static_cast<int>(x.size()));
    for (std::size_t i = 0; i < x.size(); ++i)
    {
      g->SetPoint(static_cast<int>(i), x[i], y[i]);
      g->SetPointError(static_cast<int>(i), 0., ey[i]);
    }
    g->SetMarkerStyle(marker);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetMarkerSize(size);
    g->SetLineWidth(2);
    return g;
  }

  // one sPHENIX data set (p+p, O+O, ...)
  struct DataSet
  {
    std::string label, short_;  // legend label, short name for the printout / graph names
    Point pts[5];               // pbar/p, Lambdabar/Lambda, Xibar/Xi, Omegabar/Omega, Sigma(1385)bar/Sigma(1385)
    double dx = 0.;             // x offset
    int marker = 20, color = kBlue + 1;
    TGraphErrors* g = nullptr;

    bool any() const
    {
      for (const auto& p : pts)
        if (p.ok) return true;
      return false;
    }
    // x position of point k (slot of the ratio + the set's offset)
    double xOf(int k) const { return kSlot[k] + dx; }
    void load(const std::string& lambdaFile, const std::string& xiFile, const std::string& omegaFile, const std::string& ppbarFile,
              int ppbarDcaIndex, double ppbarPtMin, double ppbarPtMax, const std::string& sigmaFile)
    {
      pts[0] = fromPPbarFile(ppbarFile, ppbarDcaIndex, ppbarPtMin, ppbarPtMax);
      pts[1] = fromSpectrumFile(lambdaFile);
      pts[2] = fromSpectrumFile(xiFile);
      pts[3] = fromSpectrumFile(omegaFile);
      pts[4] = fromSpectrumFile(sigmaFile);
    }
    void makeGraphs()
    {
      std::vector<double> x, y, e;
      for (int k = 0; k < 5; ++k)
        if (pts[k].ok)
        {
          x.push_back(xOf(k));
          y.push_back(pts[k].value);
          e.push_back(pts[k].error);
        }
      g = graph(x, y, e, marker, color, 1.5);
      g->SetName(("g_sphenix_" + short_).c_str());
    }
  };
}  // namespace pabr

void PlotAntiBaryonRatioVsStrangeness(
    // ---- sPHENIX set 1 (default p+p) ----
    const std::string lambdaFile = "plots_spectra_pp/spectrum_lambda_KFP.root",
    const std::string xiFile = "plots_spectra_pp/spectrum_xi_ME.root",
    const std::string omegaFile = "plots_spectra_pp/spectrum_omega_ME.root",
    const std::string ppbarFile = "", 
    const int ppbarDcaIndex = 1,      
    const double ppbarPtMin = 0.4,
    const double ppbarPtMax = 1.0,
    const std::string sigmaFile = "plots_spectra_pp/spectrum_sigma1385_minus_ME.root",
    const std::string label = "sPHENIX p+p 200 GeV (raw, uncorrected)",
    // ---- sPHENIX set 2 (default O+O) ----
    const std::string lambdaFileOO = "plots_spectra_oo/spectrum_lambda_KFP.root",
    const std::string xiFileOO = "plots_spectra_oo/spectrum_xi_ME.root",
    const std::string omegaFileOO = "",
    const std::string ppbarFileOO = "",  
    const std::string sigmaFileOO = "plots_spectra/spectrum_sigma1385_minus_ME.root",
    const std::string labelOO = "sPHENIX O+O 200 GeV (raw, uncorrected)",
    const std::string outBase = "ratio_vs_strangeness")
{
  using namespace pabr;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetEndErrorSize(4);

  // ---------------- sPHENIX ratios ----------------
  std::vector<DataSet> sets(2);
  sets[0].label = label;
  sets[0].short_ = "set1";
  sets[0].dx = kDxSet1;
  sets[0].marker = 20;
  sets[0].color = kBlue + 1;
  sets[0].load(lambdaFile, xiFile, omegaFile, ppbarFile, ppbarDcaIndex, ppbarPtMin, ppbarPtMax, sigmaFile);

  sets[1].label = labelOO;
  sets[1].short_ = "OO";
  sets[1].dx = kDxSet2;
  sets[1].marker = 33;
  sets[1].color = kGreen + 2;
  sets[1].load(lambdaFileOO, xiFileOO, omegaFileOO, ppbarFileOO, ppbarDcaIndex, ppbarPtMin, ppbarPtMax, sigmaFileOO);

  const char* names[5] = {"pbar/p", "Lambdabar/Lambda", "Xibar/Xi", "Omegabar/Omega", "Sigma*bar/Sigma*"};
  const int order[5] = {0, 1, 4, 2, 3};
  std::cout << "\n strangeness  ratio              ";
  for (const auto& d : sets) std::cout << TString::Format("%-22s", d.short_.c_str());
  std::cout << "STAR p+p           STAR Au+Au (from figure)" << std::endl;
  for (int k : order)
  {
    std::cout << TString::Format("     %d       %-17s  ", k < 4 ? k : 1, names[k]);
    for (const auto& d : sets)
    {
      if (d.pts[k].ok)
        std::cout << TString::Format("%.3f +- %.3f         ", d.pts[k].value, d.pts[k].error);
      else
        std::cout << "      -               ";
    }
    if (k < 4)
      std::cout << TString::Format("%.2f +- %.2f        %.2f +- %.2f", kStarPP[k], kStarPPErr[k], kStarAuAu[k], kStarAuAuErr[k]);
    else
      std::cout << "     -                  -";
    std::cout << std::endl;
  }
  for (const auto& d : sets)
    for (int k : order)
      if (d.pts[k].ok) std::cout << "   [" << d.label << "] " << names[k] << ": " << d.pts[k].how << std::endl;

  // ---------------- graphs ----------------
  for (auto& d : sets) d.makeGraphs();
  std::vector<double> xP, yP, eP, xA, yA, eA;
  for (int s = 0; s < 4; ++s)
  {
    xP.push_back(kSlot[s] + kDxStarPP);
    yP.push_back(kStarPP[s]);
    eP.push_back(kStarPPErr[s]);
    xA.push_back(kSlot[s] + kDxStarAuAu);
    yA.push_back(kStarAuAu[s]);
    eA.push_back(kStarAuAuErr[s]);
  }
  TGraphErrors* gPP = graph(xP, yP, eP, 29, kRed + 1, 2.0);
  TGraphErrors* gAuAu = graph(xA, yA, eA, 26, kBlack, 1.5);
  gPP->SetName("g_star_pp");
  gAuAu->SetName("g_star_auau_from_figure");

  // ---------------- canvas ----------------
  TCanvas* c = new TCanvas("c_ratio_vs_strangeness", "anti-baryon / baryon vs strangeness", 800, 750);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.04);
  c->SetBottomMargin(0.16);
  c->SetTopMargin(0.05);
  c->SetTicks(1, 1);
  const double xLo = -0.5, xHi = kNSlots - 0.5, yLo = 0., yHi = 1.5;
  TH1F* frame = c->DrawFrame(xLo, yLo, xHi, yHi);
  frame->GetXaxis()->SetTitle("Strangeness Content");
  frame->GetYaxis()->SetTitle("Anti-Baryon/Baryon Ratio");
  frame->GetXaxis()->SetLabelSize(0.);   // no numbers on x: the slots are labelled below
  frame->GetXaxis()->SetTickLength(0.);  // and no ticks
  frame->GetXaxis()->SetTitleSize(0.045);
  frame->GetYaxis()->SetTitleSize(0.045);
  frame->GetYaxis()->SetLabelSize(0.040);
  frame->GetYaxis()->SetTitleOffset(1.35);
  frame->GetXaxis()->SetTitleOffset(1.55);

  // slot separators
  for (int i = 1; i < kNSlots; ++i)
  {
    TLine* sep = new TLine(i - 0.5, yLo, i - 0.5, yHi);
    sep->SetLineStyle(3);
    sep->SetLineColor(kGray + 1);
    sep->Draw();
  }
  TLine* one = new TLine(xLo, 1., xHi, 1.);
  one->SetLineStyle(2);
  one->Draw();

  // slot labels below the axis (in place of the numbers) and the strangeness of each slot
  const char* slotLabel[kNSlots] = {"#bar{p}/p", "#bar{#Lambda}/#Lambda", "#bar{#Sigma}^{*}/#Sigma^{*}", "#bar{#Xi}/#Xi", "#bar{#Omega}/#Omega"};
  const int slotS[kNSlots] = {0, 1, 1, 2, 3};
  TLatex tl;
  tl.SetTextFont(42);
  tl.SetTextSize(0.042);
  tl.SetTextAlign(23);
  TLatex tsS;
  tsS.SetTextFont(42);
  tsS.SetTextSize(0.030);
  tsS.SetTextAlign(21);
  tsS.SetTextColor(kGray + 2);
  bool anySigma = false;
  for (auto& d : sets) anySigma = anySigma || d.pts[4].ok;
  for (int i = 0; i < kNSlots; ++i)
  {
    if (i == kSlot[4] && !anySigma) continue;
    tl.DrawLatex(i, yLo - 0.025 * (yHi - yLo), slotLabel[i]);
    tsS.DrawLatex(i, yLo + 0.03 * (yHi - yLo), TString::Format("S = %d", slotS[i]));
  }

  gAuAu->Draw("P SAME");
  gPP->Draw("P SAME");
  for (auto& d : sets)
    if (d.g->GetN() > 0) d.g->Draw("P SAME");

  TLegend* leg = new TLegend(0.17, 0.68, 0.70, 0.93);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.033);
  for (auto& d : sets)
  {
    if (d.g->GetN() > 0) leg->AddEntry(d.g, d.label.c_str(), "pe");
  }
  leg->AddEntry(gPP, "STAR p+p 200 GeV", "pe");
  leg->AddEntry(gAuAu, "STAR Au+Au 200 GeV", "pe");
  leg->Draw();
  TLatex note;
  note.SetNDC();
  note.SetTextFont(42);
  note.SetTextSize(0.025);
  note.SetTextColor(kGray + 2);
  note.DrawLatex(0.02, 0.015, "STAR: PRC 75, 064901 (2007), Fig. 10a; Au+Au points read off the figure.  #Sigma^{*} = #Sigma(1385)^{-}");

  c->SaveAs((outBase + ".pdf").c_str());
  c->SaveAs((outBase + ".png").c_str());
  TFile fo((outBase + ".root").c_str(), "RECREATE");
  for (auto& d : sets)
  {
    d.g->Write();
  }
  gPP->Write();
  gAuAu->Write();
  c->Write();
  fo.Close();
  std::cout << "-> " << outBase << ".pdf/.png/.root" << std::endl;
}