// fig_timing_calib.C: Run 2025 p+p TimingCut calibration (lead-jet time vs lead-jet OHCal energy fraction) with the
// final Run 2025 pol4 fit (jetTimingCalib/macros/fit_final, the payload used from v12) and the Run 2024 pol2 payload.
// Input: jetTimingCalib/macros/fit_final/jetTimingFit_hists.root (fitJetTiming.C, dijet selection, Jet10 bit 22,
// 15 < pT_lead < 60 GeV, |eta| < 0.7, profile-mean method, fit range 0-1).
//   root -l -b -q 'fig_timing_calib.C+'
#include "noteStyle.h"

#include <TF1.h>
#include <TFile.h>
#include <TH2D.h>
#include <TPaletteAxis.h>
#include <TProfile.h>

#include <iostream>

void fig_timing_calib(const char *in = "/sphenix/user/bkimelman/analysis/jetTimingCalib/macros/fit_final/jetTimingFit_hists.root")
{
  note::setStyle();
  TFile *f = TFile::Open(in);
  auto *h2 = (TH2D *) f->Get("h_t_ohfrac");
  auto *prof = (TProfile *) f->Get("prof_t_ohfrac");
  auto *f25 = (TF1 *) f->Get("JET_TIMING_CALO_FRACTION_CALIB_fullrange");
  if (!h2 || !prof || !f25)
  {
    std::cout << "missing input" << std::endl;
    return;
  }
  // Run 2024 p+p payload (CDB OHCAL_JET_TIME_FRACTION, runs 47289-53864), as in fitJetTiming.C
  TF1 *f24 = new TF1("f_run24", "pol2", 0.0, 1.0);
  f24->SetParameters(-1.05886, -2.01489, -0.783555);

  // show the map only for -12 < t < 8 ns, leaving headroom above it for the labels and legend
  h2 = (TH2D *) h2->Clone("h_t_ohfrac_show");
  for (int ix = 0; ix <= h2->GetNbinsX() + 1; ++ix)
    for (int iy = 0; iy <= h2->GetNbinsY() + 1; ++iy)
    {
      const double y = h2->GetYaxis()->GetBinCenter(iy);
      if (y > 8 || y < -12) h2->SetBinContent(ix, iy, 0);
    }
  auto *c = new TCanvas("c_timing_calib", "", 800, 680);
  c->SetRightMargin(0.19);
  c->SetLeftMargin(0.14);
  c->SetLogz();
  h2->GetXaxis()->SetTitle("Leading-jet OHCal energy fraction");
  h2->GetYaxis()->SetTitle("#it{t}_{lead} [ns]");
  h2->GetZaxis()->SetTitle("Dijet events");
  h2->GetZaxis()->SetTitleOffset(1.0);
  h2->GetZaxis()->SetLabelSize(0.04);
  h2->SetMinimum(1);
  h2->GetXaxis()->SetRangeUser(-0.05, 1.05);
  h2->GetYaxis()->SetRangeUser(-12, 27);
  h2->GetXaxis()->SetNdivisions(505);
  TH1F *fr = c->DrawFrame(-0.05, -12, 1.05, 27);
  fr->GetXaxis()->SetTitle(h2->GetXaxis()->GetTitle());
  fr->GetYaxis()->SetTitle(h2->GetYaxis()->GetTitle());
  fr->GetXaxis()->SetNdivisions(505);
  h2->Draw("colz same");
  c->Update();
  if (auto *pal = (TPaletteAxis *) h2->GetListOfFunctions()->FindObject("palette"))
  {
    pal->SetX1NDC(0.825);
    pal->SetX2NDC(0.86);
    pal->SetY1NDC(0.16);
    pal->SetY2NDC(0.95);
  }

  prof->GetXaxis()->SetRangeUser(-0.05, 1.05);
  note::style(prof, note::kData);
  prof->SetMarkerSize(1.0);
  prof->Draw("same p");

  TF1 *g25 = new TF1("f_run25", f25->GetExpFormula(), 0.0, 1.0);
  for (int i = 0; i < f25->GetNpar(); ++i) g25->SetParameter(i, f25->GetParameter(i));
  g25->SetLineColor(note::colour(note::kDataCA));
  g25->SetLineWidth(4);
  g25->SetLineStyle(1);
  g25->Draw("same");
  f24->SetLineColor(note::colour(note::kAlt1));
  f24->SetLineWidth(4);
  f24->SetLineStyle(2);
  f24->Draw("same");

  note::label(0.18, 0.885, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, Run 2025",
              "Jet10 dijets, 15 < #it{p}_{T}^{lead} < 60 GeV", "|#eta^{lead}| < 0.7", 0.04);
  auto *leg = note::legend(0.18, 0.585, 0.62, 0.725);
  leg->SetTextSize(0.037);
  leg->AddEntry(prof, "Profile mean", "p");
  leg->AddEntry(g25, "Run 2025 fit (pol4)", "l");
  leg->AddEntry(f24, "Run 2024 calibration (pol2)", "l");
  leg->Draw();
  note::save(c, "fig_timing_calib");

  for (double x : {0.0, 0.2, 0.5, 0.8, 0.9})
    std::cout << "ohfrac " << x << ": run25 " << g25->Eval(x) << "  run24 " << f24->Eval(x) << "  diff " << g25->Eval(x) - f24->Eval(x) << std::endl;
  std::cout << "dijet entries " << h2->GetEntries() << std::endl;
}
