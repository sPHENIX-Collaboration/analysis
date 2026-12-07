// fig_timing.C: leading-jet time from the Run 2025 TimingCut module in data (v8_fracTime), events with a selected
// calo jet (after the calo-fraction cuts, BEFORE the timing cut is applied): h_tcut_t (x lead-jet time, y lead-jet time
// corrected for its OHCal fraction (corrMaxJett), z lead-jet OHCal fraction). TimingCut window: |corr. t_lead| < 6 ns
// plus dijet |Delta t| < 3 ns (dphi > 3pi/4); the event rejection is 1 - h_evtCutflow bin 5 / h_tcut_t entries
// (h_tcut_flags is filled AFTER the cut and cannot be used for it). TimingCut is not run in the simulation.
//   root -l -b -q 'fig_timing.C+'
#include "noteStyle.h"

#include <TBox.h>
#include <TFile.h>
#include <TH3.h>

#include <cstdio>
#include <memory>

void fig_timing()
{
  note::setStyle();
  std::unique_ptr<TFile> f(TFile::Open("/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v8_fracTime/merged/data_Jet10MBD_ana581.root"));
  auto *h3 = (TH3 *) f->Get("h_tcut_t");
  auto *cf = (TH1 *) f->Get("h_evtCutflow");
  auto *tc = h3->ProjectionY("ft_corr", 0, -1, 0, -1, "e");
  auto *tr = h3->ProjectionX("ft_raw", 0, -1, 0, -1, "e");
  tc->SetDirectory(nullptr);
  tr->SetDirectory(nullptr);
  const double nAll = h3->Integral(0, -1, 0, -1, 0, -1), nPass = cf->GetBinContent(5);
  const double nIn = tc->Integral(tc->FindFixBin(-6 + 1e-6), tc->FindFixBin(6 - 1e-6));
  printf("events with a selected jet: %.0f, after TimingCut %.0f -> rejected %.4f; |corr t_lead| >= 6 ns: %.4f; raw |t|>=6: %.4f\n", nAll, nPass, 1 - nPass / nAll,
         1 - nIn / tc->Integral(0, -1), 1 - tr->Integral(tr->FindFixBin(-6 + 1e-6), tr->FindFixBin(6 - 1e-6)) / tr->Integral(0, -1));
  printf("corr t: mean %.2f rms %.2f; raw t: mean %.2f rms %.2f\n", tc->GetMean(), tc->GetRMS(), tr->GetMean(), tr->GetRMS());
  tc->Scale(1. / nAll);
  tr->Scale(1. / nAll);

  auto *c = note::canvas("c_tim");
  c->cd();
  gPad->SetLogy();
  const double mx = std::max(tc->GetMaximum(), tr->GetMaximum());
  auto *fr = gPad->DrawFrame(-30, 2e-6, 30, 1e4 * mx);
  fr->GetXaxis()->SetTitle("Leading-jet time [ns]");
  fr->GetYaxis()->SetTitle("Fraction of events / 0.5 ns");
  auto *bx = new TBox(-6, 2e-6, 6, 3 * mx);
  bx->SetFillColorAlpha(kGray, 0.4);
  bx->SetLineWidth(0);
  bx->Draw();
  note::style(tr, note::kAlt3);
  note::style(tc, note::kData);
  tr->SetMarkerSize(0.9);
  tc->SetMarkerSize(0.9);
  tr->Draw("PE X0 SAME");
  tc->Draw("PE X0 SAME");
  gPad->RedrawAxis();
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, Data", "Events with a jet #it{p}_{T}^{jet} > 15 GeV", nullptr, 0.042);
  auto *leg = note::legend(0.19, 0.63, 0.55, 0.735);
  leg->SetTextSize(0.038);
  leg->AddEntry(tc, "#it{f}_{OHCal}-corrected", "pe");
  leg->AddEntry(tr, "Uncorrected", "pe");
  leg->Draw();
  auto *leg2 = note::legend(0.60, 0.68, 0.92, 0.735);
  leg2->SetTextSize(0.038);
  leg2->AddEntry(bx, "|#it{t}_{corr}| < 6 ns", "f");
  leg2->Draw();
  note::save(c, "fig_timing");
}
