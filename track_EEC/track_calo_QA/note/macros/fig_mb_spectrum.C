// fig_mb_spectrum.C: raw jet pT spectrum shape, data vs sim jet samples vs sim jets + MB (v15), with data/sim ratios.
// Inclusive selected jets (raw pT >= 10 GeV; h15_selFrac of the v15 "pass" files holds every jet passing the other
// cuts, kept AND dropped by the OHCal single-tower cut, i.e. the inclusive sample = pass + fail).
// Shapes normalised to unit integral over raw 15-30 GeV (as plotV15.C secV15Cut panel 2).
// root -l -b -q 'fig_mb_spectrum.C+'
#include "fig_mbnosi_common.h"

using namespace mbns;

void fig_mb_spectrum()
{
  note::setStyle();
  Set S = open(kV15 + "/pass/merged");
  const double edges[] = {10, 11, 12, 13, 14, 15, 17, 20, 25, 30, 40, 60};
  const int nb = sizeof(edges) / sizeof(double) - 1;
  TH1D *h[3];
  for (int w = 0; w < 3; w++)
  {
    auto *p = P(get(S, w, "h15_selFrac"), {0, 1}, 'x', 1, 9);
    h[w] = (TH1D *) p->Rebin(nb, Form("sp%d", w), edges);
    h[w]->SetDirectory(nullptr);
    const double n = h[w]->Integral(h[w]->FindBin(15.01), h[w]->FindBin(29.99));
    h[w]->Scale(1.0 / n, "width");  // per GeV, unit integral at 15-30
  }
  // MB share (weighted) and MB raw counts
  {
    auto *mbw = P(get(S, 3, "h15_selFrac"), {0, 1}, 'x', 1, 9);
    auto *mbc = P(get(S, 4, "h15_selFrac"), {0, 1}, 'x', 1, 9);
    auto *all = P(get(S, 2, "h15_selFrac"), {0, 1}, 'x', 1, 9);
    for (int b = 1; b <= 5; b++) printf("[mb] raw %.0f-%.0f: MB jets %.1f, MB share of sim jets+MB %.3f\n", mbc->GetBinLowEdge(b), mbc->GetBinLowEdge(b + 1), mbc->GetBinContent(b) / 4.19734e10, mbw->GetBinContent(b) / all->GetBinContent(b));
    printf("[mb] total MB jets raw>=10: %.0f\n", mbc->Integral() / 4.19734e10);
  }
  TH1D *r[2];
  for (int w = 1; w < 3; w++)
  {
    r[w - 1] = (TH1D *) h[0]->Clone(Form("r%d", w));
    r[w - 1]->Divide(h[w]);
    for (int b : {1, 2, 3, 5, 6, 7, 8}) printf("[ratio] data / %s raw %.1f: %.3f +- %.3f\n", w == 1 ? "sim jets" : "sim jets+MB", r[w - 1]->GetBinCenter(b), r[w - 1]->GetBinContent(b), r[w - 1]->GetBinError(b));
  }

  auto *c = note::canvas("c", 1, 1);
  c->SetCanvasSize(685, 760);
  TPad *up, *lo;
  const double split = 0.34;
  note::ratioPads(c, up, lo, split);
  up->cd();
  up->SetLogy();
  auto *fr = frame(";#it{p}_{T}^{raw} [GeV];(1/#it{N}_{15-30}) d#it{N}/d#it{p}_{T}^{raw} [GeV^{-1}]", 10, 40, 2e-4, 30);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetXaxis()->SetTitleSize(0);
  fr->GetYaxis()->SetTitleSize(0.055);
  fr->GetYaxis()->SetLabelSize(0.05);
  fr->GetYaxis()->SetTitleOffset(1.25);
  fr->Draw("axis");
  const int roles[3] = {note::kData, note::kSim, note::kSimMB};
  const double dx[3] = {0, -0.18, 0.18};
  TGraphErrors *g[3];
  for (int w = 0; w < 3; w++)
  {
    g[w] = note::style(graph(h[w], dx[w], false, 0, 10, 40), roles[w]);
    g[w]->Draw("p same");
  }
  note::label(0.40, 0.87, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}| < 0.7", "shapes normalised at raw 15-30 GeV", 0.046);
  auto *l = note::legend(0.42, 0.44, 0.92, 0.62);
  l->SetTextSize(0.048);
  l->AddEntry(g[0], "Data", "p");
  l->AddEntry(g[1], "PYTHIA8 jet samples", "p");
  l->AddEntry(g[2], "PYTHIA8 jet samples + MB", "p");
  l->Draw();
  TLatex nmb;
  nmb.SetNDC();
  nmb.SetTextFont(42);
  nmb.SetTextSize(0.044);
  nmb.DrawLatex(0.20, 0.12, "MB: only 20 selected jets, each with a large weight");

  lo->cd();
  auto *fl = frame(";#it{p}_{T}^{raw} [GeV];Data / Sim", 10, 40, 0.3, 2.3);
  note::ratioAxis(fl, split);
  fl->GetXaxis()->SetNdivisions(510);
  fl->Draw("axis");
  note::hline(10, 40, 1.0);
  for (int k = 0; k < 2; k++)
  {
    auto *gr = note::style(graph(r[k], k ? 0.18 : -0.18, false, 0, 10, 40), roles[k + 1]);
    gr->Draw("p same");
  }
  note::save(c, "fig_mb_spectrum");
}
