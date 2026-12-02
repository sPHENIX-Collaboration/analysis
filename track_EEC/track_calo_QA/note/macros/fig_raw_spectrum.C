// fig_raw_spectrum.C: raw (uncalibrated) calo-jet pT spectrum shape, data vs sim, both normalised to unit integral
// in raw 15-30 GeV, with the data/sim ratio. v13 (jets selected on raw pT >= 10 GeV in data and sim; sim jet10-50
// stitched), h12_jetPt: x raw jet pT (1 GeV bins), y class (si + 2 role); inclusive jets, role "all".
// root -l -b -q 'fig_raw_spectrum.C+'
#include "noteStyle.h"
#include "figTile_common.h"
#include <TBox.h>

using namespace tile;

void fig_raw_spectrum()
{
  note::setStyle();
  auto S = open(13);
  TH1D *sp[2];
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH2 *) get(S, sim, "h12_jetPt");
    TH1D *p = nullptr;
    for (int c : cls(0))
    {
      auto *q = h->ProjectionX(Form("px_%d_%d", sim, c), c + 1, c + 1, "e");
      q->SetDirectory(nullptr);
      if (!p)
        p = q;
      else
        p->Add(q);
    }
    p->Scale(1.0 / p->Integral(p->FindFixBin(15.01), p->FindFixBin(29.99)));
    p->Scale(1.0, "width");
    sp[sim] = p;
  }
  auto *r = (TH1D *) sp[0]->Clone("ratio");
  r->Divide(sp[1]);
  for (int i = 1; i <= 20; i++) printf("[rawshape] raw %.1f data/sim %.3f +- %.3f\n", r->GetBinCenter(i), r->GetBinContent(i), r->GetBinError(i));
  note::style(sp[0], note::kData);
  note::style(sp[1], note::kSim);
  note::style(r, note::kData);

  const double xlo = 10, xhi = 36;
  auto *c = note::canvas("c_raw");
  TPad *up, *lo;
  note::ratioPads(c, up, lo);
  up->cd();
  up->SetLogy();
  auto *fr = (TH1D *) sp[0]->Clone("frame");
  fr->Reset();
  fr->GetXaxis()->SetRangeUser(xlo, xhi);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetXaxis()->SetTitleSize(0);
  fr->SetMinimum(2e-4);
  fr->SetMaximum(1e4);
  fr->GetYaxis()->SetTitle("(1/#it{N}_{15#minus30}) d#it{N}/d#it{p}_{T,raw}^{jet} [GeV^{#minus1}]");
  fr->GetYaxis()->SetTitleSize(0.05 / 0.68 * 0.75);
  fr->GetYaxis()->SetLabelSize(0.05 / 0.68 * 0.75);
  fr->GetYaxis()->SetTitleOffset(1.35);
  fr->Draw("axis");
  // normalisation window
  auto *bx = new TBox(15, 2e-4, 30, 20);
  bx->SetFillColorAlpha(kGray, 0.25);
  bx->SetLineWidth(0);
  bx->Draw();
  sp[1]->Draw("pe same");
  sp[0]->Draw("pe same");
  fr->Draw("axis same");
  note::label(0.19, 0.86, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{T} #it{R} = 0.4 calo jets", "|#eta^{jet}| < 0.7", 0.05);
  auto *l = note::legend(0.60, 0.64, 0.93, 0.88);
  l->SetTextSize(0.05);
  l->AddEntry(sp[0], "Data", "p");
  l->AddEntry(sp[1], "Sim (PYTHIA8)", "p");
  l->AddEntry(bx, "Norm. 15#minus30 GeV", "f");
  l->Draw();

  lo->cd();
  auto *rf = (TH1D *) r->Clone("rframe");
  rf->Reset();
  rf->GetXaxis()->SetRangeUser(xlo, xhi);
  rf->SetMinimum(0.6);
  rf->SetMaximum(1.95);
  rf->GetXaxis()->SetTitle("#it{p}_{T,raw}^{jet} [GeV]");
  rf->GetYaxis()->SetTitle("Data / Sim");
  note::ratioAxis(rf);
  rf->Draw("axis");
  note::hline(xlo, xhi, 1.0);
  r->Draw("pe same");
  note::save(c, "fig_raw_spectrum");
}
