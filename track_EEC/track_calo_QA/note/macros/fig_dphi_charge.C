// fig_dphi_charge.C: azimuthal distance between low-pT tracks and the calo-jet axis, by track charge, data vs sim.
// v13 (jets selected on raw pT >= 10 GeV in data and sim), h12_dPhi: x dphi (|deta| < R), y track pT,
// z (cat * 2 + charge) * 2 + (raw pT >= 15). Inclusive jets (cat = si + 2 * role, role 0), raw 10-15 GeV.
// Normalised per jet (jets counted in h12_chFrac, raw bins 10-12 + 12-15) and per rad.
// The shaded band marks where a positive track from the vertex reaches the OHCal (dphi = +0.47 GeV / pT).
// root -l -b -q 'fig_dphi_charge.C+'
#include "noteStyle.h"
#include "figTile_common.h"
#include <TBox.h>

using namespace tile;

void fig_dphi_charge(double ptLo = 1.0, double ptHi = 1.5, const char *name = "fig_dphi_charge")
{
  note::setStyle();
  auto S = open(13);
  TH1D *hq[2][2];  // [sim][q]
  double bm[2][2];  // bent/mirror window ratio
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(S, sim, "h12_dPhi");
    auto *cf = (TH3 *) get(S, sim, "h12_chFrac");
    const double nj = I3(cf, cls(0), 0, -1, 1, 2);
    const int y1 = h->GetYaxis()->FindFixBin(ptLo + 1e-3), y2 = h->GetYaxis()->FindFixBin(ptHi - 1e-3);
    for (int q = 0; q < 2; q++)
    {
      std::vector<int> zs;
      for (int c : cls(0)) zs.push_back((c * 2 + q) * 2 + 0);
      auto *p = P(h, zs, 'x', y1, y2);
      // window +-[0.47/ptHi - 0.03, 0.47/ptLo + 0.03] on the bending side vs the mirrored side
      const double lo = 0.47 / ptHi - 0.03, hi = 0.47 / ptLo + 0.03;
      const double pos = p->Integral(p->FindFixBin(lo + 1e-4), p->FindFixBin(hi - 1e-4));
      const double neg = p->Integral(p->FindFixBin(-hi + 1e-4), p->FindFixBin(-lo - 1e-4));
      bm[sim][q] = q ? pos / neg : neg / pos;
      p->Rebin(2);
      p->Scale(1.0 / nj / p->GetBinWidth(1));
      hq[sim][q] = p;
      printf("[dphi] %s q%s jets %.4g, tracks/jet %.4f, bent/mirror window %.2f\n", sim ? "sim" : "data", q ? "+" : "-", nj, p->Integral("width"), bm[sim][q]);
    }
  }
  // roles: data + black circle, data - purple triangle-down, sim + blue square, sim - sky-blue star
  note::style(hq[0][1], note::kData);
  note::style(hq[0][0], note::kAlt1);
  note::style(hq[1][1], note::kSim);
  note::style(hq[1][0], note::kAlt2);

  auto *c = note::canvas("c_dphi");
  c->cd();
  gPad->SetRightMargin(0.05);
  auto *fr = (TH1D *) hq[0][1]->Clone("frame");
  fr->Reset();
  fr->GetXaxis()->SetRangeUser(-1.0, 1.0);
  double mx = 0;
  for (auto &a : hq)
    for (auto *p : a)
      for (int i = p->FindFixBin(-1.0); i <= p->FindFixBin(1.0); i++) mx = std::max(mx, p->GetBinContent(i) + p->GetBinError(i));
  fr->SetMinimum(0);
  fr->SetMaximum(mx * 2.3);
  fr->GetXaxis()->SetTitle("#Delta#phi = #phi^{trk} #minus #phi^{jet} [rad]");
  fr->GetYaxis()->SetTitle("Tracks / jet / rad");
  fr->Draw("axis");
  // expected OHCal impact window of positive tracks (and its mirror for negative tracks)
  auto *bx = new TBox(0.47 / ptHi, 0, 0.47 / ptLo, mx * 1.05);
  bx->SetFillColorAlpha(note::colour(note::kSimMB), 0.25);
  bx->SetLineWidth(0);
  bx->Draw();
  auto *bm2 = new TBox(-0.47 / ptLo, 0, -0.47 / ptHi, mx * 1.05);
  bm2->SetFillColorAlpha(kGray, 0.35);
  bm2->SetLineWidth(0);
  bm2->Draw();
  for (int sim = 1; sim >= 0; sim--)
    for (int q = 0; q < 2; q++) hq[sim][q]->Draw("pe same");
  fr->Draw("axis same");

  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", nullptr, nullptr, 0.040);
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  t.SetTextSize(0.036);
  t.DrawLatex(0.19, 0.770, "anti-#it{k}_{T} #it{R} = 0.4 calo jets");
  t.DrawLatex(0.19, 0.715, "10 < #it{p}_{T,raw}^{jet} < 15 GeV");
  t.DrawLatex(0.19, 0.655, Form("%.4g < #it{p}_{T}^{trk} < %.4g GeV, |#Delta#eta| < 0.4", ptLo, ptHi));
  auto *l = note::legend(0.70, 0.70, 0.93, 0.90);
  l->SetTextSize(0.036);
  l->AddEntry(hq[0][1], "Data +", "p");
  l->AddEntry(hq[0][0], "Data #minus", "p");
  l->AddEntry(hq[1][1], "Sim +", "p");
  l->AddEntry(hq[1][0], "Sim #minus", "p");
  l->Draw();
  t.SetTextSize(0.030);
  t.SetTextAlign(31);
  t.DrawLatex(0.93, 0.66, "Sim: PYTHIA8 + GEANT4");
  auto *l2 = note::legend(0.19, 0.51, 0.62, 0.60);
  l2->SetTextSize(0.033);
  l2->AddEntry(bx, "+ track at OHCal: 0.47 GeV / #it{p}_{T}", "f");
  l2->AddEntry(bm2, "mirror window", "f");
  l2->Draw();
  note::save(c, name);
}
