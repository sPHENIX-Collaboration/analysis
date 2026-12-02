// fig_tile.C: the OHCal-tile population (v14).
// (a) N+/N- of the track matched to the OHCal lead tower vs track momentum, data vs sim.
//     h14_leadE: jets raw < 22 GeV with an OHCal lead tower and an all-cut 0.5-3 GeV track projected (mid-depth, bent)
//     within one tower of it; x lead tower E, y matched track p (0.5-0.75-1-1.5-2-3-5), z charge * 2 + si. Both Si classes.
// (b) fraction of jets with a + (and -) track at the OHCal lead tower vs raw jet pT, jets with a crossing-0 Si seed.
//     h12_spFrac: x raw jet pT (10-12-15-20-30-60), y 0 lead not OHCal, 1 no track, 2 - track, 3 + track; z class.
//     Fraction = N(y) / N(all y), as plotV13/14 secSingle.
// root -l -b -q 'fig_tile.C+'
#include "noteStyle.h"
#include "figTile_common.h"

using namespace tile;

void fig_tile(int siSel = -1)
{
  note::setStyle();
  auto S = open(14);
  // ---- (a)
  TGraphErrors *gR[2];
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(S, sim, "h14_leadE");
    std::vector<int> zm, zp;
    for (int si = 0; si < 2; si++)
      if (siSel < 0 || siSel == si)
      {
        zm.push_back(si);
        zp.push_back(2 + si);
      }
    gR[sim] = new TGraphErrors();
    for (int y = 2; y <= 5; y++)  // p 0.75-1, 1-1.5, 1.5-2, 2-3
    {
      const double np = I3(h, zp, 0, -1, y, y), nm = I3(h, zm, 0, -1, y, y);
      const double ep = E3(h, zp, 0, -1, y, y), em = E3(h, zm, 0, -1, y, y);
      const double r = np / nm, er = r * std::hypot(ep / np, em / nm);
      const double x = 0.5 * (h->GetYaxis()->GetBinLowEdge(y) + h->GetYaxis()->GetBinUpEdge(y)) + (sim ? 0.03 : -0.03);
      const int n = gR[sim]->GetN();
      gR[sim]->SetPoint(n, x, r);
      gR[sim]->SetPointError(n, 0, er);
      printf("[leadE] %s p %.2f-%.2f  N+ %.4g  N- %.4g  N+/N- %.2f +- %.2f\n", sim ? "sim" : "data", h->GetYaxis()->GetBinLowEdge(y), h->GetYaxis()->GetBinUpEdge(y), np, nm, r, er);
    }
  }
  note::style(gR[0], note::kData);
  note::style(gR[1], note::kSim);

  // ---- (b)
  TGraphErrors *gF[2][2];  // [sim][q]
  const double off[2][2] = {{-0.45, -0.15}, {0.15, 0.45}};
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(S, sim, "h12_spFrac");
    for (int q = 0; q < 2; q++) gF[sim][q] = new TGraphErrors();
    for (int x = 1; x <= 4; x++)  // raw 10-12, 12-15, 15-20, 20-30
    {
      const double all = I3(h, cls(1), x, x, 0, -1), eall = E3(h, cls(1), x, x, 0, -1);
      const double neff = all * all / (eall * eall);
      const double xc = h->GetXaxis()->GetBinCenter(x);
      for (int q = 0; q < 2; q++)
      {
        const double f = I3(h, cls(1), x, x, 3 + q, 3 + q) / all;  // y bin 3 = '-' (value 2), 4 = '+' (value 3)
        const int n = gF[sim][q]->GetN();
        gF[sim][q]->SetPoint(n, xc + off[sim][q], f);
        gF[sim][q]->SetPointError(n, 0, std::sqrt(f * (1 - f) / neff));
        printf("[spFrac] %s Si jets raw %.0f-%.0f  %s at OHCal lead %.4f +- %.4f\n", sim ? "sim" : "data", h->GetXaxis()->GetBinLowEdge(x), h->GetXaxis()->GetBinUpEdge(x), q ? "+" : "-", f,
               std::sqrt(f * (1 - f) / neff));
      }
      printf("[spFrac] %s Si jets raw %.0f-%.0f  OHCal lead %.3f\n", sim ? "sim" : "data", h->GetXaxis()->GetBinLowEdge(x), h->GetXaxis()->GetBinUpEdge(x),
             1 - I3(h, cls(1), x, x, 1, 1) / all);
    }
  }
  note::style(gF[0][1], note::kData);
  note::style(gF[0][0], note::kAlt1);
  note::style(gF[1][1], note::kSim);
  note::style(gF[1][0], note::kAlt2);

  for (int panel = 0; panel < 2; panel++)
  {
    auto *c = note::canvas(panel ? "c_tile_b" : "c_tile_a");
    c->cd();
    gPad->SetRightMargin(0.05);
    if (panel == 0)
    {
      auto *fr = new TH1D("fr_a", "", 10, 0.6, 3.1);
      fr->SetMinimum(0);
      fr->SetMaximum(11);
      fr->GetXaxis()->SetTitle("Track #it{p} [GeV]");
      fr->GetYaxis()->SetTitle("#it{N}_{+} / #it{N}_{#minus} at OHCal lead tower");
      fr->Draw("axis");
      // bin edges of the momentum axis
      TLine bl;
      bl.SetLineColor(kGray);
      bl.SetLineStyle(3);
      for (double e : {1.0, 1.5, 2.0}) bl.DrawLine(e, 0, e, 6.5);
      note::hline(0.6, 3.1, 1.0);
      gR[1]->Draw("p same");
      gR[0]->Draw("p same");
      note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", nullptr, nullptr, 0.040);
      TLatex t;
      t.SetNDC();
      t.SetTextFont(42);
      t.SetTextSize(0.036);
      t.DrawLatex(0.19, 0.775, "Calo jets, #it{p}_{T,raw}^{jet} < 22 GeV, OHCal lead tower");
      t.DrawLatex(0.19, 0.725, "Track projected onto the lead tower");
      auto *l = note::legend(0.62, 0.56, 0.93, 0.68);
      l->SetTextSize(0.040);
      l->AddEntry(gR[0], "Data", "p");
      l->AddEntry(gR[1], "Sim (PYTHIA8)", "p");
      l->Draw();
      note::save(c, "fig_tile_a");
    }
    else
    {
      auto *fr = new TH1D("fr_b", "", 10, 10, 30);
      fr->SetMinimum(0);
      fr->SetMaximum(0.25);
      fr->GetXaxis()->SetTitle("#it{p}_{T,raw}^{jet} [GeV]");
      fr->GetYaxis()->SetTitle("Fraction of jets");
      fr->GetYaxis()->SetTitleOffset(1.45);
      fr->Draw("axis");
      TLine bl;
      bl.SetLineColor(kGray);
      bl.SetLineStyle(3);
      for (double e : {12.0, 15.0, 20.0}) bl.DrawLine(e, 0, e, 0.15);
      for (int sim = 1; sim >= 0; sim--)
        for (int q = 0; q < 2; q++) gF[sim][q]->Draw("p same");
      note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Calo jets with a crossing-0 Si seed", "Track 0.5 < #it{p}_{T} < 3 GeV at OHCal lead", 0.038);
      auto *l = note::legend(0.66, 0.42, 0.93, 0.66);
      l->SetTextSize(0.038);
      l->AddEntry(gF[0][1], "Data +", "p");
      l->AddEntry(gF[0][0], "Data #minus", "p");
      l->AddEntry(gF[1][1], "Sim +", "p");
      l->AddEntry(gF[1][0], "Sim #minus", "p");
      l->Draw();
      note::save(c, "fig_tile_b");
    }
  }
}
