// fig_iso_centroid.C: isolated-track calorimeter centroid phi offset per calorimeter, data vs sim (v13).
// h13_isoCen: x = E-weighted 5x5 tower phi centroid - projected track phi [rad] (clamped to +-0.15),
// y track pT (1-1.5-2-3-5-8), z = calo (0 EMCal retowered, 1 IHCal, 2 OHCal) * 2 + charge.
// Charge average 0.5 (<dphi>_- + <dphi>_+) cancels the residual bending; shown for pT > 2 GeV (and printed per pT bin).
// The dashed line is the calo-jet - track phi offset difference data - sim for OHCal-dominated jets (v12: 0.054 - 0.013).
// root -l -b -q 'fig_iso_centroid.C+'
#include "noteStyle.h"
#include "figTile_common.h"
#include <TAxis.h>

using namespace tile;

// mean and its error of x for class z and pT bins [y1, y2]
static void meanOf(TH3 *h, int z, int y1, int y2, double &m, double &e)
{
  auto *p = P(h, {z}, 'x', y1, y2);
  m = p->GetMean();
  e = p->GetMeanError();
  delete p;
}

void fig_iso_centroid(int y1 = 3, int y2 = 5)
{
  note::setStyle();
  auto S = open(13);
  const char *cN[3] = {"EMCal", "IHCal", "OHCal"};
  double av[2][3], ae[2][3];
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(S, sim, "h13_isoCen");
    for (int c = 0; c < 3; c++)
    {
      double m[2], e[2];
      for (int q = 0; q < 2; q++) meanOf(h, c * 2 + q, y1, y2, m[q], e[q]);
      av[sim][c] = 0.5 * (m[0] + m[1]);
      ae[sim][c] = 0.5 * std::hypot(e[0], e[1]);
      printf("[isoCen] %s %s pT %.0f-%.0f: - %+.4f  + %+.4f  avg %+.4f +- %.4f  half-diff %+.4f\n", sim ? "sim" : "data", cN[c], h->GetYaxis()->GetBinLowEdge(y1), h->GetYaxis()->GetBinUpEdge(y2), m[0], m[1],
             av[sim][c], ae[sim][c], 0.5 * (m[1] - m[0]));
      for (int y = 1; y <= 5; y++)
      {
        double mm[2], ee[2];
        for (int q = 0; q < 2; q++) meanOf(h, c * 2 + q, y, y, mm[q], ee[q]);
        printf("    [isoCenPt] %s %s pT %.1f-%.1f avg %+.4f\n", sim ? "sim" : "data", cN[c], h->GetYaxis()->GetBinLowEdge(y), h->GetYaxis()->GetBinUpEdge(y), 0.5 * (mm[0] + mm[1]));
      }
    }
  }
  auto *gD = new TGraphErrors(3), *gS = new TGraphErrors(3), *gDiff = new TGraphErrors(3);
  for (int c = 0; c < 3; c++)
  {
    gD->SetPoint(c, c + 1 - 0.15, av[0][c]);
    gD->SetPointError(c, 0, ae[0][c]);
    gS->SetPoint(c, c + 1, av[1][c]);
    gS->SetPointError(c, 0, ae[1][c]);
    gDiff->SetPoint(c, c + 1 + 0.15, av[0][c] - av[1][c]);
    gDiff->SetPointError(c, 0, std::hypot(ae[0][c], ae[1][c]));
    printf("[isoCen] data - sim %s %+.4f +- %.4f\n", cN[c], av[0][c] - av[1][c], std::hypot(ae[0][c], ae[1][c]));
  }
  note::style(gD, note::kData);
  note::style(gS, note::kSim);
  note::style(gDiff, note::kAlt1);

  auto *c = note::canvas("c_isocen");
  c->cd();
  gPad->SetLeftMargin(0.19);
  auto *fr = new TH1D("fr_isocen", "", 3, 0.5, 3.5);
  for (int i = 0; i < 3; i++) fr->GetXaxis()->SetBinLabel(i + 1, cN[i]);
  fr->GetXaxis()->SetLabelSize(0.06);
  fr->GetXaxis()->SetLabelOffset(0.012);
  fr->SetMinimum(-0.02);
  fr->SetMaximum(0.10);
  fr->GetYaxis()->SetTitle("#LT#phi_{centroid} #minus #phi_{proj}#GT [rad]");
  fr->GetYaxis()->SetTitleOffset(1.6);
  fr->GetYaxis()->SetNdivisions(505);
  fr->Draw("axis");
  note::hline(0.5, 3.5, 0.0, 1);
  TLine ref;
  ref.SetLineColor(note::colour(note::kDataCA));
  ref.SetLineStyle(7);
  ref.SetLineWidth(3);
  ref.DrawLine(0.5, 0.041, 3.5, 0.041);
  gS->Draw("p same");
  gD->Draw("p same");
  gDiff->Draw("p same");

  note::label(0.23, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV",
              Form("Isolated tracks, %.0f < #it{p}_{T} < %.0f GeV", ((TH3 *) get(S, false, "h13_isoCen"))->GetYaxis()->GetBinLowEdge(y1),
                   ((TH3 *) get(S, false, "h13_isoCen"))->GetYaxis()->GetBinUpEdge(y2)),
              "5#times5 towers, charge averaged", 0.038);
  auto *l = note::legend(0.23, 0.37, 0.60, 0.52);
  l->SetTextSize(0.036);
  l->AddEntry(gD, "Data", "p");
  l->AddEntry(gS, "Sim (PYTHIA8)", "p");
  l->AddEntry(gDiff, "Data #minus Sim", "p");
  l->Draw();
  TLatex t;
  t.SetTextFont(42);
  t.SetTextSize(0.032);
  t.SetTextColor(note::colour(note::kDataCA));
  t.SetTextAlign(33);
  t.DrawLatex(3.42, 0.0385, "Jet axis #minus track offset,");
  t.DrawLatex(3.42, 0.0330, "data #minus sim, OHCal-dominated jets");
  note::save(c, "fig_iso_centroid");
}
