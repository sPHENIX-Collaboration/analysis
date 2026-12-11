// fig_spi_rate.C: single-pion G4 study (singlePion v1, MDC2 run-17 single pi+/pi-, vertex at 0, truth pion).
// Upper: fraction of pions with lead OHCal tower E_OHlead > 2 GeV vs pion momentum p, pi+ and pi-.
// Lower: pi+/pi- ratio. Selection |eta_pi| < 0.9 (as ana_singlePion.C / README); denominator = all pions in the p bin.
// Errors: binomial sqrt(f(1-f)/N).
// root -l -b -q 'fig_spi_rate.C+'
#include "noteStyle.h"
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TTree.h>
#include <cmath>

void fig_spi_rate()
{
  note::setStyle();
  const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v1";
  const char *fn[2] = {"pip", "pim"};
  TTree *T[2];
  for (int k = 0; k < 2; k++) T[k] = (TTree *) TFile::Open(Form("%s/%s.root", dir, fn[k]))->Get("pi");
  const char *base = "abs(eta)<0.9";
  const char *num = "eOHlead>2";
  const double pb[] = {0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0};
  const int npb = sizeof(pb) / sizeof(double) - 1;

  TGraphErrors *g[2], *gr = new TGraphErrors();
  const double dx[2] = {-0.025, 0.025};
  double f[2][16], ef[2][16];
  for (int k = 0; k < 2; k++)
  {
    g[k] = new TGraphErrors();
    for (int i = 0; i < npb; i++)
    {
      const char *pc = Form("%s&&p>=%g&&p<%g", base, pb[i], pb[i + 1]);
      const double n = T[k]->GetEntries(pc), m = T[k]->GetEntries(Form("%s&&%s", pc, num));
      f[k][i] = m / n;
      ef[k][i] = std::sqrt(std::max(f[k][i] * (1 - f[k][i]), 1. / n) / n);
      g[k]->SetPoint(i, 0.5 * (pb[i] + pb[i + 1]) + dx[k], f[k][i]);
      g[k]->SetPointError(i, 0, ef[k][i]);
    }
  }
  for (int i = 0; i < npb; i++)
  {
    const double r = f[0][i] / f[1][i], er = r * std::hypot(ef[0][i] / f[0][i], ef[1][i] / f[1][i]);
    gr->SetPoint(i, 0.5 * (pb[i] + pb[i + 1]), r);
    gr->SetPointError(i, 0, er);
    printf("[rate] p %.2f-%.2f  pi+ %.3f%% +- %.3f  pi- %.3f%% +- %.3f  ratio %.2f +- %.2f\n", pb[i], pb[i + 1], 100 * f[0][i], 100 * ef[0][i], 100 * f[1][i], 100 * ef[1][i], r, er);
  }
  // README binning cross-check
  for (auto pr : {std::make_pair(0.5, 1.0), std::make_pair(1.0, 1.5), std::make_pair(1.5, 2.0), std::make_pair(2.0, 3.0), std::make_pair(3.0, 4.0)})
  {
    double ff[2];
    for (int k = 0; k < 2; k++)
    {
      const char *pc = Form("%s&&p>=%g&&p<%g", base, pr.first, pr.second);
      ff[k] = T[k]->GetEntries(Form("%s&&%s", pc, num)) / (double) T[k]->GetEntries(pc);
    }
    printf("[README bins] p %.1f-%.1f  pi+ %.2f%%  pi- %.2f%%  ratio %.2f\n", pr.first, pr.second, 100 * ff[0], 100 * ff[1], ff[0] / ff[1]);
  }

  note::style(g[0], note::kSim);
  note::style(g[1], note::kSimMB);
  note::style(gr, note::kData);

  auto *c = note::canvas("c_spi_rate");
  TPad *up, *lo;
  note::ratioPads(c, up, lo);
  up->cd();
  up->SetLogy();
  up->SetRightMargin(0.05);
  auto *fr = new TH1D("fr_u", "", 10, 0.4, 4.1);
  fr->SetMinimum(5e-4);
  fr->SetMaximum(0.6);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetYaxis()->SetTitle("Fraction with #it{E}_{OH}^{lead} > 2 GeV");
  fr->GetYaxis()->SetTitleSize(0.05 / 0.68 * 0.75);
  fr->GetYaxis()->SetLabelSize(0.05 / 0.68 * 0.75);
  fr->GetYaxis()->SetTitleOffset(1.25);
  fr->Draw("axis");
  g[0]->Draw("p same");
  g[1]->Draw("p same");
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  const double sz = 0.052;
  t.SetTextSize(sz);
  t.DrawLatex(0.19, 0.86, "#bf{#it{sPHENIX}} Simulation Internal");
  t.DrawLatex(0.19, 0.86 - 1.2 * sz, "Single #kern[-0.6]{#pi^{#pm}}, GEANT4, |#it{#eta}| < 0.9");
  auto *l = note::legend(0.70, 0.08, 0.93, 0.28);
  l->SetTextSize(sz);
  l->AddEntry(g[0], "#pi^{+}", "p");
  l->AddEntry(g[1], "#pi^{#minus}", "p");
  l->Draw();

  lo->cd();
  lo->SetRightMargin(0.05);
  auto *fl = new TH1D("fr_l", "", 10, 0.4, 4.1);
  fl->SetMinimum(0);
  fl->SetMaximum(5.4);
  fl->GetXaxis()->SetTitle("Pion #kern[-0.4]{#it{p}} [GeV]");
  fl->GetYaxis()->SetTitle("#pi^{+} / #pi^{#minus}");
  note::ratioAxis(fl);
  fl->GetYaxis()->SetTitleOffset(0.6);
  fl->Draw("axis");
  note::hline(0.4, 4.1, 1.0);
  gr->Draw("p same");
  note::save(c, "fig_spi_rate");
}
