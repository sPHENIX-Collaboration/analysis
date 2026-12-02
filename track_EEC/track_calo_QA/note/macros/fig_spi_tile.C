// fig_spi_tile.C: single-pion G4 OHCal tile study (singlePion v2 tile, MDC2 run-17 single pi+/pi-, G4HIT_HCALOUT).
// Selection as ana_singlePionTile.C: |eta_pi| < 0.9, an OHCal lead tower exists (leadIeta >= 0), 1 <= p < 1.5 GeV.
// (a) primPsi: xy direction of the primary pion relative to radial at its first OHCal hit [deg] (+ = towards +phi),
//     pions that reach the OHCal (primPsi defined); pi+ and pi-, each normalised to unit area (incl. under/overflow).
//     Dashed line: tile direction, -11.7 deg (where long single-tile paths occur, README v2).
// (b) pi+ only: domLen = path of the dominant track (most light) in the brightest tile of the lead OHCal tower [cm],
//     "big" towers E_OHlead > 2 GeV vs "normal" towers 0.3 < E_OHlead < 1 GeV (ana_singlePionTile.C definitions),
//     domLen > 0; each normalised to unit area.
// root -l -b -q 'fig_spi_tile.C+'
#include "noteStyle.h"
#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TTree.h>

namespace spitile
{
double median(TTree *t, const char *v, const char *c)
{
  t->Draw(v, c, "goff");
  const Long64_t n = t->GetSelectedRows();
  return n > 0 ? TMath::Median(n, t->GetV1()) : NAN;
}
TH1D *hist(TTree *t, const char *v, const char *c, const char *name, int nb, double lo, double hi)
{
  auto *h = new TH1D(name, "", nb, lo, hi);
  h->Sumw2();
  t->Draw(Form("%s>>%s", v, name), c, "goff");
  // note: TH1::AddDirectory(false) -> Draw(">>name") needs the histogram in gDirectory
  return h;
}
}  // namespace spitile

void fig_spi_tile()
{
  note::setStyle();
  TH1::AddDirectory(true);
  const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v2_tile";
  const char *fn[2] = {"pip", "pim"};
  TTree *T[2];
  for (int k = 0; k < 2; k++) T[k] = (TTree *) TFile::Open(Form("%s/%s.root", dir, fn[k]))->Get("tile");
  gROOT->cd();
  const char *sel = "abs(eta)<0.9&&leadIeta>=0&&p>=1&&p<1.5";
  const double psiTile = -11.7;

  // (a)
  TH1D *hP[2];
  for (int k = 0; k < 2; k++)
  {
    const char *c = Form("%s&&primPsi==primPsi", sel);
    hP[k] = spitile::hist(T[k], "primPsi", c, Form("hPsi%d", k), 40, -40, 40);
    const double n = hP[k]->Integral(0, hP[k]->GetNbinsX() + 1);
    printf("[psi] %s p 1-1.5: N(reach OHCal) %.0f of %lld with lead tower; median primPsi %+.2f deg; in range %.3f\n", k ? "pi-" : "pi+", n, T[k]->GetEntries(sel),
           spitile::median(T[k], "primPsi", c), hP[k]->Integral() / n);
    hP[k]->Scale(1. / n);
  }
  note::style(hP[0], note::kSim);
  note::style(hP[1], note::kSimMB);

  // (b)
  const char *ssel[2] = {"eOHlead>2", "eOHlead>0.3&&eOHlead<1"};
  TH1D *hL[2];
  for (int s = 0; s < 2; s++)
  {
    const char *c = Form("%s&&%s&&domLen>0", sel, ssel[s]);
    hL[s] = spitile::hist(T[0], "domLen", c, Form("hLen%d", s), 30, 0, 120);
    const double n = hL[s]->Integral(0, hL[s]->GetNbinsX() + 1);
    printf("[len] pi+ p 1-1.5 %s: N %.0f, median domLen %.2f cm, frac domLen>10cm %.3f, overflow %.4f\n", s ? "normal (0.3-1 GeV)" : "big (>2 GeV)", n,
           spitile::median(T[0], "domLen", c), T[0]->GetEntries(Form("%s&&domLen>10", c)) / n, hL[s]->GetBinContent(31) / n);
    hL[s]->Scale(1. / n);
  }
  note::style(hL[0], note::kAlt1);
  note::style(hL[1], note::kSimCA);

  auto *cv = note::canvas("c_spi_tile", 2, 1);
  // ---- left
  cv->cd(1);
  gPad->SetRightMargin(0.05);
  auto *fa = new TH1D("fa", "", 10, -40, 40);
  fa->SetMinimum(0);
  const double mxa = std::max(hP[0]->GetMaximum(), hP[1]->GetMaximum());
  printf("[psi] max bin content %.3f / %.3f\n", hP[0]->GetMaximum(), hP[1]->GetMaximum());
  fa->SetMaximum(1.55 * mxa);
  fa->GetXaxis()->SetTitle("Primary-#pi entry angle #kern[-0.6]{#psi} to radial [deg]");
  fa->GetYaxis()->SetTitle("Normalised to unit area");
  fa->GetYaxis()->SetTitleOffset(1.5);
  fa->Draw("axis");
  TLine ln;
  ln.SetLineStyle(2);
  ln.SetLineWidth(2);
  ln.SetLineColor(kGray + 2);
  ln.DrawLine(psiTile, 0, psiTile, 1.12 * mxa);
  for (int k = 0; k < 2; k++)
  {
    hP[k]->Draw("pe same");
  }
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  const double sz = 0.042;
  t.SetTextSize(sz);
  t.DrawLatex(0.19, 0.88, "#bf{#it{sPHENIX}} Simulation Internal");
  t.DrawLatex(0.19, 0.88 - 1.2 * sz, "Single #kern[-0.6]{#pi^{#pm}}, GEANT4, |#kern[-0.3]{#it{#eta}}| < 0.9");
  t.DrawLatex(0.19, 0.88 - 2.4 * sz, "1 < #kern[-0.4]{#it{p}} < 1.5 GeV, first OHCal hit");
  auto *la = note::legend(0.78, 0.78, 0.93, 0.90);
  la->SetTextSize(sz);
  la->AddEntry(hP[0], "#pi^{+}", "p");
  la->AddEntry(hP[1], "#pi^{#minus}", "p");
  la->Draw();
  TLatex tl;
  tl.SetTextFont(42);
  tl.SetTextSize(0.036);
  tl.SetTextColor(kGray + 2);
  tl.SetTextAlign(31);
  tl.DrawLatex(psiTile - 1.0, 1.05 * mxa, "tile direction");

  // ---- right
  cv->cd(2);
  gPad->SetRightMargin(0.05);
  gPad->SetLogy();
  auto *fb = new TH1D("fb", "", 10, 0, 120);
  fb->SetMinimum(2e-4);
  fb->SetMaximum(8);
  fb->GetXaxis()->SetTitle("Dominant-track path in brightest tile [cm]");
  fb->GetYaxis()->SetTitle("Normalised to unit area");
  fb->GetYaxis()->SetTitleOffset(1.5);
  fb->Draw("axis");
  for (int s = 1; s >= 0; s--)
  {
    hL[s]->Draw("pe same");
  }
  t.DrawLatex(0.19, 0.88, "#bf{#it{sPHENIX}} Simulation Internal");
  t.DrawLatex(0.19, 0.88 - 1.2 * sz, "Single #kern[-0.6]{#pi^{+}}, GEANT4, |#kern[-0.3]{#it{#eta}}| < 0.9");
  t.DrawLatex(0.19, 0.88 - 2.4 * sz, "1 < #kern[-0.4]{#it{p}} < 1.5 GeV, lead OHCal tower");
  auto *lb = note::legend(0.45, 0.60, 0.93, 0.74);
  lb->SetTextSize(sz);
  lb->AddEntry(hL[0], "#it{E}_{OH}^{lead} > 2 GeV", "p");
  lb->AddEntry(hL[1], "0.3 < #it{E}_{OH}^{lead} < 1 GeV", "p");
  lb->Draw();
  note::save(cv, "fig_spi_tile");
}
