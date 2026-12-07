// ana_singlePionTile.C: tile-level (OHCal G4 hit) test of the pi+ over-response, singlePion v2 tile.
// Question: are the big lead OHCal towers of ~1 GeV pi+ made by one charged track running along one scintillator tile?
// Usage: root -l -b -q 'ana_singlePionTile.C+("/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v2_tile","singlePion_v2_tile")'
// Inputs: <dir>/pip.root, <dir>/pim.root (hadd of Fun4All_singlePionTile.C outputs, tree "tile").
// Output: <tag>_plots.pdf and <tag>_png/ in the current directory, summary on stdout.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace spt
{
  TTree *T[2];  // 0 = pi+, 1 = pi-
  const int col[2] = {kRed + 1, kBlue + 1};
  const char *nm[2] = {"#pi^{+}", "#pi^{-}"};
  std::string pdf, pngDir;
  int page = 0;
  const char *base = "abs(eta)<0.9&&leadIeta>=0";
  const char *pLo = "p>=0.5&&p<2";  // where the asymmetry lives
  const char *big = "eOHlead>2";
  const char *nrm = "eOHlead>0.3&&eOHlead<1";
  double gLchan = 10;  // cm: "channelled" = one track with >= this path in the brightest lead-tower tile

  void save(TCanvas *c, const char *name)
  {
    c->Print(pdf.c_str());
    c->Print(Form("%s/p%02d_%s.png", pngDir.c_str(), page++, name));
  }
  void tex(double x, double y, const char *s, double sz = 0.04)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(sz);
    l.DrawLatex(x, y, s);
  }
  TH1D *h1(int k, const char *var, const char *cut, const char *name, int nb, double lo, double hi, int style = 1)
  {
    TH1D *h = new TH1D(Form("%s_%d", name, k), "", nb, lo, hi);
    h->Sumw2();
    T[k]->Draw(Form("%s>>%s", var, h->GetName()), Form("%s&&%s", base, cut), "goff");
    if (h->Integral(0, nb + 1) > 0) h->Scale(1. / h->Integral(0, nb + 1));
    h->SetLineColor(col[k]);
    h->SetMarkerColor(col[k]);
    h->SetLineWidth(2);
    h->SetLineStyle(style);
    return h;
  }
  double frac(int k, const char *den, const char *num)
  {
    const double n = T[k]->GetEntries(Form("%s&&%s", base, den));
    return n > 0 ? T[k]->GetEntries(Form("%s&&%s&&%s", base, den, num)) / n : 0;
  }
  // four curves: pi+/pi- x big/normal
  void four(const char *var, const char *name, int nb, double lo, double hi, const char *title, bool logy, double extraCutLine = NAN)
  {
    TH1D *h[4];
    const char *sel[2] = {big, nrm};
    for (int s = 0; s < 2; s++)
      for (int k = 0; k < 2; k++)
        h[2 * s + k] = h1(k, var, Form("%s&&%s", pLo, sel[s]), Form("%s_s%d", name, s), nb, lo, hi, s ? 2 : 1);
    double mx = 0;
    for (auto *x : h) mx = std::max(mx, x->GetMaximum());
    h[0]->SetTitle(title);
    h[0]->SetMaximum(logy ? mx * 5 : mx * 1.3);
    if (logy) h[0]->SetMinimum(1e-4);
    h[0]->Draw("hist");
    for (int i = 1; i < 4; i++) h[i]->Draw("hist same");
    if (std::isfinite(extraCutLine))
    {
      TLine *l = new TLine(extraCutLine, logy ? 1e-4 : 0, extraCutLine, h[0]->GetMaximum());
      l->SetLineStyle(3);
      l->Draw();
    }
    TLegend *lg = new TLegend(0.55, 0.68, 0.88, 0.88);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.035);
    lg->AddEntry(h[0], "#pi^{+}, E_{OH lead} > 2 GeV", "l");
    lg->AddEntry(h[1], "#pi^{-}, E_{OH lead} > 2 GeV", "l");
    lg->AddEntry(h[2], "#pi^{+}, 0.3-1 GeV", "l");
    lg->AddEntry(h[3], "#pi^{-}, 0.3-1 GeV", "l");
    lg->Draw();
    tex(0.15, 0.92, "0.5 < p < 2 GeV, |#eta| < 0.9", 0.035);
  }
}  // namespace spt

void ana_singlePionTile(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v2_tile", const char *tag = "singlePion_v2_tile")
{
  using namespace spt;
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetPadBottomMargin(0.12);
  gStyle->SetPadRightMargin(0.12);
  TFile *f[2] = {TFile::Open(Form("%s/pip.root", dir)), TFile::Open(Form("%s/pim.root", dir))};
  for (int k = 0; k < 2; k++) T[k] = (TTree *) f[k]->Get("tile");
  std::cout << "entries " << T[0]->GetEntries() << " / " << T[1]->GetEntries() << std::endl;
  pdf = Form("%s_plots.pdf", tag);
  pngDir = Form("%s_png", tag);
  gSystem->mkdir(pngDir.c_str(), true);
  TCanvas *c = new TCanvas("c", "", 1000, 700);
  c->Print((pdf + "[").c_str());

  // 1. path of the dominant track in the brightest lead-tower tile, and the longest single-track path in the lead tower
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  gPad->SetLogy();
  four("domLen", "domLen", 60, 0, 120, ";path of dominant track in brightest tile [cm];fraction", true, gLchan);
  c->cd(2);
  gPad->SetLogy();
  four("leadMaxLen", "leadMaxLen", 60, 0, 120, ";longest single-track path in a lead-tower tile [cm];fraction", true, gLchan);
  c->cd();
  save(c, "pathlen");

  // 2. direction of the dominant track relative to radial in the brightest tile
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  four("domPsi", "domPsi", 90, -45, 45, ";#psi of dominant track (vs radial) in brightest tile [deg];fraction", false);
  {
    c->cd(2);
    TH1D *h[4];
    const char *sel[2] = {big, nrm};
    for (int s = 0; s < 2; s++)
      for (int k = 0; k < 2; k++)
        h[2 * s + k] = h1(k, "domPsi", Form("%s&&%s&&domLen>%g", pLo, sel[s], gLchan), Form("domPsiL2_s%d", s), 90, -45, 45, s ? 2 : 1);
    double mx = 0;
    for (auto *x : h) mx = std::max(mx, x->GetMaximum());
    h[0]->SetTitle(Form(";#psi, dominant-track path > %g cm [deg];fraction", gLchan));
    h[0]->SetMaximum(1.3 * mx);
    h[0]->Draw("hist");
    for (int i = 1; i < 4; i++) h[i]->Draw("hist same");
    tex(0.15, 0.92, "0.5 < p < 2 GeV, |#eta| < 0.9", 0.035);
  }
  c->cd();
  save(c, "psi");

  // 3. path length vs direction (all events with a lead tower), pi+ and pi-
  c->Clear();
  c->Divide(2, 1);
  for (int k = 0; k < 2; k++)
  {
    c->cd(k + 1);
    gPad->SetLogz();
    TH2D *h = new TH2D(Form("h2LP%d", k), Form("%s, 0.5<p<2, E_{OH lead}>0.3;#psi of dominant track [deg];its path in brightest tile [cm]", nm[k]), 90, -45, 45, 60, 0, 120);
    T[k]->Draw(Form("domLen:domPsi>>%s", h->GetName()), Form("%s&&%s&&eOHlead>0.3", base, pLo), "goff");
    h->Draw("colz");
  }
  c->cd();
  save(c, "len_vs_psi");

  // 4. single-tile and single-track dominance
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  gPad->SetLogy();
  four("lyMaxTile/lyLead", "tileShare", 50, 0, 1.0001, ";brightest tile / lead tower light;fraction", true);
  c->cd(2);
  gPad->SetLogy();
  four("domShare", "domShare", 50, 0, 1.0001, ";dominant track / brightest tile light;fraction", true);
  c->cd();
  save(c, "dominance");

  // 5. lead tower energy vs dominant-track path
  c->Clear();
  c->Divide(2, 1);
  for (int k = 0; k < 2; k++)
  {
    c->cd(k + 1);
    gPad->SetLogz();
    TH2D *h = new TH2D(Form("h2EL%d", k), Form("%s, 0.5<p<2;dominant-track path in brightest tile [cm];E_{OH lead} [GeV]", nm[k]), 60, 0, 120, 64, 0, 8);
    T[k]->Draw(Form("eOHlead:domLen>>%s", h->GetName()), Form("%s&&%s&&eOHlead>0.1", base, pLo), "goff");
    h->Draw("colz");
  }
  c->cd();
  save(c, "E_vs_len");

  // 6. what the dominant track is
  c->Clear();
  c->Divide(2, 1);
  const char *cat[] = {"domPrim==1", "domPrim==0&&domPid==211", "domPrim==0&&domPid==-211", "abs(domPid)==2212", "abs(domPid)==11", "abs(domPid)==13", "domPid==0"};
  const char *catN[] = {"primary #pi", "sec. #pi^{+}", "sec. #pi^{-}", "p / #bar{p}", "e^{#pm}", "#mu^{#pm}", "not in truth"};
  const int ncat = 7;
  const char *sel6[2] = {big, nrm};
  for (int s = 0; s < 2; s++)
  {
    c->cd(s + 1);
    TH1D *hc[2];
    for (int k = 0; k < 2; k++)
    {
      hc[k] = new TH1D(Form("hcat%d_%d", s, k), s ? "0.3 < E_{OH lead} < 1 GeV;;fraction" : "E_{OH lead} > 2 GeV;;fraction", ncat + 1, 0, ncat + 1);
      const char *d = Form("%s&&%s&&domLen>0", pLo, sel6[s]);
      double other = 1;
      for (int i = 0; i < ncat; i++)
      {
        double x = frac(k, d, cat[i]);
        hc[k]->SetBinContent(i + 1, x);
        hc[k]->GetXaxis()->SetBinLabel(i + 1, catN[i]);
        other -= x;
      }
      hc[k]->SetBinContent(ncat + 1, std::max(0., other));
      hc[k]->GetXaxis()->SetBinLabel(ncat + 1, "other");
      hc[k]->SetLineColor(col[k]);
      hc[k]->SetLineWidth(2);
      hc[k]->SetFillColorAlpha(col[k], 0.25);
      hc[k]->SetBarWidth(0.4);
      hc[k]->SetBarOffset(0.1 + 0.4 * k);
    }
    hc[0]->SetMaximum(1);
    hc[0]->SetMinimum(0);
    hc[0]->Draw("bar");
    hc[1]->Draw("bar same");
    TLegend *lg = new TLegend(0.65, 0.78, 0.88, 0.88);
    lg->SetBorderSize(0);
    lg->AddEntry(hc[0], nm[0], "f");
    lg->AddEntry(hc[1], nm[1], "f");
    lg->Draw();
  }
  c->cd();
  save(c, "dominant_track");

  // 7. decomposition of the big-tower rate: channelled (domLen > L) vs not, vs p, and pi+/pi- ratio of each
  c->Clear();
  c->Divide(2, 1);
  const double pb[] = {0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0};
  const int npb = sizeof(pb) / sizeof(double) - 1;
  TGraphErrors *gR[2][2];  // [k][channelled?]
  for (int k = 0; k < 2; k++)
    for (int ch = 0; ch < 2; ch++) gR[k][ch] = new TGraphErrors();
  for (int i = 0; i < npb; i++)
  {
    const char *pc = Form("p>=%g&&p<%g", pb[i], pb[i + 1]);
    for (int k = 0; k < 2; k++)
    {
      const double n = T[k]->GetEntries(Form("%s&&%s", base, pc));
      if (n <= 0) continue;
      for (int ch = 0; ch < 2; ch++)
      {
        const double m = T[k]->GetEntries(Form("%s&&%s&&%s&&%s", base, pc, big, ch ? Form("domLen>%g", gLchan) : Form("domLen<=%g", gLchan)));
        const int ip = gR[k][ch]->GetN();
        gR[k][ch]->SetPoint(ip, 0.5 * (pb[i] + pb[i + 1]), m / n);
        gR[k][ch]->SetPointError(ip, 0.5 * (pb[i + 1] - pb[i]), std::sqrt(std::max(m, 1.)) / n);
      }
    }
  }
  c->cd(1);
  gPad->SetLogy();
  gPad->SetLogx();
  TH1D *fr = new TH1D("fr7", Form(";p [GeV];fraction with E_{OH lead} > 2 GeV"), 1, 0.3, 10);
  fr->SetMinimum(1e-5);
  fr->SetMaximum(0.3);
  fr->Draw();
  TLegend *l7 = new TLegend(0.15, 0.7, 0.6, 0.88);
  l7->SetBorderSize(0);
  for (int k = 0; k < 2; k++)
    for (int ch = 0; ch < 2; ch++)
    {
      gR[k][ch]->SetMarkerColor(col[k]);
      gR[k][ch]->SetLineColor(col[k]);
      gR[k][ch]->SetMarkerStyle(ch ? (k ? 24 : 20) : (k ? 25 : 21));
      gR[k][ch]->Draw("p same");
      l7->AddEntry(gR[k][ch], Form("%s, %s", nm[k], ch ? Form("dom. path > %g cm", gLchan) : Form("dom. path #leq %g cm", gLchan)), "p");
    }
  l7->Draw();
  c->cd(2);
  gPad->SetLogx();
  TH1D *fr2 = new TH1D("fr7b", ";p [GeV];N(#pi^{+}) / N(#pi^{-}), E_{OH lead} > 2 GeV", 1, 0.3, 10);
  fr2->SetMinimum(0);
  fr2->SetMaximum(12);
  fr2->Draw();
  TLegend *l7b = new TLegend(0.45, 0.75, 0.88, 0.88);
  l7b->SetBorderSize(0);
  for (int ch = 0; ch < 2; ch++)
  {
    TGraphErrors *r = new TGraphErrors();
    for (int i = 0; i < gR[0][ch]->GetN() && i < gR[1][ch]->GetN(); i++)
    {
      const double a = gR[0][ch]->GetY()[i], b = gR[1][ch]->GetY()[i];
      if (a <= 0 || b <= 0) continue;
      const int ip = r->GetN();
      r->SetPoint(ip, gR[0][ch]->GetX()[i], a / b);
      r->SetPointError(ip, gR[0][ch]->GetEX()[i], a / b * std::hypot(gR[0][ch]->GetEY()[i] / a, gR[1][ch]->GetEY()[i] / b));
    }
    r->SetMarkerStyle(ch ? 20 : 25);
    r->SetMarkerColor(ch ? kBlack : kGray + 2);
    r->SetLineColor(ch ? kBlack : kGray + 2);
    r->Draw("p same");
    l7b->AddEntry(r, ch ? Form("dom. path > %g cm", gLchan) : Form("dom. path #leq %g cm", gLchan), "p");
  }
  l7b->Draw();
  TLine *one = new TLine(0.3, 1, 10, 1);
  one->SetLineStyle(2);
  one->Draw();
  c->cd();
  save(c, "decomposition");

  c->Print((pdf + "]").c_str());

  // summary
  std::cout << "\n=== summary: |eta| < 0.9, lead OHCal tower ===" << std::endl;
  for (auto pr : {std::make_pair(0.5, 1.0), std::make_pair(1.0, 1.5), std::make_pair(1.5, 2.0), std::make_pair(2.0, 3.0), std::make_pair(3.0, 5.0)})
  {
    const char *pc = Form("p>=%g&&p<%g", pr.first, pr.second);
    printf("p %.1f-%.1f\n", pr.first, pr.second);
    for (int k = 0; k < 2; k++)
    {
      const char *bb = Form("%s&&%s", pc, big);
      const char *nn = Form("%s&&%s", pc, nrm);
      const double nB = T[k]->GetEntries(Form("%s&&%s", base, bb));
      T[k]->Draw("domLen:domPsi:lyMaxTile/lyLead", Form("%s&&%s&&domLen>0", base, bb), "goff");
      const double medLen = T[k]->GetSelectedRows() > 0 ? TMath::Median(T[k]->GetSelectedRows(), T[k]->GetV1()) : NAN;
      T[k]->Draw("domLen", Form("%s&&%s&&domLen>0", base, nn), "goff");
      const double medLenN = T[k]->GetSelectedRows() > 0 ? TMath::Median(T[k]->GetSelectedRows(), T[k]->GetV1()) : NAN;
      T[k]->Draw("domPsi", Form("%s&&%s&&domLen>%g", base, bb, gLchan), "goff");
      const double medPsi = T[k]->GetSelectedRows() > 0 ? TMath::Median(T[k]->GetSelectedRows(), T[k]->GetV1()) : NAN;
      printf("  %s: N(E>2) %5.0f | dom path median %.1f cm (normal towers %.1f) | path>%gcm %.2f (normal %.3f) | 1-tile >0.8 %.2f (normal %.2f) | dom share>0.8 %.2f | prim %.2f, sec pi+ %.2f, sec pi- %.2f, p %.2f | median psi(long) %+.1f deg\n",
             k ? "pi-" : "pi+", nB, medLen, medLenN, gLchan, frac(k, bb, Form("domLen>%g", gLchan)), frac(k, nn, Form("domLen>%g", gLchan)),
             frac(k, bb, "lyMaxTile/lyLead>0.8"), frac(k, nn, "lyMaxTile/lyLead>0.8"), frac(k, bb, "domShare>0.8"), frac(k, bb, "domPrim==1"),
             frac(k, bb, "domPrim==0&&domPid==211"), frac(k, bb, "domPrim==0&&domPid==-211"), frac(k, bb, "abs(domPid)==2212"), medPsi);
    }
  }
}
