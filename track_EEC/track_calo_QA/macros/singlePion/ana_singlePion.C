// ana_singlePion.C: pi+ vs pi- OHCal response from singlePion_v1 (truth pion + calo, run-17 single pions).
// Usage: root -l -b -q 'ana_singlePion.C("/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v1","singlePion_v1")'
// Output: <tag>_plots.pdf and <tag>_png/ in the current directory.
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TLine.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <iostream>
#include <vector>
#include <string>

namespace sp
{
  TTree *T[2];  // 0 = pi+, 1 = pi-
  const int col[2] = {kRed + 1, kBlue + 1};
  const char *nm[2] = {"#pi^{+}", "#pi^{-}"};
  std::string pdf, pngDir;
  int page = 0;
  const char *base = "abs(eta)<0.9";
  const double pb[] = {0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0};
  const int npb = sizeof(pb) / sizeof(double) - 1;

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
  TH1D *h1(int k, const char *var, const char *cut, const char *name, int nb, double lo, double hi, bool norm = true)
  {
    TH1D *h = new TH1D(Form("%s_%d", name, k), "", nb, lo, hi);
    h->Sumw2();
    T[k]->Draw(Form("%s>>%s", var, h->GetName()), Form("%s&&%s", base, cut), "goff");
    if (norm)
    {
      double n = T[k]->GetEntries(Form("%s&&%s", base, cut));
      if (n > 0) h->Scale(1. / n);
    }
    h->SetLineColor(col[k]);
    h->SetMarkerColor(col[k]);
    h->SetLineWidth(2);
    return h;
  }
  // fraction of events passing 'num' vs p, per charge
  TGraphErrors *fracVsP(int k, const char *num, const char *den = "1")
  {
    TGraphErrors *g = new TGraphErrors();
    for (int i = 0; i < npb; i++)
    {
      const char *pc = Form("p>=%g&&p<%g&&%s&&%s", pb[i], pb[i + 1], base, den);
      double n = T[k]->GetEntries(pc);
      double m = T[k]->GetEntries(Form("%s&&%s", pc, num));
      if (n <= 0) continue;
      double f = m / n;
      int ip = g->GetN();
      g->SetPoint(ip, 0.5 * (pb[i] + pb[i + 1]), f);
      g->SetPointError(ip, 0.5 * (pb[i + 1] - pb[i]), std::sqrt(std::max(m, 1.)) / n);
    }
    g->SetLineColor(col[k]);
    g->SetMarkerColor(col[k]);
    g->SetMarkerStyle(k ? 24 : 20);
    g->SetLineWidth(2);
    return g;
  }
  TGraphErrors *ratioG(TGraphErrors *a, TGraphErrors *b)
  {
    TGraphErrors *g = new TGraphErrors();
    for (int i = 0; i < a->GetN() && i < b->GetN(); i++)
    {
      double ya = a->GetY()[i], yb = b->GetY()[i];
      if (yb <= 0 || ya <= 0) continue;
      double r = ya / yb;
      double e = r * std::sqrt(std::pow(a->GetEY()[i] / ya, 2) + std::pow(b->GetEY()[i] / yb, 2));
      int ip = g->GetN();
      g->SetPoint(ip, a->GetX()[i], r);
      g->SetPointError(ip, a->GetEX()[i], e);
    }
    g->SetMarkerStyle(21);
    g->SetLineWidth(2);
    return g;
  }
  void legPM(double x1 = 0.65, double y1 = 0.72, double x2 = 0.88, double y2 = 0.88, TObject *a = nullptr, TObject *b = nullptr, const char *opt = "l")
  {
    TLegend *l = new TLegend(x1, y1, x2, y2);
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->AddEntry(a, nm[0], opt);
    l->AddEntry(b, nm[1], opt);
    l->Draw();
  }
}  // namespace sp

void ana_singlePion(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v1", const char *tag = "singlePion_v1")
{
  using namespace sp;
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetPadBottomMargin(0.12);
  TFile *f[2] = {TFile::Open(Form("%s/pip.root", dir)), TFile::Open(Form("%s/pim.root", dir))};
  for (int k = 0; k < 2; k++) T[k] = (TTree *) f[k]->Get("pi");
  pdf = Form("%s_plots.pdf", tag);
  pngDir = Form("%s_png", tag);
  gSystem->mkdir(pngDir.c_str(), true);
  TCanvas *c = new TCanvas("c", "", 900, 700);
  c->Print((pdf + "[").c_str());

  const double ps[] = {0.5, 1.0, 1.5, 2.0, 3.0};
  const int nps = 4;

  // 1. E_OHlead/p in p bins
  c->Clear();
  c->Divide(2, 2);
  for (int i = 0; i < nps; i++)
  {
    c->cd(i + 1);
    gPad->SetLogy();
    const char *pc = Form("p>=%g&&p<%g", ps[i], ps[i + 1]);
    TH1D *a = h1(0, "eOHlead/p", pc, Form("hOHp%d", i), 60, 0, 3);
    TH1D *b = h1(1, "eOHlead/p", pc, Form("hOHp%d", i), 60, 0, 3);
    a->SetTitle(Form("%g < p < %g GeV;E_{OH lead}/p;fraction of pions", ps[i], ps[i + 1]));
    a->SetMinimum(1e-6);
    a->Draw("hist");
    b->Draw("hist same");
    legPM(0.65, 0.72, 0.88, 0.88, a, b);
    double fa = T[0]->GetEntries(Form("%s&&%s&&eOHlead>p", base, pc)) / T[0]->GetEntries(Form("%s&&%s", base, pc));
    double fb = T[1]->GetEntries(Form("%s&&%s&&eOHlead>p", base, pc)) / T[1]->GetEntries(Form("%s&&%s", base, pc));
    tex(0.4, 0.62, Form("E_{lead}>p: %.2e / %.2e", fa, fb), 0.045);
  }
  c->cd();
  save(c, "eOHlead_over_p");

  // 2. lead OHCal tower energy (absolute) for p 1-1.5
  c->Clear();
  c->Divide(2, 1);
  for (int i = 0; i < 2; i++)
  {
    c->cd(i + 1);
    gPad->SetLogy();
    double lo = i ? 1.5 : 1.0, hi = i ? 2.0 : 1.5;
    const char *pc = Form("p>=%g&&p<%g", lo, hi);
    TH1D *a = h1(0, "eOHlead", pc, Form("hOHabs%d", i), 80, 0, 8);
    TH1D *b = h1(1, "eOHlead", pc, Form("hOHabs%d", i), 80, 0, 8);
    a->SetTitle(Form("%g < p < %g GeV;E_{OH lead} [GeV];fraction of pions", lo, hi));
    a->SetMinimum(1e-6);
    a->Draw("hist");
    b->Draw("hist same");
    legPM(0.65, 0.72, 0.88, 0.88, a, b);
  }
  c->cd();
  save(c, "eOHlead_abs");

  // 3. Fraction with E_OHlead > thresholds vs p and +/- ratio
  c->Clear();
  c->Divide(2, 1);
  const double thr[] = {1.0, 2.0, 3.0};
  const int tst[] = {20, 21, 22};
  const int tcol[] = {kBlack, kGreen + 2, kMagenta + 1};
  std::vector<TGraphErrors *> gr;
  c->cd(1);
  gPad->SetLogy();
  gPad->SetLogx();
  TH1D *fr = new TH1D("fr3", ";p [GeV];fraction with E_{OH lead} > E_{thr}", 1, 0.3, 10);
  fr->SetMinimum(1e-5);
  fr->SetMaximum(1);
  fr->Draw();
  TLegend *l3 = new TLegend(0.15, 0.7, 0.6, 0.88);
  l3->SetBorderSize(0);
  l3->SetNColumns(2);
  for (int t = 0; t < 3; t++)
  {
    TGraphErrors *a = fracVsP(0, Form("eOHlead>%g", thr[t]));
    TGraphErrors *b = fracVsP(1, Form("eOHlead>%g", thr[t]));
    a->SetMarkerStyle(tst[t]);
    b->SetMarkerStyle(tst[t] + 4);
    a->Draw("p same");
    b->Draw("p same");
    l3->AddEntry(a, Form("#pi^{+} > %g GeV", thr[t]), "p");
    l3->AddEntry(b, Form("#pi^{-} > %g GeV", thr[t]), "p");
    TGraphErrors *r = ratioG(a, b);
    r->SetMarkerColor(tcol[t]);
    r->SetLineColor(tcol[t]);
    r->SetMarkerStyle(tst[t]);
    gr.push_back(r);
  }
  l3->Draw();
  c->cd(2);
  gPad->SetLogx();
  TH1D *fr2 = new TH1D("fr3b", ";p [GeV];N(#pi^{+}) / N(#pi^{-})", 1, 0.3, 10);
  fr2->SetMinimum(0);
  fr2->SetMaximum(10);
  fr2->Draw();
  TLegend *l3b = new TLegend(0.5, 0.7, 0.88, 0.88);
  l3b->SetBorderSize(0);
  for (int t = 0; t < 3; t++)
  {
    gr[t]->Draw("p same");
    l3b->AddEntry(gr[t], Form("E_{OH lead} > %g GeV", thr[t]), "p");
  }
  l3b->Draw();
  TLine *one = new TLine(0.3, 1, 10, 1);
  one->SetLineStyle(2);
  one->Draw();
  c->cd();
  save(c, "frac_vs_p");

  // 4. lead tower angular position vs model (ohDphi*pT), p bins; and the in-tower impact position for big towers
  c->Clear();
  c->Divide(2, 2);
  for (int i = 0; i < nps; i++)
  {
    c->cd(i + 1);
    const char *pc = Form("p>=%g&&p<%g&&eOHlead>0.1", ps[i], ps[i + 1]);
    TH1D *a = h1(0, "ohDphi*pt", pc, Form("hDp%d", i), 80, -1.6, 1.6);
    TH1D *b = h1(1, "ohDphi*pt", pc, Form("hDp%d", i), 80, -1.6, 1.6);
    a->SetTitle(Form("%g < p < %g GeV, E_{OH lead}>0.1;(#phi_{OH lead} - #phi_{#pi}) #times p_{T} [GeV rad];fraction", ps[i], ps[i + 1]));
    a->SetMaximum(1.3 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw("hist");
    b->Draw("hist same");
    TLine *m1 = new TLine(-0.43, 0, -0.43, a->GetMaximum());
    TLine *m2 = new TLine(0.43, 0, 0.43, a->GetMaximum());
    m1->SetLineColor(col[0]);
    m2->SetLineColor(col[1]);
    m1->SetLineStyle(2);
    m2->SetLineStyle(2);
    m1->Draw();
    m2->Draw();
    legPM(0.7, 0.72, 0.88, 0.88, a, b);
  }
  c->cd();
  save(c, "ohDphi_pt");

  // 5. big-tower events: where in the tower the pion lands (ohLocal), and E_lead vs ohLocal
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  {
    const char *pc = "p>=1&&p<2";
    TProfile *a = new TProfile("prL0", ";local #phi of modelled impact in lead tower (bin units);<E_{OH lead}> [GeV]", 20, -0.5, 0.5);
    TProfile *b = new TProfile("prL1", "", 20, -0.5, 0.5);
    T[0]->Draw("eOHlead:ohLocal>>prL0", Form("%s&&%s", base, pc), "goff prof");
    T[1]->Draw("eOHlead:ohLocal>>prL1", Form("%s&&%s", base, pc), "goff prof");
    a->SetLineColor(col[0]);
    b->SetLineColor(col[1]);
    a->SetMarkerColor(col[0]);
    b->SetMarkerColor(col[1]);
    a->SetMarkerStyle(20);
    b->SetMarkerStyle(24);
    a->SetMinimum(0);
    a->SetMaximum(1.5 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw();
    b->Draw("same");
    legPM(0.65, 0.75, 0.88, 0.88, a, b, "p");
    tex(0.16, 0.85, "1 < p < 2 GeV, |#eta|<0.9");
  }
  c->cd(2);
  {
    const char *pc = "p>=1&&p<2&&eOHlead>2";
    TH1D *a = h1(0, "ohLocal", pc, "hLoc", 20, -0.5, 0.5, false);
    TH1D *b = h1(1, "ohLocal", pc, "hLoc", 20, -0.5, 0.5, false);
    a->SetTitle(";local #phi of modelled impact (bin units);pions with E_{OH lead} > 2 GeV");
    a->SetMinimum(0);
    a->SetMaximum(1.3 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw("hist");
    b->Draw("hist same");
    legPM(0.65, 0.75, 0.88, 0.88, a, b);
  }
  c->cd();
  save(c, "ohLocal");

  // 6. single-tower share for big towers
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  gPad->SetLogy();
  {
    const char *pc = "p>=1&&p<1.5&&eOHlead>1";
    TH1D *a = h1(0, "eOHlead/eOH3x3", pc, "hSh", 50, 0, 1.0001);
    TH1D *b = h1(1, "eOHlead/eOH3x3", pc, "hSh", 50, 0, 1.0001);
    a->SetTitle("1 < p < 1.5 GeV, E_{OH lead} > 1 GeV;E_{lead}/E_{3#times3};fraction");
    a->SetMinimum(1e-3);
    a->Draw("hist");
    b->Draw("hist same");
    legPM(0.2, 0.72, 0.4, 0.88, a, b);
  }
  c->cd(2);
  gPad->SetLogx();
  {
    TGraphErrors *a = fracVsP(0, "eOHlead/eOH3x3>0.95", "eOHlead>1");
    TGraphErrors *b = fracVsP(1, "eOHlead/eOH3x3>0.95", "eOHlead>1");
    TH1D *fr6 = new TH1D("fr6", ";p [GeV];fraction E_{lead}/E_{3#times3}>0.95 (E_{OH lead}>1)", 1, 0.3, 10);
    fr6->SetMinimum(0);
    fr6->SetMaximum(1);
    fr6->Draw();
    a->Draw("p same");
    b->Draw("p same");
    legPM(0.65, 0.75, 0.88, 0.88, a, b, "p");
  }
  c->cd();
  save(c, "single_tower");

  // 7. jets: rate of a lead tower jet above 2/4/6 GeV vs p and +/- ratio
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  gPad->SetLogy();
  gPad->SetLogx();
  TH1D *fr7 = new TH1D("fr7", ";p [GeV];fraction with lead jet p_{T} > X", 1, 0.3, 10);
  fr7->SetMinimum(1e-6);
  fr7->SetMaximum(1);
  fr7->Draw();
  const double jt[] = {2, 4, 6};
  std::vector<TGraphErrors *> gj;
  TLegend *l7 = new TLegend(0.15, 0.7, 0.6, 0.88);
  l7->SetBorderSize(0);
  l7->SetNColumns(2);
  for (int t = 0; t < 3; t++)
  {
    TGraphErrors *a = fracVsP(0, Form("jPt>%g", jt[t]));
    TGraphErrors *b = fracVsP(1, Form("jPt>%g", jt[t]));
    a->SetMarkerStyle(tst[t]);
    b->SetMarkerStyle(tst[t] + 4);
    a->Draw("p same");
    b->Draw("p same");
    l7->AddEntry(a, Form("#pi^{+} jet > %g", jt[t]), "p");
    l7->AddEntry(b, Form("#pi^{-} jet > %g", jt[t]), "p");
    TGraphErrors *r = ratioG(a, b);
    r->SetMarkerColor(tcol[t]);
    r->SetLineColor(tcol[t]);
    r->SetMarkerStyle(tst[t]);
    gj.push_back(r);
  }
  l7->Draw();
  c->cd(2);
  gPad->SetLogx();
  TH1D *fr7b = new TH1D("fr7b", ";p [GeV];N(#pi^{+}) / N(#pi^{-})", 1, 0.3, 10);
  fr7b->SetMinimum(0);
  fr7b->SetMaximum(10);
  fr7b->Draw();
  TLegend *l7b = new TLegend(0.5, 0.7, 0.88, 0.88);
  l7b->SetBorderSize(0);
  for (int t = 0; t < 3; t++)
  {
    gj[t]->Draw("p same");
    l7b->AddEntry(gj[t], Form("jet p_{T} > %g GeV", jt[t]), "p");
  }
  l7b->Draw();
  one->Draw();
  c->cd();
  save(c, "jet_rate");

  // 8. jet-axis offset: (phi_pi - phi_jet)*pT for pions with a jet, the data observable
  c->Clear();
  c->Divide(2, 2);
  const double pj[] = {0.5, 1.0, 1.5, 3.0, 10.0};
  for (int i = 0; i < 4; i++)
  {
    c->cd(i + 1);
    const char *pc = Form("p>=%g&&p<%g&&jPt>1&&abs(jDphi)<0.8", pj[i], pj[i + 1]);
    TH1D *a = h1(0, "jDphi*pt", pc, Form("hJd%d", i), 80, -1.6, 1.6, false);
    TH1D *b = h1(1, "jDphi*pt", pc, Form("hJd%d", i), 80, -1.6, 1.6, false);
    a->SetTitle(Form("%g < p < %g GeV, jet p_{T}>1;(#phi_{#pi} - #phi_{jet}) #times p_{T} [GeV rad];pions", pj[i], pj[i + 1]));
    a->SetMaximum(1.3 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw("hist");
    b->Draw("hist same");
    TLine *m = new TLine(0.47, 0, 0.47, a->GetMaximum());
    m->SetLineStyle(2);
    m->Draw();
    legPM(0.7, 0.72, 0.88, 0.88, a, b);
    tex(0.16, 0.85, Form("N: %.0f / %.0f", a->Integral(), b->Integral()), 0.045);
  }
  c->cd();
  save(c, "jet_dphi");

  // 9. jet composition and mean E/p
  c->Clear();
  c->Divide(2, 1);
  c->cd(1);
  {
    const char *pc = "p>=1&&p<1.5&&jPt>2";
    TH1D *a = h1(0, "jOhF", pc, "hOhF", 25, 0, 1.0001);
    TH1D *b = h1(1, "jOhF", pc, "hOhF", 25, 0, 1.0001);
    a->SetTitle("1 < p < 1.5 GeV, jet p_{T} > 2;jet OHCal fraction;fraction");
    a->SetMaximum(1.3 * std::max(a->GetMaximum(), b->GetMaximum()));
    a->Draw("hist");
    b->Draw("hist same");
    legPM(0.2, 0.72, 0.4, 0.88, a, b);
  }
  c->cd(2);
  gPad->SetLogx();
  {
    TProfile *pr[2];
    for (int k = 0; k < 2; k++)
    {
      pr[k] = new TProfile(Form("prEp%d", k), ";p [GeV];<E_{EM+IH+OH}>/p", npb, pb);
      T[k]->Draw(Form("(eEM+eIH+eOH)/p:p>>prEp%d", k), base, "goff prof");
      pr[k]->SetLineColor(col[k]);
      pr[k]->SetMarkerColor(col[k]);
      pr[k]->SetMarkerStyle(k ? 24 : 20);
    }
    pr[0]->SetMinimum(0);
    pr[0]->SetMaximum(1.2);
    pr[0]->Draw();
    pr[1]->Draw("same");
    legPM(0.65, 0.2, 0.88, 0.35, pr[0], pr[1], "p");
  }
  c->cd();
  save(c, "jet_comp_Ep");

  c->Print((pdf + "]").c_str());

  // numbers
  std::cout << "\n=== summary (|eta|<0.9) ===\n";
  for (double lo : {0.5, 1.0, 1.5, 2.0, 3.0})
  {
    double hi = lo < 1.9 ? lo + 0.5 : lo + 1;
    const char *pc = Form("%s&&p>=%g&&p<%g", base, lo, hi);
    double n[2], e2[2], ep[2], j2[2], j4[2], sh[2], dp[2];
    for (int k = 0; k < 2; k++)
    {
      n[k] = T[k]->GetEntries(pc);
      e2[k] = T[k]->GetEntries(Form("%s&&eOHlead>2", pc)) / n[k];
      ep[k] = T[k]->GetEntries(Form("%s&&eOHlead>p", pc)) / n[k];
      j2[k] = T[k]->GetEntries(Form("%s&&jPt>2", pc)) / n[k];
      j4[k] = T[k]->GetEntries(Form("%s&&jPt>4", pc)) / n[k];
      sh[k] = T[k]->GetEntries(Form("%s&&eOHlead>1&&eOHlead/eOH3x3>0.95", pc)) / std::max(1., (double) T[k]->GetEntries(Form("%s&&eOHlead>1", pc)));
      T[k]->Draw("ohDphi*pt", Form("%s&&eOHlead>2", pc), "goff");
      dp[k] = TMath::Median(T[k]->GetSelectedRows(), T[k]->GetV1());
    }
    printf("p %.1f-%.1f  N %.0f/%.0f | E_lead>2: %.4f/%.4f (r %.2f) | E_lead>p: %.4f/%.4f (r %.2f) | jet>2: %.4f/%.4f (r %.2f) | jet>4: %.5f/%.5f (r %.2f) | 1-tower share: %.2f/%.2f | median ohDphi*pT(E>2): %+.2f/%+.2f\n",
           lo, hi, n[0], n[1], e2[0], e2[1], e2[0] / e2[1], ep[0], ep[1], ep[0] / ep[1], j2[0], j2[1], j2[0] / j2[1], j4[0], j4[1], j4[0] / j4[1], sh[0], sh[1], dp[0], dp[1]);
  }
}
