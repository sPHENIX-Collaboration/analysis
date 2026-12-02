// coreNotch_v1.C: does the O+O close-pair "notch" mechanism (neighbouring TPC seeds offered the same silicon seed; the
// fit with the neighbour's silicon hits fails or gives chi2/ndf >= 10; C.W. Robertson, 20 Nov 2026) show up in the pp
// jet cores, and does it differ between data and sim? Uses the v18 merged outputs (existing histograms only).
//  1. chi2/ndf (quality) < 10 pass fraction vs dR to the closest selected calo jet, for tracks passing all other cuts
//     (h_quality_dRjet, level n_TPC), data vs sim, pT-integrated (> 0.2).
//  2. Yield vs dR to the jet axis: all-cut tracks / vertex TPC seeds (h_dR_pt_trk level quality / h_dR_pt_tpc level 2),
//     data / sim, pT 0.5-1, 1-2, 2-4, > 4.
//  3. Sim: tracking efficiency vs dR to the nearest other truth charged primary (h12_effNN), in and out of jets.
//  4. TPC seeds p_T > 0.5: fraction with a crossing-0 Si candidate vs dR to the closest jet (h_tpcMatch_dRjet).
//  5. TPC seeds: number of distinct Si seeds among the candidates (h_tpcNCandUnique_pt), data vs sim.
// Sim = PYTHIA jet samples (MB left out of these track-level shapes: its 20 jets carry weights ~4e3).
// Output: coreNotch_v1_plots.pdf, coreNotch_v1_png/, stdout -> coreNotch_v1.log
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TH3.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <string>
#include <vector>

namespace cn
{
TFile *gD = nullptr;
std::vector<std::pair<TFile *, double>> gS;
std::string gPdf, gPng;
TCanvas *gC = nullptr;
int gPage = 0;

TH1 *getD(const char *n)
{
  auto *h = (TH1 *) gD->Get(n)->Clone(Form("%s_d", n));
  h->SetDirectory(nullptr);
  return h;
}
TH1 *getS(const char *n)
{
  TH1 *s = nullptr;
  for (auto &[f, w] : gS)
  {
    auto *h = (TH1 *) f->Get(n);
    if (!s)
    {
      s = (TH1 *) h->Clone(Form("%s_s", n));
      s->SetDirectory(nullptr);
      s->Reset();
    }
    s->Add(h, w);
  }
  return s;
}
void print()
{
  gC->Print(gPdf.c_str());
  if (!gPng.empty()) gC->Print(Form("%s/p%02d.png", gPng.c_str(), ++gPage));
}
void style(TH1 *h, int c, int m)
{
  h->SetLineColor(c);
  h->SetMarkerColor(c);
  h->SetMarkerStyle(m);
  h->SetLineWidth(2);
}

// 1. quality pass fraction vs dR to the closest jet
void quality()
{
  gC->Clear();
  gC->Divide(2, 1);
  TH3 *H[2] = {(TH3 *) getD("h_quality_dRjet"), (TH3 *) getS("h_quality_dRjet")};
  TH1D *f[2], *r = nullptr;
  printf("\n== 1. quality < 10 pass fraction (tracks passing all other cuts) vs dR to the closest selected jet ==\n");
  for (int s = 0; s < 2; s++)
  {
    auto *h = H[s];
    const int zb = h->GetZaxis()->FindBin(6);  // level n_TPC: passes every cut before quality
    auto *all = h->ProjectionX(Form("all%d", s), 1, h->GetNbinsY() + 1, zb, zb, "e");
    const int yq = h->GetYaxis()->FindBin(9.999);
    auto *pass = h->ProjectionX(Form("pass%d", s), 0, yq, zb, zb, "e");
    f[s] = (TH1D *) pass->Clone(Form("fq%d", s));
    f[s]->Divide(pass, all, 1, 1, "B");
    style(f[s], s ? kAzure + 1 : kBlack, s ? 24 : 20);
  }
  gC->cd(1);
  f[0]->SetTitle("tracks passing all cuts but quality;#DeltaR to the closest selected calo jet;fraction with #chi^{2}/ndf < 10");
  f[0]->GetYaxis()->SetRangeUser(0.6, 1.0);
  f[0]->Draw("e");
  f[1]->Draw("e same");
  auto *l = new TLegend(0.55, 0.15, 0.88, 0.3);
  l->AddEntry(f[0], "data", "lp");
  l->AddEntry(f[1], "sim (jet samples)", "lp");
  l->Draw();
  gC->cd(2);
  r = (TH1D *) f[0]->Clone("rq");
  r->Divide(f[1]);
  r->SetTitle("data / sim;#DeltaR to the closest selected calo jet;pass fraction data / sim");
  r->GetYaxis()->SetRangeUser(0.9, 1.25);
  r->Draw("e");
  TLine one(0, 1, 2, 1);
  one.SetLineStyle(2);
  one.DrawClone();
  print();
  for (int b = 1; b <= f[0]->GetNbinsX(); b += 2)
    printf("  dR %.2f-%.2f: data %.3f sim %.3f ratio %.3f\n", f[0]->GetXaxis()->GetBinLowEdge(b), f[0]->GetXaxis()->GetBinUpEdge(b),
           f[0]->GetBinContent(b), f[1]->GetBinContent(b), r->GetBinContent(b));
}

// 2. all-cut tracks / vertex TPC seeds vs dR to the jet axis
void yieldRatio()
{
  TH3 *T[2] = {(TH3 *) getD("h_dR_pt_trk"), (TH3 *) getS("h_dR_pt_trk")};
  TH3 *P[2] = {(TH3 *) getD("h_dR_pt_tpc"), (TH3 *) getS("h_dR_pt_tpc")};
  const double pl[4] = {0.5, 1, 2, 4}, ph[4] = {1, 2, 4, 50};
  gC->Clear();
  gC->Divide(4, 2);
  printf("\n== 2. all-cut tracks / vertex TPC seeds vs dR to the jet axis (selected jets); double ratio data / sim ==\n");
  for (int p = 0; p < 4; p++)
  {
    TH1D *rr[2];
    for (int s = 0; s < 2; s++)
    {
      const int y0 = T[s]->GetYaxis()->FindBin(pl[p] + 1e-4), y1 = T[s]->GetYaxis()->FindBin(ph[p] - 1e-4);
      const int zt = T[s]->GetZaxis()->FindBin(7), zp = P[s]->GetZaxis()->FindBin(2);
      auto *t = T[s]->ProjectionX(Form("t%d%d", s, p), y0, y1, zt, zt, "e");
      auto *q = P[s]->ProjectionX(Form("q%d%d", s, p), y0, y1, zp, zp, "e");
      t->Rebin(2);
      q->Rebin(2);
      rr[s] = (TH1D *) t->Clone(Form("rr%d%d", s, p));
      rr[s]->Divide(t, q, 1, 1, "B");
      style(rr[s], s ? kAzure + 1 : kBlack, s ? 24 : 20);
    }
    gC->cd(p + 1);
    rr[0]->SetTitle(Form("p_{T} %.1f-%.0f;#DeltaR to jet axis;all-cut tracks / vertex TPC seeds", pl[p], ph[p]));
    rr[0]->GetYaxis()->SetRangeUser(0, 1.2);
    rr[0]->Draw("e");
    rr[1]->Draw("e same");
    if (p == 0)
    {
      auto *l = new TLegend(0.5, 0.15, 0.88, 0.3);
      l->AddEntry(rr[0], "data", "lp");
      l->AddEntry(rr[1], "sim", "lp");
      l->Draw();
    }
    gC->cd(p + 5);
    auto *d = (TH1D *) rr[0]->Clone(Form("dd%d", p));
    d->Divide(rr[1]);
    d->SetTitle(Form("p_{T} %.1f-%.0f;#DeltaR to jet axis;data / sim", pl[p], ph[p]));
    d->GetYaxis()->SetRangeUser(0.6, 1.2);
    d->Draw("e");
    TLine one(0, 1, 1, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    printf("  pT %.1f-%.0f: double ratio by dR (0.04 bins):", pl[p], ph[p]);
    for (int b = 1; b <= 15; b++) printf(" %.3f", d->GetBinContent(b));
    printf("\n");
  }
  print();
}

// 3. sim efficiency vs nearest-neighbour distance
void effNN()
{
  auto *h = (TH3 *) getS("h12_effNN");
  const double pl[3] = {0.5, 1, 2}, ph[3] = {1, 2, 50};
  gC->Clear();
  gC->Divide(3, 1);
  printf("\n== 3. sim tracking efficiency (all cuts) vs dR to the nearest other truth charged primary ==\n");
  for (int p = 0; p < 3; p++)
  {
    gC->cd(p + 1);
    const int y0 = h->GetYaxis()->FindBin(pl[p] + 1e-4), y1 = h->GetYaxis()->FindBin(ph[p] - 1e-4);
    TH1D *e[2];
    for (int j = 0; j < 2; j++)
    {
      auto *den = h->ProjectionX(Form("den%d%d", p, j), y0, y1, j + 1, j + 1, "e");
      auto *num = h->ProjectionX(Form("num%d%d", p, j), y0, y1, j + 3, j + 3, "e");
      den->Rebin(2);
      num->Rebin(2);
      e[j] = (TH1D *) num->Clone(Form("eff%d%d", p, j));
      e[j]->Divide(num, den, 1, 1, "B");
      style(e[j], j ? kRed + 1 : kGray + 2, j ? 20 : 24);
    }
    e[0]->SetTitle(Form("sim, truth p_{T} %.1f-%.0f;#DeltaR to nearest other charged primary (p_{T} > 0.2);efficiency (all cuts)", pl[p], ph[p]));
    e[0]->GetYaxis()->SetRangeUser(0, 1);
    e[0]->Draw("e");
    e[1]->Draw("e same");
    auto *l = new TLegend(0.5, 0.15, 0.88, 0.3);
    l->AddEntry(e[1], "in a truth jet", "lp");
    l->AddEntry(e[0], "outside jets", "lp");
    l->Draw();
    printf("  pT %.1f-%.0f in jets:", pl[p], ph[p]);
    for (int b = 1; b <= e[1]->GetNbinsX(); b++) printf(" [%.3f-%.3f] %.3f", e[1]->GetXaxis()->GetBinLowEdge(b), e[1]->GetXaxis()->GetBinUpEdge(b), e[1]->GetBinContent(b));
    printf("\n");
  }
  print();
}

// 4. Si candidate status of TPC seeds vs dR to jet; 5. distinct Si candidates
void tpcMatch()
{
  gC->Clear();
  gC->Divide(2, 1);
  TH2 *H[2] = {(TH2 *) getD("h_tpcMatch_dRjet"), (TH2 *) getS("h_tpcMatch_dRjet")};
  printf("\n== 4. TPC seeds p_T > 0.5: fraction with a crossing-0 Si candidate vs dR to the closest jet ==\n");
  TH1D *f[2];
  for (int s = 0; s < 2; s++)
  {
    auto *all = H[s]->ProjectionX(Form("ma%d", s), 1, 3, "e");
    auto *x0 = H[s]->ProjectionX(Form("mx%d", s), 3, 3, "e");
    f[s] = (TH1D *) x0->Clone(Form("mf%d", s));
    f[s]->Divide(x0, all, 1, 1, "B");
    style(f[s], s ? kAzure + 1 : kBlack, s ? 24 : 20);
  }
  gC->cd(1);
  f[0]->SetTitle("TPC seeds p_{T} > 0.5 (all, no vertex cut);#DeltaR to the closest selected jet;fraction with a crossing-0 Si candidate");
  f[0]->GetYaxis()->SetRangeUser(0, 1);
  f[0]->Draw("e");
  f[1]->Draw("e same");
  for (int b = 1; b <= 20; b += 2) printf("  dR %.2f: data %.3f sim %.3f\n", f[0]->GetXaxis()->GetBinLowEdge(b), f[0]->GetBinContent(b), f[1]->GetBinContent(b));
  gC->cd(2);
  TH2 *U[2] = {(TH2 *) getD("h_tpcNCandUnique_pt"), (TH2 *) getS("h_tpcNCandUnique_pt")};
  printf("\n== 5. distinct Si seeds among a TPC seed's candidates (TPC seed p_T > 0.5) ==\n");
  for (int s = 0; s < 2; s++)
  {
    const int x0 = U[s]->GetXaxis()->FindBin(0.5001);
    auto *u = U[s]->ProjectionY(Form("u%d", s), x0, U[s]->GetNbinsX() + 1, "e");
    u->Scale(1.0 / u->Integral());
    style(u, s ? kAzure + 1 : kBlack, s ? 24 : 20);
    u->SetTitle("TPC seeds p_{T} > 0.5;distinct Si seeds among the candidates;fraction");
    u->Draw(s ? "e same" : "e");
    printf("  %s: 0 %.3f, 1 %.3f, 2 %.3f, 3 %.3f, >=4 %.3f, mean %.2f\n", s ? "sim " : "data", u->GetBinContent(1), u->GetBinContent(2), u->GetBinContent(3), u->GetBinContent(4),
           u->Integral(5, u->GetNbinsX() + 1), u->GetMean());
  }
  gPad->SetLogy();
  print();
}
}  // namespace cn

void coreNotch_v1(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged",
                  const char *pdf = "coreNotch_v1_plots.pdf", const char *png = "coreNotch_v1_png")
{
  using namespace cn;
  gStyle->SetOptStat(0);
  TH1::AddDirectory(false);
  gPdf = pdf;
  gPng = png;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  const char *sn[6] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"};
  for (auto *n : sn)
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, n));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  gC = new TCanvas("c", "", 1500, 700);
  gC->Print(Form("%s[", pdf));
  quality();
  yieldRatio();
  effNN();
  tpcMatch();
  gC->Print(Form("%s]", pdf));
}
