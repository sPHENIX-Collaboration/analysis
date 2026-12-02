// fig_nosi_map.C: where the calo jets without a crossing-0 silicon seed (pT > 0.5 GeV) in the cone sit.
//  (a) no-Si fraction in jet eta-phi, data 15-20 GeV (v9_noSiMap, h_jetEtaPhi_si, rebinned 2x2 as plotNoSiMap.C)
//  (b) no-Si fraction vs jet eta, data 15-20 GeV and >= 20 GeV
//  (c) no-Si fraction vs calibrated jet pT, data and poly re-tracked PYTHIA8 sim (v10_noSiQA, h_n_si_pt05_jet:
//      fraction of jets with zero Si seeds pT > 0.5 at the crossing-0 level in the cone)
// root -l -b -q 'fig_nosi_map.C+'
#include "noteStyle.h"

#include <TFile.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TGraphErrors.h>

#include <cstdio>

namespace
{
const char *kBase = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_";

TH1 *getSim(const char *ver, const char *name)
{
  TH1 *sum = nullptr;
  for (int pt : {12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s%s/merged/simPoly_jet%d_nopileup.root", kBase, ver, pt));
    auto *h = (TH1 *) f->Get(name);
    const double N = ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    if (!sum)
    {
      sum = (TH1 *) h->Clone(Form("%s_sim", name));
      sum->SetDirectory(nullptr);
      sum->Reset();
    }
    sum->Add(h, 1.0 / N);
    f->Close();
  }
  return sum;
}

// fraction of jets with 0 crossing-0 Si seeds (h_n_si_pt05_jet: x jet pT, y count, z level; level bin 2 = crossing 0)
TH1D *noSiVsPt(TH3 *h, const char *name)
{
  h->GetZaxis()->SetRange(2, 2);
  auto *all = (TH1D *) h->Project3D("x")->Clone(Form("%s_all", name));
  h->GetYaxis()->SetRange(1, 1);
  auto *zero = (TH1D *) h->Project3D("x")->Clone(Form("%s_zero", name));
  h->GetYaxis()->SetRange(0, 0);
  h->GetZaxis()->SetRange(0, 0);
  auto *f = (TH1D *) zero->Clone(name);
  f->SetDirectory(nullptr);
  f->Divide(zero, all, 1, 1, "B");
  for (int b = 1; b <= f->GetNbinsX(); b++)
    if (all->GetBinContent(b) > 0)
      printf("  %s pT %2.0f-%2.0f: jets %10.4g  no-Si fraction %.4f +- %.4f\n", name, f->GetXaxis()->GetBinLowEdge(b), f->GetXaxis()->GetBinUpEdge(b),
             all->GetBinContent(b), f->GetBinContent(b), f->GetBinError(b));
  return f;
}
// bins with centres in [lo, hi] as a graph
TGraphErrors *toGraph(TH1 *h, double lo, double hi)
{
  auto *g = new TGraphErrors();
  for (int b = 1; b <= h->GetNbinsX(); b++)
  {
    const double x = h->GetBinCenter(b);
    if (x < lo || x > hi) continue;
    const int n = g->GetN();
    g->SetPoint(n, x, h->GetBinContent(b));
    g->SetPointError(n, 0, h->GetBinError(b));
  }
  return g;
}
}  // namespace

void fig_nosi_map()
{
  note::setStyle();

  // ---------------- (a), (b): v9 data map
  auto *fd = TFile::Open(Form("%sv9_noSiMap/merged/data_Jet10MBD_ana581.root", kBase));
  auto *h3 = (TH3D *) fd->Get("h_jetEtaPhi_si");
  TH2D *jm[4];
  for (int c = 0; c < 4; c++)
  {
    h3->GetZaxis()->SetRange(c + 1, c + 1);
    jm[c] = (TH2D *) h3->Project3D("yx")->Clone(Form("jm%d", c));
    jm[c]->SetDirectory(nullptr);
    jm[c]->Rebin2D(2, 2);  // 0.1 in eta x 2pi/32 in phi
  }
  h3->GetZaxis()->SetRange(0, 0);
  auto *tot0 = (TH2D *) jm[0]->Clone("tot0");
  tot0->Add(jm[1]);
  auto *map = (TH2D *) jm[0]->Clone("noSiMap");
  map->Divide(jm[0], tot0, 1, 1, "B");
  double mn = 1, mx = 0;
  for (int i = 1; i <= map->GetNbinsX(); i++)
    for (int j = 1; j <= map->GetNbinsY(); j++)
    {
      mn = std::min(mn, map->GetBinContent(i, j));
      mx = std::max(mx, map->GetBinContent(i, j));
    }
  printf("v9 data 15-20 GeV: jets %.0f, no-Si %.4f; cell fraction range %.3f-%.3f, mean jets/cell %.1f\n", tot0->Integral(), jm[0]->Integral() / tot0->Integral(),
         mn, mx, tot0->Integral() / (tot0->GetNbinsX() * tot0->GetNbinsY()));
  printf("v9 data >= 20 GeV: jets %.0f, no-Si %.4f\n", jm[2]->Integral() + jm[3]->Integral(), jm[2]->Integral() / (jm[2]->Integral() + jm[3]->Integral()));

  TH1D *fEta[2];
  for (int k = 0; k < 2; k++)
  {
    auto *a = jm[2 * k]->ProjectionX(Form("ae%d", k));
    auto *b = jm[2 * k + 1]->ProjectionX(Form("be%d", k));
    b->Add(a);
    fEta[k] = (TH1D *) a->Clone(Form("fEta%d", k));
    fEta[k]->Divide(a, b, 1, 1, "B");
    for (int i = 1; i <= fEta[k]->GetNbinsX(); i++)
      printf("  %s eta %+.2f: no-Si %.3f +- %.3f\n", k ? ">=20" : "15-20", fEta[k]->GetBinCenter(i), fEta[k]->GetBinContent(i), fEta[k]->GetBinError(i));
  }
  // phi spread of the per-phi-bin fraction
  {
    auto *a = jm[0]->ProjectionY("ap"), *b = jm[1]->ProjectionY("bp");
    b->Add(a);
    auto *fp = (TH1D *) a->Clone("fPhi");
    fp->Divide(a, b, 1, 1, "B");
    double lo = 1, hi = 0;
    for (int i = 1; i <= fp->GetNbinsX(); i++)
    {
      lo = std::min(lo, fp->GetBinContent(i));
      hi = std::max(hi, fp->GetBinContent(i));
    }
    for (int i = 1; i <= fp->GetNbinsX(); i++)
      if (fp->GetBinContent(i) > 0.25 || fp->GetBinContent(i) < 0.18) printf("  phi bin %+.2f: %.3f +- %.3f\n", fp->GetBinCenter(i), fp->GetBinContent(i), fp->GetBinError(i));
    printf("15-20 GeV no-Si fraction per phi bin (|eta|<0.7): %.3f-%.3f; chi2/ndf vs flat = ", lo, hi);
    double m = jm[0]->Integral() / tot0->Integral(), chi2 = 0;
    for (int i = 1; i <= fp->GetNbinsX(); i++) chi2 += std::pow((fp->GetBinContent(i) - m) / fp->GetBinError(i), 2);
    printf("%.1f / %d\n", chi2, fp->GetNbinsX() - 1);
  }

  // ---------------- (c): no-Si fraction vs pT, v10 data and sim
  auto *fd10 = TFile::Open(Form("%sv10_noSiQA/merged/data_Jet10MBD_ana581.root", kBase));
  TH1D *fPtD = noSiVsPt((TH3 *) fd10->Get("h_n_si_pt05_jet"), "fPtData");
  TH1D *fPtS = noSiVsPt((TH3 *) getSim("v10_noSiQA", "h_n_si_pt05_jet"), "fPtSim");

  // ---------------- draw
  auto *c = note::canvas("c_nosi_map", 3, 1);

  // (a) map
  c->cd(1);
  gPad->SetRightMargin(0.24);
  gPad->SetTopMargin(0.17);
  gPad->SetLeftMargin(0.15);
  map->SetMinimum(0);
  map->SetMaximum(0.5);
  map->GetXaxis()->SetTitle("Jet #eta");
  map->GetYaxis()->SetTitle("Jet #phi [rad]");
  map->GetZaxis()->SetTitle("Fraction of jets without Si seed");
  map->GetXaxis()->SetNdivisions(505);
  map->GetZaxis()->SetTitleOffset(1.6);
  map->GetZaxis()->SetNdivisions(505);
  map->GetYaxis()->SetTitleOffset(1.1);
  map->Draw("colz");
  note::label(0.15, 0.925, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, 15 < #it{p}_{T}^{jet} < 20 GeV", nullptr, nullptr, 0.04);
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, "(a)");
  }

  // (b) vs eta
  c->cd(2);
  gPad->SetLeftMargin(0.17);
  auto *frB = new TH1D("frB", ";Jet #eta;Fraction of jets without Si seed", 1, -0.7, 0.7);
  frB->SetMinimum(0);
  frB->SetMaximum(0.55);
  frB->GetXaxis()->SetNdivisions(505);
  frB->Draw("axis");
  note::style(fEta[0], note::kData);
  note::style(fEta[1], note::kAlt1);
  fEta[0]->Draw("e same");
  fEta[1]->Draw("e same");
  note::label(0.21, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Data, anti-#it{k}_{T} #it{R} = 0.4 calo jets");
  {
    auto *l = note::legend(0.21, 0.62, 0.6, 0.74);
    l->AddEntry(fEta[0], "15 < #it{p}_{T}^{jet} < 20 GeV", "pe");
    l->AddEntry(fEta[1], "#it{p}_{T}^{jet} #geq 20 GeV", "pe");
    l->Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, "(b)");
  }

  // (c) vs pT
  c->cd(3);
  gPad->SetLeftMargin(0.17);
  auto *frC = new TH1D("frC", ";#it{p}_{T}^{jet} [GeV];Fraction of jets without Si seed", 1, 15, 40);
  frC->SetMinimum(0);
  frC->SetMaximum(0.33);
  frC->Draw("axis");
  auto *gD = note::style(toGraph(fPtD, 15, 40), note::kData);
  auto *gS = note::style(toGraph(fPtS, 15, 40), note::kSim);
  gD->Draw("pe same");
  gS->Draw("pe same");
  note::label(0.21, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{T} #it{R} = 0.4 calo jets, |#eta| < 0.7");
  {
    auto *l = note::legend(0.55, 0.50, 0.92, 0.62);
    l->AddEntry(gD, "Data", "pe");
    l->AddEntry(gS, "PYTHIA8 sim.", "pe");
    l->Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, "(c)");
  }

  note::save(c, "fig_nosi_map");
}
