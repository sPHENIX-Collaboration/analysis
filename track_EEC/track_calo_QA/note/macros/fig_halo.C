// fig_halo.C: beam-halo tests for 15-20 GeV calo jets without a crossing-0 Si seed (v11_halo, as plotNoSiQA.C drawHalo).
//  (a) OHCal towers E > 0.2 GeV in the lead tower's iphi +-1 strip outside the jet (|dieta| > 4) minus the same in a
//      control strip 16 iphi away (h_ns_stripN x - y)
//  (b) E-weighted slope of OHCal constituent tower time vs ieta (h_ns_tGrad, both jet-eta signs)
// Data no-Si (class 0), data Si (class 1), poly re-tracked PYTHIA8 with Si seed (class 1), unit normalised.
// root -l -b -q 'fig_halo.C+'
#include "noteStyle.h"
#include <cmath>


#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH3D.h>

#include <algorithm>
#include <cstdio>

namespace
{
const char *kDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v11_halo/merged";
TFile *gD = nullptr;
std::vector<std::pair<TFile *, double>> gS;
int uid = 0;

TH1 *getS(const char *n)
{
  TH1 *sum = nullptr;
  for (auto &[f, w] : gS)
  {
    auto *h = (TH1 *) f->Get(n);
    if (!sum)
    {
      sum = (TH1 *) h->Clone(Form("%s_sim", n));
      sum->SetDirectory(nullptr);
      sum->Reset();
    }
    sum->Add(h, w);
  }
  return sum;
}
// x projection of class cls (TH2: y = class, TH3: z = class)
TH1D *projX(TH1 *h, int cls)
{
  TH1D *p;
  if (auto *h3 = dynamic_cast<TH3 *>(h))
  {
    h3->GetZaxis()->SetRange(cls + 1, cls + 1);
    p = (TH1D *) h3->Project3D("x")->Clone(Form("px%d", uid++));
    h3->GetZaxis()->SetRange(0, 0);
  }
  else
    p = ((TH2 *) h)->ProjectionX(Form("px%d", uid++), cls + 1, cls + 1, "e");
  p->SetDirectory(nullptr);
  return p;
}
// unit normalised (incl. under/overflow) graph, x shifted by dx * bin width
TGraphErrors *toGraph(TH1 *h, double dx, double xlo, double xhi)
{
  const double s = h->Integral(0, h->GetNbinsX() + 1);
  auto *g = new TGraphErrors();
  for (int b = 1; b <= h->GetNbinsX(); b++)
  {
    const double x = h->GetBinCenter(b);
    if (x < xlo || x > xhi || h->GetBinContent(b) <= 0) continue;
    const int n = g->GetN();
    g->SetPoint(n, x + dx * h->GetBinWidth(b), h->GetBinContent(b) / s);
    g->SetPointError(n, 0, h->GetBinError(b) / s);
  }
  return g;
}
double ymax(std::initializer_list<TGraphErrors *> gs)
{
  double m = 0;
  for (auto *g : gs)
    for (int i = 0; i < g->GetN(); i++) m = std::max(m, g->GetY()[i] + g->GetEY()[i]);
  return m;
}
}  // namespace


// x - y of a TH3 (x jet strip, y control strip) for class cls
TH1D *diffXY(TH3 *h, int cls, int nb, double lo, double hi)
{
  auto *d = new TH1D(Form("dxy_%d", uid++), "", nb, lo, hi);
  d->SetDirectory(nullptr);
  d->Sumw2();
  for (int i = 0; i <= h->GetNbinsX() + 1; i++)
    for (int j = 0; j <= h->GetNbinsY() + 1; j++)
    {
      const double w = h->GetBinContent(i, j, cls + 1), e = h->GetBinError(i, j, cls + 1);
      if (w == 0) continue;
      const int b = d->FindBin(h->GetXaxis()->GetBinCenter(i) - h->GetYaxis()->GetBinCenter(j));
      d->SetBinContent(b, d->GetBinContent(b) + w);
      d->SetBinError(b, std::hypot(d->GetBinError(b), e));
    }
  return d;
}

void fig_halo()
{
  note::setStyle();
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", kDir));
  for (int pt : {12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", kDir, pt));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  auto *dN3 = gD->Get<TH3>("h_ns_stripN");
  auto *sN3 = (TH3 *) getS("h_ns_stripN");
  auto *dT3 = gD->Get<TH3>("h_ns_tGrad");
  auto *sT3 = (TH3 *) getS("h_ns_tGrad");

  // (a) strip - control, 15-20 GeV
  TH1D *a[3] = {diffXY(dN3, 0, 41, -20.5, 20.5), diffXY(dN3, 1, 41, -20.5, 20.5), diffXY(sN3, 1, 41, -20.5, 20.5)};
  // (b) OHCal time slope, both jet-eta signs together, 15-20 GeV
  TH1D *b[3];
  {
    TH3 *src[3] = {dT3, dT3, sT3};
    int cl[3] = {0, 1, 1};
    for (int i = 0; i < 3; i++)
    {
      b[i] = src[i]->ProjectionX(Form("tg%d", i), 1, 2, cl[i] + 1, cl[i] + 1, "e");
      b[i]->SetDirectory(nullptr);
      b[i]->Rebin(2);
    }
  }
  const char *nm[3] = {"data no-Si", "data Si", "sim Si"};
  for (int i = 0; i < 3; i++)
  {
    const double t = a[i]->Integral(0, -1);
    printf("%-10s strip-control OHCal towers: mean %.3f, P(>=3) %.4f, P(>=5) %.4f | time slope mean %.4f rms %.4f\n", nm[i], a[i]->GetMean(),
           a[i]->Integral(a[i]->FindBin(3), -1) / t, a[i]->Integral(a[i]->FindBin(5), -1) / t, b[i]->GetMean(), b[i]->GetRMS());
  }
  for (int cls : {2, 3})
  {
    auto *d = diffXY(dN3, cls, 41, -20.5, 20.5), *s = diffXY(sN3, cls, 41, -20.5, 20.5);
    printf(">=20 class %d: data mean %.3f, sim mean %.3f\n", cls, d->GetMean(), s->GetMean());
  }
  {
    auto *s0 = diffXY(sN3, 0, 41, -20.5, 20.5);
    printf("sim no-Si 15-20 strip-control mean %.3f\n", s0->GetMean());
  }

  auto *c = note::canvas("c_halo", 2, 1);
  const char *pl[2] = {"(a)", "(b)"};
  for (int k = 0; k < 2; k++)
  {
    c->cd(k + 1);
    gPad->SetLeftMargin(0.18);
    gPad->SetLogy();
    TH1D **h = k ? b : a;
    const double dx = k ? 0.004 : 0.18;
    auto *gN = note::style(toGraph(h[0], -dx / h[0]->GetBinWidth(1), -1e9, 1e9), note::kAlt1);
    auto *gSi = note::style(toGraph(h[1], 0, -1e9, 1e9), note::kData);
    auto *gSim = note::style(toGraph(h[2], dx / h[2]->GetBinWidth(1), -1e9, 1e9), note::kSim);
    auto *fr = k ? new TH1D("frb", ";Fitted OHCal slope d#it{t}/d#it{i}_{#eta} [samples/tower];Fraction of jets / 0.02", 1, -0.4, 0.4)
                 : new TH1D("fra", ";OHCal towers: lead i#phi strip #minus control;Fraction of jets", 1, -12.5, 12.5);
    fr->SetMinimum(k ? 1e-4 : 1e-5);
    fr->SetMaximum(k ? 1e4 : 1e5);
    fr->GetYaxis()->SetTitleOffset(1.6);
    fr->GetXaxis()->SetNdivisions(505);
    fr->Draw("axis");
    gSim->Draw("pe same");
    gSi->Draw("pe same");
    gN->Draw("pe same");
    note::label(0.22, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "15 < #it{p}_{T}^{jet} < 20 GeV, |#eta^{jet}| < 0.7", nullptr, 0.042);
    auto *l = note::legend(0.22, 0.585, 0.7, 0.765);
    l->SetTextSize(0.038);
    l->AddEntry(gN, "Data, no Si seed", "pe");
    l->AddEntry(gSi, "Data, with Si seed", "pe");
    l->AddEntry(gSim, "PYTHIA8, with Si seed", "pe");
    l->Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, pl[k]);
  }
  note::save(c, "fig_halo");
}
