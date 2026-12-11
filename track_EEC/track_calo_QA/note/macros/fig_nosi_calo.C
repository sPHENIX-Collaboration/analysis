// fig_nosi_calo.C: calorimeter / event properties of 15-20 GeV calo jets without a crossing-0 Si seed (pT > 0.5 GeV)
// in the cone (data), compared with data jets that have one and with poly re-tracked PYTHIA8 jets that have one.
// v10_noSiQA h_ns_* (class 0 = no Si seed 15-20 GeV, 1 = with Si seed 15-20 GeV), unit normalised as plotNoSiQA.C.
//  (a) OHCal energy fraction (h_ns_frac x)  (b) lead tower E / raw jet E (h_ns_leadFrac x)  (c) tracks in the lead vertex (h_ns_vtxNtrk)
// root -l -b -q 'fig_nosi_calo.C+'
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH3D.h>

#include <algorithm>
#include <cstdio>

namespace
{
const char *kDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v10_noSiQA/merged";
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

void fig_nosi_calo()
{
  note::setStyle();
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", kDir));
  for (int pt : {12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", kDir, pt));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }

  struct Var
  {
    const char *h;
    int rebin;
    double xlo, xhi, ymaxScale;
    const char *xt, *yt;
  };
  const Var vars[3] = {{"h_ns_frac", 1, -0.05, 1.05, 1.0, "OHCal energy fraction of the jet", "Fraction of jets / 0.05"},
                       {"h_ns_leadFrac", 2, 0, 1, 1.0, "#it{E}_{lead tower} / #it{E}_{jet}", "Fraction of jets / 0.04"},
                       {"h_ns_vtxNtrk", 2, 0, 50, 1.0, "Tracks in the primary vertex", "Fraction of jets / 2"}};
  const char *pl[3] = {"(a)", "(b)", "(c)"};

  auto *c = note::canvas("c_nosi_calo", 3, 1);
  for (int k = 0; k < 3; k++)
  {
    const Var &v = vars[k];
    TH1 *hd = gD->Get<TH1>(v.h), *hs = getS(v.h);
    TH1D *dN = projX(hd, 0), *dS = projX(hd, 1), *sS = projX(hs, 1);
    // numbers for the text
    for (auto [h, nm] : {std::pair<TH1D *, const char *>{dN, "data no-Si"}, {dS, "data Si"}, {sS, "sim Si"}})
    {
      const double t = h->Integral(0, -1);
      if (k == 0)
        printf("%-10s OHCal frac: mean %.3f, >0.6 %.3f, >0.8 %.3f\n", nm, h->GetMean(), h->Integral(h->FindBin(0.6001), -1) / t, h->Integral(h->FindBin(0.8001), -1) / t);
      if (k == 1)
      {
        auto *L = (TH3 *) (h == sS ? hs : hd);
        const int cls = h == dN ? 0 : 1;
        const double all = L->Integral(0, -1, 0, -1, cls + 1, cls + 1), oh = L->Integral(0, -1, 3, 3, cls + 1, cls + 1), em = L->Integral(0, -1, 1, 1, cls + 1, cls + 1);
        printf("%-10s lead tower: mean frac %.3f, >0.5 %.3f, in OHCal %.3f, in EMCal %.3f\n", nm, h->GetMean(), h->Integral(h->FindBin(0.5001), -1) / t, oh / all, em / all);
      }
      if (k == 2) printf("%-10s vertex tracks: mean %.2f (jets %.4g)\n", nm, h->GetMean(), t);
    }
    for (auto *h : {dN, dS, sS})
      if (v.rebin > 1) h->Rebin(v.rebin);
    auto *gN = note::style(toGraph(dN, -0.18, v.xlo, v.xhi), note::kAlt1);
    auto *gSi = note::style(toGraph(dS, 0, v.xlo, v.xhi), note::kData);
    auto *gSim = note::style(toGraph(sS, 0.18, v.xlo, v.xhi), note::kSim);

    c->cd(k + 1);
    gPad->SetLeftMargin(0.18);
    auto *fr = new TH1D(Form("fr%d", k), Form(";%s;%s", v.xt, v.yt), 1, v.xlo, v.xhi);
    fr->SetMinimum(0);
    fr->SetMaximum(2.0 * ymax({gN, gSi, gSim}));
    fr->GetXaxis()->SetNdivisions(505);
    fr->GetYaxis()->SetTitleOffset(1.6);
    fr->Draw("axis");
    gSim->Draw("pe same");
    gSi->Draw("pe same");
    gN->Draw("pe same");
    note::label(0.22, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "15 < #it{p}_{T}^{jet} < 20 GeV, |#eta^{jet}| < 0.7", nullptr, 0.042);
    auto *l = note::legend(k == 0 ? 0.22 : 0.52, 0.56, 0.93, 0.74);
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
  note::save(c, "fig_nosi_calo");
}
