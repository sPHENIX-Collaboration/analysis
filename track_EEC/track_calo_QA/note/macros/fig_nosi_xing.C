// fig_nosi_xing.C: silicon seeds (pT > 0.5 GeV) at non-zero bunch crossings in the cone of 15-20 GeV data calo jets
// without a crossing-0 Si seed, compared with data jets that have one and with the perpendicular-cone background.
// v10_noSiQA data.
//  (a) Si seeds per cone per crossing vs crossing.
//      jet cones: h_ns_siXing (class 0 = no Si seed, 1 = with Si seed, 15-20 GeV) / number of jets in the class.
//      perpendicular cone: crossing shape of h_xingCone_si (perp cone, jet pT 15-20; only available for seed pT > 0.2),
//      normalised to the pT > 0.5 non-crossing-0 yield per perp cone from h_n_si_pt05_perp (level all - level crossing 0);
//      its crossing-0 bin is the pT > 0.5 crossing-0 yield of h_n_si_pt05_perp.
//  (b) number of Si seeds pT > 0.5 at any crossing per cone: h_ns_nSiAnyX (classes 0, 1) and h_n_si_pt05_perp level all.
//      The perp cone is averaged over all 15-20 GeV jets (no split by class exists).
// root -l -b -q 'fig_nosi_xing.C+'
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH3D.h>

#include <cstdio>
#include <vector>

namespace
{
const char *kFile = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v10_noSiQA/merged/data_Jet10MBD_ana581.root";

// crossing bins: single bin at 0, 25 crossings elsewhere (the -50 and 549 bins hold the clamped tails and are dropped,
// the unset bin 550 is dropped)
std::vector<double> edges()
{
  std::vector<double> e = {-49.5, -24.5, -0.5, 0.5};
  for (double x = 25.5; x < 548; x += 25) e.push_back(x);
  e.push_back(548.5);
  return e;
}
// per-crossing yield graph from a 1-crossing-binned histogram, scaled by s, x shifted by dx
TGraphErrors *perXing(TH1 *h, double s, double dx, std::vector<double> *xing0 = nullptr)
{
  const auto e = edges();
  auto *g = new TGraphErrors();
  for (size_t i = 0; i + 1 < e.size(); i++)
  {
    const int b1 = h->FindBin(e[i] + 0.5), b2 = h->FindBin(e[i + 1] - 0.5);
    double err = 0;
    const double v = h->IntegralAndError(b1, b2, err);
    const double w = e[i + 1] - e[i];
    const int n = g->GetN();
    const double xc = 0.5 * (e[i] + e[i + 1]);
    g->SetPoint(n, xc + (w > 1 ? dx : 0), v * s / w);
    g->SetPointError(n, 0, err * s / w);
  }
  return g;
}
double mean(TH1 *h) { return h->GetMean(); }
}  // namespace

void fig_nosi_xing()
{
  note::setStyle();
  auto *f = TFile::Open(kFile);
  auto *X = f->Get<TH2>("h_ns_siXing");
  auto *A = f->Get<TH2>("h_ns_nSiAnyX");
  auto *xc = f->Get<TH3>("h_xingCone_si");
  auto *nP = f->Get<TH3>("h_n_si_pt05_perp");

  // jets per class (15-20 GeV)
  auto *a0 = A->ProjectionX("a0", 1, 1, "e"), *a1 = A->ProjectionX("a1", 2, 2, "e");
  const double nJ0 = a0->Integral(0, -1), nJ1 = a1->Integral(0, -1), nJ = nJ0 + nJ1;
  auto *x0 = X->ProjectionX("x0", 1, 1, "e"), *x1 = X->ProjectionX("x1", 2, 2, "e");

  // perp cone, pT > 0.5: per-cone multiplicity at level all and level crossing 0 (jet pT bin 15-20)
  const int jb = nP->GetXaxis()->FindBin(17.5);
  auto *pAll = nP->ProjectionY("pAll", jb, jb, 1, 1, "e");
  auto *pX0 = nP->ProjectionY("pX0", jb, jb, 2, 2, "e");
  const double perpAll = mean(pAll), perpX0 = mean(pX0), perpOOT = perpAll - perpX0, nPerp = pAll->Integral(0, -1);
  // perp cone crossing shape (pT > 0.2)
  const int zb = xc->GetZaxis()->FindBin(17.5);
  auto *p02 = xc->ProjectionX("p02", 2, 2, zb, zb, "e");
  const int bx0 = p02->FindBin(0.);
  const double p02oot = p02->Integral(0, -1) - p02->GetBinContent(bx0);
  const double sPerp = perpOOT / p02oot;  // per perp cone, pT > 0.5 equivalent

  // numbers
  auto oot = [&](TH1 *h, double n, const char *nm)
  {
    const int b0 = h->FindBin(0.), bu = h->GetNbinsX(), bl = h->FindBin(-50.), bh = h->FindBin(549.);
    const double tot = h->Integral(0, -1);
    printf("%-14s per cone: all %.3f, crossing 0 %.3f, non-zero+unset %.3f (crossing<0 %.3f, >0 %.3f, unset %.3f, clamped tails %.3f)\n", nm, tot / n,
           h->GetBinContent(b0) / n, (tot - h->GetBinContent(b0)) / n, h->Integral(1, b0 - 1) / n, h->Integral(b0 + 1, bu - 1) / n, h->GetBinContent(bu) / n,
           (h->GetBinContent(bl) + h->GetBinContent(bh)) / n);
  };
  printf("jets 15-20 GeV: no-Si %.0f, Si %.0f, all %.0f (perp cones %.0f)\n", nJ0, nJ1, nJ, nPerp);
  oot(x0, nJ0, "data no-Si");
  oot(x1, nJ1, "data Si");
  oot(p02, 1.0 / sPerp, "perp (scaled)");  // crossing-0 entry here is the pT > 0.2 one, scaled
  printf("perp cone pT>0.5 (h_n_si_pt05_perp): all %.3f, crossing 0 %.3f, non-zero+unset %.3f;  pT>0.2 non-zero per cone %.3f\n", perpAll, perpX0, perpOOT,
         p02oot / nJ);
  printf("any-crossing multiplicity means: no-Si %.3f, Si %.3f, perp %.3f;  P(0): %.3f %.3f %.3f\n", a0->GetMean(), a1->GetMean(), pAll->GetMean(),
         a0->GetBinContent(1) / nJ0, a1->GetBinContent(1) / nJ1, pAll->GetBinContent(1) / nPerp);
  // flat out-of-time per-crossing level, crossings 1..500
  {
    const int b1 = x0->FindBin(1.), b2 = x0->FindBin(500.);
    printf("per-crossing yield, crossings 1-500: no-Si %.5f, Si %.5f, perp %.5f;  crossing +1: no-Si %.5f Si %.5f perp %.5f\n", x0->Integral(b1, b2) / nJ0 / 500,
           x1->Integral(b1, b2) / nJ1 / 500, p02->Integral(b1, b2) * sPerp / 500, x0->GetBinContent(b1) / nJ0, x1->GetBinContent(b1) / nJ1, p02->GetBinContent(b1) * sPerp);
  }

  // ---------------- graphs
  auto *gN = note::style(perXing(x0, 1.0 / nJ0, -6), note::kAlt1);
  auto *gS = note::style(perXing(x1, 1.0 / nJ1, 0), note::kData);
  auto *gP = note::style(perXing(p02, sPerp, 6), note::kAlt2);
  // perp crossing-0 point: measured pT > 0.5 yield
  for (int i = 0; i < gP->GetN(); i++)
    if (std::abs(gP->GetX()[i]) < 0.6)
    {
      gP->SetPoint(i, 0, perpX0);
      gP->SetPointError(i, 0, pX0->GetMeanError());
    }
  // no-Si crossing-0 point: 1 seed in 8711 jets, draw it but as is
  // multiplicity
  auto mult = [](TH1 *h, double dx)
  {
    const double s = h->Integral(0, -1);
    auto *g = new TGraphErrors();
    for (int b = 1; b <= h->GetNbinsX(); b++)
    {
      if (h->GetBinCenter(b) > 25) break;
      if (h->GetBinContent(b) <= 0) continue;
      const int n = g->GetN();
      g->SetPoint(n, h->GetBinCenter(b) + dx, h->GetBinContent(b) / s);
      g->SetPointError(n, 0, h->GetBinError(b) / s);
    }
    return g;
  };
  auto *mN = note::style(mult(a0, -0.2), note::kAlt1);
  auto *mS = note::style(mult(a1, 0), note::kData);
  auto *mP = note::style(mult(pAll, 0.2), note::kAlt2);

  auto *c = note::canvas("c_nosi_xing", 2, 1);
  c->cd(1);
  gPad->SetLeftMargin(0.17);
  gPad->SetLogy();
  auto *fa = new TH1D("fa", ";Si-seed bunch crossing;Si seeds per cone per crossing", 1, -60, 560);
  fa->SetMinimum(5e-5);
  fa->SetMaximum(3e3);
  fa->GetXaxis()->SetNdivisions(506);
  fa->Draw("axis");
  gP->Draw("pe same");
  gS->Draw("pe same");
  gN->Draw("pe same");
  note::label(0.21, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Data, 15 < #it{p}_{T}^{jet} < 20 GeV", "Si seeds #it{p}_{T} > 0.5 GeV, #it{R} = 0.4 cone", 0.042);
  {
    auto *l = note::legend(0.52, 0.45, 0.93, 0.63);
    l->SetTextSize(0.038);
    l->AddEntry(gN, "Jet cone, no Si seed", "pe");
    l->AddEntry(gS, "Jet cone, with Si seed", "pe");
    l->AddEntry(gP, "Perpendicular cone", "pe");
    l->Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, "(a)");
  }

  c->cd(2);
  gPad->SetLeftMargin(0.17);
  auto *fb = new TH1D("fb", ";Si seeds in the cone, any crossing;Fraction of cones", 1, -0.5, 25.5);
  fb->SetMinimum(0);
  double ym = 0;
  for (auto *g : {mN, mS, mP})
    for (int i = 0; i < g->GetN(); i++) ym = std::max(ym, g->GetY()[i]);
  fb->SetMaximum(1.9 * ym);
  fb->Draw("axis");
  mP->Draw("pe same");
  mS->Draw("pe same");
  mN->Draw("pe same");
  note::label(0.21, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Data, 15 < #it{p}_{T}^{jet} < 20 GeV", "Si seeds #it{p}_{T} > 0.5 GeV, #it{R} = 0.4 cone", 0.042);
  {
    auto *l = note::legend(0.45, 0.45, 0.93, 0.63);
    l->SetTextSize(0.038);
    l->AddEntry(mN, Form("Jet cone, no Si seed (%.1f)", a0->GetMean()), "pe");
    l->AddEntry(mS, Form("Jet cone, with Si seed (%.1f)", a1->GetMean()), "pe");
    l->AddEntry(mP, Form("Perpendicular cone (%.1f)", pAll->GetMean()), "pe");
    l->Draw();
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.05);
    t.DrawLatex(0.02, 0.02, "(b)");
  }
  note::save(c, "fig_nosi_xing");
}
