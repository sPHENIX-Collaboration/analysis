// fig_nosi_classes.C: the two classes of jets without a crossing-0 Si seed (d1) vs raw jet pT (v18):
// (a) Si-partner jets (no d1, but a vertex TPC seed paired at crossing 0 in the cone, d2),
// (b) no-charged jets (no d1, no d2).
// Counts from h17_fch (one fill per selected jet; z class c17 = raw bin * 4 + d1 + 2 d2; raw bins 10-15, 15-20, 20-30, >= 30).
// Data: Clopper-Pearson 68% intervals. Sim: weighted binomial variance, ((1-f)^2 S2_pass + f^2 S2_fail) / n^2, so the large
// weights of the 20 MB jets enter the sim + MB errors.
// root -l -b -q 'fig_nosi_classes.C+'
#include "fig_mbnosi_common.h"

#include <TEfficiency.h>
#include <TGraphAsymmErrors.h>

using namespace mbns;

namespace
{
struct Cnt
{
  double n, e2;
};
Cnt cnt(TH3 *h, int c)
{
  double e = 0;
  const double n = h->IntegralAndError(0, h->GetNbinsX() + 1, 0, h->GetNbinsY() + 1, c + 1, c + 1, e);
  return {n, e * e};
}
}  // namespace

void fig_nosi_classes()
{
  note::setStyle();
  Set S = open("/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged");
  const char *kSet[3] = {"data", "sim jets", "sim jets+MB"};
  const char *kPb[4] = {"10-15", "15-20", "20-30", ">=30"};
  // g[cls][set], cls 0 = Si-partner (c17 = pb*4+2), 1 = no-charged (pb*4+0)
  TGraphAsymmErrors *g[2][3];
  auto *hMBw = (TH3 *) get(S, 3, "h17_fch"), *hMBn = (TH3 *) get(S, 4, "h17_fch");  // MB weighted / sigma-weighted fills
  const double sigMB = ((TH1 *) S.mb.first->Get("h_sampleNorm"))->GetBinContent(2) * S.mb.second;  // fill weight per MB jet
  auto nMB = [&](int z) { return cnt(hMBn, z).n / sigMB; };
  const double dx[3] = {-0.18, 0, 0.18};
  for (int w = 0; w < 3; w++)
  {
    auto *h = (TH3 *) get(S, w, "h17_fch");
    for (int k = 0; k < 2; k++) g[k][w] = new TGraphAsymmErrors();
    for (int pb = 0; pb < 4; pb++)
    {
      Cnt c[4];
      double n = 0, n2 = 0;
      for (int i = 0; i < 4; i++)
      {
        c[i] = cnt(h, pb * 4 + i);
        n += c[i].n;
        n2 += c[i].e2;
      }
      for (int k = 0; k < 2; k++)
      {
        const Cnt a = c[k == 0 ? 2 : 0];
        const double f = a.n / n;
        double el, eh;
        if (w == 0)
        {
          el = f - TEfficiency::ClopperPearson(n, a.n, 0.682689, false);
          eh = TEfficiency::ClopperPearson(n, a.n, 0.682689, true) - f;
        }
        else
        {
          el = eh = std::sqrt((1 - f) * (1 - f) * a.e2 + f * f * (n2 - a.e2)) / n;
          if (w == 2)
          {
            // MB jets in this raw bin: if none of them is in the class, add the one-sided 68% Poisson upper limit (1.14
            // jets) at the MB per-jet weight
            double mw = 0, mn = 0;
            for (int i = 0; i < 4; i++) mw += cnt(hMBw, pb * 4 + i).n, mn += nMB(pb * 4 + i);
            const double mk = nMB(pb * 4 + (k == 0 ? 2 : 0));
            if (k == 0) printf("[MB] raw %-5s: %.0f MB jets (weight %.3g each), no-charged %.0f, Si-partner %.0f\n", kPb[pb], mn, mn > 0 ? mw / mn : 0, nMB(pb * 4), nMB(pb * 4 + 2));
            if (mn > 0 && mk == 0) eh = std::hypot(eh, 1.14 * (mw / mn) / n);
          }
          el = std::min(el, 0.95 * f);  // log scale
        }
        const int p = g[k][w]->GetN();
        g[k][w]->SetPoint(p, pb + 0.5 + dx[w], f);
        g[k][w]->SetPointError(p, 0, 0, el, eh);
        printf("[%s] %-12s raw %-5s: jets %9.4g (Neff %8.0f)  frac %.4f -%.4f +%.4f\n", k ? "no-charged" : "Si-partner", kSet[w], kPb[pb], n, n2 > 0 ? n * n / n2 : 0, f, el, eh);
      }
    }
  }

  auto *c = note::canvas("c", 2, 1);
  const char *yt[2] = {"Fraction of jets: Si-partner", "Fraction of jets: no-charged"};
  const double ylo[2] = {5e-4, 1e-3}, yhi[2] = {1.5, 1.5};
  const int roles[3] = {note::kData, note::kSim, note::kSimMB};
  const char *bl[4] = {"10-15", "15-20", "20-30", "#geq 30"};
  for (int k = 0; k < 2; k++)
  {
    c->cd(k + 1);
    gPad->SetLogy();
    auto *fr = frame(Form(";#it{p}_{T}^{raw} [GeV];%s", yt[k]), 0, 4, ylo[k], yhi[k]);
    fr->SetBins(4, 0, 4);
    for (int i = 0; i < 4; i++) fr->GetXaxis()->SetBinLabel(i + 1, bl[i]);
    fr->GetXaxis()->SetLabelSize(0.06);
    fr->GetXaxis()->SetLabelOffset(0.01);
    fr->SetMinimum(ylo[k]);
    fr->SetMaximum(yhi[k]);
    fr->Draw("axis");
    for (int w = 0; w < 3; w++)
    {
      note::style(g[k][w], roles[w]);
      g[k][w]->Draw("p same");
    }
    note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}| < 0.7");
    if (k == 1)
    {
      auto *l = note::legend(0.20, 0.19, 0.70, 0.33);
      l->AddEntry(g[k][0], "Data", "p");
      l->AddEntry(g[k][1], "PYTHIA8 jet samples", "p");
      l->AddEntry(g[k][2], "PYTHIA8 jet samples + MB", "p");
      l->Draw();
    }
  }
  note::save(c, "fig_nosi_classes");
}
