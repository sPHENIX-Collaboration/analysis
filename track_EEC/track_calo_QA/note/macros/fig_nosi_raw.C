// fig_nosi_raw.C: fraction of selected jets with no crossing-0 Si seed (pT > 0.5) in the R = 0.4 cone vs raw jet pT:
// data, sim jet samples, sim jets + MB. Inclusive sample = v15 pass + fail sets (h12_spFrac, role "all", z 0 = no Si,
// z 1 = Si; summed over the lead class). Cross-check: v16 (single instance, cut off) printed.
// root -l -b -q 'fig_nosi_raw.C+'
#include "fig_mbnosi_common.h"

using namespace mbns;

void fig_nosi_raw()
{
  note::setStyle();
  Set Sp = open(kV15 + "/pass/merged"), Sf = open(kV15 + "/fail/merged");
  TH1D *f[3];
  TH1D *fp[3];
  for (int w = 0; w < 3; w++)
  {
    auto *h = add(get(Sp, w, "h12_spFrac"), get(Sf, w, "h12_spFrac"));
    auto *a = P(h, {0}, 'x'), *b = P(h, {0, 1}, 'x');
    f[w] = frac(a, b);
    auto *hp = get(Sp, w, "h12_spFrac");
    fp[w] = frac(P(hp, {0}, 'x'), P(hp, {0, 1}, 'x'));
    for (int i = 1; i <= 5; i++)
      printf("[noSi] %-12s raw %2.0f-%2.0f: all %.3f +- %.3f (Neff %.0f) | pass only %.3f\n", w == 0 ? "data" : (w == 1 ? "sim jets" : "sim jets+MB"), b->GetBinLowEdge(i), b->GetBinLowEdge(i + 1), f[w]->GetBinContent(i), f[w]->GetBinError(i), neff(b, i), fp[w]->GetBinContent(i));
  }
  // MB raw counts (unweighted)
  {
    auto *mp = (TH3 *) Sp.mb.first->Get("h12_spFrac"), *mf = (TH3 *) Sf.mb.first->Get("h12_spFrac");
    for (int i = 1; i <= 5; i++)
    {
      const double ns = (I3(mp, {0}, i, i) + I3(mf, {0}, i, i)) / 4.19734e10, nt = (I3(mp, {0, 1}, i, i) + I3(mf, {0, 1}, i, i)) / 4.19734e10;
      printf("[MB] raw bin %d: MB jets %.1f, no-Si %.1f\n", i, nt, ns);
    }
  }
  // v16 cross-check (inclusive by construction, MB = 200 of the 1000 jobs)
  {
    Set S6 = open(kV16);
    for (int w = 0; w < 2; w++)
    {
      auto *h = get(S6, w, "h12_spFrac");
      auto *r = frac(P(h, {0}, 'x'), P(h, {0, 1}, 'x'));
      printf("[v16] %s:", w ? "sim jets" : "data");
      for (int i = 1; i <= 5; i++) printf(" %.3f", r->GetBinContent(i));
      printf("\n");
    }
  }

  auto *c = note::canvas("c");
  c->SetLogy();
  auto *fr = frame(";#it{p}_{T}^{raw} [GeV];Fraction of jets without a crossing-0 Si seed", 10, 60, 1e-3, 5);
  fr->Draw("axis");
  const int roles[3] = {note::kData, note::kSim, note::kSimMB};
  const double dx[3] = {0, -0.5, 0.5};  // GeV
  TGraphErrors *g[3];
  for (int w = 0; w < 3; w++)
  {
    g[w] = note::style(graph(f[w], 0, false, 0), roles[w]);
    for (int i = 0; i < g[w]->GetN(); i++) g[w]->SetPointX(i, g[w]->GetPointX(i) + dx[w]);
    g[w]->Draw("p same");
  }
  note::label(0.42, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}| < 0.7", "#it{p}_{T}^{raw} #geq 10 GeV, |#it{z}_{vtx}| < 10 cm");
  auto *l = note::legend(0.20, 0.19, 0.70, 0.33);
  l->AddEntry(g[0], "Data", "p");
  l->AddEntry(g[1], "PYTHIA8 jet samples", "p");
  l->AddEntry(g[2], "PYTHIA8 jet samples + MB (20 MB jets)", "p");
  l->Draw();
  note::save(c, "fig_nosi_raw");
}
