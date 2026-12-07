// fig_fch.C: charged fraction f_ch = (sum pT of vertex TPC seeds in the cone - same in the perpendicular cone) / raw jet pT,
// selected jets at raw 10-15 GeV, unit area (v18 h17_fch; x = f_ch clamped to [-0.5, 2), z class c17 = raw bin * 4 + d1 + 2 d2).
// Data: d1 jets, Si-partner jets (no d1, d2), no-charged jets (no d1, no d2). Sim (PYTHIA8 jet samples only; the 20 MB jets
// carry weights ~4e3 and make spikes in a differential distribution, the +MB means are printed): d1 jets, no-d1 jets.
// root -l -b -q 'fig_fch.C+'
#include "fig_mbnosi_common.h"

using namespace mbns;

namespace
{
TH1D *proj(TH1 *h, std::vector<int> zs) { return P(h, zs, 'x'); }
void stats(const char *n, TH1D *h)
{
  const double t = h->Integral(0, h->GetNbinsX() + 1);
  const double lo = h->Integral(0, h->FindFixBin(0.1 - 1e-6)) / t;
  printf("[fch] %-22s jets %10.4g  mean %.3f  rms %.3f  frac(f_ch < 0.1) %.3f\n", n, t, h->GetMean(), h->GetRMS(), lo);
}
}  // namespace

void fig_fch()
{
  note::setStyle();
  Set S = open("/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged");
  auto *hd = get(S, 0, "h17_fch"), *hs = get(S, 1, "h17_fch"), *hm = get(S, 2, "h17_fch");
  // raw 10-15: classes 0 = no d1 no d2, 1 = d1 only, 2 = d2 only, 3 = d1 and d2
  auto *dD1 = proj(hd, {1, 3}), *dSP = proj(hd, {2}), *dNC = proj(hd, {0});
  auto *sD1 = proj(hs, {1, 3}), *sN1 = proj(hs, {0, 2});
  stats("data d1", dD1);
  stats("data Si-partner", dSP);
  stats("data no-charged", dNC);
  stats("data no-d1", proj(hd, {0, 2}));
  stats("data no-d2", proj(hd, {0, 1}));
  stats("sim jets d1", sD1);
  stats("sim jets no-d1", sN1);
  stats("sim jets no-charged", proj(hs, {0}));
  stats("sim jets no-d2", proj(hs, {0, 1}));
  stats("sim jets+MB d1", proj(hm, {1, 3}));
  stats("sim jets+MB no-d1", proj(hm, {0, 2}));
  stats("sim jets+MB no-charged", proj(hm, {0}));

  std::vector<TH1D *> hh = {dD1, dSP, dNC, sD1, sN1};
  for (auto *h : hh)
  {
    h->Rebin(5);  // 0.1
    h->Scale(1.0 / h->Integral(0, h->GetNbinsX() + 1), "width");
  }
  auto *c = note::canvas("c");
  c->SetLogy();
  c->SetRightMargin(0.07);
  auto *fr = frame(";#it{f}_{ch} = (#Sigma#it{p}_{T}^{cone}#minus#Sigma#it{p}_{T}^{perp})/#it{p}_{T}^{raw};Probability density", -0.5, 1.5, 2e-3, 5e3);
  fr->GetXaxis()->SetNdivisions(505);
  fr->Draw("axis");
  // sim as lines, data as markers
  note::style(sD1, note::kSim);
  note::style(sN1, note::kSimCA, 2);
  for (auto *h : {sD1, sN1})
  {
    h->SetLineWidth(3);
    h->Draw("hist same");
  }
  const int dr[3] = {note::kData, note::kDataCA, note::kAlt1};
  for (int i = 0; i < 3; i++)
  {
    note::style(hh[i], dr[i]);
    hh[i]->Draw("pe same");
  }
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4", "#it{p}_{T}^{raw} = 10-15 GeV");
  auto *l = note::legend(0.55, 0.63, 0.90, 0.92);
  l->SetTextSize(0.038);
  l->AddEntry(dD1, "Data Si jets", "p");
  l->AddEntry(dSP, "Data Si-partner", "p");
  l->AddEntry(dNC, "Data no-charged", "p");
  l->AddEntry(sD1, "PYTHIA8 Si jets", "l");
  l->AddEntry(sN1, "PYTHIA8 no-Si jets", "l");
  l->Draw();
  note::save(c, "fig_fch");
}
