// fig_jetsample_ratio.C: data / sim of <N tracks> (pT > 0.5 GeV, all track cuts) in the calo-jet cone vs jet pT for
// the calo-jet sample variations v5 (all jets), v6_siJet (jets with a crossing-0 Si seed), v8_fracTime (tower-based
// calo-fraction cuts + TimingCut in data) and v8 tag-and-probe jets (non-overlapping 0.8x0.8 patch E_T > 15 GeV).
//   root -l -b -q 'fig_jetsample_ratio.C+'
// Data: ana581 Jet10MBD (poly seeding). Sim: PYTHIA8 jet12/20/30/40/50 re-tracked with poly seeding, stitched as
// sum_s h_s / N_s (N_s = h_sampleNorm bin 1), as in macros/compareSeeding.C and macros/trigTurnOn.C.
// v5/v6: h_n_trk_pt05_jet (x jet pT, y count, z cut level; level 7 = all cuts), as compareSeeding.C.
// v8: h_trg_nTrk_event (all selected jets) and h_trg_nTrk_other with other patch > 15 GeV (probe), as trigTurnOn.C.
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH3.h>

#include <cmath>
#include <memory>
#include <cstdio>
#include <string>
#include <vector>

namespace fjr
{
const std::string base = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_";
const char *simS[5] = {"jet12", "jet20", "jet30", "jet40", "jet50"};
int uid = 0;

TH3 *getD(const std::string &ver, const char *n)
{
  std::unique_ptr<TFile> f(TFile::Open((base + ver + "/merged/data_Jet10MBD_ana581.root").c_str()));
  auto *h = (TH3 *) f->Get(n);
  if (!h) return nullptr;
  h = (TH3 *) h->Clone(Form("fjr_%d", uid++));
  h->SetDirectory(nullptr);
  return h;
}
TH3 *getS(const std::string &ver, const char *n)
{
  TH3 *sum = nullptr;
  for (auto *s : simS)
  {
    std::unique_ptr<TFile> f(TFile::Open((base + ver + "/merged/simPoly_" + s + "_nopileup.root").c_str()));
    if (!f || f->IsZombie()) continue;
    auto *h0 = (TH3 *) f->Get(n);
    auto *sn = (TH1 *) f->Get("h_sampleNorm");
    if (!h0 || !sn) continue;
    auto *h = (TH3 *) h0->Clone(Form("fjr_%d", uid++));
    h->SetDirectory(nullptr);
    h->Scale(1. / sn->GetBinContent(1));
    if (!sum)
      sum = h;
    else
    {
      sum->Add(h);
      delete h;
    }
  }
  return sum;
}

struct ME
{
  double m{NAN}, e{NAN};
};
// mean of y over x-bin centres in [xlo, xhi) and z-bin centres in [zlo, zhi) (z overflow included if zhi > axis max);
// error from the effective number of entries (as trigTurnOn.C mean3)
ME mean3(TH3 *h, double xlo, double xhi, double zlo, double zhi)
{
  double s0 = 0, s1 = 0, s2 = 0, v0 = 0;
  for (int ix = 1; ix <= h->GetNbinsX(); ix++)
  {
    const double x = h->GetXaxis()->GetBinCenter(ix);
    if (x < xlo || x >= xhi) continue;
    for (int iz = 0; iz <= h->GetNbinsZ() + 1; iz++)
    {
      const double z = h->GetZaxis()->GetBinCenter(iz);
      if (iz >= 1 && iz <= h->GetNbinsZ() && (z < zlo || z >= zhi)) continue;
      if ((iz == 0 && zlo > h->GetZaxis()->GetXmin()) || (iz == h->GetNbinsZ() + 1 && zhi <= h->GetZaxis()->GetXmax())) continue;
      for (int iy = 1; iy <= h->GetNbinsY(); iy++)
      {
        const double y = h->GetYaxis()->GetBinCenter(iy), c = h->GetBinContent(ix, iy, iz), e = h->GetBinError(ix, iy, iz);
        s0 += c, s1 += c * y, s2 += c * y * y, v0 += e * e;
      }
    }
  }
  ME r;
  if (s0 <= 0) return r;
  r.m = s1 / s0;
  const double neff = s0 * s0 / std::max(v0, 1e-300);
  r.e = std::sqrt(std::max(s2 / s0 - r.m * r.m, 0.0) / std::max(neff, 1.0));
  return r;
}
const std::vector<double> lo = {15, 20, 25, 30, 40}, hi = {20, 25, 30, 40, 60};
std::vector<ME> dsRatio(TH3 *d, TH3 *s, double zlo, double zhi, const char *tag)
{
  std::vector<ME> r;
  printf("%-28s", tag);
  for (size_t i = 0; i < lo.size(); i++)
  {
    ME a = mean3(d, lo[i], hi[i], zlo, zhi), b = mean3(s, lo[i], hi[i], zlo, zhi), q;
    if (a.m > 0 && b.m > 0)
    {
      q.m = a.m / b.m;
      q.e = q.m * std::hypot(a.e / a.m, b.e / b.m);
    }
    printf("  %g-%g: %.3f/%.3f=%.3f+-%.3f", lo[i], hi[i], a.m, b.m, q.m, q.e);
    r.push_back(q);
  }
  printf("\n");
  return r;
}
}  // namespace fjr

void fig_jetsample_ratio()
{
  using namespace fjr;
  note::setStyle();
  // level 7 = all track cuts in h_n_trk_pt05_jet
  auto v5 = dsRatio(getD("v5", "h_n_trk_pt05_jet"), getS("v5", "h_n_trk_pt05_jet"), 6.5, 7.5, "v5 all jets");
  auto v6 = dsRatio(getD("v6_siJet", "h_n_trk_pt05_jet"), getS("v6_siJet", "h_n_trk_pt05_jet"), 6.5, 7.5, "v6 Si-seed jets");
  auto v8n = dsRatio(getD("v8_fracTime", "h_n_trk_pt05_jet"), getS("v8_fracTime", "h_n_trk_pt05_jet"), 6.5, 7.5, "v8 cleaned (h_n_trk)");
  auto v8 = dsRatio(getD("v8_fracTime", "h_trg_nTrk_event"), getS("v8_fracTime", "h_trg_nTrk_event"), -1e9, 1e9, "v8 cleaned (h_trg_nTrk_event)");
  auto v8p = dsRatio(getD("v8_fracTime", "h_trg_nTrk_other"), getS("v8_fracTime", "h_trg_nTrk_other"), 15, 1e9, "v8 probe (other patch>15)");
  auto v7 = dsRatio(getD("v7_trig", "h_trg_nTrk_event"), getS("v7_trig", "h_trg_nTrk_event"), -1e9, 1e9, "v7 all jets (cross-check)");
  auto v7p = dsRatio(getD("v7_trig", "h_trg_nTrk_other"), getS("v7_trig", "h_trg_nTrk_other"), 15, 1e9, "v7 probe (cross-check)");

  struct Ser
  {
    std::vector<ME> *v;
    int role;
    const char *lab;
    double dx;
  };
  std::vector<Ser> ser = {{&v5, note::kData, "All jets (v5)", -0.9},
                          {&v6, note::kAlt1, "Si-seed jets (v6)", -0.3},
                          {&v8, note::kDataCA, "Calo-frac. + timing cuts (v8)", 0.3},
                          {&v8p, note::kAlt2, "Tag-and-probe jets (v8)", 0.9}};

  auto *c = note::canvas("c_jsr");
  c->cd();
  auto *fr = gPad->DrawFrame(13, 0.5, 62, 1.5);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
  fr->GetYaxis()->SetTitle("#LT#it{N}_{trk}#GT_{data} / #LT#it{N}_{trk}#GT_{sim}");
  note::hline(13, 62, 1.0);
  auto *leg = note::legend(0.40, 0.175, 0.86, 0.175 + 4 * 0.052);
  leg->SetTextSize(0.038);
  for (auto &s : ser)
  {
    auto *g = new TGraphErrors();
    for (size_t i = 0; i < lo.size(); i++)
    {
      if (!std::isfinite((*s.v)[i].m)) continue;
      const int n = g->GetN();
      g->SetPoint(n, 0.5 * (lo[i] + hi[i]) + s.dx, (*s.v)[i].m);
      g->SetPointError(n, 0, (*s.v)[i].e);
    }
    note::style(g, s.role);
    if (s.role == note::kDataCA || s.role == note::kAlt2) g->SetMarkerSize(2.1);
    g->Draw("P SAME");
    leg->AddEntry(g, s.lab, "pe");
  }
  leg->Draw();
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Calo jets anti-#it{k}_{t} #it{R} = 0.4",
              "Tracks #it{p}_{T} > 0.5 GeV, all cuts", 0.042);
  note::save(c, "fig_jetsample_ratio");
}
