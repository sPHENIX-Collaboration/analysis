// fig_seedingCommon.h: inputs and helpers shared by fig_cutflow.C, fig_seeding_jetpt.C, fig_seeding_radial.C, fig_gem.C
// (the v4/v5 seeding comparison). Definitions follow macros/compareSeeding.C exactly:
//   - sim stitched as sum_s h_s / N_s, N_s = h_sampleNorm bin 1 (fills carry sigma_s)
//   - <N> per jet = mean of the count axis (y) of h_n_<obj>_<pt>_jet (x jet pT, y count, z cut level)
//   - radial density = per-jet area density of h_dR_pt_<obj> for pT > 0.5 GeV, minus the mean density at 0.8 < dR < 1
#pragma once
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace seed
{
const std::string kBase = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/";
const char *kSamples[5] = {"jet12", "jet20", "jet30", "jet40", "jet50"};

// kPoly: ana581 all runs; kCA: ana538 (CA seeding, 2025p011, runs 795xx-797xx only); kPoly795: ana581 restricted to
// runs 795xx (run-matched to ana538). Poly sets use the v5 poly re-tracked sim, CA uses the v4 MDC2 (CA) sim.
enum Set { kPoly = 0, kCA = 1, kPoly795 = 2, kNSet = 3 };

struct Input
{
  TFile *d{nullptr};
  std::vector<std::pair<TFile *, double>> s;
};
inline Input &in(int k)
{
  static Input inp[kNSet];
  static bool init = false;
  if (!init)
  {
    init = true;
    inp[kPoly].d = TFile::Open((kBase + "trackCaloQA_v5/merged/data_Jet10MBD_ana581.root").c_str());
    inp[kCA].d = TFile::Open((kBase + "trackCaloQA_v5/merged/data_Jet10MBD_ana538.root").c_str());
    inp[kPoly795].d = TFile::Open((kBase + "trackCaloQA_v5/merged/data_Jet10MBD_ana581_run795xx.root").c_str());
    for (int k = 0; k < kNSet; k++)
    {
      for (auto *smp : kSamples)
      {
        const std::string f = kBase + (k != kCA ? "trackCaloQA_v5/merged/simPoly_" : "trackCaloQA_v4/merged/sim_") + smp + "_nopileup.root";
        auto *tf = TFile::Open(f.c_str());
        if (!tf || tf->IsZombie())
        {
          std::cout << "missing " << f << std::endl;
          continue;
        }
        auto *sn = (TH1 *) tf->Get("h_sampleNorm");
        inp[k].s.push_back({tf, sn ? sn->GetBinContent(1) : 0});
      }
    }
  }
  return inp[k];
}

inline int uid = 0;
inline std::string U() { return "sd_" + std::to_string(uid++); }
inline TH1 *clone(TH1 *h)
{
  if (!h) return nullptr;
  auto *c = (TH1 *) h->Clone(U().c_str());
  c->SetDirectory(nullptr);
  return c;
}
inline TH1 *D(int k, const std::string &n) { return clone((TH1 *) in(k).d->Get(n.c_str())); }
inline TH1 *S(int k, const std::string &n)
{
  TH1 *sum = nullptr;
  for (auto &[f, np] : in(k).s)
  {
    TH1 *h = clone((TH1 *) f->Get(n.c_str()));
    if (!h) continue;
    if (np > 0) h->Scale(1. / np);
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
inline TH1 *get(int k, bool sim, const std::string &n) { return sim ? S(k, n) : D(k, n); }

inline int bLo(const TAxis *a, double v) { return std::max(1, a->FindFixBin(v + 1e-6)); }
inline int bHi(const TAxis *a, double v) { return std::min(a->GetNbins(), a->FindFixBin(v - 1e-6)); }

// <count> per jet at level L, jets lo < pT < hi (as compareSeeding meanN)
inline double meanN(TH1 *hin, int L, double lo, double hi, double *err = nullptr)
{
  auto *h = dynamic_cast<TH3 *>(hin);
  if (!h) return NAN;
  std::unique_ptr<TH1D> p(h->ProjectionY(U().c_str(), bLo(h->GetXaxis(), lo), bHi(h->GetXaxis(), hi), L + 1, L + 1, "e"));
  if (p->GetEffectiveEntries() <= 0) return NAN;
  if (err) *err = p->GetMeanError();
  return p->GetMean();
}
inline double nJets(int k, bool sim)
{
  std::unique_ptr<TH1> h(get(k, sim, "h_nJets"));
  return h ? h->GetBinContent(1) : 0;
}
// background-subtracted area density per jet vs dR, objects pT > 0.5 (compareSeeding density())
inline TH1D *density(TH1 *hin, int L, double nj)
{
  auto *h = dynamic_cast<TH3 *>(hin);
  if (!h || nj <= 0) return nullptr;
  auto *p = h->ProjectionX(U().c_str(), bLo(h->GetYaxis(), 0.5), h->GetNbinsY(), L + 1, L + 1, "e");
  p->SetDirectory(nullptr);
  for (int i = 1; i <= p->GetNbinsX(); i++)
  {
    const double r1 = p->GetXaxis()->GetBinLowEdge(i), r2 = p->GetXaxis()->GetBinUpEdge(i), A = M_PI * (r2 * r2 - r1 * r1) * nj;
    p->SetBinContent(i, p->GetBinContent(i) / A);
    p->SetBinError(i, p->GetBinError(i) / A);
  }
  double bg = 0;
  int nb = 0;
  for (int i = p->FindBin(0.81); i <= p->FindBin(0.99); i++, nb++) bg += p->GetBinContent(i);
  if (nb) bg /= nb;
  for (int i = 1; i <= p->GetNbinsX(); i++) p->SetBinContent(i, p->GetBinContent(i) - bg);
  return p;
}

// TGraphErrors from (x, y, ey) with an x offset (to separate overlapping series), no x error bars
inline TGraphErrors *graph(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &ey, double dx, int role)
{
  auto *g = new TGraphErrors();
  for (size_t i = 0; i < x.size(); i++)
  {
    if (!std::isfinite(y[i])) continue;
    const int n = g->GetN();
    g->SetPoint(n, x[i] + dx, y[i]);
    g->SetPointError(n, 0, ey[i]);
  }
  note::style(g, role);
  return g;
}
}  // namespace seed
