// figTile_common.h: file access and projection helpers shared by the positive-track / OHCal-tile figures
// (fig_dphi_charge, fig_raw_spectrum, fig_iso_centroid, fig_tile). Same conventions as macros/plotV12-14.C:
// sim = sum over simPoly_jet{10,12,20,30,40,50} of h / N_s, N_s = h_sampleNorm bin 1 (fills carry sigma_s).
#pragma once
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace tile
{
inline std::string mergedDir(int v)
{
  return Form("/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v%d/merged", v);
}
struct Samples
{
  TFile *d = nullptr;
  std::vector<std::pair<TFile *, double>> s;
};
inline Samples open(int v)
{
  Samples o;
  o.d = TFile::Open((mergedDir(v) + "/data_Jet10MBD_ana581.root").c_str());
  std::vector<int> pts = {12, 20, 30, 40, 50};
  if (v >= 13) pts.insert(pts.begin(), 10);
  for (int pt : pts)
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", mergedDir(v).c_str(), pt));
    o.s.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  return o;
}
inline int uid = 0;
inline TH1 *get(const Samples &S, bool sim, const char *n)
{
  if (!sim)
  {
    auto *h = (TH1 *) S.d->Get(n);
    if (!h) printf("missing data %s\n", n);
    return h;
  }
  TH1 *sum = nullptr;
  for (auto &[f, w] : S.s)
  {
    auto *h = (TH1 *) f->Get(n);
    if (!h)
    {
      printf("missing sim %s\n", n);
      return nullptr;
    }
    if (!sum)
    {
      sum = (TH1 *) h->Clone(Form("%s_sim%d", n, uid++));
      sum->SetDirectory(nullptr);
      sum->Reset();
    }
    sum->Add(h, w);
  }
  return sum;
}
// 1D projection of a TH3 on 'x' or 'y', summing z classes zs (bin = value + 1), other axis restricted to [lo, hi]
inline TH1D *P(TH3 *h3, std::vector<int> zs, char ax = 'x', int lo = 0, int hi = -1)
{
  TH1D *out = nullptr;
  TAxis *o = ax == 'x' ? h3->GetYaxis() : h3->GetXaxis();
  if (hi >= 0) o->SetRange(lo, hi);
  for (int z : zs)
  {
    h3->GetZaxis()->SetRange(z + 1, z + 1);
    auto *p = (TH1D *) h3->Project3D(ax == 'x' ? "xe" : "ye");
    if (!out)
    {
      out = (TH1D *) p->Clone(Form("p_%d", uid++));
      out->SetDirectory(nullptr);
    }
    else
      out->Add(p);
  }
  h3->GetZaxis()->SetRange(0, 0);
  o->SetRange(0, 0);
  return out;
}
inline double I3(TH3 *h, std::vector<int> zs, int x1 = 0, int x2 = -1, int y1 = 0, int y2 = -1)
{
  if (x2 < 0) x2 = h->GetNbinsX() + 1;
  if (y2 < 0) y2 = h->GetNbinsY() + 1;
  double s = 0;
  for (int z : zs) s += h->Integral(x1, x2, y1, y2, z + 1, z + 1);
  return s;
}
// statistical error of a weighted TH3 integral
inline double E3(TH3 *h, std::vector<int> zs, int x1 = 0, int x2 = -1, int y1 = 0, int y2 = -1)
{
  if (x2 < 0) x2 = h->GetNbinsX() + 1;
  if (y2 < 0) y2 = h->GetNbinsY() + 1;
  double s2 = 0;
  for (int z : zs)
  {
    double e = 0;
    h->IntegralAndError(x1, x2, y1, y2, z + 1, z + 1, e);
    s2 += e * e;
  }
  return std::sqrt(s2);
}
// jet classes c = si + 2 role (role 0 = all). k 0 inclusive, 1 Si, 2 no Si
inline std::vector<int> cls(int k, int role = 0)
{
  if (k == 0) return {2 * role, 2 * role + 1};
  if (k == 1) return {2 * role + 1};
  return {2 * role};
}
}  // namespace tile
