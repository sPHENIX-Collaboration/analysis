// fig_mbnosi_common.h: helpers shared by fig_mb_spectrum, fig_nosi_raw, fig_nosi_tpc, fig_nosi_rate
// (MB simulation, v15, and the origin of the no-Si jets, v16). Reproduces plotV15.C / plotV16.C conventions:
// sim stitching = sum_s h_s / h_sampleNorm[1]; projections P() as in those macros.
#pragma once
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace mbns
{
const std::string kV15 = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v15";
const std::string kV16 = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v16/merged";
int uid = 0;

struct Set
{
  TFile *d{nullptr};
  std::vector<std::pair<TFile *, double>> s;  // jet samples, 1 / N
  std::pair<TFile *, double> mb{nullptr, 0};
};
inline Set open(const std::string &dir)
{
  Set S;
  S.d = TFile::Open((dir + "/data_Jet10MBD_ana581.root").c_str());
  for (int pt : {10, 12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir.c_str(), pt));
    S.s.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  auto *f = TFile::Open((dir + "/simPoly_mb_nopileup.root").c_str());
  S.mb = {f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)};
  return S;
}
// which: 0 data, 1 sim jet samples, 2 sim jets + MB, 3 MB only (weighted), 4 MB only (unweighted counts)
inline TH1 *get(Set &S, int which, const char *n)
{
  if (which == 0)
  {
    auto *h = (TH1 *) S.d->Get(n)->Clone(Form("d_%d", uid++));
    h->SetDirectory(nullptr);
    return h;
  }
  std::vector<std::pair<TFile *, double>> fs;
  if (which <= 2) fs = S.s;
  if (which >= 2) fs.push_back({S.mb.first, which == 4 ? 1.0 : S.mb.second});
  TH1 *sum = nullptr;
  for (auto &[f, w] : fs)
  {
    auto *h = (TH1 *) f->Get(n);
    if (!sum)
    {
      sum = (TH1 *) h->Clone(Form("s_%d", uid++));
      sum->SetDirectory(nullptr);
      sum->Reset();
      sum->Sumw2();
    }
    sum->Add(h, w);
  }
  return sum;
}
// sum of two histograms (pass + fail sets)
inline TH1 *add(TH1 *a, TH1 *b)
{
  auto *h = (TH1 *) a->Clone(Form("a_%d", uid++));
  h->SetDirectory(nullptr);
  h->Add(b);
  return h;
}

// 1D projection on 'x' or 'y' of a TH3 summing z classes zs, other axis restricted to bins [lo,hi] (hi<0: all)
inline TH1D *P(TH1 *h, std::vector<int> zs, char ax = 'x', int lo = 0, int hi = -1)
{
  TH1D *out = nullptr;
  if (auto *h3 = dynamic_cast<TH3 *>(h))
  {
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
  }
  else
  {
    auto *h2 = (TH2 *) h;
    for (int z : zs)
    {
      auto *p = h2->ProjectionX(Form("px_%d", uid++), z + 1, z + 1, "e");
      p->SetDirectory(nullptr);
      if (!out)
        out = p;
      else
      {
        out->Add(p);
        delete p;
      }
    }
  }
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
// a/b with binomial errors using the effective number of entries of the denominator (as plotV16.C frac)
inline TH1D *frac(TH1 *a, TH1 *b)
{
  auto *r = (TH1D *) a->Clone(Form("f_%d", uid++));
  r->SetDirectory(nullptr);
  for (int i = 1; i <= r->GetNbinsX(); i++)
  {
    const double n = b->GetBinContent(i), k = a->GetBinContent(i);
    if (n <= 0)
    {
      r->SetBinContent(i, 0);
      r->SetBinError(i, 0);
      continue;
    }
    const double f = k / n;
    const double e2 = b->GetBinError(i) * b->GetBinError(i);
    const double neff = e2 > 0 ? n * n / e2 : n;
    r->SetBinContent(i, f);
    r->SetBinError(i, std::sqrt(std::max(f * (1 - f), 1.0 / neff) / neff));
  }
  return r;
}
inline double neff(TH1 *b, int i)
{
  const double e = b->GetBinError(i);
  return e > 0 ? std::pow(b->GetBinContent(i) / e, 2) : b->GetBinContent(i);
}
// histogram -> graph at bin centres shifted by dx (fraction of the bin width if rel), skipping empty bins / bins with
// content <= ymin; x errors = 0
inline TGraphErrors *graph(TH1 *h, double dx = 0, bool rel = false, double ymin = -1e30, double xlo = -1e30, double xhi = 1e30)
{
  auto *g = new TGraphErrors();
  for (int i = 1; i <= h->GetNbinsX(); i++)
  {
    const double x = h->GetBinCenter(i);
    if (x < xlo || x > xhi) continue;
    if (h->GetBinContent(i) <= ymin || (h->GetBinContent(i) == 0 && h->GetBinError(i) == 0)) continue;
    const int k = g->GetN();
    g->SetPoint(k, x + (rel ? dx * h->GetBinWidth(i) : dx), h->GetBinContent(i));
    g->SetPointError(k, 0, h->GetBinError(i));
  }
  return g;
}
// empty frame with axis titles and ranges
inline TH1D *frame(const char *t, double x1, double x2, double y1, double y2)
{
  auto *h = new TH1D(Form("fr_%d", uid++), t, 100, x1, x2);
  h->SetDirectory(nullptr);
  h->SetMinimum(y1);
  h->SetMaximum(y2);
  h->SetStats(false);
  return h;
}
inline void text(double x, double y, const char *s, double size = 0.045, int align = 11)
{
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  t.SetTextSize(size);
  t.SetTextAlign(align);
  t.DrawLatex(x, y, s);
}
}  // namespace mbns
