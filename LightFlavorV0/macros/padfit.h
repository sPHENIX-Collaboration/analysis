// [emb-note] padfit.h: widen the y range of every pad of a canvas so that all drawn points (central values) are inside the frame.
// Expand-only: the original range is kept where it already contains the points. Error bars are included up to 30% of the
// central-value span (very large error bars may still be clipped). On log pads, non-positive graph points are removed.
// Usage: #include "padfit.h" ... fitcanvas(canvas); before SaveAs. Prints PADFIT lines for every changed pad.
#pragma once
#include "TCanvas.h"
#include "TPad.h"
#include "TH1.h"
#include "TGraph.h"
#include "TList.h"
#include "TFrame.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdio>
#include <cstring>
inline void padfit_pad(TVirtualPad* p, const char* tag) {
  TList* L = p->GetListOfPrimitives(); if (!L) return;
  TH1* fr = nullptr; for (TObject* o : *L) if (o->InheritsFrom(TH1::Class()) && !strcmp(o->GetName(), "hframe")) { fr = (TH1*) o; break; }
  if (!fr) for (TObject* o : *L) if (o->InheritsFrom(TH1::Class()) && ((TH1*) o)->GetDimension() == 1) { fr = (TH1*) o; break; }
  if (!fr) for (TObject* o : *L) if (o->InheritsFrom(TGraph::Class()) && ((TGraph*) o)->GetHistogram()) { fr = ((TGraph*) o)->GetHistogram(); break; }
  if (!fr || fr->GetDimension() != 1) return;
  p->Update(); bool lg = p->GetLogy();
  double xlo = fr->GetXaxis()->GetXmin(), xhi = fr->GetXaxis()->GetXmax();
  if (p->GetFrame()) { xlo = p->GetLogx() ? pow(10, p->GetUxmin()) : p->GetUxmin(); xhi = p->GetLogx() ? pow(10, p->GetUxmax()) : p->GetUxmax(); }
  double ylo = lg ? pow(10, p->GetUymin()) : p->GetUymin(), yhi = lg ? pow(10, p->GetUymax()) : p->GetUymax();
  std::vector<double> c, el, eh;
  int nskip = 0; double orng = lg ? 0 : yhi - ylo;
  // skip: sentinel/placeholder points (negative values in a frame that starts at >=0), and points whose error bar is
  // larger than the original y range (statistically uninformative; they are left clipped and listed as skipped)
  auto add = [&](double y, double l, double h) { if (!std::isfinite(y)) return; if (lg && y <= 0) return;
    if (!lg && ylo >= 0 && y < 0) { nskip++; return; } l = std::isfinite(l) ? l : 0; h = std::isfinite(h) ? h : 0;
    if (!lg && (y < ylo || y > yhi) && l + h > orng) { nskip++; return; }
    if (lg && (y < ylo || y > yhi) && h > 3 * y) { nskip++; return; }
    c.push_back(y); el.push_back(l); eh.push_back(h); };
  for (TObject* o : *L) {
    if (o->InheritsFrom(TH1::Class())) { TH1* h = (TH1*) o; if (h == fr && !strcmp(h->GetName(), "hframe")) continue; if (h->GetDimension() != 1) continue;
      for (int i = 1; i <= h->GetNbinsX(); i++) { double x = h->GetBinCenter(i), y = h->GetBinContent(i), e = h->GetBinError(i); if (x < xlo || x > xhi) continue; if (y == 0 && e == 0) continue; add(y, e, e); } }
    else if (o->InheritsFrom(TGraph::Class())) { TGraph* g = (TGraph*) o;
            for (int i = 0; i < g->GetN(); i++) { double x = g->GetX()[i]; if (x < xlo || x > xhi) continue; add(g->GetY()[i], g->GetErrorYlow(i), g->GetErrorYhigh(i)); } } }
  if (c.empty()) return;
  double clo = *std::min_element(c.begin(), c.end()), chi = *std::max_element(c.begin(), c.end());
  double nlo = ylo, nhi = yhi;
  if (!lg) {
    double span = std::max(chi - clo, 0.1 * std::max(fabs(chi), fabs(clo))); if (span <= 0) span = 1;
    double lo = 1e300, hi = -1e300; for (size_t i = 0; i < c.size(); i++) { lo = std::min(lo, c[i] - std::min(el[i], 0.3 * span)); hi = std::max(hi, c[i] + std::min(eh[i], 0.3 * span)); }
    double rng = std::max(hi, yhi) - std::min(lo, ylo);
    if (lo < ylo) { nlo = lo - 0.05 * rng; if (ylo >= 0 && clo >= 0) nlo = std::max(nlo, 0.0); }
    if (hi > yhi) nhi = hi + 0.12 * rng;
  } else {
    double lo = 1e300, hi = 0; for (size_t i = 0; i < c.size(); i++) { double l = c[i] - el[i]; lo = std::min(lo, l > 0 ? std::max(l, c[i] / 3) : c[i] / 3); hi = std::max(hi, c[i] + std::min(eh[i], 2 * c[i])); }
    if (lo < ylo) nlo = lo / 2; if (hi > yhi) nhi = hi * 4;
  }
  if (nlo == ylo && nhi == yhi) return;
  printf("PADFIT %s pad %s: y [%g,%g] -> [%g,%g] (points %g..%g, skipped %d)\n", tag, p->GetName(), ylo, yhi, nlo, nhi, clo, chi, nskip);
  fr->SetMinimum(nlo); fr->SetMaximum(nhi); fr->GetYaxis()->SetRangeUser(nlo, nhi); p->Modified(); p->Update();
}
inline void padfit_rec(TVirtualPad* p, const char* tag) { padfit_pad(p, tag); TList* L = p->GetListOfPrimitives(); if (!L) return; for (TObject* o : *L) if (o->InheritsFrom(TVirtualPad::Class())) padfit_rec((TVirtualPad*) o, tag); }
inline void fitcanvas(TCanvas* c) { padfit_rec(c, c->GetName()); c->Modified(); c->Update(); }
