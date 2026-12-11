// noteStyle.h: shared style for the figures of the track-jet internal note.
// Every figure macro in note/macros includes this file, so all figures share fonts, colours, markers and labels.
//
// Fixed role -> (colour, marker) mapping. Every series in a figure gets a DIFFERENT colour AND a DIFFERENT marker
// shape. Filled/open pairs of the same colour+shape are only allowed when the two sets are already far apart.
//   kData     data (ana581, poly seeding)                 black          full circle (20)
//   kSim      PYTHIA8 jet samples, poly re-tracked         blue  #0072B2  full square (21)
//   kSimMB    PYTHIA8 jet samples + minimum bias           orange #E69F00 full triangle up (22)
//   kDataCA   data, CA seeding (ana573)                    vermillion #D55E00 full diamond (33)
//   kSimCA    MDC2 sim, CA seeding                         green #009E73  full cross (34)
//   kAlt1     extra series                                 purple #CC79A7 full triangle down (23)
//   kAlt2     extra series                                 sky blue #56B4E9 full star (29)
//   kAlt3     extra series                                 grey #7F7F7F   open circle (24)
// Colours are the Okabe-Ito colour-blind safe set.
//
// Style: official sPHENIX style (SetsPhenixStyle), square 685x630 canvases per panel (note::canvas).
// Output: note::save(c, "name") writes ../fig/name.pdf (vector, for the note) and ../png/name.png (preview).
#pragma once
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <string>

#include "/sphenix/u/bkimelman/macros/macros/sPHENIXStyle/sPhenixStyle.h"
#include "/sphenix/u/bkimelman/macros/macros/sPHENIXStyle/sPhenixStyle.C"

namespace note
{
enum Role { kData = 0, kSim, kSimMB, kDataCA, kSimCA, kAlt1, kAlt2, kAlt3, kNRole };

inline int colour(int r)
{
  static int c[kNRole] = {0};
  if (!c[0] && !c[1])
  {
    c[kData] = TColor::GetColor("#000000");
    c[kSim] = TColor::GetColor("#0072B2");
    c[kSimMB] = TColor::GetColor("#E69F00");
    c[kDataCA] = TColor::GetColor("#D55E00");
    c[kSimCA] = TColor::GetColor("#009E73");
    c[kAlt1] = TColor::GetColor("#CC79A7");
    c[kAlt2] = TColor::GetColor("#56B4E9");
    c[kAlt3] = TColor::GetColor("#7F7F7F");
  }
  return c[r];
}
inline int marker(int r)
{
  static const int m[kNRole] = {20, 21, 22, 33, 34, 23, 29, 24};
  return m[r];
}
inline double msize(int r)
{
  // diamonds, crosses and stars look smaller at the same size
  return (r == kDataCA || r == kSimCA || r == kAlt2) ? 1.7 : 1.3;
}

template <class T>
inline T *style(T *h, int role, int lineStyle = 1)
{
  h->SetLineColor(colour(role));
  h->SetMarkerColor(colour(role));
  h->SetMarkerStyle(marker(role));
  h->SetMarkerSize(msize(role));
  h->SetLineWidth(2);
  h->SetLineStyle(lineStyle);
  return h;
}

// Official sPHENIX style (macros/sPHENIXStyle: SetsPhenixStyle) plus the note's conventions:
// square canvases (note::canvas), units in [ ], "#it{#bf{sPHENIX}} Internal" + system/energy on every plot,
// no overlapping elements. Only harmless additions on top of the official style (batch, no TH1 directory,
// x error bars kept off for markers).
inline void setStyle()
{
  gROOT->SetBatch(true);
  SetsPhenixStyle();
  gStyle->SetErrorX(0.);
  TH1::AddDirectory(false);
}
// square canvas as in sPHENIXplots.C (685 x 630 per panel); nx x ny panels
inline TCanvas *canvas(const char *name, int nx = 1, int ny = 1)
{
  auto *c = new TCanvas(name, name, 685 * nx, 630 * ny);
  if (nx * ny > 1) c->Divide(nx, ny, 0.001, 0.001);
  return c;
}

// "sPHENIX Internal" + up to two extra lines, top-left by default (NDC).
inline void label(double x = 0.19, double y = 0.88, const char *l1 = "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV",
                  const char *l2 = nullptr, const char *l3 = nullptr, double size = 0.045)
{
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  t.SetTextSize(size);
  t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  double dy = 1.2 * size;
  if (l1) t.DrawLatex(x, y - dy, l1);
  if (l2) t.DrawLatex(x, y - 2 * dy, l2);
  if (l3) t.DrawLatex(x, y - 3 * dy, l3);
}

inline TLegend *legend(double x1, double y1, double x2, double y2)
{
  auto *l = new TLegend(x1, y1, x2, y2);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextFont(42);
  l->SetTextSize(0.042);  // official style uses 0.05; reduce only when space requires
  return l;
}

inline void hline(double x1, double x2, double y = 1.0, int st = 2)
{
  TLine l;
  l.SetLineStyle(st);
  l.SetLineColor(kGray + 2);
  l.SetLineWidth(2);
  l.DrawLine(x1, y, x2, y);
}

// Upper/lower pads for a spectrum + ratio figure. Returns the two pads; c must be the current canvas.
inline void ratioPads(TCanvas *c, TPad *&up, TPad *&lo, double split = 0.32)
{
  c->cd();
  up = new TPad(Form("up_%s", c->GetName()), "", 0, split, 1, 1);
  lo = new TPad(Form("lo_%s", c->GetName()), "", 0, 0, 1, split);
  up->SetBottomMargin(0.02);
  lo->SetTopMargin(0.03);
  lo->SetBottomMargin(0.36);
  up->Draw();
  lo->Draw();
}
// scale label/title sizes of a ratio-pad histogram to the pad height
inline void ratioAxis(TH1 *r, double split = 0.32)
{
  const double f = (1 - split) / split;
  r->GetXaxis()->SetLabelSize(0.05 * f);
  r->GetXaxis()->SetTitleSize(0.05 * f);
  r->GetYaxis()->SetLabelSize(0.05 * f);
  r->GetYaxis()->SetTitleSize(0.05 * f);
  r->GetYaxis()->SetTitleOffset(1.4 / f);
  r->GetXaxis()->SetTitleOffset(1.1);
  r->GetYaxis()->SetNdivisions(505);
}

inline std::string dir()
{
  return "/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/note";
}
inline void save(TCanvas *c, const std::string &name)
{
  c->SaveAs((dir() + "/fig/" + name + ".pdf").c_str());
  c->SaveAs((dir() + "/png/" + name + ".png").c_str());
}

// Sim stitching used by every trackCaloQA plot macro: fills carry sigma_s, so sum_s h_s / N_s with
// N_s = h_sampleNorm bin 1 (v8+; for older outputs see the original macros, e.g. compareSeeding.C).
}  // namespace note
