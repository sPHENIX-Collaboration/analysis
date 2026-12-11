/*
 * drawTrackCaloQA.C: every trackCaloQA histogram, data vs simulation (reco and truth), in one PDF
 * with a bookmark per page.
 *
 *   root -b -q 'drawTrackCaloQA.C+("sim_jet12.root,sim_jet20.root,...", "data.root", "trackCaloQA_plots.pdf")'
 *
 * Inputs are the hadd'ed outputs (hadd_trackCaloQA.sh makes them); either may be empty.
 * Simulation: one file per jet sample. The fills already carry sigma_s [pb], so the samples are
 * stitched as sum_s h_s / N_s with N_s = events processed (h_sampleNorm bin 1).
 * Normalisation: means (<N>, <sum pT>, ...) need none; distributions are unit-area shapes,
 * "per jet" (divided by the selected jets) or "per event" (divided by the selected events).
 * Markers / colours: data black circles, sim reco red triangles, truth blue line (truth particles around truth
 * jets), green line (truth particles around the reco calo jet axis). Open markers / dashed lines
 * are the perpendicular cone or the negative charge where noted.
 */
#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TPaveText.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace tcqa
{
const int kNObj = 4;
const char *objName[kNObj] = {"trk", "tpc", "si", "match"};
const char *objTitle[kNObj] = {"tracks", "TPC seeds", "silicon seeds", "matched seeds"};
const int nLvlObj[kNObj] = {8, 3, 3, 3};
const int kNPt = 3;
const char *ptName[kNPt] = {"pt02", "pt05", "pt10"};
const char *ptTitle[kNPt] = {"p_{T} > 0.2 GeV", "p_{T} > 0.5 GeV", "p_{T} > 1.0 GeV"};
const char *ptPlain[kNPt] = {"pT>0.2", "pT>0.5", "pT>1.0"};
const double ptCut[kNPt] = {0.2, 0.5, 1.0};
const char *regName[3] = {"toward", "trans", "away"};
const char *regTitle[3] = {"toward", "transverse", "away"};
const char *vtxName[2] = {"lead", "sub"};
const char *effVar[5] = {"pt", "eta", "phi", "vtxZ", "dRjet"};
const char *effTitle[5] = {"truth p_{T} [GeV]", "truth #eta", "truth #phi", "truth vertex z [cm]", "#DeltaR to closest truth jet"};
const int lvlCol[8] = {kBlack, kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kBlue + 2, kMagenta + 1, kGray + 2};
const int ptCol[kNPt] = {kBlack, kRed + 1, kAzure + 2};
const int smpCol[8] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kViolet + 1, kMagenta + 2, kCyan + 2, kGray + 2};
const int cData = kBlack, cSim = kRed + 1, cTruth = kAzure + 2, cTruthCalo = kGreen + 2;
const double jetLo = 15, jetHi = 70;

struct Sample
{
  TFile *f{nullptr};
  std::string label;
  double nProc{0};
  double xsec{0};
};
std::vector<Sample> sims;
TFile *fData = nullptr;
std::map<std::string, TH1 *> simCache, dataCache;
TCanvas *can = nullptr;
TPad *mainPad = nullptr;
std::string pdfName, pageBookmark;
int nPages = 0;
int uid = 0;

std::string U() { return "tcqa_" + std::to_string(uid++); }
bool hasSim() { return !sims.empty(); }
bool hasData() { return fData != nullptr; }

//____________________________________________________________ input
TH1 *fromFile(TFile *f, const std::string &n) { return f ? dynamic_cast<TH1 *>(f->Get(n.c_str())) : nullptr; }

TH1 *cloneOf(const TH1 *h)
{
  if (!h) return nullptr;
  auto *c = (TH1 *) h->Clone(U().c_str());
  c->SetDirectory(nullptr);
  return c;
}

TH1 *D(const std::string &n)
{
  auto it = dataCache.find(n);
  if (it != dataCache.end()) return it->second;
  return dataCache[n] = cloneOf(fromFile(fData, n));
}

// one simulation sample, sigma-weighted per event processed
TH1 *Ssample(size_t i, const std::string &n)
{
  TH1 *c = cloneOf(fromFile(sims[i].f, n));
  if (c && sims[i].nProc > 0) c->Scale(1. / sims[i].nProc);
  return c;
}

// stitched simulation
TH1 *S(const std::string &n)
{
  auto it = simCache.find(n);
  if (it != simCache.end()) return it->second;
  TH1 *sum = nullptr;
  for (size_t i = 0; i < sims.size(); i++)
  {
    TH1 *c = Ssample(i, n);
    if (!c) continue;
    if (!sum)
      sum = c;
    else
    {
      sum->Add(c);
      delete c;
    }
  }
  return simCache[n] = sum;
}
TH2 *D2(const std::string &n) { return dynamic_cast<TH2 *>(D(n)); }
TH2 *S2(const std::string &n) { return dynamic_cast<TH2 *>(S(n)); }

double bin(TH1 *h, int b) { return h ? h->GetBinContent(b) : 0; }
double nJetsD() { return bin(D("h_nJets"), 1); }
double nJetsS() { return bin(S("h_nJets"), 1); }
double nJetsT() { return bin(S("h_tNJets"), 1); }
double nEvtD() { return bin(D("h_evtCutflow"), 5); }
double nEvtS() { return bin(S("h_evtCutflow"), 5); }

//____________________________________________________________ level labels
std::string lvlLab(int o, int L)
{
  static std::map<int, std::vector<std::string>> labs;
  if (!labs.count(o))
  {
    TH1 *h = S(std::string("h_pt_lvl_") + objName[o]);
    if (!h) h = D(std::string("h_pt_lvl_") + objName[o]);
    std::vector<std::string> v;
    for (int i = 0; i < 8; i++)
    {
      std::string s = h ? h->GetYaxis()->GetBinLabel(i + 1) : "";
      v.push_back(s.empty() ? Form("level %d", i) : s);
    }
    labs[o] = v;
  }
  return labs[o][L];
}
void labelLvl(TH1 *h, int o, int nL)
{
  for (int i = 0; i < nL; i++) h->GetXaxis()->SetBinLabel(i + 1, lvlLab(o, i).c_str());
}

//____________________________________________________________ projections
// 2D (x, y) of a TH3 at level bin L (0-based), all levels for L < 0. Level fills are cumulative.
TH2D *zSlice(TH1 *in, int L)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h) return nullptr;
  if (L >= 0)
    h->GetZaxis()->SetRange(L + 1, L + 1);
  else
    h->GetZaxis()->SetRange(1, h->GetNbinsZ());
  auto *p = dynamic_cast<TH2D *>(h->Project3D("yxe"));
  h->GetZaxis()->SetRange(0, 0);
  if (!p) return nullptr;
  p->SetName(U().c_str());
  p->SetDirectory(nullptr);
  return p;
}

int binLo(const TAxis *a, double v) { return std::isnan(v) ? 1 : std::max(1, a->FindFixBin(v + 1e-9)); }
int binHi(const TAxis *a, double v) { return std::isnan(v) ? a->GetNbins() : std::min(a->GetNbins(), a->FindFixBin(v - 1e-9)); }

TH1D *projX(TH2 *h, double ylo = NAN, double yhi = NAN)
{
  if (!h) return nullptr;
  auto *p = h->ProjectionX(U().c_str(), binLo(h->GetYaxis(), ylo), binHi(h->GetYaxis(), yhi), "e");
  p->SetDirectory(nullptr);
  return p;
}
TH1D *projY(TH2 *h, double xlo = NAN, double xhi = NAN)
{
  if (!h) return nullptr;
  auto *p = h->ProjectionY(U().c_str(), binLo(h->GetXaxis(), xlo), binHi(h->GetXaxis(), xhi), "e");
  p->SetDirectory(nullptr);
  return p;
}
// mean of y vs x (y restricted to [ylo, yhi])
TH1D *profX(TH2 *h, double ylo = NAN, double yhi = NAN)
{
  if (!h) return nullptr;
  std::unique_ptr<TProfile> p(h->ProfileX(U().c_str(), binLo(h->GetYaxis(), ylo), binHi(h->GetYaxis(), yhi)));
  auto *r = p->ProjectionX(U().c_str());
  r->SetDirectory(nullptr);
  return r;
}
// mean of x vs y
TH1D *profY(TH2 *h, double xlo = NAN, double xhi = NAN)
{
  if (!h) return nullptr;
  std::unique_ptr<TProfile> p(h->ProfileY(U().c_str(), binLo(h->GetXaxis(), xlo), binHi(h->GetXaxis(), xhi)));
  auto *r = p->ProjectionX(U().c_str());
  r->SetDirectory(nullptr);
  return r;
}
// standard deviation of y vs x
TH1D *rmsX(TH2 *h, double ylo = NAN, double yhi = NAN)
{
  if (!h) return nullptr;
  auto *r = h->ProjectionX(U().c_str());
  r->Reset();
  r->SetDirectory(nullptr);
  for (int i = 1; i <= h->GetNbinsX(); i++)
  {
    std::unique_ptr<TH1D> py(h->ProjectionY(U().c_str(), i, i));
    py->GetXaxis()->SetRange(binLo(py->GetXaxis(), ylo), binHi(py->GetXaxis(), yhi));
    if (py->GetEffectiveEntries() < 10) continue;
    r->SetBinContent(i, py->GetStdDev());
    r->SetBinError(i, py->GetStdDevError());
  }
  return r;
}
// h / by (unit area when by <= 0), optionally divided by the bin width
TH1 *norm(TH1 *h, double by = -1, bool width = false)
{
  TH1 *c = cloneOf(h);
  if (!c) return nullptr;
  const double s = by > 0 ? by : c->Integral();
  if (s > 0) c->Scale(1. / s, width ? "width" : "");
  return c;
}
TH1 *normRange(TH1 *h, double lo, double hi)
{
  if (!h) return nullptr;
  return norm(h, h->Integral(binLo(h->GetXaxis(), lo), binHi(h->GetXaxis(), hi)));
}
TH1 *perJet(TH1 *h, double nj, bool width = true) { return nj > 0 ? norm(h, nj, width) : nullptr; }
TH1 *ratio(TH1 *n, TH1 *d, bool binom = true)
{
  if (!n || !d) return nullptr;
  TH1 *r = cloneOf(n);
  r->Divide(n, d, 1, 1, binom ? "B" : "");
  return r;
}
TH1 *sum2(TH1 *a, TH1 *b)
{
  if (!a || !b) return nullptr;
  TH1 *r = cloneOf(a);
  r->Add(b);
  return r;
}
// mean of the y projection of each level slice (x in [xlo, xhi]) as a histogram over levels
TH1D *meanVsLevel(TH1 *h3, int o, double xlo, double xhi)
{
  if (!dynamic_cast<TH3 *>(h3)) return nullptr;
  const int nL = nLvlObj[o];
  auto *r = new TH1D(U().c_str(), "", nL, -0.5, nL - 0.5);
  r->SetDirectory(nullptr);
  labelLvl(r, o, nL);
  for (int L = 0; L < nL; L++)
  {
    std::unique_ptr<TH2D> s(zSlice(h3, L));
    std::unique_ptr<TH1D> py(projY(s.get(), xlo, xhi));
    if (!py || py->GetEffectiveEntries() <= 0) continue;
    r->SetBinContent(L + 1, py->GetMean());
    r->SetBinError(L + 1, py->GetMeanError());
  }
  return r;
}
// a constant (truth reference) over the level axis
TH1D *flatVsLevel(TH1 *h, int o)
{
  if (!h || h->GetEffectiveEntries() <= 0) return nullptr;
  const int nL = nLvlObj[o];
  auto *r = new TH1D(U().c_str(), "", nL, -0.5, nL - 0.5);
  r->SetDirectory(nullptr);
  labelLvl(r, o, nL);
  for (int L = 0; L < nL; L++) r->SetBinContent(L + 1, h->GetMean());
  return r;
}

//____________________________________________________________ drawing
struct Cv
{
  TH1 *h;
  std::string lab;
  int col;
  int mk;
  int ls;
  std::string opt;
};
Cv cD(TH1 *h, const std::string &lab = "data", int mk = 20) { return {h, lab, cData, mk, 1, "PE"}; }
Cv cS(TH1 *h, const std::string &lab = "sim reco", int mk = 22) { return {h, lab, cSim, mk, 1, "PE"}; }
Cv cT(TH1 *h, const std::string &lab = "truth", int ls = 1) { return {h, lab, cTruth, 1, ls, "HIST"}; }
Cv cTc(TH1 *h, const std::string &lab = "truth, calo axis", int ls = 1) { return {h, lab, cTruthCalo, 1, ls, "HIST"}; }
Cv cL(TH1 *h, const std::string &lab, int col, int mk, const std::string &opt = "PE", int ls = 1) { return {h, lab, col, mk, ls, opt}; }

void padTitle(const std::string &t)
{
  TLatex l;
  l.SetNDC();
  l.SetTextFont(42);
  l.SetTextSize(0.05);
  l.DrawLatex(gPad->GetLeftMargin(), 1 - gPad->GetTopMargin() + 0.025, t.c_str());
}

void overlay(std::vector<Cv> cs, const std::string &title, const std::string &xt, const std::string &yt, bool logy = false,
             double xlo = 0, double xhi = 0, double ylo = NAN, double yhi = NAN, bool logx = false)
{
  cs.erase(std::remove_if(cs.begin(), cs.end(), [](const Cv &c) { return c.h == nullptr; }), cs.end());
  if (cs.empty())
  {
    padTitle(title + "   [no input]");
    return;
  }
  TH1 *ref = cs[0].h;
  if (xlo >= xhi)
  {
    xlo = ref->GetXaxis()->GetXmin();
    xhi = ref->GetXaxis()->GetXmax();
  }
  double mx = -1e300, mn = 1e300, mnPos = 1e300;
  for (auto &c : cs)
  {
    for (int i = 1; i <= c.h->GetNbinsX(); i++)
    {
      const double x = c.h->GetXaxis()->GetBinCenter(i);
      if (x < xlo || x > xhi) continue;
      const double v = c.h->GetBinContent(i), e = c.h->GetBinError(i);
      if (v == 0 && e == 0) continue;
      mx = std::max(mx, v + e);
      mn = std::min(mn, v - e);
      if (v > 0) mnPos = std::min(mnPos, v);
    }
  }
  if (mx < -1e299)
  {
    mx = 1;
    mn = 0;
  }
  double lo, hi;
  if (logy)
  {
    if (mx <= 0) mx = 1;
    if (mnPos > 1e299) mnPos = mx * 1e-3;
    lo = mnPos * 0.5;
    hi = mx * std::pow(mx / lo, 0.4);
  }
  else
  {
    lo = mn < 0 ? mn - 0.1 * (mx - mn) : 0;
    hi = mx + 0.5 * (mx - lo);
    if (hi <= lo) hi = lo + 1;
  }
  if (!std::isnan(ylo)) lo = ylo;
  if (!std::isnan(yhi)) hi = yhi;

  gPad->SetLogy(logy);
  gPad->SetLogx(logx);
  TH1 *fr = cloneOf(ref);
  fr->Reset("ICES");
  fr->SetTitle("");
  fr->SetStats(false);
  fr->GetXaxis()->SetRangeUser(xlo, xhi);
  fr->SetMinimum(lo);
  fr->SetMaximum(hi);
  fr->GetXaxis()->SetTitle(xt.c_str());
  fr->GetYaxis()->SetTitle(yt.c_str());
  fr->Draw("AXIS");

  int nLab = 0;
  for (auto &c : cs) nLab += !c.lab.empty();
  const int nCol = nLab > 5 ? 2 : 1;
  const double x2 = 1 - gPad->GetRightMargin() - 0.01, y2 = 1 - gPad->GetTopMargin() - 0.01;
  auto *leg = new TLegend(x2 - (nCol == 2 ? 0.62 : 0.42), y2 - 0.055 * std::ceil(nLab / (double) nCol), x2, y2);
  leg->SetNColumns(nCol);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(nCol == 2 ? 0.035 : 0.04);
  for (auto &c : cs)
  {
    TAttLine *al;
    TAttMarker *am;
    TObject *obj;
    if (c.opt.find("P") != std::string::npos)
    {
      // points as a graph, so empty bins are not drawn at zero
      auto *g = new TGraphErrors();
      for (int i = 1; i <= c.h->GetNbinsX(); i++)
      {
        const double x = c.h->GetXaxis()->GetBinCenter(i), v = c.h->GetBinContent(i), e = c.h->GetBinError(i);
        if ((v == 0 && e == 0) || x < xlo || x > xhi || (logy && v <= 0)) continue;
        const int n = g->GetN();
        g->SetPoint(n, x, v);
        g->SetPointError(n, 0.5 * c.h->GetXaxis()->GetBinWidth(i), e);
      }
      g->Draw("P SAME");
      al = g;
      am = g;
      obj = g;
    }
    else
    {
      TH1 *h = cloneOf(c.h);
      h->SetStats(false);
      h->SetFillStyle(0);
      h->Draw((c.opt + " SAME").c_str());
      al = h;
      am = h;
      obj = h;
    }
    al->SetLineColor(c.col);
    al->SetLineStyle(c.ls);
    al->SetLineWidth(c.opt.find("HIST") != std::string::npos ? 2 : 1);
    am->SetMarkerColor(c.col);
    am->SetMarkerStyle(c.mk);
    am->SetMarkerSize(c.mk == 22 || c.mk == 26 || c.mk == 23 || c.mk == 32 ? 1.15 : 0.9);
    if (!c.lab.empty()) leg->AddEntry(obj, c.lab.c_str(), c.opt.find("P") != std::string::npos ? "pe" : "l");
  }
  if (nLab) leg->Draw();
  padTitle(title);
}

void draw2D(TH1 *h, const std::string &title, bool logz = true, double xlo = 0, double xhi = 0, double ylo = 0, double yhi = 0,
            double zmin = NAN, double zmax = NAN)
{
  if (!h)
  {
    padTitle(title + "   [no input]");
    return;
  }
  TH1 *c = cloneOf(h);
  c->SetTitle("");
  c->SetStats(false);
  if (xlo < xhi) c->GetXaxis()->SetRangeUser(xlo, xhi);
  if (ylo < yhi) c->GetYaxis()->SetRangeUser(ylo, yhi);
  if (!std::isnan(zmin)) c->SetMinimum(zmin);
  if (!std::isnan(zmax)) c->SetMaximum(zmax);
  gPad->SetRightMargin(0.15);
  gPad->SetLogz(logz && c->GetMaximum() > 0);
  c->Draw("COLZ");
  padTitle(title);
}

// data / sim of two unit-normalised 2D maps
TH1 *ratio2D(TH1 *d, TH1 *s)
{
  if (!d || !s || d->Integral() <= 0 || s->Integral() <= 0) return nullptr;
  TH1 *dn = norm(d), *sn = norm(s);
  dn->Divide(sn);
  return dn;
}

void line(double x1, double y1, double x2, double y2, int style = 2)
{
  auto *l = new TLine(x1, y1, x2, y2);
  l->SetLineStyle(style);
  l->SetLineColor(kGray + 2);
  l->Draw();
}

//____________________________________________________________ pages
void grid(int n, int &nx, int &ny)
{
  if (n <= 1) nx = ny = 1;
  else if (n == 2) { nx = 2; ny = 1; }
  else if (n == 3) { nx = 3; ny = 1; }
  else if (n == 4) { nx = 2; ny = 2; }
  else if (n <= 6) { nx = 3; ny = 2; }
  else if (n <= 8) { nx = 4; ny = 2; }
  else if (n == 9) { nx = 3; ny = 3; }
  else if (n == 10) { nx = 5; ny = 2; }
  else { nx = 4; ny = (n + 3) / 4; }
}
void page(const std::string &title, const std::string &bookmark, int nx, int ny)
{
  can->Clear();
  can->cd();
  auto *tp = new TPad(U().c_str(), "", 0, 0.955, 1, 1);
  tp->Draw();
  mainPad = new TPad(U().c_str(), "", 0, 0, 1, 0.955);
  mainPad->Draw();
  tp->cd();
  TLatex l;
  l.SetNDC();
  l.SetTextFont(62);
  l.SetTextSize(0.5);
  l.DrawLatex(0.01, 0.3, title.c_str());
  mainPad->Divide(nx, ny, 0.002, 0.002);
  pageBookmark = bookmark;
}
void pageN(const std::string &title, const std::string &bookmark, int n)
{
  int nx, ny;
  grid(n, nx, ny);
  page(title, bookmark, nx, ny);
}
void cd(int i) { mainPad->cd(i); }
// TPad::Print searches the whole option string for format names: a bookmark containing "tex" or
// "svg" (e.g. "Vertex") switches the output to TeX / SVG and crashes. Break those up.
std::string safeBookmark(std::string b)
{
  for (const std::string &bad : {"tex", "Tex", "TEX", "svg", "SVG"})
  {
    for (size_t p = b.find(bad); p != std::string::npos; p = b.find(bad, p)) b.insert(p + 1, "-");
  }
  return b;
}
void flush()
{
  can->cd();
  can->Print(pdfName.c_str(), ("Title:" + safeBookmark(pageBookmark)).c_str());
  nPages++;
}

std::string hn(const std::string &pre, int o, int c, const std::string &suf)
{
  return "h_" + pre + "_" + objName[o] + "_" + ptName[c] + "_" + suf;
}

struct StitchQ
{
  const char *n, *t, *xt;
  double lo, hi;
  bool sum;
};
struct QualVar
{
  const char *n, *xt, *bm;
  bool logy;
  double lo, hi;
};
struct NameTitle
{
  const char *n, *yt;
};

//____________________________________________________________ overview
void titlePage(const std::string &simFiles, const std::string &dataFile)
{
  page("trackCaloQA: data vs simulation (reco and truth)", "Overview", 1, 1);
  cd(1);
  auto *pt = new TPaveText(0.03, 0.03, 0.97, 0.97, "NDC");
  pt->SetTextAlign(12);
  pt->SetTextFont(42);
  pt->SetTextSize(0.024);
  pt->SetFillColor(0);
  pt->SetBorderSize(0);
  pt->AddText("#bf{Data}");
  if (hasData())
  {
    pt->AddText(Form("   %s", dataFile.c_str()));
    TH1 *cf = D("h_evtCutflow");
    pt->AddText(Form("   events: %.0f processed, %.0f selected (MBD |z|, lead crossing-0 vertex |z|, calo jet > 15 GeV); %.0f selected calo jets",
                     bin(cf, 1), bin(cf, 5), nJetsD()));
  }
  else
    pt->AddText("   none");
  pt->AddText("#bf{Simulation} (PYTHIA8 jet samples, no pileup; stitched as #Sigma_{s} #sigma_{s} h_{s} / N_{s})");
  if (!hasSim()) pt->AddText("   none");
  for (size_t i = 0; i < sims.size(); i++)
  {
    const double w = sims[i].xsec > 0 ? sims[i].xsec : 1;
    TH1 *sn = fromFile(sims[i].f, "h_sampleNorm");
    TH1 *cf = fromFile(sims[i].f, "h_evtCutflow");
    TH1 *nj = fromFile(sims[i].f, "h_nJets");
    pt->AddText(Form("   %s: #sigma = %.4g pb, %.0f events processed, %.0f pass the sample cuts, %.0f selected, %.0f selected calo jets",
                     sims[i].label.c_str(), sims[i].xsec, sims[i].nProc, bin(sn, 3), bin(cf, 5) / w, bin(nj, 1) / w));
  }
  pt->AddText("#bf{Legend}: data = black points, sim reco = red squares, truth = blue line (charged primaries around truth jets),");
  pt->AddText("   green line = charged primaries around the reco calo jet axis. Open markers / dashed lines: perpendicular cone or negative charge.");
  pt->AddText("#bf{Normalisation}: <...> are means; distributions are unit area, per jet or per event as labelled. Levels are cumulative cuts.");
  std::string lt = "Cut levels, tracks: ", ls = "Cut levels, seeds: ";
  for (int L = 0; L < nLvlObj[0]; L++) lt += (L ? " | " : "") + lvlLab(0, L);
  for (int L = 0; L < nLvlObj[1]; L++) ls += (L ? " | " : "") + lvlLab(1, L);
  pt->AddText(lt.c_str());
  pt->AddText(ls.c_str());
  pt->Draw();
  (void) simFiles;
  flush();
}

void pagesStitching()
{
  if (!hasSim()) return;
  pageN("Sample stitching: per-sample contributions (#sigma-weighted per event processed)", "Sample stitching", 6);
  const std::vector<StitchQ> qs = {{"h_leadTruthJetPt", "leading truth jet, all events", "p_{T}^{lead truth jet} [GeV]", 0, 100, false},
                             {"h_leadTruthJetPt_acc", "leading truth jet, passing sample cuts", "p_{T}^{lead truth jet} [GeV]", 0, 100, true},
                             {"h_leadRawRecoJetPt_acc", "leading uncalibrated reco jet, passing sample cuts", "p_{T}^{lead raw jet} [GeV]", 0, 100, true},
                             {"h_jetPt", "selected calibrated calo jets", "p_{T}^{jet} [GeV]", 0, 70, true},
                             {"h_tJetPt", "selected truth jets", "p_{T}^{truth jet} [GeV]", 0, 70, true}};
  for (size_t k = 0; k < qs.size(); k++)
  {
    cd(k + 1);
    std::vector<Cv> cs;
    for (size_t i = 0; i < sims.size(); i++) cs.push_back(cL(Ssample(i, qs[k].n), sims[i].label, smpCol[i % 8], 1, "HIST"));
    if (qs[k].sum) cs.push_back(cL(S(qs[k].n), "sum", kBlack, 20));
    overlay(cs, qs[k].t, qs[k].xt, "#sigma-weighted [pb]", true, qs[k].lo, qs[k].hi);
  }
  cd(6);
  {
    // fraction of each sample's events surviving the sample cuts
    auto *h = new TH1D(U().c_str(), "", sims.size(), -0.5, sims.size() - 0.5);
    h->SetDirectory(nullptr);
    for (size_t i = 0; i < sims.size(); i++)
    {
      TH1 *sn = fromFile(sims[i].f, "h_sampleNorm");
      if (sims[i].nProc > 0) h->SetBinContent(i + 1, bin(sn, 3) / sims[i].nProc);
      h->GetXaxis()->SetBinLabel(i + 1, sims[i].label.c_str());
    }
    overlay({cL(h, "", kBlack, 20, "P")}, "fraction of events passing the sample cuts", "", "fraction", false, 0, 0, 0, 1.1);
  }
  flush();
}

void pagesEvents()
{
  pageN("Event selection and vertices (unit area unless noted)", "Events and vtx", 8);
  cd(1);
  {
    TH1 *d = D("h_evtCutflow"), *s = S("h_evtCutflow");
    overlay({cD(norm(d, bin(d, 1))), cS(norm(s, bin(s, 1)))}, "reco event selection (cumulative)", "", "fraction of events", true);
  }
  cd(2);
  overlay({cD(norm(D("h_nVtx_all"))), cS(norm(S("h_nVtx_all")))}, "track vertices, any crossing", "vertices", "", true);
  cd(3);
  overlay({cD(norm(D("h_nVtx_xing0"))), cS(norm(S("h_nVtx_xing0"))), cT(norm(S("h_tNVtx")), "truth primary vertices")},
          "crossing-0 vertices", "vertices", "", true);
  cd(4);
  overlay({cD(norm(D("h_vtxZ"))), cS(norm(S("h_vtxZ")))}, "lead crossing-0 vertex", "z [cm]", "", false, -12, 12);
  cd(5);
  overlay({cD(norm(D("h_vtx_dz_lead_sub"))), cS(norm(S("h_vtx_dz_lead_sub")))}, "lead - sub-lead crossing-0 vertex", "#Deltaz [cm]", "", true);
  cd(6);
  overlay({cD(norm(projX(D2("h_vtxNtrk_lead_sub")))), cS(norm(projX(S2("h_vtxNtrk_lead_sub"))))}, "tracks in the lead vertex", "tracks", "", true, -0.5, 100.5);
  cd(7);
  overlay({cD(norm(projY(D2("h_vtxNtrk_lead_sub")))), cS(norm(projY(S2("h_vtxNtrk_lead_sub"))))}, "tracks in the sub-lead vertex (0 = none)", "tracks", "", true, -0.5, 100.5);
  cd(8);
  overlay({cD(norm(D("h_mbdQsum"))), cS(norm(S("h_mbdQsum")))}, "MBD charge sum, selected events", "Q_{N} + Q_{S}", "", true);
  flush();

  page("Vertex maps (top: data, bottom: simulation)", "Vtx maps", 3, 2);
  cd(1);
  draw2D(D("h_vtxXY"), "data: lead crossing-0 vertex x-y");
  cd(4);
  draw2D(S("h_vtxXY"), "sim: lead crossing-0 vertex x-y");
  cd(2);
  draw2D(D("h_vtxZ_mbdZ"), "data: MBD z vs lead vertex z");
  cd(5);
  draw2D(S("h_vtxZ_mbdZ"), "sim: MBD z vs lead vertex z");
  cd(3);
  draw2D(D("h_vtxNtrk_lead_sub"), "data: tracks in sub-lead vs lead vertex", true, -0.5, 60.5, -0.5, 60.5);
  cd(6);
  draw2D(S("h_vtxNtrk_lead_sub"), "sim: tracks in sub-lead vs lead vertex", true, -0.5, 60.5, -0.5, 60.5);
  flush();

  pageN("Vertex the tower jets were built with (read from the raw jet container)", "Jet z vtx", 6);
  cd(1);
  overlay({cD(norm(D("h_jetVtx_has"))), cS(norm(S("h_jetVtx_has")))}, "jets built with a vertex (bin 2) or z = 0 (bin 1)", "", "fraction of events", false, 0, 0, 0, 1.3);
  cd(6);
  overlay({cD(norm(D("h_jetVtx_dzMbd"))), cS(norm(S("h_jetVtx_dzMbd")))}, "z_{jet vtx} - z_{MBD}", "#Deltaz [cm]", "fraction of events", true);
  cd(2);
  overlay({cD(norm(D("h_jetVtx_dz"))), cS(norm(S("h_jetVtx_dz")))}, "z_{jet vtx} - z_{lead xing-0 vtx}", "#Deltaz [cm]", "fraction of events", true);
  cd(3);
  overlay({cD(profX(D2("h_dEta_jetVtxDz"))), cS(profX(S2("h_dEta_jetVtxDz")))}, "tracks p_{T} > 0.5 in lead vertex, |#Delta#phi| < 0.4",
          "z_{jet vtx} - z_{lead} [cm]", "<#eta - #eta_{jet}>", false);
  cd(4);
  draw2D(D("h_dEta_jetVtxDz"), "data: #Delta#eta vs jet-vertex offset");
  cd(5);
  draw2D(S("h_dEta_jetVtxDz"), "sim: #Delta#eta vs jet-vertex offset");
  flush();

  pageN("Selected calo jets (p_{T} > 15 GeV, |#eta| < 0.7) and truth jets", "Calo jets", 8);
  cd(1);
  overlay({cD(normRange(D("h_jetPt"), jetLo, jetHi)), cS(normRange(S("h_jetPt"), jetLo, jetHi)), cT(normRange(S("h_tJetPt"), jetLo, jetHi), "truth jets")},
          "jet p_{T} (unit area above 15 GeV)", "p_{T}^{jet} [GeV]", "", true, 0, 70);
  cd(2);
  overlay({cD(norm(projX(D2("h_jetEtaPhi")))), cS(norm(projX(S2("h_jetEtaPhi")))), cT(norm(projX(S2("h_tJetEtaPhi"))), "truth jets")}, "jet #eta", "#eta", "", false);
  cd(3);
  overlay({cD(norm(projY(D2("h_jetEtaPhi")))), cS(norm(projY(S2("h_jetEtaPhi")))), cT(norm(projY(S2("h_tJetEtaPhi"))), "truth jets")}, "jet #phi", "#phi", "", false);
  cd(4);
  overlay({cD(profX(D2("h_jetEta_vtxZ"))), cS(profX(S2("h_jetEta_vtxZ")))}, "<jet #eta> vs lead vertex z", "z [cm]", "<#eta^{jet}>", false);
  cd(5);
  draw2D(D("h_jetEtaPhi"), "data: calo jet #eta-#phi", false);
  cd(6);
  draw2D(S("h_jetEtaPhi"), "sim: calo jet #eta-#phi", false);
  cd(7);
  overlay({cD(profX(D2("h_jetEta_mbdZ"))), cS(profX(S2("h_jetEta_mbdZ")))}, "<jet #eta> vs MBD z", "z_{MBD} [cm]", "<#eta^{jet}>", false);
  cd(8);
  draw2D(ratio2D(D("h_jetEtaPhi"), S("h_jetEtaPhi")), "data / sim, unit-area #eta-#phi maps", false, 0, 0, 0, 0, 0, 2);
  flush();
}

//____________________________________________________________ the requested per-jet counts
void pagesCounts(int o, int c)
{
  const int nL = nLvlObj[o];
  const std::string tag = std::string(objTitle[o]) + ", " + ptTitle[c];
  const std::string bm = std::string(objTitle[o]) + " " + ptPlain[c];
  for (const std::string q : {"n", "sumPt"})
  {
    const bool isN = q == "n";
    const std::string qt = isN ? "N" : "#Sigma p_{T}";
    const std::string qy = isN ? "<N>" : "<#Sigma p_{T}> [GeV]";
    std::vector<TH2D *> dj(nL), dp(nL), sj(nL), sp(nL);
    for (int L = 0; L < nL; L++)
    {
      dj[L] = zSlice(D(hn(q, o, c, "jet")), L);
      dp[L] = zSlice(D(hn(q, o, c, "perp")), L);
      sj[L] = zSlice(S(hn(q, o, c, "jet")), L);
      sp[L] = zSlice(S(hn(q, o, c, "perp")), L);
    }
    TH2 *tj = S2("h_t_" + q + "_" + ptName[c] + "_jet"), *tpp = S2("h_t_" + q + "_" + ptName[c] + "_perp");

    pageN(tag + ": <" + qt + "> per jet vs jet p_{T}, jet cone (full) and perpendicular cone (open / dashed)", bm + " - mean " + q + " vs jet pT", nL);
    for (int L = 0; L < nL; L++)
    {
      cd(L + 1);
      overlay({cD(profX(dj[L]), "data jet"), cD(profX(dp[L]), "data perp", 24), cS(profX(sj[L]), "sim jet"), cS(profX(sp[L]), "sim perp", 26),
               cT(profX(tj), "truth jet"), cT(profX(tpp), "truth perp", 2)},
              lvlLab(o, L), "p_{T}^{jet} [GeV]", qy, false, jetLo, jetHi);
    }
    flush();

    pageN(tag + ": " + qt + " per jet, 15 < p_{T}^{jet} < 70 GeV (unit area)", bm + " - " + q + " distribution", nL);
    for (int L = 0; L < nL; L++)
    {
      cd(L + 1);
      overlay({cD(norm(projY(dj[L], jetLo, jetHi)), "data jet"), cD(norm(projY(dp[L], jetLo, jetHi)), "data perp", 24),
               cS(norm(projY(sj[L], jetLo, jetHi)), "sim jet"), cS(norm(projY(sp[L], jetLo, jetHi)), "sim perp", 26),
               cT(norm(projY(tj, jetLo, jetHi)), "truth jet"), cT(norm(projY(tpp, jetLo, jetHi)), "truth perp", 2)},
              lvlLab(o, L), isN ? "N in cone" : "#Sigma p_{T} in cone [GeV]", "fraction of jets", true, isN ? -0.5 : 0, isN ? 40.5 : 40);
    }
    flush();
  }

  pageN(tag + ": <#Sigma p_{T} / p_{T}^{jet}> in the jet cone", bm + " - charged fraction", nL);
  TH2 *tf = S2(std::string("h_t_chFrac_") + ptName[c]);
  for (int L = 0; L < nL; L++)
  {
    cd(L + 1);
    const std::string n = std::string("h_chFrac_") + objName[o] + "_" + ptName[c];
    overlay({cD(profX(zSlice(D(n), L))), cS(profX(zSlice(S(n), L))), cT(profX(tf), "truth (truth jets)")}, lvlLab(o, L), "p_{T}^{jet} [GeV]",
            "<#Sigma p_{T} / p_{T}^{jet}>", false, jetLo, jetHi);
  }
  flush();

  // toward / transverse / away of the leading jet, at three levels
  const std::vector<int> sel = o == 0 ? std::vector<int>{0, 2, nLvlObj[0] - 1} : std::vector<int>{0, 1, 2};
  page(tag + ": <N> per event in the toward / transverse / away regions of the leading calo jet", bm + " - regions", 3, 3);
  for (int g = 0; g < 3; g++)
  {
    const std::string n = std::string("h_nRegion_") + objName[o] + "_" + ptName[c] + "_" + regName[g];
    TH2 *t = S2(std::string("h_t_nRegion_") + ptName[c] + "_" + regName[g]);
    for (int k = 0; k < 3; k++)
    {
      cd(g * 3 + k + 1);
      overlay({cD(profX(zSlice(D(n), sel[k]))), cS(profX(zSlice(S(n), sel[k]))), cT(profX(t), "truth (lead truth jet)")},
              std::string(regTitle[g]) + ", " + lvlLab(o, sel[k]), "p_{T}^{lead jet} [GeV]", "<N>", false, jetLo, jetHi);
    }
  }
  flush();
}

void pageLevelSummary(int o)
{
  pageN(std::string(objTitle[o]) + ": means vs cut level, 15 < p_{T}^{jet} < 70 GeV (points: data circles, sim triangles; dashed: truth)",
        std::string(objTitle[o]) + " - summary vs level", 4);
  int k = 0;
  for (const std::string q : {"n", "sumPt"})
  {
    for (const std::string cone : {"jet", "perp"})
    {
      cd(++k);
      std::vector<Cv> cs;
      for (int c = 0; c < kNPt; c++)
      {
        cs.push_back(cL(meanVsLevel(D(hn(q, o, c, cone)), o, jetLo, jetHi), std::string("data ") + ptTitle[c], ptCol[c], 20));
        cs.push_back(cL(meanVsLevel(S(hn(q, o, c, cone)), o, jetLo, jetHi), std::string("sim ") + ptTitle[c], ptCol[c], 22));
        cs.push_back(cL(flatVsLevel(projY(S2("h_t_" + q + "_" + ptName[c] + "_" + cone), jetLo, jetHi), o), "truth", ptCol[c], 1, "HIST", 2));
      }
      overlay(cs, cone + " cone", "", q == "n" ? "<N>" : "<#Sigma p_{T}> [GeV]", false);
    }
  }
  flush();
}

void pagesVtxAssoc(int o)
{
  const int nL = nLvlObj[o];
  const std::string bm = std::string(objTitle[o]) + " - in vtx";
  page(std::string(objTitle[o]) + " in the lead (top) / sub-lead (bottom) crossing-0 vertex vs cut level; truth: charged primaries |#eta|<1.1 of that truth vertex",
       bm + " - mean", 3, 2);
  for (int v = 0; v < 2; v++)
  {
    TH2 *t = S2(std::string("h_t_nInVtx_") + vtxName[v]);
    for (int c = 0; c < kNPt; c++)
    {
      cd(v * 3 + c + 1);
      const std::string n = std::string("h_nInVtx_") + objName[o] + "_" + ptName[c] + "_" + vtxName[v];
      overlay({cD(profX(D2(n))), cS(profX(S2(n))), cT(flatVsLevel(projY(t, c, c), o), "truth")},
              std::string(vtxName[v]) + " vertex, " + ptTitle[c], "", "<N>", false, -0.5, nL - 0.5);
    }
  }
  flush();

  page(std::string(objTitle[o]) + " in the lead (top) / sub-lead (bottom) vertex at '" + lvlLab(o, nL - 1) + "' (unit area; sub-lead: events that have one)",
       bm + " - distribution", 3, 2);
  for (int v = 0; v < 2; v++)
  {
    TH2 *t = S2(std::string("h_t_nInVtx_") + vtxName[v]);
    for (int c = 0; c < kNPt; c++)
    {
      cd(v * 3 + c + 1);
      const std::string n = std::string("h_nInVtx_") + objName[o] + "_" + ptName[c] + "_" + vtxName[v];
      overlay({cD(norm(projY(D2(n), nL - 1, nL - 1))), cS(norm(projY(S2(n), nL - 1, nL - 1))), cT(norm(projY(t, c, c)), "truth")},
              std::string(vtxName[v]) + " vertex, " + ptTitle[c], "N", "", true, -0.5, 80.5);
    }
  }
  flush();
}

//____________________________________________________________ geometry around the jet axis
void pagesGeometry(int o)
{
  const int nL = nLvlObj[o], Lf = nL - 1;
  const std::string on = objName[o], ot = objTitle[o];
  const double njD = nJetsD(), njS = nJetsS(), njT = nJetsT();

  pageN(ot + " p_{T} > 0.5 GeV around the calo jet axis: #Delta#eta vs #Delta#phi", ot + " - deta dphi maps", 6);
  cd(1);
  draw2D(zSlice(D("h_dEtaDPhi_" + on), 0), "data, " + lvlLab(o, 0));
  cd(2);
  draw2D(zSlice(D("h_dEtaDPhi_" + on), Lf), "data, " + lvlLab(o, Lf));
  cd(3);
  draw2D(S("h_t_dEtaDPhi"), "truth charged primaries around truth jets");
  cd(4);
  draw2D(zSlice(S("h_dEtaDPhi_" + on), 0), "sim, " + lvlLab(o, 0));
  cd(5);
  draw2D(zSlice(S("h_dEtaDPhi_" + on), Lf), "sim, " + lvlLab(o, Lf));
  cd(6);
  draw2D(ratio2D(zSlice(D("h_dEtaDPhi_" + on), Lf), zSlice(S("h_dEtaDPhi_" + on), Lf)), "data / sim (unit area), " + lvlLab(o, Lf), false, 0, 0, 0, 0, 0, 2);
  flush();

  for (int ax = 0; ax < 2; ax++)
  {
    const std::string what = ax == 0 ? "#Delta#phi for |#Delta#eta| < 0.4" : "#Delta#eta for |#Delta#phi| < 0.4";
    pageN(ot + " p_{T} > 0.5 GeV: " + what + ", per jet", ot + (ax == 0 ? " - dphi" : " - deta") + " per jet", nL);
    TH2 *t = S2("h_t_dEtaDPhi");
    TH1 *tr = perJet(ax == 0 ? projX(t, -0.4, 0.4) : projY(t, -0.4, 0.4), njT);
    for (int L = 0; L < nL; L++)
    {
      cd(L + 1);
      TH2D *d = zSlice(D("h_dEtaDPhi_" + on), L), *s = zSlice(S("h_dEtaDPhi_" + on), L);
      TH1 *dd = perJet(ax == 0 ? projX(d, -0.4, 0.4) : projY(d, -0.4, 0.4), njD);
      TH1 *ss = perJet(ax == 0 ? projX(s, -0.4, 0.4) : projY(s, -0.4, 0.4), njS);
      overlay({cD(dd), cS(ss), cT(tr, "truth (truth jets)")}, lvlLab(o, L), ax == 0 ? "#phi - #phi_{jet}" : "#eta - #eta_{jet}", ax == 0 ? "1/N_{jet} dN/d#Delta#phi" : "1/N_{jet} dN/d#Delta#eta", false);
    }
    flush();
  }

  pageN(ot + " p_{T} > 0.5 GeV, |#Delta#phi| < 0.4: <#eta - #eta_{jet}> vs lead vertex z", ot + " - deta vs vtx z", nL);
  for (int L = 0; L < nL; L++)
  {
    cd(L + 1);
    overlay({cD(profX(zSlice(D("h_dEta_vtxZ_" + on), L))), cS(profX(zSlice(S("h_dEta_vtxZ_" + on), L))), cTc(profX(S2("h_tc_dEta_vtxZ")))},
            lvlLab(o, L), "lead vertex z [cm]", "<#eta - #eta_{jet}>", false);
  }
  flush();

  pageN(ot + ", |#Delta#eta| < 0.4: <#phi - #phi_{jet}> vs p_{T} by charge (full +, open / dashed -)", ot + " - dphi vs pT by charge", nL);
  for (int L = 0; L < nL; L++)
  {
    cd(L + 1);
    overlay({cD(profY(zSlice(D("h_dPhi_pt_" + on + "_pos"), L)), "data +"), cD(profY(zSlice(D("h_dPhi_pt_" + on + "_neg"), L)), "data -", 24),
             cS(profY(zSlice(S("h_dPhi_pt_" + on + "_pos"), L)), "sim +"), cS(profY(zSlice(S("h_dPhi_pt_" + on + "_neg"), L)), "sim -", 26),
             cTc(profY(S2("h_tc_dPhi_pt_pos")), "truth +, calo axis"), cTc(profY(S2("h_tc_dPhi_pt_neg")), "truth -, calo axis", 2)},
            lvlLab(o, L), "p_{T} [GeV]", "<#phi - #phi_{jet}>", false, 0.2, 20, NAN, NAN, true);
  }
  flush();

  pageN(ot + " p_{T} > 0.5 GeV: radial profile around the jet axis, per jet", ot + " - radial profile", nL);
  TH1 *tr = perJet(projX(S2("h_t_dR_pt"), 0.5, NAN), njT);
  TH1 *tcr = perJet(projX(S2("h_tc_dR_pt"), 0.5, NAN), njS);
  for (int L = 0; L < nL; L++)
  {
    cd(L + 1);
    overlay({cD(perJet(projX(zSlice(D("h_dR_pt_" + on), L), 0.5, NAN), njD)), cS(perJet(projX(zSlice(S("h_dR_pt_" + on), L), 0.5, NAN), njS)),
             cT(tr, "truth (truth jets)"), cTc(tcr)},
            lvlLab(o, L), "#DeltaR", "1/N_{jet} dN/d#DeltaR", true);
  }
  flush();

  const std::vector<std::pair<double, double>> sl = {{0.2, 0.5}, {0.5, 1}, {1, 2}, {2, 4}, {4, 20}};
  pageN(ot + ": radial profile per jet in p_{T} slices at '" + lvlLab(o, Lf) + "'", ot + " - radial profile in pT slices", sl.size());
  TH2D *dL = zSlice(D("h_dR_pt_" + on), Lf), *sL = zSlice(S("h_dR_pt_" + on), Lf);
  for (size_t k = 0; k < sl.size(); k++)
  {
    cd(k + 1);
    const double a = sl[k].first, b = sl[k].second;
    overlay({cD(perJet(projX(dL, a, b), njD)), cS(perJet(projX(sL, a, b), njS)), cT(perJet(projX(S2("h_t_dR_pt"), a, b), njT), "truth (truth jets)"),
             cTc(perJet(projX(S2("h_tc_dR_pt"), a, b), njS))},
            Form("%g < p_{T} < %g GeV", a, b), "#DeltaR", "1/N_{jet} dN/d#DeltaR", true);
  }
  flush();
}

//____________________________________________________________ inclusive object QA
void pagesInclusive(int o)
{
  const int nL = nLvlObj[o], Lf = nL - 1;
  const std::string on = objName[o], ot = objTitle[o];
  TH2 *dpt = D2("h_pt_lvl_" + on), *spt = S2("h_pt_lvl_" + on);
  TH1 *dep = D("h_etaPhi_" + on), *sep = S("h_etaPhi_" + on);
  const double nED = nEvtD(), nES = nEvtS();

  pageN(ot + " in selected events: p_{T} spectra and survival per cut level (survival: data circles, sim triangles)", ot + " - pT and survival", 6);
  cd(1);
  {
    std::vector<Cv> cs;
    for (int L = 0; L < nL; L++) cs.push_back(cL(norm(projX(dpt, L, L), nED, true), lvlLab(o, L), lvlCol[L], 1, "HIST"));
    overlay(cs, "data", "p_{T} [GeV]", "1/N_{evt} dN/dp_{T}", true, 0, 20);
  }
  cd(2);
  {
    std::vector<Cv> cs;
    for (int L = 0; L < nL; L++) cs.push_back(cL(norm(projX(spt, L, L), nES, true), lvlLab(o, L), lvlCol[L], 1, "HIST"));
    overlay(cs, "sim reco", "p_{T} [GeV]", "1/N_{evt} dN/dp_{T}", true, 0, 20);
  }
  for (int k = 0; k < 3; k++)
  {
    cd(3 + k);
    std::vector<Cv> cs;
    for (int L = 1; L < nL; L++)
    {
      TH1 *dn, *dd, *sn, *sd;
      if (k == 0)
      {
        dn = projX(dpt, L, L);
        dd = projX(dpt, 0, 0);
        sn = projX(spt, L, L);
        sd = projX(spt, 0, 0);
      }
      else
      {
        TH2D *a = zSlice(dep, L), *b = zSlice(dep, 0), *c = zSlice(sep, L), *e = zSlice(sep, 0);
        dn = k == 1 ? projX(a) : projY(a);
        dd = k == 1 ? projX(b) : projY(b);
        sn = k == 1 ? projX(c) : projY(c);
        sd = k == 1 ? projX(e) : projY(e);
      }
      cs.push_back(cL(ratio(dn, dd), lvlLab(o, L), lvlCol[L], 20));
      cs.push_back(cL(ratio(sn, sd), "", lvlCol[L], 22));
    }
    const char *xt[3] = {"p_{T} [GeV]", "#eta", "#phi"};
    overlay(cs, std::string("fraction of '") + lvlLab(o, 0) + "' passing", xt[k], "fraction", false, k == 0 ? 0.1 : 0, k == 0 ? 20 : 0, 0, 1.6, k == 0);
  }
  cd(6);
  overlay({cD(norm(projX(dpt, 0, 0)), "data " + lvlLab(o, 0), 24), cS(norm(projX(spt, 0, 0)), "sim " + lvlLab(o, 0), 26),
           cD(norm(projX(dpt, Lf, Lf)), "data " + lvlLab(o, Lf)), cS(norm(projX(spt, Lf, Lf)), "sim " + lvlLab(o, Lf))},
          "p_{T} shapes (unit area)", "p_{T} [GeV]", "", true, 0, 20);
  flush();

  page(ot + ": #eta (top) and #phi (bottom) per cut level, unit area", ot + " - eta and phi", nL, 2);
  for (int L = 0; L < nL; L++)
  {
    TH2D *a = zSlice(dep, L), *b = zSlice(sep, L);
    cd(L + 1);
    overlay({cD(norm(projX(a))), cS(norm(projX(b)))}, lvlLab(o, L), "#eta", "", false);
    cd(nL + L + 1);
    overlay({cD(norm(projY(a))), cS(norm(projY(b)))}, lvlLab(o, L), "#phi", "", false);
  }
  flush();

  page(ot + ": #eta-#phi maps (top: data, bottom: sim, right: data / sim of unit-area maps)", ot + " - eta phi maps", 3, 2);
  cd(1);
  draw2D(zSlice(dep, 0), "data, " + lvlLab(o, 0), false);
  cd(2);
  draw2D(zSlice(dep, Lf), "data, " + lvlLab(o, Lf), false);
  cd(3);
  draw2D(ratio2D(zSlice(dep, 0), zSlice(sep, 0)), "data / sim, " + lvlLab(o, 0), false, 0, 0, 0, 0, 0, 2);
  cd(4);
  draw2D(zSlice(sep, 0), "sim, " + lvlLab(o, 0), false);
  cd(5);
  draw2D(zSlice(sep, Lf), "sim, " + lvlLab(o, Lf), false);
  cd(6);
  draw2D(ratio2D(zSlice(dep, Lf), zSlice(sep, Lf)), "data / sim, " + lvlLab(o, Lf), false, 0, 0, 0, 0, 0, 2);
  flush();
}

//____________________________________________________________ track quality
void pagesTrackQuality()
{
  const int nL = nLvlObj[0];
  const std::vector<QualVar> vs = {{"h_nMvtx_lvl", "MVTX clusters", "MVTX clusters", false, -0.5, 7.5},
                             {"h_nIntt_lvl", "INTT clusters", "INTT clusters", false, -0.5, 7.5},
                             {"h_nTpc_lvl", "TPC clusters", "TPC clusters", false, -0.5, 60.5},
                             {"h_nTpot_lvl", "TPOT clusters", "TPOT clusters", true, -0.5, 4.5},
                             {"h_chi2_lvl", "#chi^{2}/ndf", "chi2 per ndf", true, 0, 50},
                             {"h_quality_lvl", "track quality", "quality", true, 0, 50}};
  for (const auto &v : vs)
  {
    pageN(std::string("tracks in selected events: ") + v.xt + " per cut level (unit area)", std::string("tracks - ") + v.bm, nL);
    for (int L = 0; L < nL; L++)
    {
      cd(L + 1);
      overlay({cD(norm(projX(D2(v.n), L, L))), cS(norm(projX(S2(v.n), L, L)))}, lvlLab(0, L), v.xt, "fraction", v.logy, v.lo, v.hi);
    }
    flush();
  }

  const int Ld = 2;  // crossing 0 and in the lead vertex, before the DCA cut
  page("tracks: DCA_{xy} vs #phi at '" + lvlLab(0, Ld) + "' (before the DCA cut)", "tracks - DCA maps", 3, 2);
  cd(1);
  draw2D(zSlice(D("h_dcaXY_phi"), Ld), "data: DCA_{xy} to lead vertex");
  cd(2);
  draw2D(zSlice(D("h_dcaXY0_phi"), Ld), "data: DCA_{xy} to (0, 0, z_{vtx})");
  cd(4);
  draw2D(zSlice(S("h_dcaXY_phi"), Ld), "sim: DCA_{xy} to lead vertex");
  cd(5);
  draw2D(zSlice(S("h_dcaXY0_phi"), Ld), "sim: DCA_{xy} to (0, 0, z_{vtx})");
  cd(3);
  overlay({cD(profX(zSlice(D("h_dcaXY_phi"), Ld), -0.5, 0.5), "data, to vertex"), cS(profX(zSlice(S("h_dcaXY_phi"), Ld), -0.5, 0.5), "sim, to vertex"),
           cD(profX(zSlice(D("h_dcaXY0_phi"), Ld), -0.5, 0.5), "data, to (0,0)", 24), cS(profX(zSlice(S("h_dcaXY0_phi"), Ld), -0.5, 0.5), "sim, to (0,0)", 26)},
          "<DCA_{xy}> (|DCA_{xy}| < 0.5 cm)", "track #phi", "<DCA_{xy}> [cm]", false);
  cd(6);
  overlay({cD(rmsX(zSlice(D("h_dcaXY_phi"), Ld), -0.5, 0.5)), cS(rmsX(zSlice(S("h_dcaXY_phi"), Ld), -0.5, 0.5))}, "#sigma(DCA_{xy}) to lead vertex (|DCA_{xy}| < 0.5 cm)",
          "track #phi", "#sigma(DCA_{xy}) [cm]", false);
  flush();

  const int Lf = nL - 1;
  pageN("tracks: DCA distributions (full: '" + lvlLab(0, Ld) + "', open: '" + lvlLab(0, Lf) + "') and resolution", "tracks - DCA", 6);
  cd(1);
  overlay({cD(norm(projY(zSlice(D("h_dcaXY_pt"), Ld)))), cS(norm(projY(zSlice(S("h_dcaXY_pt"), Ld)))), cD(norm(projY(zSlice(D("h_dcaXY_pt"), Lf))), "", 24),
           cS(norm(projY(zSlice(S("h_dcaXY_pt"), Lf))), "", 26)},
          "DCA_{xy} to lead vertex", "DCA_{xy} [cm]", "", true);
  cd(2);
  overlay({cD(norm(projY(zSlice(D("h_dcaXY0_phi"), Ld)))), cS(norm(projY(zSlice(S("h_dcaXY0_phi"), Ld)))), cD(norm(projY(zSlice(D("h_dcaXY0_phi"), Lf))), "", 24),
           cS(norm(projY(zSlice(S("h_dcaXY0_phi"), Lf))), "", 26)},
          "DCA_{xy} to (0, 0, z_{vtx})", "DCA_{xy} [cm]", "", true);
  cd(3);
  overlay({cD(norm(projY(zSlice(D("h_dcaZ_eta"), Ld)))), cS(norm(projY(zSlice(S("h_dcaZ_eta"), Ld)))), cD(norm(projY(zSlice(D("h_dcaZ_eta"), Lf))), "", 24),
           cS(norm(projY(zSlice(S("h_dcaZ_eta"), Lf))), "", 26)},
          "DCA_{z} to lead vertex", "DCA_{z} [cm]", "", true);
  cd(4);
  overlay({cD(rmsX(zSlice(D("h_dcaXY_pt"), Ld), -0.5, 0.5)), cS(rmsX(zSlice(S("h_dcaXY_pt"), Ld), -0.5, 0.5))}, "#sigma(DCA_{xy}), |DCA_{xy}| < 0.5 cm", "p_{T} [GeV]",
          "#sigma(DCA_{xy}) [cm]", false, 0.2, 20, NAN, NAN, true);
  cd(5);
  overlay({cD(rmsX(zSlice(D("h_dcaZ_eta"), Ld), -1, 1)), cS(rmsX(zSlice(S("h_dcaZ_eta"), Ld), -1, 1))}, "#sigma(DCA_{z}), |DCA_{z}| < 1 cm", "#eta", "#sigma(DCA_{z}) [cm]", false);
  cd(6);
  overlay({cD(profX(zSlice(D("h_dcaZ_eta"), Ld), -1, 1)), cS(profX(zSlice(S("h_dcaZ_eta"), Ld), -1, 1))}, "<DCA_{z}>, |DCA_{z}| < 1 cm", "#eta", "<DCA_{z}> [cm]", false);
  flush();

  pageN("tracks: bunch crossing (all tracks in selected events; data circles, sim triangles)", "tracks - crossing", 6);
  cd(1);
  overlay({cD(norm(projX(D2("h_xing_nIntt")))), cS(norm(projX(S2("h_xing_nIntt"))))}, "crossing (last bin = unset)", "crossing", "fraction", true);
  const char *stTitle[3] = {"crossing 0", "other crossing", "unset"};
  const int stCol[3] = {kBlack, kRed + 1, kAzure + 2};
  for (int k = 0; k < 3; k++)
  {
    cd(2 + k);
    std::vector<Cv> cs;
    for (int st = 0; st < 3; st++)
    {
      TH1 *dn, *dd, *sn, *sd;
      if (k < 2)
      {
        TH2D *a = zSlice(D("h_xingStat_pt_eta"), st), *b = zSlice(D("h_xingStat_pt_eta"), -1);
        TH2D *c = zSlice(S("h_xingStat_pt_eta"), st), *e = zSlice(S("h_xingStat_pt_eta"), -1);
        dn = k == 0 ? projX(a) : projY(a);
        dd = k == 0 ? projX(b) : projY(b);
        sn = k == 0 ? projX(c) : projY(c);
        sd = k == 0 ? projX(e) : projY(e);
      }
      else
      {
        dn = projX(D2("h_xingStat_nSil"), st, st);
        dd = projX(D2("h_xingStat_nSil"));
        sn = projX(S2("h_xingStat_nSil"), st, st);
        sd = projX(S2("h_xingStat_nSil"));
      }
      cs.push_back(cL(ratio(dn, dd), stTitle[st], stCol[st], 20));
      cs.push_back(cL(ratio(sn, sd), "", stCol[st], 22));
    }
    const char *xt[3] = {"p_{T} [GeV]", "#eta", "MVTX + INTT clusters"};
    overlay(cs, "crossing status fraction", xt[k], "fraction", false, k == 0 ? 0.2 : 0, k == 0 ? 20 : 0, 0, 1.5, k == 0);
  }
  cd(5);
  draw2D(D("h_xing_nIntt"), "data: INTT clusters vs crossing");
  cd(6);
  draw2D(S("h_xing_nIntt"), "sim: INTT clusters vs crossing");
  flush();

  const std::vector<int> sel = {0, 2, nL - 1};
  pageN("tracks: quality vs #DeltaR to the closest calo jet, and multiplicity vs MBD charge (data circles, sim triangles)", "tracks - vs dR to jet and MBD charge", 8);
  const std::vector<NameTitle> qs = {{"h_nTpc_dRjet", "<TPC clusters>"}, {"h_nSil_dRjet", "<MVTX + INTT clusters>"}, {"h_chi2_dRjet", "<#chi^{2}/ndf>"},
                                     {"h_quality_dRjet", "<track quality>"}, {"h_nTrk_mbdQ", "<tracks p_{T} > 0.2>"}};
  for (size_t k = 0; k < qs.size(); k++)
  {
    cd(k + 1);
    std::vector<Cv> cs;
    for (int L : sel)
    {
      cs.push_back(cL(profX(zSlice(D(qs[k].n), L)), lvlLab(0, L), lvlCol[L], 20));
      cs.push_back(cL(profX(zSlice(S(qs[k].n), L)), "", lvlCol[L], 22));
    }
    overlay(cs, "", k == 4 ? "MBD charge sum" : "#DeltaR to closest calo jet", qs[k].yt, false);
  }
  cd(6);
  draw2D(zSlice(D("h_nTrk_mbdQ"), 0), "data: tracks vs MBD charge, " + lvlLab(0, 0));
  cd(7);
  draw2D(zSlice(S("h_nTrk_mbdQ"), 0), "sim: tracks vs MBD charge, " + lvlLab(0, 0));
  flush();
}

void pageSiTpcMatching()
{
  pageN("TPC seeds: silicon-seed candidates (full: any candidate, open: crossing-0 candidate)", "Si-TPC matching", 8);
  // status: 0 no Si candidate, 1 candidate (not crossing 0), 2 crossing-0 candidate
  // data circles, sim triangles; filled: any candidate, open: crossing-0 candidate
  auto fracs = [](TH1 *h3, int axis, std::vector<Cv> &cs, int col, const std::string &lab)
  {
    const int mf = col == cSim ? 22 : 20, mo = col == cSim ? 26 : 24;
    TH2D *all = zSlice(h3, -1), *s1 = zSlice(h3, 1), *s2 = zSlice(h3, 2);
    auto p = [axis](TH2D *h) { return axis == 0 ? projX(h) : projY(h); };
    cs.push_back(cL(ratio(sum2(p(s1), p(s2)), p(all)), lab + " any", col, mf));
    cs.push_back(cL(ratio(p(s2), p(all)), lab + " xing 0", col, mo));
  };
  auto fracs2 = [](TH2 *h, std::vector<Cv> &cs, int col, const std::string &lab)
  {
    const int mf = col == cSim ? 22 : 20, mo = col == cSim ? 26 : 24;
    cs.push_back(cL(ratio(projX(h, 1, 2), projX(h)), lab + " any", col, mf));
    cs.push_back(cL(ratio(projX(h, 2, 2), projX(h)), lab + " xing 0", col, mo));
  };
  for (int k = 0; k < 4; k++)
  {
    cd(k + 1);
    std::vector<Cv> cs;
    if (k < 2)
    {
      fracs(D("h_tpcMatch_pt_eta"), k, cs, cData, "data");
      fracs(S("h_tpcMatch_pt_eta"), k, cs, cSim, "sim");
    }
    else
    {
      const char *n = k == 2 ? "h_tpcMatch_phi" : "h_tpcMatch_dRjet";
      fracs2(D2(n), cs, cData, "data");
      fracs2(S2(n), cs, cSim, "sim");
    }
    const char *xt[4] = {"TPC seed p_{T} [GeV]", "#eta", "#phi (p_{T} > 0.5)", "#DeltaR to closest calo jet (p_{T} > 0.5)"};
    overlay(cs, "fraction with a Si candidate", xt[k], "fraction", false, k == 0 ? 0.2 : 0, k == 0 ? 20 : 0, 0, 1.5, k == 0);
  }
  cd(5);
  overlay({cD(norm(projY(D2("h_candDEta_pt")))), cS(norm(projY(S2("h_candDEta_pt"))))}, "Si candidates", "#eta_{TPC} - #eta_{Si}", "", false);
  cd(6);
  overlay({cD(norm(projY(D2("h_candDPhi_pt")))), cS(norm(projY(S2("h_candDPhi_pt"))))}, "Si candidates", "#phi_{TPC} - #phi_{Si}", "", false);
  cd(7);
  overlay({cD(norm(projY(D2("h_candDZ_pt")))), cS(norm(projY(S2("h_candDZ_pt"))))}, "crossing-0 Si candidates", "z_{TPC} - z_{Si} [cm]", "", true);
  cd(8);
  overlay({cD(profX(D2("h_tpcNCand_pt"))), cS(profX(S2("h_tpcNCand_pt")))}, "Si candidates per TPC seed", "TPC seed p_{T} [GeV]", "<candidates>", false, 0.2, 20, NAN, NAN, true);
  flush();
}

//____________________________________________________________ crossing diagnostics
// wrong-crossing fraction of the jet-associated multiplicity from the per-jet sums (data; the
// variance formula needs unscaled sums, so it is not used for the stitched simulation)
TH1D *lostFraction(TH1 *in)
{
  auto *h = dynamic_cast<TH2 *>(in);
  if (!h) return nullptr;
  auto *r = new TH1D(U().c_str(), "", h->GetNbinsX(), h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
  if (h->GetXaxis()->GetXbins()->GetSize()) r->SetBins(h->GetNbinsX(), h->GetXaxis()->GetXbins()->GetArray());
  r->SetDirectory(nullptr);
  for (int i = 1; i <= h->GetNbinsX(); i++)
  {
    const double sx = h->GetBinContent(i, 1), sy = h->GetBinContent(i, 2), sxx = h->GetBinContent(i, 3), syy = h->GetBinContent(i, 4), sxy = h->GetBinContent(i, 5);
    if (sx <= 0) continue;
    const double f = sy / sx;
    const double var = (syy - 2 * f * sxy + f * f * sxx) / (sx * sx);
    r->SetBinContent(i, f);
    r->SetBinError(i, var > 0 ? std::sqrt(var) : 0);
  }
  return r;
}

// crossing distribution of jet-cone minus perp-cone objects, per jet with 15 < pT^jet < 70
TH1D *xingJetMinusPerp(TH1 *in, double nJets)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h || nJets <= 0) return nullptr;
  const int z1 = h->GetZaxis()->FindFixBin(jetLo + 1e-3), z2 = h->GetZaxis()->FindFixBin(jetHi - 1e-3);
  auto *j = h->ProjectionX(U().c_str(), 1, 1, z1, z2, "e");
  auto *p = h->ProjectionX(U().c_str(), 2, 2, z1, z2, "e");
  j->Add(p, -1);
  delete p;
  j->SetDirectory(nullptr);
  j->Rebin(5);
  j->Scale(1. / nJets);
  return j;
}

void pageCrossingDiag()
{
  const char *on[5] = {"trk", "tpc", "si", "match", "matchBest"};
  const char *ot[5] = {"tracks", "TPC seeds", "Si seeds", "matched seeds", "closest-#Deltaz matched"};
  const int oc5[5] = {kBlack, kAzure + 2, kOrange + 7, kGreen + 2, kMagenta + 1};
  const int om5[5] = {20, 21, 22, 33, 34};
  pageN("Crossing diagnostics: wrong-crossing fraction, crossing of jet-associated objects, how pair crossings are chosen", "Crossing diagnostics", 8);

  cd(1);
  {
    std::vector<Cv> cs;
    for (int o = 0; o < 5; o++) cs.push_back(cL(lostFraction(D(std::string("h_lostSums_") + on[o])), ot[o], oc5[o], om5[o]));
    overlay(cs, "data: jet-associated fraction with crossing #neq 0", "p_{T}^{jet} [GeV]", "fraction", false, jetLo, 45, -0.05, 0.6);
  }
  double nJ = 0;
  if (TH1 *jp = D("h_jetPt")) nJ = jp->Integral(jp->FindFixBin(jetLo + 1e-3), jp->FindFixBin(jetHi - 1e-3));
  for (int k = 0; k < 2; k++)
  {
    cd(2 + k);
    const char *o = k == 0 ? "trk" : "si";
    overlay({cL(xingJetMinusPerp(D(std::string("h_xingCone_") + o), nJ), "data", cData, 20)},
            std::string("data: crossing of jet-associated ") + (k == 0 ? "tracks" : "Si seeds") + " (jet - perp), last bin = unset", "crossing", "per jet", false);
  }

  cd(4);
  {
    auto catFrac = [](TH1 *in, int z)
    {
      auto *h = dynamic_cast<TH3 *>(in);
      if (!h) return (TH1D *) nullptr;
      auto *p = h->ProjectionY(U().c_str(), 1, h->GetNbinsX(), z, z, "e");
      p->SetDirectory(nullptr);
      if (p->Integral() > 0) p->Scale(1. / p->Integral());
      return p;
    };
    overlay({cD(catFrac(D("h_pairXingCat"), 1), "data, all pairs", 24), cD(catFrac(D("h_pairXingCat"), 2), "data, in jet cone", 20),
             cS(catFrac(S("h_pairXingCat"), 1), "sim, all pairs", 26), cS(catFrac(S("h_pairXingCat"), 2), "sim, in jet cone", 22)},
            "pair crossing taken from (0 Si = TPC, 1 Si, 2 TPC, 3 unset, 4 other)", "category", "fraction of pairs", false, -0.5, 4.5, 0, 1.3);
  }
  cd(5);
  draw2D(D("h_pairXing_siTpc"), "data: TPC-seed vs Si-seed crossing of each pair");
  cd(6);
  {
    auto py = [](TH1 *in) { auto *h = dynamic_cast<TH2 *>(in); if (!h) return (TH1D *) nullptr; auto *p = h->ProjectionY(U().c_str()); p->SetDirectory(nullptr); return p; };
    overlay({cD(norm(py(D("h_pairXing_estDiff")))), cS(norm(py(S("h_pairXing_estDiff"))))}, "pair crossing - geometric (z-mismatch) estimate", "#Delta crossing", "fraction of pairs", true);
  }
  cd(7);
  {
    // fraction of pairs with |dz| < 1 cm vs number of candidates of the TPC seed
    auto core = [](TH1 *in, int z)
    {
      auto *h = dynamic_cast<TH3 *>(in);
      if (!h) return (TH1D *) nullptr;
      auto *r = new TH1D(U().c_str(), "", h->GetNbinsX(), h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
      r->SetDirectory(nullptr);
      const int y1 = h->GetYaxis()->FindFixBin(-0.999), y2 = h->GetYaxis()->FindFixBin(0.999);
      for (int i = 1; i <= h->GetNbinsX(); i++)
      {
        const double t = h->Integral(i, i, 0, h->GetNbinsY() + 1, z, z), c = h->Integral(i, i, y1, y2, z, z);
        if (t <= 0) continue;
        r->SetBinContent(i, c / t);
        r->SetBinError(i, std::sqrt(c / t * (1 - c / t) / t));
      }
      return r;
    };
    overlay({cD(core(D("h_candDZ_nCand"), 1), "data, all pairs", 24), cD(core(D("h_candDZ_nCand"), 2), "data, crossing-0 pairs", 20),
             cS(core(S("h_candDZ_nCand"), 1), "sim, all pairs", 26), cS(core(S("h_candDZ_nCand"), 2), "sim, crossing-0 pairs", 22)},
            "pairs with |z_{TPC} - z_{Si}| < 1 cm", "Si candidates of the TPC seed", "fraction", false, 0.5, 20.5, 0, 1.3);
  }
  cd(8);
  {
    // matched seeds (any crossing-0 pair) vs only the closest-dz candidate: <N> per jet vs level, pT > 0.2
    std::vector<Cv> cs;
    for (const std::string cone : {"jet", "perp"})
    {
      const int mk = cone == "jet" ? 0 : 4;
      // data circles, sim triangles; filled: jet cone, open: perp cone
      cs.push_back(cL(meanVsLevel(D("h_n_match_pt02_" + cone), 3, jetLo, jetHi), "data matched, " + cone, kGreen + 2, mk ? 24 : 20));
      cs.push_back(cL(meanVsLevel(D("h_n_matchBest_pt02_" + cone), 3, jetLo, jetHi), "data closest-#Deltaz, " + cone, kMagenta + 1, mk ? 24 : 20));
      cs.push_back(cL(meanVsLevel(S("h_n_match_pt02_" + cone), 3, jetLo, jetHi), "sim matched, " + cone, kGreen + 2, mk ? 26 : 22));
      cs.push_back(cL(meanVsLevel(S("h_n_matchBest_pt02_" + cone), 3, jetLo, jetHi), "sim closest-#Deltaz, " + cone, kMagenta + 1, mk ? 26 : 22));
    }
    overlay(cs, "<N> per jet, p_{T} > 0.2: matched vs closest-#Deltaz matched seeds", "", "<N>", false);
  }
  flush();

  pageN("Crossing diagnostics (2): Si-seed crossing vs clusters, crossing per object, pileup dependence, duplicate pairs", "Crossing diagnostics 2", 6);
  cd(1);
  {
    // Si-seed crossing status vs INTT clusters (summed over MVTX clusters)
    std::vector<Cv> cs;
    const char *stT[3] = {"crossing 0", "other crossing", "unset"};
    const int stC[3] = {kBlack, kRed + 1, kAzure + 2};
    for (int st = 0; st < 3; st++)
    {
      for (int k = 0; k < 2; k++)
      {
        auto *h = dynamic_cast<TH3 *>(k ? S("h_siXingStat_nIntt_nMvtx") : D("h_siXingStat_nIntt_nMvtx"));
        if (!h) continue;
        auto *n = h->ProjectionY(U().c_str(), st + 1, st + 1, 1, h->GetNbinsZ(), "e");
        auto *d = h->ProjectionY(U().c_str(), 1, 3, 1, h->GetNbinsZ(), "e");
        n->SetDirectory(nullptr);
        d->SetDirectory(nullptr);
        cs.push_back(cL(ratio(n, d), k ? "" : stT[st], stC[st], k ? 22 : 20));
      }
    }
    overlay(cs, "Si seeds: crossing status vs INTT clusters (data circles, sim triangles)", "INTT clusters on the Si seed", "fraction", false, -0.5, 5.5, 0, 1.4);
  }
  cd(2);
  {
    std::vector<Cv> cs;
    auto *h = dynamic_cast<TH2 *>(D("h_siXing_nIntt"));
    const int c3[3] = {kAzure + 2, kOrange + 7, kBlack};
    const char *l3[3] = {"0 INTT clusters", "1 INTT cluster", "#geq 2 INTT clusters"};
    for (int k = 0; h && k < 3; k++)
    {
      auto *p = h->ProjectionX(U().c_str(), k + 1, k < 2 ? k + 1 : h->GetNbinsY(), "e");
      p->SetDirectory(nullptr);
      p->Rebin(5);
      cs.push_back(cL(norm(p), l3[k], c3[k], 20 + k));
    }
    overlay(cs, "data: Si-seed crossing by INTT clusters (last bin = unset)", "crossing", "fraction", true);
  }
  cd(3);
  {
    std::vector<Cv> cs;
    for (int o = 0; o < 5; o++)
    {
      TH1 *h = D(std::string("h_xingAll_") + on[o]);
      if (!h) continue;
      TH1 *r = (TH1 *) h->Clone(U().c_str());
      r->SetDirectory(nullptr);
      r->Rebin(5);
      cs.push_back(cL(norm(r), ot[o], oc5[o], om5[o]));
    }
    overlay(cs, "data: crossing of each object type, p_{T} > 0.2 (last bin = unset)", "crossing", "fraction", true);
  }
  cd(4);
  {
    std::vector<Cv> cs;
    for (int o = 0; o < 5; o++) cs.push_back(cL(lostFraction(D(std::string("h_lostSumsVtx_") + on[o])), ot[o], oc5[o], om5[o]));
    overlay(cs, "data: jet-associated fraction with crossing #neq 0 vs pileup (15 < p_{T}^{jet} < 70)", "track vertices not at crossing 0", "fraction", false, -0.5, 15.5, -0.1, 0.7);
  }
  cd(5);
  overlay({cD(profX(D2("h_tpcNCand_pt")), "data, pairs"), cD(profX(D2("h_tpcNCandUnique_pt")), "data, distinct Si seeds", 24),
           cS(profX(S2("h_tpcNCand_pt")), "sim, pairs"), cS(profX(S2("h_tpcNCandUnique_pt")), "sim, distinct Si seeds", 26)},
          "Si candidates per TPC seed: pairs vs distinct Si seeds", "TPC seed p_{T} [GeV]", "<candidates>", false, 0.2, 20, NAN, NAN, true);
  cd(6);
  draw2D(D("h_tpcNCand_rawUnique"), "data: distinct Si seeds vs pairs per TPC seed");
  flush();
}

//____________________________________________________________ vs the TPC GEM load current (data only)
// The h_gem_* histograms carry the event's GEM load current (TpcConditionsReco: median G4 IMon of the
// undamaged GEMs, interpolated at the event BCO) on x, a proxy for the collision rate.
const char *gemT = "GEM load current";
double gemLo = 0, gemHi = 6;
const char *gOn[5] = {"trk", "tpc", "si", "match", "matchBest"};
const char *gOt[5] = {"tracks", "TPC seeds", "Si seeds", "matched seeds", "closest-#Deltaz matched"};
const int gOc[5] = {kBlack, kAzure + 2, kOrange + 7, kGreen + 2, kMagenta + 1};
const int gOm[5] = {20, 21, 22, 33, 34};
const int gNL[5] = {8, 3, 3, 3, 3};
std::string gLvl(int o, int L) { return lvlLab(std::min(o, kNObj - 1), L); }

bool hasGem()
{
  TH1 *h = hasData() ? D("h_gem_cutflow") : nullptr;
  return h && h->GetEntries() > 0;
}
// populated GEM range of all events (cutflow step 0)
void gemRange()
{
  std::unique_ptr<TH1D> p(projX(D2("h_gem_cutflow"), 0, 0));
  if (!p) return;
  int b1 = 0, b2 = 0;
  for (int i = 1; i <= p->GetNbinsX(); i++)
  {
    if (p->GetBinContent(i) <= 0) continue;
    if (!b1) b1 = i;
    b2 = i;
  }
  if (!b1) return;
  gemLo = std::max(0.0, p->GetXaxis()->GetBinLowEdge(b1) - 0.2);
  gemHi = p->GetXaxis()->GetBinUpEdge(b2) + 0.2;
}
// GEM values splitting the selected events into n equal parts (bin edges)
std::vector<double> gemSplits(int n)
{
  std::vector<double> e = {gemLo};
  std::unique_ptr<TH1D> p(projX(D2("h_gem_cutflow"), 4, 4));
  if (p && p->Integral() > 0)
  {
    const double tot = p->Integral();
    double cum = 0;
    int k = 1;
    for (int i = 1; i <= p->GetNbinsX() && k < n; i++)
    {
      cum += p->GetBinContent(i);
      if (cum >= tot * k / n)
      {
        e.push_back(p->GetXaxis()->GetBinUpEdge(i));
        k++;
      }
    }
  }
  e.push_back(gemHi);
  return e;
}
// mean of y vs GEM at level bin L of a TH3 (x GEM, y quantity, z level)
TH1D *gemMean(TH1 *h3, int L)
{
  std::unique_ptr<TH2D> s(zSlice(h3, L));
  return s ? profX(s.get()) : nullptr;
}
// same, divided by its GEM-integrated mean
TH1D *gemRel(TH1 *h3, int L)
{
  std::unique_ptr<TH2D> s(zSlice(h3, L));
  if (!s || s->GetMean(2) <= 0) return nullptr;
  TH1D *p = profX(s.get());
  p->Scale(1. / s->GetMean(2));
  return p;
}
// TH3 (x GEM, y, z): fraction of entries with z in [zlo, zhi] vs GEM, y in [ylo, yhi] (axis values)
TH1 *gemFrac3(TH1 *in, double ylo, double yhi, double zlo, double zhi)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h) return nullptr;
  const int y1 = binLo(h->GetYaxis(), ylo), y2 = binHi(h->GetYaxis(), yhi);
  std::unique_ptr<TH1D> all(h->ProjectionX(U().c_str(), y1, y2, 1, h->GetNbinsZ(), "e"));
  std::unique_ptr<TH1D> sel(h->ProjectionX(U().c_str(), y1, y2, binLo(h->GetZaxis(), zlo), binHi(h->GetZaxis(), zhi), "e"));
  all->SetDirectory(nullptr);
  sel->SetDirectory(nullptr);
  return ratio(sel.get(), all.get());
}
// TH2 (x GEM, y): fraction with y in [ylo, yhi] vs GEM
TH1 *gemFrac2(TH1 *in, double ylo, double yhi)
{
  auto *h = dynamic_cast<TH2 *>(in);
  if (!h) return nullptr;
  std::unique_ptr<TH1D> all(projX(h)), sel(projX(h, ylo, yhi));
  return ratio(sel.get(), all.get());
}

void pagesGem()
{
  gemRange();
  const std::vector<double> sp = gemSplits(3);
  std::cout << "GEM pages: populated range " << gemLo << " - " << gemHi << ", selected-event tertiles at";
  for (size_t i = 1; i + 1 < sp.size(); i++) std::cout << " " << sp[i];
  std::cout << std::endl;

  // ---- coverage, event selection, pileup indicators
  page("Data vs TPC GEM load current (luminosity proxy): coverage, event selection, pileup indicators", "GEM - events", 3, 2);
  cd(1);
  {
    std::unique_ptr<TH1D> a(projX(D2("h_gem_cutflow"), 0, 0)), s(projX(D2("h_gem_cutflow"), 4, 4));
    TH1 *av = D("h_gem_avail");
    const double fAv = av && av->Integral() > 0 ? av->GetBinContent(2) / av->Integral() : 0;
    overlay({cD(norm(a.get()), "all events", 24), cD(norm(s.get()), "selected events")},
            Form("GEM current per event (available in %.1f%% of events)", 100 * fAv), gemT, "fraction of events", false, gemLo, gemHi);
  }
  cd(2);
  {
    // one bin per populated run: mean GEM current, error bar = spread (RMS) within the run
    TH2 *r = D2("h_gem_run");
    TH1D *pr = nullptr;
    if (r)
    {
      std::vector<int> bins;
      for (int i = 1; i <= r->GetNbinsX(); i++)
      {
        if (r->Integral(i, i, 0, r->GetNbinsY() + 1) > 0) bins.push_back(i);
      }
      if (!bins.empty())
      {
        pr = new TH1D(U().c_str(), "", bins.size(), 0, bins.size());
        pr->SetDirectory(nullptr);
        for (size_t k = 0; k < bins.size(); k++)
        {
          std::unique_ptr<TH1D> py(r->ProjectionY(U().c_str(), bins[k], bins[k]));
          pr->SetBinContent(k + 1, py->GetMean());
          pr->SetBinError(k + 1, py->GetStdDev());
          pr->GetXaxis()->SetBinLabel(k + 1, Form("%.0f", r->GetXaxis()->GetBinCenter(bins[k])));
        }
        pr->GetXaxis()->LabelsOption("v");
      }
    }
    overlay({cD(pr, "mean #pm RMS in run")}, "selected events: GEM current per run (run period and luminosity are confounded)", "", gemT, false, 0, 0, gemLo, gemHi);
  }
  cd(3);
  {
    TH2 *h = D2("h_gem_cutflow");
    std::unique_ptr<TH1D> s0(projX(h, 0, 0));
    std::vector<Cv> cs;
    const char *lab[5] = {"all", "MBD |z|", "xing-0 vtx choice", "vtx |z|", "calo jet"};
    for (int k = 1; k < 5; k++)
    {
      std::unique_ptr<TH1D> sk(projX(h, k, k));
      cs.push_back(cL(ratio(sk.get(), s0.get()), lab[k], lvlCol[k], 20));
    }
    overlay(cs, "event selection: fraction of all events passing each step", gemT, "fraction", false, gemLo, gemHi, 0, 1.3);
  }
  cd(4);
  {
    TH1 *h = D("h_gem_nVtx");
    const char *lab[4] = {"all", "crossing 0", "not crossing 0", "merged crossing 0"};
    std::vector<Cv> cs;
    for (int z = 0; z < 4; z++) cs.push_back(cL(gemMean(h, z), lab[z], lvlCol[z], 20 + z));
    overlay(cs, "selected events: <track vertices>", gemT, "<vertices>", false, gemLo, gemHi);
  }
  cd(5);
  overlay({cD(profX(D2("h_gem_mbdQ")), "data")}, "selected events: <MBD charge sum N+S>", gemT, "<MBD Q_{N+S}>", false, gemLo, gemHi);
  cd(6);
  {
    std::vector<Cv> cs;
    for (size_t i = 0; i + 1 < sp.size(); i++)
    {
      cs.push_back(cL(norm(projY(D2("h_gem_jetPt"), sp[i] + 1e-6, sp[i + 1] - 1e-6)), Form("GEM %.2f - %.2f", sp[i], sp[i + 1]), lvlCol[i], 20 + i));
    }
    overlay(cs, "selected calo jets: p_{T} spectrum in GEM tertiles (unit area)", "p_{T}^{jet} [GeV]", "fraction of jets", true, jetLo, jetHi);
  }
  flush();

  // ---- tracks per event and track / seed quality
  page("Data vs GEM current: tracks per event, crossing assignment, cluster counts, Si-TPC matching, wrong-crossing fraction", "GEM - tracks", 3, 3);
  cd(1);
  {
    std::vector<Cv> cs;
    for (int L = 0; L < 8; L++) cs.push_back(cL(gemMean(D("h_gem_nTrk"), L), gLvl(0, L), lvlCol[L], 20));
    overlay(cs, "<tracks p_{T} > 0.2 per selected event> per cut level", gemT, "<tracks>", true, gemLo, gemHi);
  }
  cd(2);
  {
    std::vector<Cv> cs;
    for (int L = 0; L < 8; L++) cs.push_back(cL(gemRel(D("h_gem_nTrk"), L), gLvl(0, L), lvlCol[L], 20));
    overlay(cs, "same, divided by the GEM-integrated mean", gemT, "<tracks> / <tracks>_{all GEM}", false, gemLo, gemHi);
  }
  cd(3);
  {
    std::unique_ptr<TH1D> m0(gemMean(D("h_gem_nTrk"), 0));
    std::vector<Cv> cs;
    for (int L = 1; L < 8; L++)
    {
      TH1D *mL = gemMean(D("h_gem_nTrk"), L);
      cs.push_back(cL(mL && m0 ? ratio(mL, m0.get(), false) : nullptr, gLvl(0, L), lvlCol[L], 20));
    }
    overlay(cs, "<tracks at level> / <all tracks> per event", gemT, "fraction kept", false, gemLo, gemHi, 0, 1.4);
  }
  cd(4);
  {
    const char *lab[3] = {"crossing 0", "other crossing", "unset"};
    std::vector<Cv> cs;
    for (int z = 0; z < 3; z++) cs.push_back(cL(gemFrac3(D("h_gem_xingStat"), 0.2, NAN, z, z), lab[z], lvlCol[z], 20 + z));
    overlay(cs, "all tracks p_{T} > 0.2: crossing status", gemT, "fraction of tracks", false, gemLo, gemHi, 0, 1.2);
  }
  cd(5);
  {
    const double pb[5] = {0.2, 0.5, 1, 2, 20};
    std::vector<Cv> cs;
    for (int i = 0; i < 4; i++) cs.push_back(cL(gemFrac3(D("h_gem_xingStat"), pb[i], pb[i + 1], 0, 0), Form("%g < p_{T} < %g", pb[i], pb[i + 1]), lvlCol[i], 20 + i));
    overlay(cs, "all tracks: fraction assigned to crossing 0", gemT, "fraction of tracks", false, gemLo, gemHi, 0, 1.2);
  }
  cd(6);
  {
    std::vector<Cv> cs;
    for (int L : {0, 1, 2, 7}) cs.push_back(cL(gemMean(D("h_gem_nTpc"), L), gLvl(0, L), lvlCol[L], 20));
    overlay(cs, "tracks: <TPC clusters>", gemT, "<n_{TPC}>", false, gemLo, gemHi);
  }
  cd(7);
  {
    std::vector<Cv> cs;
    for (int L : {0, 1, 2, 7}) cs.push_back(cL(gemMean(D("h_gem_nSil"), L), gLvl(0, L), lvlCol[L], 20));
    overlay(cs, "tracks: <MVTX + INTT clusters>", gemT, "<n_{MVTX} + n_{INTT}>", false, gemLo, gemHi);
  }
  cd(8);
  {
    const char *lab[3] = {"no Si candidate", "Si candidate", "crossing-0 Si candidate"};
    std::vector<Cv> cs;
    for (int y = 0; y < 3; y++) cs.push_back(cL(gemFrac2(D("h_gem_tpcMatch"), y, y), lab[y], lvlCol[y], 20 + y));
    overlay(cs, "TPC seeds p_{T} > 0.5: Si matching", gemT, "fraction of TPC seeds", false, gemLo, gemHi, 0, 1.2);
  }
  cd(9);
  {
    std::vector<Cv> cs;
    for (int o = 0; o < 5; o++) cs.push_back(cL(lostFraction(D(std::string("h_gem_lostSums_") + gOn[o])), gOt[o], gOc[o], gOm[o]));
    overlay(cs, "jet-associated fraction with crossing #neq 0 (15 < p_{T}^{jet} < 70)", gemT, "fraction", false, gemLo, gemHi, -0.1, 0.8);
  }
  flush();

  // ---- per-jet counts per object and cut level
  for (int c = 0; c < kNPt; c++)
  {
    page(std::string("Data vs GEM current: <N> per selected calo jet, ") + ptTitle[c] + " (rows: jet cone, perp cone, jet - perp; colours: cut level)",
         std::string("GEM - per-jet counts ") + ptPlain[c], 5, 3);
    for (int o = 0; o < 5; o++)
    {
      std::vector<Cv> cj, cp, cd3;
      for (int L = 0; L < gNL[o]; L++)
      {
        const std::string lab = o <= 1 ? gLvl(o, L) : "";
        TH1D *mj = gemMean(D(std::string("h_gem_n_") + gOn[o] + "_" + ptName[c] + "_jet"), L);
        TH1D *mp = gemMean(D(std::string("h_gem_n_") + gOn[o] + "_" + ptName[c] + "_perp"), L);
        cj.push_back(cL(mj, lab, lvlCol[L], 20));
        cp.push_back(cL(mp, lab, lvlCol[L], 24));
        TH1 *d = nullptr;
        if (mj && mp)
        {
          d = cloneOf(mj);
          d->Add(mp, -1);
        }
        cd3.push_back(cL(d, lab, lvlCol[L], 20));
      }
      cd(o + 1);
      overlay(cj, std::string(gOt[o]) + ", jet cone", gemT, "<N> per jet", false, gemLo, gemHi);
      cd(o + 6);
      overlay(cp, std::string(gOt[o]) + ", perp cone", gemT, "<N> per jet", false, gemLo, gemHi);
      cd(o + 11);
      overlay(cd3, std::string(gOt[o]) + ", jet - perp", gemT, "<N_{jet}> - <N_{perp}>", false, gemLo, gemHi);
    }
    flush();
  }

  // ---- jets without crossing-0 seeds / tracks, OHCal fraction, summary
  page("Data vs GEM current: jets without crossing-0 Si seeds or good tracks, OHCal fraction, relative change of the per-jet counts", "GEM - seedless jets", 3, 2);
  const double jb[5] = {15, 20, 25, 40, 70};
  cd(1);
  {
    std::vector<Cv> cs;
    for (int i = 0; i < 4; i++) cs.push_back(cL(gemFrac3(D("h_gem_nSiJet"), jb[i], jb[i + 1], 0, 0), Form("%g < p_{T}^{jet} < %g", jb[i], jb[i + 1]), lvlCol[i], 20 + i));
    overlay(cs, "fraction of jets with no crossing-0 Si seed p_{T} > 0.5", gemT, "fraction of jets", false, gemLo, gemHi, 0, 0.8);
  }
  cd(2);
  {
    std::vector<Cv> cs;
    for (int i = 0; i < 4; i++) cs.push_back(cL(gemFrac3(D("h_gem_nTrkJet"), jb[i], jb[i + 1], 0, 0), Form("%g < p_{T}^{jet} < %g", jb[i], jb[i + 1]), lvlCol[i], 20 + i));
    overlay(cs, "fraction of jets with no track p_{T} > 0.5 passing all cuts", gemT, "fraction of jets", false, gemLo, gemHi, 0, 0.8);
  }
  cd(3);
  {
    TH1 *h = D("h_gem_ohFrac");
    std::unique_ptr<TH2D> all(zSlice(h, -1)), none(zSlice(h, 0)), some(zSlice(h, 1));
    overlay({cD(all ? profX(all.get()) : nullptr, "all jets"), cL(none ? profX(none.get()) : nullptr, "no xing-0 Si seeds", kRed + 1, 24),
             cL(some ? profX(some.get()) : nullptr, "with xing-0 Si seeds", kAzure + 2, 21)},
            "selected calo jets: <OHCal energy fraction>", gemT, "<OHCal fraction>", false, gemLo, gemHi, 0, 0.9);
  }
  cd(4);
  {
    const double ob[4] = {-0.05, 0.3, 0.6, 0.8};
    std::vector<Cv> cs;
    for (int i = 0; i < 3; i++) cs.push_back(cL(gemFrac3(D("h_gem_ohFrac"), ob[i] + 1e-6, ob[i + 1] - 1e-6, 0, 0), Form("OHCal fraction %.1f - %.1f", std::max(0.0, ob[i]), ob[i + 1]), lvlCol[i], 20 + i));
    overlay(cs, "fraction of jets with no crossing-0 Si seed, by OHCal fraction", gemT, "fraction of jets", false, gemLo, gemHi, 0, 0.8);
  }
  cd(5);
  {
    // relative change of the main per-jet counts, pT > 0.5
    std::vector<Cv> cs;
    cs.push_back(cL(gemRel(D("h_gem_n_trk_pt05_jet"), 7), "tracks, all cuts, jet cone", kBlack, 20));
    cs.push_back(cL(gemRel(D("h_gem_n_trk_pt05_perp"), 7), "tracks, all cuts, perp cone", kBlack, 24));
    cs.push_back(cL(gemRel(D("h_gem_n_trk_pt05_jet"), 0), "tracks, all, jet cone", kGray + 1, 25));
    for (int o = 1; o < 4; o++) cs.push_back(cL(gemRel(D(std::string("h_gem_n_") + gOn[o] + "_pt05_jet"), 1), std::string(gOt[o]) + ", xing 0, jet cone", gOc[o], gOm[o]));
    overlay(cs, "<N> per jet / GEM-integrated <N>, p_{T} > 0.5", gemT, "relative <N>", false, gemLo, gemHi, 0.4, 1.6);
    line(gemLo, 1, gemHi, 1);
  }
  cd(6);
  {
    std::unique_ptr<TH1D> nj(projX(D2("h_gem_jetPt"))), ne(projX(D2("h_gem_cutflow"), 4, 4));
    overlay({cD(nj && ne ? ratio(nj.get(), ne.get(), false) : nullptr, "data")},
            "selected events: <selected calo jets per event>", gemT, "<N_{jets}>", false, gemLo, gemHi, 0, 2);
  }
  flush();
}

//____________________________________________________________ simulation truth
void pagesTruth()
{
  if (!hasSim() || !S("h_truthEvtCutflow")) return;

  pageN("Simulation truth: events, vertices and truth jets", "Truth events", 6);
  cd(1);
  {
    TH1 *s = S("h_truthEvtCutflow");
    overlay({cT(norm(s, bin(s, 1)), "sim truth")}, "truth event selection (cumulative)", "", "fraction of events", true);
  }
  cd(2);
  overlay({cT(norm(S("h_tNVtx")), "truth primary vertices"), cS(norm(S("h_nVtx_xing0")), "sim reco xing-0 vertices"), cD(norm(D("h_nVtx_xing0")), "data reco xing-0 vertices")},
          "vertices", "vertices", "fraction of events", true);
  for (int v = 0; v < 2; v++)
  {
    cd(3 + v);
    std::vector<Cv> cs;
    for (int c = 0; c < kNPt; c++) cs.push_back(cL(norm(projY(S2(std::string("h_t_nInVtx_") + vtxName[v]), c, c)), ptTitle[c], ptCol[c], 1, "HIST"));
    overlay(cs, std::string("charged primaries |#eta|<1.1 of the ") + vtxName[v] + " truth vertex", "N", "fraction of events", true, -0.5, 80.5);
  }
  cd(5);
  draw2D(S("h_tJetEtaPhi"), "truth jets #eta-#phi", false);
  cd(6);
  overlay({cT(normRange(S("h_tJetPt"), jetLo, jetHi), "truth jets"), cS(normRange(S("h_jetPt"), jetLo, jetHi), "sim calo jets"), cD(normRange(D("h_jetPt"), jetLo, jetHi), "data calo jets")},
          "jet p_{T} (unit area above 15 GeV)", "p_{T}^{jet} [GeV]", "", true, 0, 70);
  flush();

  pageN("Simulation: calo jet - truth jet matching and vertex resolution", "Jet matching and vtx resolution", 8);
  cd(1);
  overlay({cS(norm(S("h_jetMatchDR")), "sim")}, "calo jet to closest truth jet (2 = none)", "#DeltaR", "fraction of calo jets", true);
  cd(2);
  draw2D(S("h_jetResp"), "jet response, #DeltaR < 0.3", true, 10, 70);
  cd(3);
  overlay({cL(profX(S2("h_jetResp")), "mean", kBlack, 20), cL(rmsX(S2("h_jetResp")), "#sigma", kRed + 1, 21)}, "p_{T}^{reco} / p_{T}^{truth}", "p_{T}^{truth} [GeV]", "", false, 10,
          70, 0, 1.6);
  cd(4);
  draw2D(S("h_jetDEta_tVtxZ"), "#eta_{reco} - #eta_{truth} vs truth vertex z");
  cd(5);
  overlay({cL(profX(S2("h_jetDEta_tVtxZ")), "mean", kBlack, 20), cL(rmsX(S2("h_jetDEta_tVtxZ")), "#sigma", kRed + 1, 21)}, "#eta_{reco} - #eta_{truth}", "truth vertex z [cm]", "",
          false);
  cd(6);
  overlay({cL(profX(S2("h_jetDPhi_tPt")), "mean", kBlack, 20), cL(rmsX(S2("h_jetDPhi_tPt")), "#sigma", kRed + 1, 21)}, "#phi_{reco} - #phi_{truth}", "p_{T}^{truth} [GeV]", "",
          false, 10, 70);
  cd(7);
  overlay({cS(norm(projY(S2("h_vtxDZ_truth"))), "z")}, "lead crossing-0 vertex - truth", "z_{reco} - z_{truth} [cm]", "fraction of events", true);
  cd(8);
  overlay({cL(norm(S("h_vtxDX_truth")), "x", kBlack, 20), cL(norm(S("h_vtxDY_truth")), "y", kRed + 1, 21)}, "lead crossing-0 vertex - truth", "#Delta [cm]", "fraction of events",
          true);
  flush();

  for (int o = 0; o < kNObj; o++)
  {
    const int nL = nLvlObj[o], Lf = nL - 1;
    const std::string on = objName[o], ot = objTitle[o];
    page(ot + " in the calo jet cone vs charged primaries in the matched truth jet cone (top: '" + lvlLab(o, Lf) + "', bottom: mean per level)",
         ot + " - reco vs truth count", 3, 2);
    for (int c = 0; c < kNPt; c++)
    {
      const std::string n = std::string("h_nTruth_nReco_") + on + "_" + ptName[c];
      cd(c + 1);
      draw2D(zSlice(S(n), Lf), ptTitle[c], true, -0.5, 30.5, -0.5, 30.5);
      line(0, 0, 30, 30);
      cd(c + 4);
      std::vector<Cv> cs;
      for (int L = 0; L < nL; L++) cs.push_back(cL(profX(zSlice(S(n), L)), lvlLab(o, L), lvlCol[L], 20));
      overlay(cs, ptTitle[c], "N_{truth} in truth jet cone", "<N_{reco}> in calo jet cone", false, -0.5, 30.5, 0, 40);
      line(0, 0, 30, 30);
    }
    flush();

    page(ot + ": efficiency for charged primaries |#eta| < 1.1, p_{T} > 0.2 GeV (top: all, bottom: in a truth jet cone)", ot + " - efficiency", 5, 2);
    for (int k = 0; k < 5; k++)
    {
      TH2 *den = S2(std::string("h_effDen_") + effVar[k]);
      TH1 *num = S(std::string("h_effNum_") + on + "_" + effVar[k]);
      for (int j = 0; j < 2; j++)
      {
        cd(j * 5 + k + 1);
        TH1D *dj = projX(den, j, j);
        std::vector<Cv> cs;
        for (int L = 0; L < nL; L++) cs.push_back(cL(ratio(projX(zSlice(num, L), j, j), dj), lvlLab(o, L), lvlCol[L], 20));
        overlay(cs, j ? "in truth jet cone" : "all", effTitle[k], "efficiency", false, k == 0 ? 0.2 : 0, k == 0 ? 20 : 0, 0, 1.6, k == 0);
      }
    }
    flush();
  }

  pageN("Fraction of matched charged primaries with more than one reco object matched", "Duplicates", 4);
  for (int o = 0; o < kNObj; o++)
  {
    cd(o + 1);
    std::vector<Cv> cs;
    for (int L = 0; L < nLvlObj[o]; L++)
    {
      TH2D *s = zSlice(S(std::string("h_dupl_") + objName[o]), L);
      cs.push_back(cL(ratio(projX(s, 2, 5), projX(s, 1, 5)), lvlLab(o, L), lvlCol[L], 20));
    }
    overlay(cs, objTitle[o], "truth p_{T} [GeV]", "N(#geq 2 matched) / N(#geq 1 matched)", false, 0.2, 20, 0, NAN, true);
  }
  flush();

  page("Track origin fractions vs p_{T} (left: all tracks, right: tracks in calo jet cones)", "Track origin", 2, 3);
  const char *orTitle[3] = {"signal secondary", "not in signal truth (pileup)", "no truth match"};
  for (int j = 0; j < 2; j++)
  {
    TH1 *h = S(j ? "h_trkOrigin_jet" : "h_trkOrigin");
    for (int r = 0; r < 3; r++)
    {
      cd(r * 2 + j + 1);
      std::vector<Cv> cs;
      for (int L = 0; L < nLvlObj[0]; L++)
      {
        TH2D *s = zSlice(h, L);
        cs.push_back(cL(ratio(projX(s, r + 1, r + 1), projX(s)), lvlLab(0, L), lvlCol[L], 20));
      }
      overlay(cs, orTitle[r], "track p_{T} [GeV]", "fraction", false, 0.2, 20, 0, NAN, true);
    }
  }
  flush();
}
}  // namespace tcqa

//____________________________________________________________ main
void drawTrackCaloQA(const std::string &simFiles =
                         "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/sim_jet12_nopileup.root,"
                         "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/sim_jet20_nopileup.root,"
                         "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/sim_jet30_nopileup.root,"
                         "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/sim_jet40_nopileup.root,"
                         "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/sim_jet50_nopileup.root",
                     const std::string &dataFile = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA/merged/data_Jet10MBD_ana581.root",
                     const std::string &outPdf = "trackCaloQA_plots.pdf")
{
  using namespace tcqa;
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadLeftMargin(0.15);
  gStyle->SetPadRightMargin(0.04);
  gStyle->SetPadTopMargin(0.1);
  gStyle->SetPadBottomMargin(0.14);
  gStyle->SetLabelSize(0.045, "xyz");
  gStyle->SetTitleSize(0.05, "xyz");
  gStyle->SetTitleOffset(1.2, "x");
  gStyle->SetTitleOffset(1.45, "y");
  gStyle->SetNdivisions(505, "x");

  std::stringstream ss(simFiles);
  std::string f;
  while (std::getline(ss, f, ','))
  {
    if (f.empty()) continue;
    auto *tf = TFile::Open(f.c_str());
    if (!tf || tf->IsZombie())
    {
      std::cout << "drawTrackCaloQA: cannot open " << f << ", skipped" << std::endl;
      continue;
    }
    Sample s;
    s.f = tf;
    s.label = gSystem->BaseName(f.c_str());
    for (const char *strip : {".root", "trackCaloQA_", "sim_", "_nopileup"})
    {
      const auto p = s.label.find(strip);
      if (p != std::string::npos) s.label.erase(p, std::string(strip).size());
    }
    TH1 *sn = fromFile(tf, "h_sampleNorm");
    s.nProc = bin(sn, 1);
    s.xsec = s.nProc > 0 ? bin(sn, 2) / s.nProc : 0;
    std::cout << "sim " << s.label << ": " << s.nProc << " events processed, sigma = " << s.xsec << " pb" << std::endl;
    sims.push_back(s);
  }
  if (!dataFile.empty())
  {
    fData = TFile::Open(dataFile.c_str());
    if (!fData || fData->IsZombie())
    {
      std::cout << "drawTrackCaloQA: cannot open " << dataFile << ", no data" << std::endl;
      fData = nullptr;
    }
  }
  if (!hasSim() && !hasData())
  {
    std::cout << "drawTrackCaloQA: no input" << std::endl;
    return;
  }

  pdfName = outPdf;
  can = new TCanvas("tcqa_can", "", 1800, 1050);
  can->Print((pdfName + "[").c_str());

  titlePage(simFiles, dataFile);
  pagesStitching();
  pagesEvents();
  for (int o = 0; o < kNObj; o++)
  {
    pageLevelSummary(o);
    for (int c = 0; c < kNPt; c++) pagesCounts(o, c);
    pagesVtxAssoc(o);
  }
  for (int o = 0; o < kNObj; o++) pagesGeometry(o);
  for (int o = 0; o < kNObj; o++) pagesInclusive(o);
  pagesTrackQuality();
  pageSiTpcMatching();
  pageCrossingDiag();
  if (hasGem())
    pagesGem();
  else
    std::cout << "drawTrackCaloQA: no GEM-current histograms in the data file (pre-v5 output), GEM pages skipped" << std::endl;
  pagesTruth();

  can->Clear();
  can->Print((pdfName + "]").c_str());
  std::cout << "drawTrackCaloQA: " << nPages << " pages written to " << pdfName << std::endl;
}
