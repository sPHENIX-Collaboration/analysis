// plotV18.C: pages for the trackCaloQA v18 histograms (h18_*; docs/v18_plan.md): where the tracks of the jets lacking a
// crossing-0 Si seed are lost. A: cut tracing by jet class (Si-partner jets = no d1 but d2, no-charged jets = no d1, no d2,
// d1 jets), N-1 counts, first failed cut. B: the Si seed of in-cone crossing-0 tracks. C: event-level n_INTT / Si crossing
// rates of crossing-0 lead-vertex tracks vs pT, eta-phi and run. G: parton-level origin (jet17 tree, sim) and dijet partner.
// Built on the plotV17.C helpers (copied below). Sim = PYTHIA jet10-50 + MB (all 10000 Detroit segments, jet pre-filter),
// no pile-up, unless noted. c17 = raw pT bin (10-15, 15-20, 20-30, >= 30) * 4 + d1 + 2 d2; region classes c17 * 2 + region.
// root -l -b -q 'plotV18.C+("<merged dir>", "v18_plots.pdf", "<png dir>")'
#include <TFile.h>
#include <TSystem.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TTree.h>
#include <TMath.h>
#include <vector>
#include <string>
#include <map>
#include <functional>
#include <algorithm>
#include <cstdio>
#include <cmath>

namespace
{
  TFile *gD = nullptr;
  std::vector<std::pair<TFile *, double>> gS;  // sim file, 1 / N
  TCanvas *gC = nullptr;
  std::string gPdf;
  double gNevD = 1, gNevS = 1;  // selected events (cutflow last bin)
  int uid = 0;
  std::vector<TObject *> keep;  // objects drawn on the current page

  TH1 *getD(const char *n)
  {
    auto *h = (TH1 *) gD->Get(n);
    if (!h) printf("missing data %s\n", n);
    return h;
  }
  TH1 *getS(const char *n)
  {
    TH1 *sum = nullptr;
    for (auto &[f, w] : gS)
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
  TH1 *get(bool sim, const char *n) { return sim ? getS(n) : getD(n); }

  template <class T>
  T *K(T *o)
  {
    if (std::find(keep.begin(), keep.end(), (TObject *) o) == keep.end()) keep.push_back(o);  // v16: idempotent
    return o;
  }

  // 1D projection on axis ax ('x' or 'y') of a TH3, summing the z classes zs (values, bin = v + 1) and restricting the
  // other of x/y to bins [lo, hi] (hi < 0: all, including under/overflow). For a TH2 the class is on y and ax must be 'x'.
  TH1D *P(TH1 *h, std::vector<int> zs, char ax = 'x', int lo = 0, int hi = -1)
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
        if (!out)
        {
          out = p;
          out->SetDirectory(nullptr);
        }
        else
        {
          out->Add(p);
          delete p;
        }
      }
    }
    return out;
  }
  // 2D map (vertical = vy, horizontal = vx axis letters) of a TH3 summed over z classes
  TH2D *P2(TH3 *h, std::vector<int> zs, const char *opt = "yx")
  {
    TH2D *out = nullptr;
    for (int z : zs)
    {
      h->GetZaxis()->SetRange(z + 1, z + 1);
      auto *p = (TH2D *) h->Project3D(opt);
      if (!out)
      {
        out = (TH2D *) p->Clone(Form("p2_%d", uid++));
        out->SetDirectory(nullptr);
      }
      else
        out->Add(p);
    }
    h->GetZaxis()->SetRange(0, 0);
    return out;
  }
  // integral of a TH3 over z classes zs and x bins [x1,x2], y bins [y1,y2] (-1: all)
  double I3(TH3 *h, std::vector<int> zs, int x1 = 0, int x2 = -1, int y1 = 0, int y2 = -1)
  {
    if (x2 < 0) x2 = h->GetNbinsX() + 1;
    if (y2 < 0) y2 = h->GetNbinsY() + 1;
    double s = 0;
    for (int z : zs) s += h->Integral(x1, x2, y1, y2, z + 1, z + 1);
    return s;
  }

  void style(TH1 *h, int col, int ms = 20, int ls = 1)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetLineStyle(ls);
    h->SetLineWidth(2);
    h->SetMarkerStyle(ms);
    h->SetMarkerSize(0.7);
  }
  void norm(TH1 *h, double n = -1)
  {
    if (n < 0) n = h->Integral(0, h->GetNbinsX() + 1);
    if (n > 0) h->Scale(1.0 / n);
  }
  void binw(TH1 *h)
  {
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      const double w = h->GetBinWidth(i);
      h->SetBinContent(i, h->GetBinContent(i) / w);
      h->SetBinError(i, h->GetBinError(i) / w);
    }
  }
  TH1D *hRatio(TH1 *a, TH1 *b, const char *yt = "")
  {
    auto *r = (TH1D *) a->Clone(Form("r_%d", uid++));
    r->SetDirectory(nullptr);
    r->Divide(b);
    r->GetYaxis()->SetTitle(yt);
    return r;
  }
  // mean of x vs y for a TH3 restricted to z classes (x is the variable, y the binning variable)
  TH1D *meanVsY(TH3 *h, std::vector<int> zs, int minN = 20)
  {
    TH2D *m = P2(h, zs, "xy");  // horizontal y, vertical x
    auto *pr = m->ProfileX(Form("pf_%d", uid++));
    auto *out = pr->ProjectionX(Form("pm_%d", uid++), "e");
    out->SetDirectory(nullptr);
    for (int i = 1; i <= out->GetNbinsX(); i++)
      if (pr->GetBinEntries(i) < minN)
      {
        out->SetBinContent(i, 0);
        out->SetBinError(i, 0);
      }
    delete pr;
    delete m;
    return out;
  }

  void page(int nx, int ny)
  {
    for (auto *o : keep) delete o;
    keep.clear();
    gC->Clear();
    gC->Divide(nx, ny, 0.004, 0.004);
  }
  std::string gPng;  // if set, also write each page as <gPng>/pNN.png
  int gPage = 0;
  void flush()
  {
    gC->Print(gPdf.c_str());
    gPage++;
    if (!gPng.empty()) gC->Print(Form("%s/p%02d.png", gPng.c_str(), gPage));
  }
  TLegend *leg(double x1 = 0.55, double y1 = 0.6, double x2 = 0.88, double y2 = 0.88)
  {
    auto *l = K(new TLegend(x1, y1, x2, y2));
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(0.04);
    return l;
  }
  void label(const char *t, double x = 0.13, double y = 0.92, double sz = 0.045)
  {
    auto *l = K(new TLatex(x, y, t));
    l->SetNDC();
    l->SetTextSize(sz);
    l->Draw();
  }
  void hline(double y, double x1, double x2, int st = 2)
  {
    auto *l = K(new TLine(x1, y, x2, y));
    l->SetLineStyle(st);
    l->SetLineColor(kGray + 1);
    l->Draw();
  }
  // draw a list of histograms with common y range
  void drawAll(std::vector<TH1 *> hs, const char *opt, double ylo, double yhi, bool logy = false)
  {
    bool first = true;
    for (auto *h : hs)
    {
      if (!h) continue;
      K(h);
      if (first)
      {
        h->SetMinimum(ylo);
        h->SetMaximum(yhi);
        h->Draw(opt);
        first = false;
      }
      else
        h->Draw(Form("%s same", opt));
    }
    gPad->SetLogy(logy);
  }
  double maxOf(std::vector<TH1 *> hs)
  {
    double m = 0;
    for (auto *h : hs)
      if (h) m = std::max(m, h->GetMaximum());
    return m;
  }

  // Jet classes c = si + 2 role. cls(k, role): k 0 inclusive, 1 Si, 2 no Si
  std::vector<int> cls(int k, int role = 0)
  {
    if (k == 0) return {2 * role, 2 * role + 1};
    if (k == 1) return {2 * role + 1};
    return {2 * role};
  }
  const char *kClsName[3] = {"inclusive", "with xing-0 Si seed", "no xing-0 Si seed"};
  const char *kRoleName[4] = {"all", "tag", "probe", "untagged"};
  const int kClsCol[3] = {kBlack, kAzure + 2, kRed + 1};
  // raw jet pT bins of the jb5 axes: 1 10-12, 2 12-15, 3 15-20, 4 20-30, 5 30-60 (+overflow 6)
  struct JB
  {
    int lo, hi;
    const char *t;
  };
  const JB kJB[3] = {{1, 2, "raw 10-15 GeV"}, {3, 3, "raw 15-20 GeV"}, {4, 6, "raw 20+ GeV"}};

  // number of jets of class list zs in jet pT bins [b1,b2] (from h12_chFrac, filled once per jet per class)
  double nJets(TH3 *chFrac, std::vector<int> zs, int b1, int b2) { return I3(chFrac, zs, 0, -1, b1, b2); }
  // classes list for z = (c * 2 + q) * 2 + s
  std::vector<int> zcq(std::vector<int> cs, int q, int s)
  {
    std::vector<int> o;
    for (int c : cs) o.push_back((c * 2 + q) * 2 + s);
    return o;
  }
  std::vector<int> zc1(std::vector<int> cs, int q)
  {
    std::vector<int> o;
    for (int c : cs) o.push_back(c * 2 + q);
    return o;
  }
  int bin(TAxis *a, double v) { return a->FindFixBin(v); }
}  // namespace

// ------------------------------------------------------------------------------------------------------------------
void pageText(const std::vector<std::string> &lines)
{
  page(1, 1);
  gC->cd(1);
  double y = 0.93;
  for (const auto &s : lines)
  {
    label(s.c_str(), 0.05, y, 0.028);
    y -= 0.042;
  }
  flush();
}

// ---- v16
namespace
{
  TFile *gPU = nullptr;  // pile-up MB sample
  double gWPU = 1;
  const char *kPb[4] = {"raw 10-15 GeV", "raw 15-20 GeV", "raw 20-30 GeV", "raw #geq 30 GeV"};
  int c16(int role, int pb, int si) { return (role * 4 + pb) * 2 + si; }
  std::vector<int> C(int si, std::vector<int> pbs, int role = 0)
  {
    std::vector<int> o;
    for (int p : pbs)
    {
      if (si != 0) o.push_back(c16(role, p, 1));
      if (si != 1) o.push_back(c16(role, p, 0));
    }
    return o;
  }
  // jets of the classes zs (h16_tpcN: cone, status "all", one fill per jet)
  double nJ(bool sim, std::vector<int> zs) { return I3((TH3 *) get(sim, "h16_tpcN"), zs, 0, -1, 4, 4); }
  const int kCol[2] = {kRed + 1, kAzure + 2};  // no Si, Si
  const char *kSiN[2] = {"no Si", "Si"};
  // 4 curves: data/sim x noSi/Si, of the x projection of hn with y bins [y1,y2], normalised per jet
  std::vector<TH1 *> four(const char *hn, std::vector<int> pbs, int y1, int y2, int rebin = 1, bool perJet = true, int role = 0)
  {
    std::vector<TH1 *> o;
    for (int sim = 0; sim < 2; sim++)
      for (int si = 0; si < 2; si++)
      {
        auto zs = C(si, pbs, role);
        auto *h = P(get(sim, hn), zs, 'x', y1, y2);
        if (rebin > 1) h->Rebin(rebin);
        norm(h, perJet ? nJ(sim, zs) : -1);
        style(h, kCol[si], sim ? 24 : 20, sim ? 2 : 1);
        h->SetTitle("");
        o.push_back(h);
      }
    return o;
  }
  TLegend *leg4(std::vector<TH1 *> hs, double x1 = 0.55, double y1 = 0.62)
  {
    auto *l = leg(x1, y1, x1 + 0.33, y1 + 0.26);
    const char *n[4] = {"data no Si", "data Si", "sim no Si", "sim Si"};
    for (int k = 0; k < 4; k++)
      if (hs[k]) l->AddEntry(hs[k], n[k], k < 2 ? "lp" : "l");
    return l;
  }
  // mean of the x projection over y bins [y1,y2]
  double meanX(bool sim, const char *hn, std::vector<int> zs, int y1, int y2)
  {
    auto *h = P(get(sim, hn), zs, 'x', y1, y2);
    double m = h->GetMean();
    delete h;
    return m;
  }
  // fraction of the x projection with |x| > a
  double farFrac(TH1 *h, double a)
  {
    const double t = h->Integral(0, h->GetNbinsX() + 1);
    if (t <= 0) return -1;
    return 1 - h->Integral(h->FindFixBin(-a + 1e-6), h->FindFixBin(a - 1e-6)) / t;
  }
  // a/b with binomial errors from the weighted counts (approximate for weighted sim)
  TH1D *frac(TH1 *a, TH1 *b)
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
      // effective N from the denominator's errors (= N for unit weights)
      const double e2 = b->GetBinError(i) * b->GetBinError(i);
      const double neff = e2 > 0 ? n * n / e2 : n;
      r->SetBinContent(i, f);
      r->SetBinError(i, std::sqrt(std::max(f * (1 - f), 1.0 / neff) / neff));
    }
    return r;
  }
}  // namespace


// ---- v17
namespace
{
  std::vector<std::pair<TFile *, double>> gSJ;  // sim jet samples only (no MB)
  bool gWithMB = false;                         // getS17: include the MB sample
  TH1 *getS17(const char *n)
  {
    auto &L = gWithMB ? gS : gSJ;
    TH1 *sum = nullptr;
    for (auto &[f, w] : L)
    {
      auto *h = (TH1 *) f->Get(n);
      if (!h)
      {
        printf("missing sim %s\n", n);
        return nullptr;
      }
      if (!sum)
      {
        sum = (TH1 *) h->Clone(Form("%s_s17_%d", n, uid++));
        sum->SetDirectory(nullptr);
        sum->Reset();
      }
      sum->Add(h, w);
    }
    return sum;
  }
  TH1 *g17(bool sim, const char *n) { return sim ? getS17(n) : getD(n); }
  const char *kPb17[4] = {"raw 10-15 GeV", "raw 15-20 GeV", "raw 20-30 GeV", "raw #geq 30 GeV"};
  // c17 = pb * 4 + d1 + 2 d2. def 1: split by d1, def 2: split by d2. has = 0 (lacks) / 1 (has) / -1 (both)
  std::vector<int> C17(int def, int has, std::vector<int> pbs)
  {
    std::vector<int> o;
    for (int p : pbs)
      for (int c = 0; c < 4; c++)
      {
        const int b = def == 1 ? (c & 1) : ((c >> 1) & 1);
        if (has < 0 || b == has) o.push_back(p * 4 + c);
      }
    return o;
  }
  // region classes z = c17 * 2 + r
  std::vector<int> R17(std::vector<int> cs, int r)
  {
    std::vector<int> o;
    for (int c : cs) o.push_back(c * 2 + r);
    return o;
  }
  // jets of classes zs: h17_fch is filled once per selected jet
  std::map<std::string, TH1 *> gCache;
  TH1 *G(bool sim, const char *n)
  {
    const std::string k = std::string(sim ? "s:" : "d:") + n + (gWithMB ? ":mb" : "");
    auto it = gCache.find(k);
    if (it != gCache.end()) return it->second;
    auto *h = g17(sim, n);
    gCache[k] = h;
    return h;
  }
  double nJ17(bool sim, std::vector<int> zs) { return I3((TH3 *) G(sim, "h17_fch"), zs); }
  // 4 curves data/sim x lacks/has (definition def), x projection of hn with y bins [y1,y2], per jet; regions: r >= 0 uses z = c*2+r
  std::vector<TH1 *> four17(const char *hn, std::vector<int> pbs, int y1, int y2, int def = 1, int rebin = 1, int r = -1, bool perJet = true)
  {
    std::vector<TH1 *> o;
    for (int sim = 0; sim < 2; sim++)
      for (int has = 0; has < 2; has++)
      {
        auto cs = C17(def, has, pbs);
        auto zs = r >= 0 ? R17(cs, r) : cs;
        TH1 *src = G(sim, hn);
        TH1D *h = nullptr;
        if (src->GetDimension() == 2)
        {
          // TH2 with classes on y
          auto *h2 = (TH2 *) src;
          for (int z : zs)
          {
            auto *p = h2->ProjectionX(Form("q_%d", uid++), z + 1, z + 1, "e");
            if (!h)
            {
              h = p;
              h->SetDirectory(nullptr);
            }
            else
            {
              h->Add(p);
              delete p;
            }
          }
        }
        else
          h = P(src, zs, 'x', y1, y2);
        if (rebin > 1) h->Rebin(rebin);
        norm(h, perJet ? nJ17(sim, cs) : -1);
        style(h, kCol[has == 0 ? 0 : 1], sim ? 24 : 20, sim ? 2 : 1);
        h->SetTitle("");
        o.push_back(h);
      }
    return o;
  }
  TLegend *leg17(std::vector<TH1 *> hs, int def = 1, double x1 = 0.55, double y1 = 0.62)
  {
    auto *l = leg(x1, y1, x1 + 0.33, y1 + 0.26);
    const char *n1[4] = {"data no d1", "data d1", "sim no d1", "sim d1"};
    const char *n2[4] = {"data no d2", "data d2", "sim no d2", "sim d2"};
    for (int k = 0; k < 4; k++)
      if (hs[k]) l->AddEntry(hs[k], def == 1 ? n1[k] : n2[k], k < 2 ? "lp" : "l");
    return l;
  }
  void printMeans(const char *what, std::vector<TH1 *> hs, double cut = NAN, bool below = true)
  {
    const char *n[4] = {"data lacks", "data has  ", "sim lacks ", "sim has   "};
    for (int k = 0; k < 4; k++)
    {
      if (!hs[k]) continue;
      const double t = hs[k]->Integral(0, hs[k]->GetNbinsX() + 1);
      double f = NAN;
      if (std::isfinite(cut) && t > 0)
      {
        const int b = hs[k]->FindFixBin(cut);
        f = below ? hs[k]->Integral(0, b - 1) / t : hs[k]->Integral(b, hs[k]->GetNbinsX() + 1) / t;
      }
      printf("  %s %s: mean %.3f rms %.3f", what, n[k], hs[k]->GetMean(), hs[k]->GetRMS());
      if (std::isfinite(cut)) printf("  frac %s %.3g: %.3f", below ? "<" : ">=", cut, f);
      printf("\n");
    }
  }
}  // namespace


// ================================================================================================================
// ---- v18
namespace
{
  // jet classes of v18: 0 = no-charged (no d1, no d2), 1 = Si-partner (no d1, d2), 2 = d1 (any d2)
  const char *kJC[3] = {"no-charged (no d1, no d2)", "Si-partner (no d1, d2)", "d1 jets"};
  const char *kJCs[3] = {"no-charged", "Si-partner", "d1"};
  std::vector<int> C18(int jc, std::vector<int> pbs)
  {
    std::vector<int> o;
    for (int p : pbs)
    {
      if (jc == 0) o.push_back(p * 4 + 0);
      if (jc == 1) o.push_back(p * 4 + 2);
      if (jc == 2)
      {
        o.push_back(p * 4 + 1);
        o.push_back(p * 4 + 3);
      }
    }
    return o;
  }
  const std::vector<std::vector<int>> kPB18 = {{0}, {1, 2}};
  const char *kPB18n[2] = {"raw 10-15 GeV", "raw 15-30 GeV"};
  const char *kLvl[8] = {"all", "xing 0", "lead vtx", "DCA", "n_{INTT}", "n_{MVTX}", "n_{TPC}", "quality"};
  const char *kCut[6] = {"lead vtx", "DCA", "n_{INTT}", "n_{MVTX}", "n_{TPC}", "quality"};

  // mean per jet (and its error) of x bin xb (0-based value) of a TH2 (x, class y), from the n and n^2 weighted versions
  std::pair<double, double> meanPerJet(bool sim, const char *hn, const char *hn2, int xb, std::vector<int> cs)
  {
    auto *h = (TH2 *) G(sim, hn);
    auto *h2 = (TH2 *) G(sim, hn2);
    double s = 0, s2 = 0;
    for (int c : cs)
    {
      s += h->GetBinContent(xb + 1, c + 1);
      s2 += h2->GetBinContent(xb + 1, c + 1);
    }
    const double n = nJ17(sim, cs);
    if (n <= 0) return {NAN, NAN};
    const double m = s / n, v = std::max(0., s2 / n - m * m);
    // effective number of jets (weighted sim): use the h17_fch sumw2
    double sw = 0, sw2 = 0;
    auto *f = (TH3 *) G(sim, "h17_fch");
    for (int c : cs)
      for (int i = 0; i <= f->GetNbinsX() + 1; i++)
        for (int j = 0; j <= f->GetNbinsY() + 1; j++)
        {
          const int b = f->GetBin(i, j, c + 1);
          sw += f->GetBinContent(b);
          sw2 += f->GetSumw2()->GetSize() ? f->GetSumw2()->At(b) : f->GetBinContent(b);
        }
    const double neff = sw2 > 0 ? sw * sw / sw2 : n;
    return {m, std::sqrt(v / std::max(1., neff))};
  }

  // A1: mean tracks per jet at each cumulative cut level, by class; data vs sim and data / sim
  void s18Levels(int r)
  {
    for (int ip = 0; ip < 2; ip++)
    {
      page(3, 2);
      printf("\n== A1 mean tracks per jet by cut level, %s, %s ==\n", r ? "perp cone" : "cone", kPB18n[ip]);
      for (int jc = 0; jc < 3; jc++)
      {
        auto cs = C18(jc, kPB18[ip]);
        TH1D *h[2];
        for (int sim = 0; sim < 2; sim++)
        {
          h[sim] = K(new TH1D(Form("lv%d_%d", sim, uid++), Form("%s, %s (%s);;mean tracks p_{T}>0.5 per jet", kJC[jc], kPB18n[ip], r ? "perp" : "cone"), 8, -0.5, 7.5));
          for (int l = 0; l < 8; l++)
          {
            auto m = meanPerJet(sim, "h18_lvlSum", "h18_lvlSum2", l * 2 + r, cs);
            h[sim]->SetBinContent(l + 1, m.first);
            h[sim]->SetBinError(l + 1, m.second);
            h[sim]->GetXaxis()->SetBinLabel(l + 1, kLvl[l]);
          }
          style(h[sim], sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
        }
        gC->cd(jc + 1);
        h[0]->SetMinimum(0);
        h[0]->SetMaximum(1.3 * std::max(h[0]->GetMaximum(), h[1]->GetMaximum()));
        h[0]->Draw("pe");
        h[1]->Draw("pe same");
        auto *l = leg(0.6, 0.75, 0.88, 0.88);
        l->AddEntry(h[0], Form("data (%.0f jets)", nJ17(false, cs)), "lp");
        l->AddEntry(h[1], "sim", "lp");
        l->Draw();
        gC->cd(jc + 4);
        auto *rt = K(hRatio(h[0], h[1], "data / sim"));
        rt->SetTitle(";;data / sim");
        rt->SetMinimum(0);
        rt->SetMaximum(std::min(3.0, 1.3 * rt->GetMaximum()));
        rt->Draw("pe");
        hline(1, -0.5, 7.5);
        printf("  %-12s data:", kJCs[jc]);
        for (int b = 1; b <= 8; b++) printf(" %.3f", h[0]->GetBinContent(b));
        printf("\n  %-12s sim :", "");
        for (int b = 1; b <= 8; b++) printf(" %.3f", h[1]->GetBinContent(b));
        printf("\n  %-12s d/s :", "");
        for (int b = 1; b <= 8; b++) printf(" %.2f", rt->GetBinContent(b));
        printf("\n");
      }
      flush();
    }
  }

  // A2: N-1: tracks per jet passing all cuts but one, relative to all cuts (gain from relaxing that cut)
  void s18Nm1()
  {
    for (int ip = 0; ip < 2; ip++)
    {
      page(3, 2);
      printf("\n== A2 N-1 per jet (cone), %s: gain = N-1 / all cuts; data / sim of the N-1 count ==\n", kPB18n[ip]);
      for (int jc = 0; jc < 3; jc++)
      {
        auto cs = C18(jc, kPB18[ip]);
        TH1D *g[2], *n1[2];
        for (int sim = 0; sim < 2; sim++)
        {
          const auto all = meanPerJet(sim, "h18_lvlSum", "h18_lvlSum2", 7 * 2, cs);
          g[sim] = K(new TH1D(Form("nm%d_%d", sim, uid++), Form("%s, %s;cut left out;(N-1) / (all cuts), per jet", kJC[jc], kPB18n[ip]), 6, -0.5, 5.5));
          n1[sim] = K(new TH1D(Form("nn%d_%d", sim, uid++), Form("%s;cut left out;N-1 tracks per jet", kJC[jc]), 6, -0.5, 5.5));
          for (int k = 0; k < 6; k++)
          {
            auto m = meanPerJet(sim, "h18_nm1Sum", "h18_nm1Sum2", k * 2, cs);
            n1[sim]->SetBinContent(k + 1, m.first);
            n1[sim]->SetBinError(k + 1, m.second);
            g[sim]->SetBinContent(k + 1, all.first > 0 ? m.first / all.first : 0);
            g[sim]->GetXaxis()->SetBinLabel(k + 1, kCut[k]);
            n1[sim]->GetXaxis()->SetBinLabel(k + 1, kCut[k]);
          }
          style(g[sim], sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
          style(n1[sim], sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
          printf("  %-12s %s all-cut %.3f | N-1:", kJCs[jc], sim ? "sim " : "data", all.first);
          for (int k = 0; k < 6; k++) printf(" %s %.3f (x%.2f)", kCut[k], n1[sim]->GetBinContent(k + 1), g[sim]->GetBinContent(k + 1));
          printf("\n");
        }
        gC->cd(jc + 1);
        g[0]->SetMinimum(0.9);
        g[0]->SetMaximum(std::max(1.5, 1.2 * std::max(g[0]->GetMaximum(), g[1]->GetMaximum())));
        g[0]->Draw("p");
        g[1]->Draw("p same");
        hline(1, -0.5, 5.5);
        auto *l = leg(0.6, 0.75, 0.88, 0.88);
        l->AddEntry(g[0], "data", "p");
        l->AddEntry(g[1], "sim", "p");
        l->Draw();
        gC->cd(jc + 4);
        auto *rt = K(hRatio(n1[0], n1[1], "data / sim"));
        rt->SetTitle(";cut left out;data / sim of N-1 tracks per jet");
        // reference: data / sim at all cuts
        const auto ad = meanPerJet(false, "h18_lvlSum", "h18_lvlSum2", 14, cs), as = meanPerJet(true, "h18_lvlSum", "h18_lvlSum2", 14, cs);
        rt->SetMinimum(0);
        rt->SetMaximum(1.6);
        rt->Draw("pe");
        hline(1, -0.5, 5.5);
        hline(ad.first / as.first, -0.5, 5.5, 3);
        label(Form("dotted: all cuts, %.2f", ad.first / as.first), 0.15, 0.2, 0.04);
      }
      flush();
    }
  }

  // A3: first failed cut of in-cone crossing-0 tracks, by class
  void s18FirstFail()
  {
    printf("\n== A3 first failed cut (in-cone xing-0 tracks pT > 0.5), fractions ==\n");
    const char *ff[7] = {"lead vtx", "DCA", "n_{INTT}", "n_{MVTX}", "n_{TPC}", "quality", "passes"};
    for (int ip = 0; ip < 2; ip++)
    {
      page(3, 2);
      for (int jc = 0; jc < 3; jc++)
        for (int row = 0; row < 2; row++)
        {
          // row 0: all pT; row 1: pT 0.5-1 and 1-2 separately for data
          gC->cd(row * 3 + jc + 1);
          std::vector<TH1 *> hs;
          auto *l = leg(0.15, 0.6, 0.5, 0.88);
          const int nCurves = row == 0 ? 2 : 4;
          for (int ic = 0; ic < nCurves; ic++)
          {
            const int sim = ic % 2;
            const int pt = row == 0 ? -1 : ic / 2;  // 0: 0.5-1, 1: 1-2
            auto *h3 = (TH3 *) G(sim, "h18_firstFail");
            auto *h = K(P(h3, C18(jc, kPB18[ip]), 'x', pt < 0 ? 0 : pt + 1, pt < 0 ? -1 : pt + 1));
            norm(h);
            for (int b = 1; b <= 7; b++) h->GetXaxis()->SetBinLabel(b, ff[b - 1]);
            style(h, sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
            if (row == 1) style(h, ic / 2 ? kRed + 1 : (sim ? kBlue + 1 : kBlack), sim ? 24 : 20, sim ? 2 : 1);
            h->SetTitle(Form("%s, %s%s;first failed cut;fraction of xing-0 tracks", kJC[jc], kPB18n[ip], row ? ", by track p_{T}" : ""));
            hs.push_back(h);
            l->AddEntry(h, Form("%s%s", sim ? "sim" : "data", row ? (pt ? " p_{T} 1-2" : " p_{T} 0.5-1") : ""), "lp");
            if (row == 0)
            {
              printf("  %s %-12s %s:", kPB18n[ip], kJCs[jc], sim ? "sim " : "data");
              for (int b = 1; b <= 7; b++) printf(" %s %.3f", ff[b - 1], h->GetBinContent(b));
              printf("\n");
            }
          }
          hs[0]->SetMinimum(0);
          hs[0]->SetMaximum(1.05);
          hs[0]->Draw("pe");
          for (size_t i = 1; i < hs.size(); i++) hs[i]->Draw("pe same");
          l->Draw();
        }
      flush();
    }
  }

  // B: Si seed of in-cone crossing-0 tracks
  void s18Si()
  {
    printf("\n== B Si seed of in-cone xing-0 tracks (raw 10-30) ==\n");
    const std::vector<int> pbs = {0, 1, 2};
    // B1: n_INTT and own crossing (h18_siA x = nINTT * 4 + xing), split by passing all cuts (y / 4)
    const char *xs[4] = {"xing 0", "xing #neq 0", "unset", "no Si"};
    page(3, 2);
    for (int pass = 0; pass < 2; pass++)
      for (int jc = 0; jc < 3; jc++)
      {
        gC->cd(pass * 3 + jc + 1);
        std::vector<TH1 *> hs;
        auto *l = leg(0.55, 0.7, 0.88, 0.88);
        for (int sim = 0; sim < 2; sim++)
        {
          auto *h3 = (TH3 *) G(sim, "h18_siA");
          auto *h = K(P(h3, C18(jc, pbs), 'x', pass * 4 + 1, pass * 4 + 4));
          norm(h);
          for (int b = 1; b <= 12; b++) h->GetXaxis()->SetBinLabel(b, Form("I%s %s", (b - 1) / 4 == 2 ? "2+" : Form("%d", (b - 1) / 4), xs[(b - 1) % 4]));
          h->GetXaxis()->LabelsOption("v");
          style(h, sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
          h->SetTitle(Form("%s, tracks %s all cuts;Si seed n_{INTT}, own crossing;fraction", kJC[jc], pass ? "passing" : "failing"));
          hs.push_back(h);
          l->AddEntry(h, sim ? "sim" : "data", "lp");
          // summaries
          double i0 = 0, xn = 0, un = 0;
          for (int b = 1; b <= 12; b++)
          {
            const int ni = (b - 1) / 4, x = (b - 1) % 4;
            if (ni == 0) i0 += h->GetBinContent(b);
            if (x == 1) xn += h->GetBinContent(b);
            if (x >= 2) un += h->GetBinContent(b);
          }
          printf("  %-12s %s %s: Si n_INTT=0 %.3f | Si own xing!=0 %.3f | unset/no Si %.3f\n", kJCs[jc], pass ? "pass" : "fail", sim ? "sim " : "data", i0, xn, un);
        }
        hs[0]->SetMinimum(0);
        hs[0]->SetMaximum(1.2 * maxOf(hs));
        hs[0]->Draw("pe");
        hs[1]->Draw("pe same");
        l->Draw();
      }
    flush();
    // B2: pairing source and n_MVTX (h18_siB: x = source, y = nMVTX * 2 + pass)
    const char *src[5] = {"Si = TPC", "Si only", "TPC only", "unset", "other"};
    page(3, 2);
    for (int jc = 0; jc < 3; jc++)
    {
      gC->cd(jc + 1);
      std::vector<TH1 *> hs;
      auto *l = leg(0.55, 0.7, 0.88, 0.88);
      for (int sim = 0; sim < 2; sim++)
        for (int pass = 0; pass < 2; pass++)
        {
          auto *h3 = (TH3 *) G(sim, "h18_siB");
          TH1D *h = nullptr;
          for (int m = 0; m < 3; m++)
          {
            auto *p = P(h3, C18(jc, pbs), 'x', m * 2 + pass + 1, m * 2 + pass + 1);
            if (!h)
              h = p;
            else
            {
              h->Add(p);
              delete p;
            }
          }
          K(h);
          norm(h);
          for (int b = 1; b <= 5; b++) h->GetXaxis()->SetBinLabel(b, src[b - 1]);
          style(h, pass ? kGreen + 2 : (sim ? kBlue + 1 : kBlack), sim ? 24 : 20, sim ? 2 : 1);
          h->SetTitle(Form("%s;pair crossing decided by;fraction", kJC[jc]));
          hs.push_back(h);
          l->AddEntry(h, Form("%s, %s", sim ? "sim" : "data", pass ? "pass" : "fail"), "lp");
          printf("  %-12s %s %s pair-xing source:", kJCs[jc], sim ? "sim " : "data", pass ? "pass" : "fail");
          for (int b = 1; b <= 5; b++) printf(" %s %.3f", src[b - 1], h->GetBinContent(b));
          printf("\n");
        }
      hs[0]->SetMinimum(0);
      hs[0]->SetMaximum(1.1);
      hs[0]->Draw("pe");
      for (size_t i = 1; i < hs.size(); i++) hs[i]->Draw("pe same");
      l->Draw();
      // Si-only pT / track pT
      gC->cd(jc + 4);
      hs.clear();
      auto *l2 = leg(0.55, 0.7, 0.88, 0.88);
      for (int sim = 0; sim < 2; sim++)
        for (int pass = 0; pass < 2; pass++)
        {
          auto *h = K(P((TH3 *) G(sim, "h18_siPt"), C18(jc, pbs), 'x', pass + 1, pass + 1));
          h->Rebin(2);
          norm(h);
          style(h, pass ? kGreen + 2 : (sim ? kBlue + 1 : kBlack), sim ? 24 : 20, sim ? 2 : 1);
          h->SetTitle(Form("%s;Si seed p_{T} / track p_{T};fraction", kJC[jc]));
          hs.push_back(h);
          l2->AddEntry(h, Form("%s, %s", sim ? "sim" : "data", pass ? "pass" : "fail"), "l");
        }
      hs[0]->SetMinimum(0);
      hs[0]->SetMaximum(1.2 * maxOf(hs));
      hs[0]->Draw("hist");
      for (size_t i = 1; i < hs.size(); i++) hs[i]->Draw("hist same");
      l2->Draw();
    }
    flush();
  }

  // C: event-level rates of crossing-0 lead-vertex tracks (h18_trkCat: x = pT, y = category)
  TH1D *catRatio(bool sim, int num, int den)
  {
    auto *h = (TH2 *) G(sim, "h18_trkCat");
    auto *a = h->ProjectionX(Form("cn_%d", uid++), num + 1, num + 1, "e");
    auto *b = h->ProjectionX(Form("cd_%d", uid++), den + 1, den + 1, "e");
    a->SetDirectory(nullptr);
    a->Divide(a, b, 1, 1, sim ? "" : "B");
    delete b;
    return a;
  }
  void s18Trk()
  {
    printf("\n== C crossing-0 lead-vertex tracks pT > 0.5 (all selected events) ==\n");
    page(3, 2);
    struct R
    {
      int num, den;
      const char *t;
    };
    const R rs[6] = {{1, 0, "fraction with track n_{INTT} = 0"}, {2, 0, "fraction with Si own crossing #neq 0"}, {3, 0, "fraction Si crossing unset / no Si"},
                     {5, 4, "P(n_{INTT} ok | DCA ok)"}, {6, 5, "P(n_{MVTX} ok | DCA, n_{INTT} ok)"}, {7, 0, "fraction passing all cuts"}};
    for (int i = 0; i < 6; i++)
    {
      gC->cd(i + 1);
      gPad->SetLogx();
      TH1D *h[2];
      for (int sim = 0; sim < 2; sim++)
      {
        h[sim] = K(catRatio(sim, rs[i].num, rs[i].den));
        style(h[sim], sim ? kBlue + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
        h[sim]->SetTitle(Form(";track p_{T} [GeV];%s", rs[i].t));
      }
      h[0]->SetMinimum(0);
      h[0]->SetMaximum(std::min(1.1, 1.3 * std::max(h[0]->GetMaximum(), h[1]->GetMaximum())));
      h[0]->Draw("pe");
      h[1]->Draw("pe same");
      auto *l = leg(0.6, 0.75, 0.88, 0.88);
      l->AddEntry(h[0], "data", "lp");
      l->AddEntry(h[1], "sim", "lp");
      l->Draw();
      printf("  %-40s data:", rs[i].t);
      for (int b = 1; b <= h[0]->GetNbinsX(); b++) printf(" %.3f", h[0]->GetBinContent(b));
      printf("\n  %-40s sim :", "");
      for (int b = 1; b <= h[1]->GetNbinsX(); b++) printf(" %.3f", h[1]->GetBinContent(b));
      printf("\n");
    }
    flush();
    // eta-phi maps: n_INTT = 0 fraction, data, sim, data - sim; and P(n_INTT ok | DCA ok) data / sim
    page(2, 2);
    TH2D *m[2][2];  // [sim][0: nINTT=0 frac, 1: INTT eff]
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h3 = (TH3 *) G(sim, "h18_trkMap");
      auto proj = [&](int c) { return P2(h3, {c}, "yx"); };
      auto *c0 = proj(0), *c1 = proj(1), *c4 = proj(4), *c5 = proj(5);
      m[sim][0] = c1;
      m[sim][0]->Divide(c0);
      m[sim][1] = c5;
      m[sim][1]->Divide(c4);
      delete c0;
      delete c4;
      K(m[sim][0]);
      K(m[sim][1]);
    }
    gC->cd(1);
    m[0][0]->SetTitle("data: fraction of xing-0 lead-vtx tracks with n_{INTT} = 0;#eta;#phi");
    m[0][0]->SetMinimum(0);
    m[0][0]->SetMaximum(0.6);
    m[0][0]->Draw("colz");
    gC->cd(2);
    m[1][0]->SetTitle("sim: fraction with n_{INTT} = 0;#eta;#phi");
    m[1][0]->SetMinimum(0);
    m[1][0]->SetMaximum(0.6);
    m[1][0]->Draw("colz");
    gC->cd(3);
    auto *rr = K((TH2D *) m[0][1]->Clone(Form("rr_%d", uid++)));
    rr->Divide(m[1][1]);
    rr->SetTitle("P(n_{INTT} ok | DCA ok): data / sim;#eta;#phi");
    rr->SetMinimum(0.5);
    rr->SetMaximum(1.2);
    rr->Draw("colz");
    gC->cd(4);
    // projections vs phi and eta of the data / sim INTT efficiency
    {
      auto *h3d = (TH3 *) G(false, "h18_trkMap"), *h3s = (TH3 *) G(true, "h18_trkMap");
      auto effPhi = [&](TH3 *h3, bool sim)
      {
        auto *a = P(h3, {5}, 'y'), *b = P(h3, {4}, 'y');
        a->Divide(a, b, 1, 1, sim ? "" : "B");
        delete b;
        return a;
      };
      auto *ed = K(effPhi(h3d, false)), *es = K(effPhi(h3s, true));
      auto *r = K(hRatio(ed, es, ""));
      style(r, kBlack);
      r->SetTitle(";#phi;P(n_{INTT} ok | DCA ok) data / sim");
      r->SetMinimum(0.5);
      r->SetMaximum(1.2);
      r->Draw("pe");
      hline(1, -M_PI, M_PI);
      int nLow = 0;
      for (int b = 1; b <= r->GetNbinsX(); b++)
        if (r->GetBinContent(b) < 0.85) nLow++;
      printf("  INTT efficiency data/sim vs phi: %d of %d phi bins < 0.85\n", nLow, r->GetNbinsX());
    }
    flush();
    // per run (data)
    page(1, 1);
    {
      auto *h = (TH2 *) G(false, "h18_trkRun");
      std::vector<double> x, y0, y1, y2, e0;
      std::vector<int> runs;
      for (int b = 1; b <= h->GetNbinsX(); b++)
      {
        const double n0 = h->GetBinContent(b, 1);
        if (n0 < 2000) continue;
        runs.push_back((int) h->GetXaxis()->GetBinCenter(b));
        x.push_back(runs.size() - 1);
        y0.push_back(h->GetBinContent(b, 2) / n0);
        y1.push_back(h->GetBinContent(b, 3) / n0);
        y2.push_back(h->GetBinContent(b, 5) > 0 ? h->GetBinContent(b, 6) / h->GetBinContent(b, 5) : 0);
        e0.push_back(0);
      }
      auto mk = [&](std::vector<double> &y, int col, int ms)
      {
        auto *g = K(new TGraphErrors(x.size(), x.data(), y.data(), e0.data(), e0.data()));
        g->SetMarkerColor(col);
        g->SetLineColor(col);
        g->SetMarkerStyle(ms);
        return g;
      };
      auto *fr = K(new TH1D(Form("frr_%d", uid++), "data per run (#geq 2000 xing-0 lead-vtx tracks);run;fraction", std::max<int>(1, x.size()), -0.5, x.size() - 0.5));
      for (size_t i = 0; i < runs.size(); i++) fr->GetXaxis()->SetBinLabel(i + 1, Form("%d", runs[i]));
      fr->GetXaxis()->LabelsOption("v");
      fr->SetMinimum(0);
      fr->SetMaximum(1.1);
      fr->Draw();
      auto *g0 = mk(y0, kRed + 1, 20), *g1 = mk(y1, kOrange + 7, 21), *g2 = mk(y2, kBlue + 1, 22);
      g0->Draw("p");
      g1->Draw("p");
      g2->Draw("p");
      auto *l = leg(0.15, 0.6, 0.6, 0.85);
      l->AddEntry(g0, "track n_{INTT} = 0", "p");
      l->AddEntry(g1, "Si own crossing #neq 0", "p");
      l->AddEntry(g2, "P(n_{INTT} ok | DCA ok)", "p");
      l->Draw();
      printf("  per run (data, runs with >= 2000 tracks):\n");
      for (size_t i = 0; i < runs.size(); i++) printf("    %d  nINTT=0 %.3f  Si xing!=0 %.3f  INTT eff %.3f\n", runs[i], y0[i], y1[i], y2[i]);
    }
    flush();
  }

  // ---------------- G: parton origin (tree) ----------------
  struct T18
  {
    float rawPt, calPt, w, tPt, x1, x2, qPdf, pPt, pDR, tLeadPt, partPt, partEta;
    int def, pFl, tLeadPid, sample, proc;
  };
  std::vector<T18> gT[2];  // 0 data, 1 sim
  void readT18(TFile *f, int sample, double norm, std::vector<T18> &out)
  {
    auto *t = (TTree *) f->Get("jet17");
    if (!t)
    {
      printf("no jet17 tree\n");
      return;
    }
    T18 v{};
    t->SetBranchAddress("rawPt", &v.rawPt);
    t->SetBranchAddress("calPt", &v.calPt);
    t->SetBranchAddress("w", &v.w);
    t->SetBranchAddress("tPt", &v.tPt);
    t->SetBranchAddress("siDef", &v.def);
    t->SetBranchAddress("partPt", &v.partPt);
    t->SetBranchAddress("partEta", &v.partEta);
    if (sample > 0)
    {
      t->SetBranchAddress("x1", &v.x1);
      t->SetBranchAddress("x2", &v.x2);
      t->SetBranchAddress("qPdf", &v.qPdf);
      t->SetBranchAddress("pFl", &v.pFl);
      t->SetBranchAddress("pPt", &v.pPt);
      t->SetBranchAddress("pDR", &v.pDR);
      t->SetBranchAddress("tLeadPt", &v.tLeadPt);
      t->SetBranchAddress("tLeadPid", &v.tLeadPid);
      t->SetBranchAddress("proc", &v.proc);
    }
    for (Long64_t i = 0; i < t->GetEntries(); i++)
    {
      t->GetEntry(i);
      T18 c = v;
      c.sample = sample;
      if (sample > 0) c.w = v.w * norm;
      else c.w = 1;
      out.push_back(c);
    }
  }
  // leading-particle category: 0 charged hadron, 1 photon (pi0/eta), 2 neutral hadron (n, K0L, ...), 3 other
  int leadCat(int pid)
  {
    const int a = std::abs(pid);
    if (a == 211 || a == 321 || a == 2212 || a == 11 || a == 13 || a == 3222 || a == 3112) return 0;
    if (a == 22 || a == 111 || a == 221) return 1;  // photon, pi0, eta (undecayed in the truth record)
    if (a == 2112 || a == 130 || a == 310 || a == 3122) return 2;
    return 3;
  }
  // fraction of jets of a class vs a variable (sim)
  struct FrV
  {
    const char *name, *title;
    int nb;
    double lo, hi;
    std::function<double(const T18 &)> f;
  };
  void s18Parton()
  {
    printf("\n== G parton origin (sim jet samples only, tree) ==\n");
    auto isNC = [](const T18 &j) { return !(j.def & 1) && !(j.def & 2); };
    auto isSP = [](const T18 &j) { return !(j.def & 1) && (j.def & 2); };
    auto isNoD1 = [](const T18 &j) { return !(j.def & 1); };
    std::vector<FrV> vs = {
        {"flavour", "nearest hard parton: 0 gluon, 1 light q, 2 s/c/b;;", 3, -0.5, 2.5, [](const T18 &j) { return j.pFl == 21 ? 0. : (std::abs(j.pFl) <= 2 ? 1. : (std::abs(j.pFl) <= 6 ? 2. : NAN)); }},
        {"log10x", "log_{10} max(x_{1}, x_{2});;", 10, -2.5, 0, [](const T18 &j) { return j.x1 > 0 ? std::log10(std::max(j.x1, j.x2)) : NAN; }},
        {"qPdf", "Q (PDF scale) [GeV];;", 10, 0, 30, [](const T18 &j) { return j.qPdf; }},
        {"zLead", "leading truth particle p_{T} / truth-jet p_{T};;", 10, 0, 1, [](const T18 &j) { return j.tPt > 0 ? j.tLeadPt / j.tPt : NAN; }},
        {"leadCat", "leading particle: 0 charged, 1 #gamma/#pi^{0}/#eta, 2 neutral hadron, 3 other;;", 4, -0.5, 3.5, [](const T18 &j) { return (double) leadCat(j.tLeadPid); }},
        {"pPtOverT", "hard parton p_{T} / truth-jet p_{T};;", 10, 0, 2.5, [](const T18 &j) { return j.tPt > 0 && j.pPt > 0 ? j.pPt / j.tPt : NAN; }},
    };
    for (int ip = 0; ip < 2; ip++)
    {
      page(3, 2);
      auto inPb = [&](const T18 &j) { return ip == 0 ? (j.rawPt >= 10 && j.rawPt < 15) : (j.rawPt >= 15 && j.rawPt < 30); };
      for (size_t iv = 0; iv < vs.size(); iv++)
      {
        gC->cd(iv + 1);
        auto &V = vs[iv];
        auto *all = K(new TH1D(Form("ga_%d", uid++), "", V.nb, V.lo, V.hi));
        auto *nc = K(new TH1D(Form("gn_%d", uid++), "", V.nb, V.lo, V.hi));
        auto *sp = K(new TH1D(Form("gs_%d", uid++), "", V.nb, V.lo, V.hi));
        auto *n1 = K(new TH1D(Form("g1_%d", uid++), "", V.nb, V.lo, V.hi));
        for (auto *h : {all, nc, sp, n1}) h->Sumw2();
        for (const auto &j : gT[1])
        {
          if (!inPb(j)) continue;
          const double x = V.f(j);
          if (!std::isfinite(x)) continue;
          all->Fill(x, j.w);
          if (isNC(j)) nc->Fill(x, j.w);
          if (isSP(j)) sp->Fill(x, j.w);
          if (isNoD1(j)) n1->Fill(x, j.w);
        }
        auto *shape = K((TH1D *) all->Clone(Form("gsh_%d", uid++)));
        norm(shape);
        for (auto *h : {nc, sp, n1}) h->Divide(h, all, 1, 1, "");
        style(n1, kRed + 1, 20);
        style(nc, kMagenta + 1, 21);
        style(sp, kOrange + 7, 22);
        style(shape, kGray + 1, 1, 1);
        shape->SetFillColorAlpha(kGray, 0.3);
        n1->SetTitle(Form("sim %s;%s fraction of jets", kPB18n[ip], V.title));
        n1->SetMinimum(0);
        n1->SetMaximum(std::max(0.25, 1.3 * n1->GetMaximum()));
        n1->Draw("pe");
        // shape scaled to the frame
        shape->Scale(n1->GetMaximum() / std::max(1e-9, shape->GetMaximum()) * 0.6);
        shape->Draw("hist same");
        n1->Draw("pe same");
        nc->Draw("pe same");
        sp->Draw("pe same");
        if (iv == 0)
        {
          auto *l = leg(0.45, 0.65, 0.88, 0.88);
          l->AddEntry(n1, "no d1", "lp");
          l->AddEntry(nc, "no-charged", "lp");
          l->AddEntry(sp, "Si-partner", "lp");
          l->AddEntry(shape, "all jets (shape)", "f");
          l->Draw();
        }
        printf("  %s %-9s no-d1 frac:", kPB18n[ip], V.name);
        for (int b = 1; b <= V.nb; b++) printf(" %.3f", n1->GetBinContent(b));
        printf("  | no-charged:");
        for (int b = 1; b <= V.nb; b++) printf(" %.3f", nc->GetBinContent(b));
        printf("  | shape:");
        for (int b = 1; b <= V.nb; b++) printf(" %.2f", all->GetBinContent(b) / std::max(1e-30, all->Integral()));
        printf("\n");
      }
      flush();
    }
    // data vs sim: no-d1 / no-charged fraction vs the dijet partner (presence, partner pT / jet pT, partner eta)
    page(3, 1);
    std::vector<FrV> pv = {
        {"partner", "dijet partner: 0 none, 1 found;;", 2, -0.5, 1.5, [](const T18 &j) { return j.partPt > 0 ? 1. : 0.; }},
        {"xJ", "partner raw p_{T} / jet raw p_{T};;", 8, 0, 1.6, [](const T18 &j) { return j.partPt > 0 ? j.partPt / j.rawPt : NAN; }},
        {"partEta", "partner #eta;;", 6, -1.2, 1.2, [](const T18 &j) { return j.partPt > 0 ? j.partEta : NAN; }},
    };
    printf("\n== G2 data vs sim, raw 10-30: no-d1 / no-charged fraction vs the dijet partner ==\n");
    for (size_t iv = 0; iv < pv.size(); iv++)
    {
      gC->cd(iv + 1);
      auto &V = pv[iv];
      std::vector<TH1 *> hs;
      auto *l = leg(0.5, 0.7, 0.88, 0.88);
      for (int sim = 0; sim < 2; sim++)
      {
        auto *all = new TH1D(Form("pa_%d", uid++), "", V.nb, V.lo, V.hi);
        auto *n1 = K(new TH1D(Form("p1_%d", uid++), "", V.nb, V.lo, V.hi));
        auto *nc = K(new TH1D(Form("pc_%d", uid++), "", V.nb, V.lo, V.hi));
        for (auto *h : {all, n1, nc}) h->Sumw2();
        for (const auto &j : gT[sim])
        {
          if (j.rawPt < 10 || j.rawPt >= 30) continue;
          const double x = V.f(j);
          if (!std::isfinite(x)) continue;
          all->Fill(x, j.w);
          if (isNoD1(j)) n1->Fill(x, j.w);
          if (isNC(j)) nc->Fill(x, j.w);
        }
        n1->Divide(n1, all, 1, 1, sim ? "" : "B");
        nc->Divide(nc, all, 1, 1, sim ? "" : "B");
        delete all;
        style(n1, sim ? kRed - 7 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        style(nc, sim ? kMagenta - 7 : kMagenta + 1, sim ? 25 : 21, sim ? 2 : 1);
        n1->SetTitle(Form("raw 10-30 GeV;%s fraction of jets", V.title));
        hs.push_back(n1);
        hs.push_back(nc);
        l->AddEntry(n1, Form("%s no d1", sim ? "sim" : "data"), "lp");
        l->AddEntry(nc, Form("%s no-charged", sim ? "sim" : "data"), "lp");
        printf("  %-8s %s no-d1:", V.name, sim ? "sim " : "data");
        for (int b = 1; b <= V.nb; b++) printf(" %.3f", n1->GetBinContent(b));
        printf("  no-charged:");
        for (int b = 1; b <= V.nb; b++) printf(" %.3f", nc->GetBinContent(b));
        printf("\n");
      }
      hs[0]->SetMinimum(0);
      hs[0]->SetMaximum(std::max(0.3, 1.3 * maxOf(hs)));
      hs[0]->Draw("pe");
      for (size_t i = 1; i < hs.size(); i++) hs[i]->Draw("pe same");
      l->Draw();
    }
    flush();
  }

  void s18Count()
  {
    printf("\n== jets per class (sim = jet samples + MB; in brackets jet samples only) ==\n");
    for (int pb = 0; pb < 4; pb++)
      for (int sim = 0; sim < 2; sim++)
      {
        const double t = nJ17(sim, C17(1, -1, {pb}));
        double tj = 0, ncj = 0, spj = 0;
        if (sim)
        {
          gWithMB = false;
          gCache.clear();
          tj = nJ17(true, C17(1, -1, {pb}));
          ncj = nJ17(true, {pb * 4}) / tj;
          spj = nJ17(true, {pb * 4 + 2}) / tj;
          gWithMB = true;
          gCache.clear();
        }
        if (sim)
          printf("sim  %s: jets %.4g  no-d1 %.4f  no-charged %.4f [jet samples only %.4f]  Si-partner %.4f [%.4f]\n", kPb17[pb], t, nJ17(sim, C17(1, 0, {pb})) / t, nJ17(sim, {pb * 4}) / t, ncj,
                 nJ17(sim, {pb * 4 + 2}) / t, spj);
        else
          printf("data %s: jets %.4g  no-d1 %.4f  no-charged %.4f  Si-partner %.4f\n", kPb17[pb], t, nJ17(sim, C17(1, 0, {pb})) / t, nJ17(sim, {pb * 4}) / t, nJ17(sim, {pb * 4 + 2}) / t);
      }
    // MB sample contribution
    auto *f = gS.back().first;
    auto *t = (TTree *) f->Get("jet17");
    printf("MB sample: %lld selected jets, %.0f processed events (h_sampleNorm)\n", t ? t->GetEntries() : -1LL, 1.0 / gS.back().second);
  }
}  // namespace

void plotV18(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged", const char *pdf = "v18_plots.pdf", const char *pngDir = "")
{
  gPng = pngDir;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadRightMargin(0.12);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetTitleFontSize(0.05);
  TH1::AddDirectory(false);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  const char *sn[7] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"};
  for (int s = 0; s < 7; s++)
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, sn[s]));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
    if (s < 6) gSJ.push_back(gS.back());
  }
  gWithMB = true;  // v18: the full MB sample is part of sim
  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 800);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v18: where do the tracks of jets lacking a crossing-0 Si seed go? (docs/v18_plan.md)",
            "Data: Jet10 + MBD, ana581. Sim: PYTHIA jet10-50 + MB (all 10000 Detroit segments, raw-jet pre-filter 9.5 GeV), no pile-up.",
            "Jet classes (raw p_{T} #geq 10): d1 = Si seed own crossing 0 p_{T}>0.5 in R<0.4; d2 = vertex TPC seed paired at crossing 0.",
            "  no-charged = no d1 and no d2; Si-partner = no d1 but d2; d1 jets.",
            "A: tracks per jet at each cumulative cut level (all, xing 0, lead vtx, DCA, n_{INTT}, n_{MVTX}, n_{TPC}, quality), N-1, first failed cut.",
            "B: the Si seed of in-cone crossing-0 tracks (n_{INTT}, own crossing, pairing source, Si p_{T}).",
            "C: all crossing-0 lead-vertex tracks: n_{INTT} = 0 and Si crossing rates vs p_{T}, #eta-#phi, run.",
            "G: sim parton origin (jet samples only; flavour, x, Q, leading-particle z and species) and data vs sim vs the dijet partner.",
            "Full = data, open = sim."});
  s18Count();
  s18Levels(0);
  s18Levels(1);
  s18Nm1();
  s18FirstFail();
  s18Si();
  s18Trk();
  // tree pages
  {
    readT18(gD, 0, 1, gT[0]);
    for (auto &[f, w] : gSJ) readT18(f, 1, w, gT[1]);  // jet samples only: the 20 MB jets carry huge weights and make spikes in differential pages
    printf("tree jets: data %zu, sim %zu\n", gT[0].size(), gT[1].size());
    s18Parton();
  }
  gC->Print(Form("%s]", pdf));
}
