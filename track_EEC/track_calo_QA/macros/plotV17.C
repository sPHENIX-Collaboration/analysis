// plotV17.C: pages for the trackCaloQA v17 histograms (h17_*; docs/v17_plan.md): Si definitions d1-d4, the Si partner of
// the TPC seeds paired at crossing 0 (A), charged content f_ch (B1), dijet balance and recoil (B2), trigger patch (B3) and
// calo quantities (B4), for selected jets lacking / having a crossing-0 Si seed. Tree pages (ROC, spectra) are in v17_calo.C.
// Data (Jet10MBD ana581) vs sim (simPoly jet10-50, no pile-up; the MB sample is read but not used in the class curves).
// c17 = raw pT bin (10-15, 15-20, 20-30, >= 30) * 4 + d1 + 2 d2; region histograms use c17 * 2 + region.
// root -l -b -q 'plotV17.C+("<merged dir>", "v17_plots.pdf", "<png dir>")'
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
#include <TMath.h>
#include <vector>
#include <string>
#include <map>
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

// A0: fraction of jets lacking each Si definition, and the patterns
void s17Def()
{
  printf("\n== Si definitions d1..d4 (pattern = d1 + 2 d2 + 4 d3 + 8 d4) ==\n");
  page(2, 1);
  const char *dn[4] = {"d1 Si seed xing 0, p_{T}>0.5", "d2 TPC seed paired at xing 0", "d3 track xing 0 + MVTX", "d4 Si seed xing 0, any p_{T}"};
  const int dc[4] = {kRed + 1, kOrange + 7, kGreen + 2, kMagenta + 1};
  gC->cd(1);
  std::vector<TH1 *> all;
  auto *l = leg(0.4, 0.55, 0.88, 0.88);
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h2 = (TH2 *) G(sim, "h17_siDef");
    auto *tot = h2->ProjectionX(Form("tot%d_%d", sim, uid++), 1, 16, "e");
    tot->Rebin(2);
    for (int d = 0; d < 4; d++)
    {
      auto *lack = (TH1D *) tot->Clone(Form("lk_%d", uid++));
      lack->Reset();
      for (int p = 0; p < 16; p++)
        if (!((p >> d) & 1))
        {
          auto *q = h2->ProjectionX(Form("q_%d", uid++), p + 1, p + 1, "e");
          q->Rebin(2);
          lack->Add(q);
          delete q;
        }
      auto *f = frac(lack, tot);
      style(f, dc[d], sim ? 24 : 20, sim ? 2 : 1);
      f->SetTitle(";raw jet p_{T} [GeV];fraction of selected jets lacking it");
      all.push_back(f);
      if (sim == 0) l->AddEntry(f, dn[d], "lp");
      delete lack;
    }
    delete tot;
  }
  drawAll(all, "p e", 0, 0.35);
  l->AddEntry((TObject *) nullptr, "full: data, open: sim jet samples", "");
  l->Draw();
  label("selected jets lacking each Si definition", 0.13, 0.94, 0.04);
  // pattern table, raw 10-15 and 15-30
  gC->cd(2);
  auto *tb = K(new TH1D("pat", ";pattern d1 + 2 d2 + 4 d3 + 8 d4;fraction of jets, raw 10-15 GeV", 16, -0.5, 15.5));
  auto *tbs = K(new TH1D("pats", "", 16, -0.5, 15.5));
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h2 = (TH2 *) G(sim, "h17_siDef");
    for (int pr = 0; pr < 3; pr++)
    {
      const double lo = pr == 0 ? 10 : (pr == 1 ? 15 : 20), hi = pr == 0 ? 15 : (pr == 1 ? 20 : 30);
      const int b1 = h2->GetXaxis()->FindFixBin(lo + 1e-3), b2 = h2->GetXaxis()->FindFixBin(hi - 1e-3);
      const double t = h2->Integral(b1, b2, 1, 16);
      printf("%s raw %.0f-%.0f patterns:", sim ? "sim " : "data", lo, hi);
      double lk[4] = {0, 0, 0, 0};
      for (int p = 0; p < 16; p++)
      {
        const double v = h2->Integral(b1, b2, p + 1, p + 1) / t;
        for (int d = 0; d < 4; d++)
          if (!((p >> d) & 1)) lk[d] += v;
        if (v > 0.003) printf(" %d:%.3f", p, v);
        if (pr == 0) (sim ? tbs : tb)->SetBinContent(p + 1, v);
      }
      printf("\n    -> lacks d1 %.3f d2 %.3f d3 %.3f d4 %.3f\n", lk[0], lk[1], lk[2], lk[3]);
    }
  }
  style(tb, kBlack, 20);
  style(tbs, kGray + 2, 24, 2);
  drawAll({tb, tbs}, "hist", 1e-4, 1.5, true);
  auto *l2 = leg(0.15, 0.75, 0.5, 0.88);
  l2->AddEntry(tb, "data", "l");
  l2->AddEntry(tbs, "sim jet samples", "l");
  l2->Draw();
  label("raw 10-15: Si-definition pattern (15 = all four)", 0.13, 0.94, 0.04);
  flush();
}

// A: the Si partner of the vertex TPC seeds paired at crossing 0
void s17Partner()
{
  printf("\n== A: Si partner of vertex TPC seeds paired at xing 0 (cone) ==\n");
  page(3, 2);
  // spFail: which jet-test condition the partner fails, cone seeds, per seed; d1=0 jets (cls 2) vs d1=1 jets (cls 3)
  const char *fn[8] = {"passes", "own X#neq0", "p_{T}#leq0.5", "X + p_{T}", "outside R", "X + R", "p_{T} + R", "all 3"};
  for (int pr = 0; pr < 2; pr++)
  {
    std::vector<int> pbs = pr == 0 ? std::vector<int>{0} : std::vector<int>{1, 2};
    gC->cd(1 + pr);
    std::vector<TH1 *> hs;
    for (int sim = 0; sim < 2; sim++)
      for (int has = 0; has < 2; has++)
      {
        auto *h2 = (TH2 *) G(sim, "h17_spFail");
        TH1D *h = nullptr;
        for (int z : R17(C17(1, has, pbs), 0))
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
        norm(h);
        style(h, kCol[has], sim ? 24 : 20, sim ? 2 : 1);
        h->SetTitle(";;fraction of xing-0-paired cone seeds");
        for (int b = 0; b < 8; b++) h->GetXaxis()->SetBinLabel(b + 1, fn[b]);
        hs.push_back(h);
        printf("%s %s %s:", pr == 0 ? "raw 10-15" : "raw 15-30", sim ? "sim " : "data", has ? "d1 jets  " : "no-d1 jets");
        for (int b = 0; b < 8; b++) printf(" %s %.3f |", fn[b], h->GetBinContent(b + 1));
        printf("\n");
      }
    drawAll(hs, "hist", 0, 1.0);
    leg17(hs, 1, 0.55, 0.6)->Draw();
    label(Form("%s: failed condition of the Si partner", pr == 0 ? "raw 10-15" : "raw 15-30"), 0.13, 0.94, 0.04);
  }
  // own crossing / clusters
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    for (int sim = 0; sim < 2; sim++)
      for (int has = 0; has < 2; has++)
      {
        auto *h = P(G(sim, "h17_spXing"), R17(C17(1, has, {0, 1, 2}), 0), 'x');
        // collapse to own-crossing category (0 zero, 1 nonzero, 2 unset): bins of 6
        auto *c = K(new TH1D(Form("oc_%d", uid++), ";Si partner own crossing;fraction", 3, -0.5, 2.5));
        for (int b = 1; b <= 18; b++) c->AddBinContent((b - 1) / 6 + 1, h->GetBinContent(b));
        norm(c);
        c->GetXaxis()->SetBinLabel(1, "0");
        c->GetXaxis()->SetBinLabel(2, "#neq 0");
        c->GetXaxis()->SetBinLabel(3, "unset");
        style(c, kCol[has], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(c);
        printf("own crossing raw 10-30 %s %s: 0 %.3f  !=0 %.3f  unset %.3f\n", sim ? "sim " : "data", has ? "d1   " : "no-d1", c->GetBinContent(1), c->GetBinContent(2), c->GetBinContent(3));
        // INTT / MVTX counts
        auto *h3 = (TH3 *) G(sim, "h17_spXing");
        auto *m = P2(h3, R17(C17(1, has, {0, 1, 2}), 0), "yx");
        double nI[6] = {0}, nM[6] = {0}, t = 0;
        for (int bx = 1; bx <= 18; bx++)
          for (int by = 1; by <= 6; by++)
          {
            const double v = m->GetBinContent(bx, by);
            nI[(bx - 1) % 6] += v;
            nM[by - 1] += v;
            t += v;
          }
        printf("    n INTT:");
        for (int i = 0; i < 6; i++) printf(" %d:%.3f", i, nI[i] / t);
        printf("   n MVTX:");
        for (int i = 0; i < 6; i++) printf(" %d:%.3f", i, nM[i] / t);
        printf("\n");
        delete m;
        delete h;
      }
    drawAll(hs, "hist", 0, 1.0);
    leg17(hs)->Draw();
    label("raw 10-30: own crossing of the Si partner", 0.13, 0.94, 0.04);
  }
  // Si pT / TPC pT
  gC->cd(4);
  {
    auto hs = four17("h17_spPt", {0, 1, 2}, 0, -1, 1, 1, 0, false);
    for (auto *h : hs) norm(h);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction");
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label("Si-only p_{T} / TPC p_{T}", 0.13, 0.94, 0.04);
    printMeans("Si/TPC pT", hs, 0.5);
  }
  gC->cd(5);
  {
    auto hs = four17("h17_spDR", {0, 1, 2}, 0, -1, 1, 1, 0, false);
    for (auto *h : hs) norm(h);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction");
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label("#DeltaR(Si partner direction, jet axis)", 0.13, 0.94, 0.04);
    printMeans("dR Si-jet", hs, 0.4, false);
  }
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    for (int sim = 0; sim < 2; sim++)
      for (int has = 0; has < 2; has++)
      {
        auto *m = P2((TH3 *) G(sim, "h17_spDir"), R17(C17(1, has, {0, 1, 2}), 0), "yx");
        auto *p = m->ProjectionY(Form("dp_%d", uid++), 1, -1, "e");  // dphi
        p->SetDirectory(nullptr);
        norm(p);
        style(p, kCol[has], sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(";#phi_{Si} - #phi_{TPC};fraction");
        hs.push_back(p);
        auto *e = m->ProjectionX(Form("de_%d", uid++), 1, -1, "e");
        printf("dphi Si-TPC %s %s: rms %.4f  |dphi|>0.05 %.3f ; deta rms %.4f\n", sim ? "sim " : "data", has ? "d1   " : "no-d1", p->GetRMS(), farFrac(p, 0.05), e->GetRMS());
        delete e;
        delete m;
      }
    drawAll(hs, "hist", 1e-4, 1, true);
    leg17(hs)->Draw();
    label("#phi_{Si} - #phi_{TPC} of the pair", 0.13, 0.94, 0.04);
  }
  flush();
}

// B1: charged content from vertex TPC seeds
void s17Fch()
{
  printf("\n== B1: f_ch = (sum pT cone - perp) / raw pT, vertex TPC seeds ==\n");
  for (int def = 1; def <= 2; def++)
  {
    page(2, 2);
    for (int pb = 0; pb < 4; pb++)
    {
      gC->cd(pb + 1);
      auto hs = four17("h17_fch", {pb}, 0, -1, def, 5);
      for (auto *h : hs) h->GetYaxis()->SetTitle("fraction of jets");
      drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
      leg17(hs, def)->Draw();
      label(Form("%s: f_{ch} (vertex TPC seeds, cone - perp)", kPb17[pb]), 0.13, 0.94, 0.04);
      printf("%s split by d%d\n", kPb17[pb], def);
      printMeans("fch", hs, 0.1);
    }
    flush();
  }
  // sim: reco f_ch vs truth charged fraction, by d1
  page(2, 2);
  for (int has = 0; has < 2; has++)
  {
    gC->cd(1 + has);
    auto *m = K(P2((TH3 *) G(true, "h17_fchTruth"), C17(1, has, {0, 1}), "yx"));
    m->SetTitle(";truth charged #Sigma p_{T} (> 0.5) / raw p_{T};reco f_{ch}");
    m->Draw("colz");
    gPad->SetLogz();
    label(Form("sim raw 10-20, %s jets", has ? "d1" : "no-d1"), 0.13, 0.94, 0.04);
    auto *px = m->ProjectionX(Form("tx_%d", uid++));
    printf("sim raw 10-20 %s: truth ch frac mean %.3f, frac < 0.1 %.3f\n", has ? "d1   " : "no-d1", px->GetMean(), px->Integral(1, px->FindFixBin(0.0999)) / px->Integral());
    delete px;
  }
  // truth content photon / neutral hadron
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    for (int has = 0; has < 2; has++)
      for (int k = 0; k < 2; k++)
      {
        auto *h = P(G(true, "h17_tCont"), C17(1, has, {0, 1}), k == 0 ? 'x' : 'y');
        norm(h);
        style(h, kCol[has], k == 0 ? 20 : 24, k == 0 ? 1 : 2);
        h->SetTitle(";fraction of visible truth p_{T} in the cone;fraction of jets");
        hs.push_back(h);
        printf("sim raw 10-20 %s: %s fraction mean %.3f\n", has ? "d1   " : "no-d1", k == 0 ? "photon" : "neutral hadron", h->GetMean());
      }
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    auto *l = leg(0.45, 0.6, 0.88, 0.88);
    l->AddEntry(hs[0], "no d1: photon", "l");
    l->AddEntry(hs[1], "no d1: neutral hadron", "l");
    l->AddEntry(hs[2], "d1: photon", "l");
    l->AddEntry(hs[3], "d1: neutral hadron", "l");
    l->Draw();
    label("sim raw 10-20: truth photon / neutral-hadron share", 0.13, 0.94, 0.04);
  }
  gC->cd(4);
  {
    auto hs = four17("h17_chAxis", {0, 1}, 0, -1, 1, 1);
    for (auto *h : hs) norm(h);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction");
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label("raw 10-20: #DeltaR(calo axis, charged axis)", 0.13, 0.94, 0.04);
    printMeans("chAxis", hs, 0.2, false);
  }
  flush();
  page(2, 1);
  gC->cd(1);
  {
    auto hs = four17("h17_leadSeed", {0}, 0, -1, 1, 2);
    drawAll(hs, "hist", 1e-4, 1, true);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction of jets");
    leg17(hs)->Draw();
    label("raw 10-15: leading vertex TPC seed p_{T} in the cone", 0.13, 0.94, 0.04);
    printMeans("leadSeed 10-15", hs, 2.0);
  }
  gC->cd(2);
  {
    auto hs = four17("h17_leadSeed", {1, 2}, 0, -1, 1, 2);
    drawAll(hs, "hist", 1e-4, 1, true);
    leg17(hs)->Draw();
    label("raw 15-30: leading vertex TPC seed p_{T} in the cone", 0.13, 0.94, 0.04);
    printMeans("leadSeed 15-30", hs, 2.0);
  }
  flush();
}

// B2: dijet balance, charged recoil
void s17Bal()
{
  printf("\n== B2: x_J and recoil ==\n");
  page(2, 2);
  for (int pr = 0; pr < 2; pr++)
  {
    std::vector<int> pbs = pr == 0 ? std::vector<int>{0} : std::vector<int>{1, 2};
    gC->cd(1 + pr);
    auto hs = four17("h17_xj", pbs, 0, -1, 1, 2);
    // fraction with a partner, then normalise to jets with one
    for (int k = 0; k < 4; k++)
    {
      const double all = hs[k]->Integral(0, hs[k]->GetNbinsX() + 1), none = hs[k]->Integral(0, hs[k]->FindFixBin(-0.01));
      printf("%s %s: with partner %.3f", pr ? "raw 15-30" : "raw 10-15", k == 0 ? "data no-d1" : k == 1 ? "data d1   " : k == 2 ? "sim no-d1 " : "sim d1    ", (all - none) / all);
      for (int b = 0; b <= hs[k]->FindFixBin(-0.01); b++) hs[k]->SetBinContent(b, 0);
      norm(hs[k]);
      printf("  <xJ> %.3f  rms %.3f\n", hs[k]->GetMean(), hs[k]->GetRMS());
      hs[k]->GetYaxis()->SetTitle("fraction of jets with a partner");
      hs[k]->GetXaxis()->SetRangeUser(0, 2);
    }
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label(Form("%s: partner raw p_{T} / jet raw p_{T}", pr ? "raw 15-30" : "raw 10-15"), 0.13, 0.94, 0.04);
  }
  for (int pr = 0; pr < 2; pr++)
  {
    std::vector<int> pbs = pr == 0 ? std::vector<int>{0} : std::vector<int>{1, 2};
    gC->cd(3 + pr);
    auto hs = four17("h17_recoil", pbs, 0, -1, 1, 2);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction of jets");
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label(Form("%s: charged recoil (vertex TPC seeds outside the cone)", pr ? "raw 15-30" : "raw 10-15"), 0.13, 0.94, 0.04);
    printf("%s recoil\n", pr ? "raw 15-30" : "raw 10-15");
    printMeans("recoil", hs);
  }
  flush();
}

// B3: trigger patch
void s17Trg()
{
  printf("\n== B3: own trigger patch ==\n");
  page(2, 2);
  for (int pr = 0; pr < 2; pr++)
  {
    std::vector<int> pbs = pr == 0 ? std::vector<int>{0} : std::vector<int>{1, 2};
    gC->cd(1 + pr);
    auto hs = four17("h17_trg", pbs, 0, -1, 1, 2, -1, false);
    for (auto *h : hs) norm(h);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction");
    drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
    leg17(hs)->Draw();
    label(Form("%s: own 8#times8 patch E_{T} (sim #times 0.73)", pr ? "raw 15-30" : "raw 10-15"), 0.13, 0.94, 0.04);
    printMeans("ownPatch", hs, 10.0);
    gC->cd(3 + pr);
    std::vector<TH1 *> hy;
    for (int sim = 0; sim < 2; sim++)
      for (int has = 0; has < 2; has++)
      {
        auto *h = P(G(sim, "h17_trg"), C17(1, has, pbs), 'y');
        norm(h);
        style(h, kCol[has], sim ? 24 : 20, sim ? 2 : 1);
        h->SetTitle(";own patch / event-max patch;fraction");
        hy.push_back(h);
      }
    drawAll(hy, "hist", 1e-3, 1.5, true);
    leg17(hy, 1, 0.15)->Draw();
    label(Form("%s: own / event-max patch", pr ? "raw 15-30" : "raw 10-15"), 0.13, 0.94, 0.04);
    printMeans("own/max", hy, 0.99, false);
  }
  flush();
}

// B4: calo quantities
void s17Calo()
{
  printf("\n== B4: calo quantities (d1 split) ==\n");
  struct V
  {
    const char *h;
    char ax;
    int y1, y2, rebin;
    const char *t;
    double cut;
    bool logy;
  };
  // h17_tRms: y = calo; h17_tLead: y = lead calo; h17_flag: y = bit; h17_nTwr: y = calo*3+thr
  std::vector<V> vs = {
      {"h17_clN", 'x', 0, -1, 1, "EMCal clusters E > 0.5 in the cone", 2, false},
      {"h17_clN", 'y', 0, -1, 2, "leading EMCal cluster E / raw E", 0.3, false},
      {"h17_clLead", 'x', 0, -1, 2, "leading cluster prob", 0.1, true},
      {"h17_deep", 'x', 0, -1, 2, "deep-only OHCal E / raw E", 0.3, true},
      {"h17_deep", 'y', 0, -1, 2, "IH / OH around the hottest OHCal tower", 0.2, true},
      {"h17_top", 'x', 0, -1, 2, "hottest tower E / raw E", 0.5, false},
      {"h17_top", 'y', 0, -1, 2, "(E_{1} + E_{2}) / raw E", 0.7, false},
      {"h17_tRms", 'x', 3, 3, 2, "OHCal E-weighted time RMS [samples]", 0.5, true},
      {"h17_tRms", 'x', 1, 1, 2, "EMCal E-weighted time RMS [samples]", 0.5, true},
      {"h17_tLead", 'x', 0, -1, 2, "t_{lead} - <t>_{others} [samples]", 1.0, true},
      {"h17_flag", 'x', 1, 1, 1, "E share of flagged towers (any bit)", 0.05, true},
      {"h17_nTwr", 'x', 1, 1, 1, "EMCal towers > 0.1 GeV", 5, false},
      {"h17_nTwr", 'x', 5, 5, 1, "IHCal towers > 0.5 GeV", 2, false},
      {"h17_nTwr", 'x', 8, 8, 1, "OHCal towers > 0.5 GeV", 2, false},
      {"h17_nTwr", 'x', 9, 9, 1, "OHCal towers > 1 GeV", 2, false},
  };
  for (int pr = 0; pr < 2; pr++)
  {
    std::vector<int> pbs = pr == 0 ? std::vector<int>{0} : std::vector<int>{1, 2};
    const char *pn = pr == 0 ? "raw 10-15" : "raw 15-30";
    for (size_t i0 = 0; i0 < vs.size(); i0 += 8)
    {
      page(4, 2);
      for (size_t i = i0; i < std::min(vs.size(), i0 + 8); i++)
      {
        gC->cd(i - i0 + 1);
        const V &v = vs[i];
        std::vector<TH1 *> hs;
        for (int sim = 0; sim < 2; sim++)
          for (int has = 0; has < 2; has++)
          {
            auto *h = P(G(sim, v.h), C17(1, has, pbs), v.ax, v.y1, v.y2);
            if (v.rebin > 1) h->Rebin(v.rebin);
            norm(h);
            style(h, kCol[has], sim ? 24 : 20, sim ? 2 : 1);
            h->SetTitle(Form(";%s;fraction", v.t));
            hs.push_back(h);
          }
        drawAll(hs, "hist", v.logy ? 1e-4 : 0, v.logy ? 1.5 : 1.3 * maxOf(hs), v.logy);
        if (i == i0) leg17(hs)->Draw();
        label(Form("%s: %s", pn, v.t), 0.13, 0.94, 0.04);
        printf("%s %s\n", pn, v.t);
        printMeans("", hs, v.cut, false);
      }
      flush();
    }
  }
}

// summary of the per-class jet counts
void s17Count()
{
  printf("\n== jets per class ==\n");
  for (int sim = 0; sim < 2; sim++)
    for (int pb = 0; pb < 4; pb++)
    {
      const double t = nJ17(sim, C17(1, -1, {pb}));
      printf("%s %s: jets %.4g  no-d1 %.4f  no-d2 %.4f  no-d1 & no-d2 %.4f  no-d1 but d2 %.4f\n", sim ? "sim " : "data", kPb17[pb], t, nJ17(sim, C17(1, 0, {pb})) / t, nJ17(sim, C17(2, 0, {pb})) / t,
             nJ17(sim, {pb * 4 + 0}) / t, nJ17(sim, {pb * 4 + 2}) / t);
    }
}

void plotV17(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v17/merged", const char *pdf = "v17_plots.pdf", const char *pngDir = "")
{
  gPng = pngDir;
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadRightMargin(0.12);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetTitleFontSize(0.05);
  TH1::AddDirectory(false);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  for (int pt : {10, 12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir, pt));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
    gSJ.push_back(gS.back());
  }
  {
    auto *f = TFile::Open(Form("%s/simPoly_mb_nopileup.root", dir));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 800);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v17: are the selected jets with no crossing-0 Si seed bad, and can the calorimeter tell? (docs/v17_plan.md)",
            "Data: Jet10 + MBD, ana581, one instance. Sim: PYTHIA jet10-50, no pile-up; sim curves use the jet samples only (no MB).",
            "Jets selected on RAW p_{T} #geq 10 GeV. Si definitions (bit set = the jet has one in R < 0.4):",
            "  d1 Si seed with own crossing 0, p_{T} > 0.5 (the v16 class); d2 vertex TPC seed (p_{T} > 0.5, |z_{0} - z_{vtx}| < 10) paired at crossing 0;",
            "  d3 SvtxTrack crossing 0 with #geq 1 MVTX cluster, p_{T} > 0.5; d4 Si seed own crossing 0, any p_{T}.",
            "Colours: red = jet lacks the definition, blue = has it; full = data, open / dashed = sim.",
            "Pages: Si definitions | Si partner of the paired TPC seeds | f_{ch} by d1, by d2 | sim truth | leading seed |",
            "  x_{J}, recoil | trigger patch | calo quantities (raw 10-15, 15-30). The tree-based pages (ROC, spectra vs truth) are in v17_calo.pdf."});
  s17Count();
  s17Def();
  s17Partner();
  s17Fch();
  s17Bal();
  s17Trg();
  s17Calo();
  gC->Print(Form("%s]", pdf));
}
