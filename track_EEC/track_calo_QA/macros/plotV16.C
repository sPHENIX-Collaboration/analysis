// plotV16.C: pages for the trackCaloQA v16 histograms (h16_*; docs/v16_plan.md): what are the selected jets with no
// crossing-0 Si seed in the cone? TPC seeds in the cone / perpendicular cone, their z0, MBD timing, GL1 rate and bunch,
// jets before the vertex selection, sim truth, raw jets >= 4 GeV incl. the 200 kHz pile-up sample.
// Data (Jet10MBD ana581) vs sim (simPoly jet10-50 + MB, no pile-up); pile-up = simPoly_mb200_pileup200khz (separate).
// Jet classes c16 = (role * 4 + pT bin) * 2 + si (role 0 all, 1 probe; raw pT bins 10-15, 15-20, 20-30, >= 30; si 0 no xing-0 Si seed).
// root -l -b -q 'plotV16.C+("<merged dir>", "v16_plots.pdf", "<png dir>")'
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

// summary of the jet classes
void s16Classes()
{
  printf("\n== jets per class (selected, role all) ==\n");
  page(2, 1);
  gC->cd(1);
  TH1D *f[2];
  for (int sim = 0; sim < 2; sim++)
  {
    f[sim] = K(new TH1D(Form("fns%d", sim), ";raw jet p_{T} bin;fraction of jets with no xing-0 Si seed", 4, -0.5, 3.5));
    for (int pb = 0; pb < 4; pb++)
    {
      const double a = nJ(sim, C(0, {pb})), b = nJ(sim, C(2, {pb}));
      f[sim]->SetBinContent(pb + 1, a / b);
      f[sim]->GetXaxis()->SetBinLabel(pb + 1, kPb[pb]);
      printf("%s %s: jets %.4g, no Si %.4f\n", sim ? "sim " : "data", kPb[pb], b, a / b);
    }
    style(f[sim], sim ? kGray + 2 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
  }
  drawAll({f[0], f[1]}, "p hist", 0, 0.3);
  auto *l = leg();
  l->AddEntry(f[0], "data", "p");
  l->AddEntry(f[1], "sim (jet10-50 + MB)", "p");
  l->Draw();
  label("selected jets: fraction without a crossing-0 Si seed (p_{T} > 0.5, R < 0.4)", 0.1, 0.94, 0.035);
  gC->cd(2);
  auto *r = K(hRatio(f[0], f[1], "data / sim"));
  r->SetMinimum(0);
  r->SetMaximum(10);
  r->Draw("p");
  flush();
}

// TPC seeds in the cone / perpendicular cone
void s16TpcN()
{
  for (int r = 0; r < 2; r++)
  {
    page(2, 2);
    for (int pb = 0; pb < 4; pb++)
    {
      gC->cd(pb + 1);
      auto hs = four("h16_tpcN", {pb}, r * 4 + 4, r * 4 + 4);
      for (auto *h : hs) h->GetXaxis()->SetRangeUser(-0.5, 25.5), h->GetXaxis()->SetTitle(Form("TPC seeds p_{T} > 0.5 in the %s", r ? "perpendicular cone" : "cone"));
      drawAll(hs, "hist", 1e-4, 1, true);
      leg4(hs)->Draw();
      label(Form("%s, %s", kPb[pb], r ? "perp cone" : "jet cone"));
    }
    flush();
  }
  // mean counts by status, cone - perp
  printf("\n== mean TPC seeds per jet: cone (perp) by status [0 no Si cand, 1 non-xing0 only, 2 xing0, 3 all] ==\n");
  page(2, 2);
  const char *stN[4] = {"no Si candidate", "Si cand. at non-zero crossing only", "crossing-0 Si", "all"};
  for (int st = 0; st < 4; st++)
  {
    gC->cd(st + 1);
    std::vector<TH1 *> hs;
    for (int sim = 0; sim < 2; sim++)
      for (int si = 0; si < 2; si++)
      {
        auto *h = K(new TH1D(Form("mn%d%d%d_%d", st, sim, si, uid++), ";;#LT n_{cone}#GT - #LT n_{perp}#GT", 4, -0.5, 3.5));
        for (int pb = 0; pb < 4; pb++)
        {
          const double mc = meanX(sim, "h16_tpcN", C(si, {pb}), st + 1, st + 1), mp = meanX(sim, "h16_tpcN", C(si, {pb}), 4 + st + 1, 4 + st + 1);
          h->SetBinContent(pb + 1, mc - mp);
          h->GetXaxis()->SetBinLabel(pb + 1, kPb[pb]);
          printf("st %d %s %s %s: cone %.2f perp %.2f\n", st, sim ? "sim " : "data", kSiN[si], kPb[pb], mc, mp);
        }
        style(h, kCol[si], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(h);
      }
    drawAll(hs, "p hist", st == 3 ? 0 : -0.5, 1.2 * maxOf(hs) + 0.5);
    hline(0, -0.5, 3.5);
    leg4(hs, 0.15, 0.62)->Draw();
    label(Form("TPC seeds (p_{T} > 0.5): %s", stN[st]));
  }
  flush();
}

// z0 of the TPC seeds relative to the event vertex
void s16Dz()
{
  printf("\n== TPC seed z0 - zvtx (status all), |dz| > 10 fraction, cone (perp) ==\n");
  page(2, 2);
  const std::vector<std::vector<int>> pbs = {{0, 1}, {2, 3}};
  const char *pbN[2] = {"raw 10-20 GeV", "raw #geq 20 GeV"};
  for (int k = 0; k < 2; k++)
    for (int r = 0; r < 2; r++)
    {
      gC->cd(k * 2 + r + 1);
      auto hs = four("h16_tpcDz", pbs[k], r * 3 + 1, r * 3 + 3, 2);
      for (auto *h : hs) h->GetXaxis()->SetTitle("z_{0} - z_{vtx} [cm]"), h->GetYaxis()->SetTitle("seeds per jet / 4 cm");
      drawAll(hs, "hist", 1e-4, 10, true);
      leg4(hs)->Draw();
      label(Form("%s, TPC seeds in the %s", pbN[k], r ? "perp cone" : "cone"));
      for (int q = 0; q < 4; q++) printf("%s %s %s %s: seeds/jet %.3f, |dz|>10 %.3f\n", pbN[k], r ? "perp" : "cone", q < 2 ? "data" : "sim ", kSiN[q % 2], hs[q]->Integral(0, -1), farFrac(hs[q], 10));
    }
  flush();
  // per-jet median and spread
  printf("\n== per-jet median z0 - zvtx (jets with >= 2 seeds) ==\n");
  page(2, 2);
  for (int k = 0; k < 2; k++)
  {
    gC->cd(k + 1);
    auto hs = four("h16_tpcMed", pbs[k], 0, -1, 2, false);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction of jets (#geq 2 seeds)");
    drawAll(hs, "hist", 1e-5, 2, true);
    leg4(hs)->Draw();
    label(Form("%s: median TPC z_{0} - z_{vtx} per jet", pbN[k]));
    for (int q = 0; q < 4; q++)
    {
      auto zs = C(q % 2, pbs[k]);
      const double nj = nJ(q >= 2, zs), n2 = P(get(q >= 2, "h16_tpcMed"), zs)->Integral(0, -1);
      printf("%s %s %s: jets with >=2 seeds %.3f, |med|>10 %.4f, |med|>25 %.4f\n", pbN[k], q < 2 ? "data" : "sim ", kSiN[q % 2], n2 / nj, farFrac(hs[q], 10), farFrac(hs[q], 25));
    }
    gC->cd(k + 3);
    auto hy = four("h16_tpcMed", pbs[k], 0, -1, 1, false);
    std::vector<TH1 *> hq;
    for (int q = 0; q < 4; q++)
    {
      auto *p = P2((TH3 *) get(q >= 2, "h16_tpcMed"), C(q % 2, pbs[k]))->ProjectionY(Form("iq%d", uid++));
      p->SetDirectory(nullptr);
      norm(p);
      style(p, kCol[q % 2], q >= 2 ? 24 : 20, q >= 2 ? 2 : 1);
      p->SetTitle("");
      hq.push_back(p);
      delete hy[q];
    }
    drawAll(hq, "hist", 1e-5, 2, true);
    leg4(hq)->Draw();
    label(Form("%s: half inter-quartile range of the seeds' z_{0}", pbN[k]));
  }
  flush();
  // eta consistency
  page(2, 2);
  for (int k = 0; k < 2; k++)
    for (int a = 0; a < 2; a++)
    {
      gC->cd(k * 2 + a + 1);
      std::vector<TH1 *> hs;
      for (int q = 0; q < 4; q++)
      {
        auto *p = P((TH3 *) get(q >= 2, "h16_tpcEta"), C(q % 2, pbs[k]), a ? 'y' : 'x');
        norm(p);
        style(p, kCol[q % 2], q >= 2 ? 24 : 20, q >= 2 ? 2 : 1);
        p->SetTitle("");
        hs.push_back(p);
      }
      drawAll(hs, "hist", 0, 1.3 * maxOf(hs));
      leg4(hs)->Draw();
      label(Form("%s: TPC p_{T}-weighted #eta - calo #eta%s", pbN[k], a ? " (seen from the median z_{0})" : ""));
    }
  flush();
}

// charged pT fraction from TPC seeds
void s16Frac()
{
  printf("\n== sum pT TPC seeds / jet pT ==\n");
  page(2, 2);
  for (int pb = 0; pb < 4; pb++)
  {
    gC->cd(pb + 1);
    auto hs = four("h16_tpcFrac", {pb}, 1, 1, 1);
    for (auto *h : hs) h->GetYaxis()->SetTitle("fraction of jets");
    drawAll(hs, "hist", 1e-4, 1, true);
    leg4(hs)->Draw();
    label(Form("%s: #Sigma p_{T}(TPC seeds) / raw jet p_{T}", kPb[pb]));
    for (int q = 0; q < 4; q++)
      printf("%s %s %s: mean %.3f, frac < 0.1 %.3f\n", kPb[pb], q < 2 ? "data" : "sim ", kSiN[q % 2], hs[q]->GetMean(), hs[q]->Integral(0, hs[q]->FindFixBin(0.0999)));
  }
  flush();
}

// MBD hit-time spread
void s16Mbd()
{
  printf("\n== MBD hit-time RMS / max gap (means) ==\n");
  page(2, 2);
  const char *hn[2] = {"h16_mbdRms", "h16_mbdGap"};
  for (int v = 0; v < 2; v++)
    for (int arm = 0; arm < 2; arm++)
    {
      gC->cd(v * 2 + arm + 1);
      std::vector<TH1 *> hs;
      for (int q = 0; q < 4; q++)
      {
        auto *p = P((TH3 *) get(q >= 2, hn[v]), C(q % 2, {0, 1, 2, 3}), arm ? 'y' : 'x');
        norm(p);
        style(p, kCol[q % 2], q >= 2 ? 24 : 20, q >= 2 ? 2 : 1);
        p->SetTitle("");
        hs.push_back(p);
        printf("%s %s %s: mean %.2f, >3 ns %.3f\n", hn[v], arm ? "N" : "S", q < 2 ? "data" : "sim ", p->GetMean(), p->Integral(p->FindFixBin(3.0001), p->GetNbinsX() + 1));
      }
      drawAll(hs, "hist", 1e-4, 1, true);
      leg4(hs)->Draw();
      label(Form("selected jets: MBD %s hit-time %s", arm ? "north" : "south", v ? "largest gap" : "RMS"));
    }
  flush();
}

// no-Si fraction vs GL1 rate and bunch (data)
void s16Rate()
{
  printf("\n== no-Si fraction vs MBD N&S rate (data) ==\n");
  page(2, 2);
  auto *h = (TH2 *) getD("h16_rate");
  const std::vector<std::vector<int>> pbs = {{0}, {1, 2, 3}};
  const char *pbN[2] = {"raw 10-15 GeV", "raw #geq 15 GeV"};
  gC->cd(1);
  auto *er = (TH1 *) getD("h16_evRate")->Clone("er");
  K(er);
  er->Rebin(2);
  er->GetXaxis()->SetRangeUser(0, 600);
  er->SetTitle("");
  er->Draw("hist");
  label(Form("selected events: MBD N&S raw rate, mean %.0f kHz", er->GetMean()));
  gC->cd(2);
  std::vector<TH1 *> fs;
  for (int k = 0; k < 2; k++)
  {
    auto *a = P(h, C(0, pbs[k])), *b = P(h, C(2, pbs[k]));
    a->Rebin(10);
    b->Rebin(10);  // 40 kHz
    auto *f = frac(a, b);
    for (int i = 1; i <= f->GetNbinsX(); i++)
      if (b->GetBinContent(i) < 200) f->SetBinContent(i, 0), f->SetBinError(i, 0);
      else printf("%s rate %.0f-%.0f kHz: jets %.0f noSi %.4f +- %.4f\n", pbN[k], b->GetBinLowEdge(i), b->GetBinLowEdge(i + 1), b->GetBinContent(i), f->GetBinContent(i), f->GetBinError(i));
    style(f, k ? kOrange + 7 : kRed + 1, k ? 21 : 20);
    f->GetXaxis()->SetRangeUser(0, 600);
    f->GetYaxis()->SetTitle("fraction no xing-0 Si");
    f->SetTitle("");
    fs.push_back(f);
  }
  drawAll(fs, "pe", 0, 0.4);
  auto *l = leg();
  l->AddEntry(fs[0], pbN[0], "p");
  l->AddEntry(fs[1], pbN[1], "p");
  l->Draw();
  label("no-Si fraction vs MBD N&S rate (data)");
  // bunch
  auto *hb = (TH2 *) getD("h16_bunch");
  gC->cd(3);
  auto *eb = K((TH1 *) getD("h16_evBunch")->Clone("eb"));
  eb->SetTitle("");
  eb->Draw("hist");
  label("selected events: GL1 bunch number");
  gC->cd(4);
  auto *a = P(hb, C(0, {0, 1, 2, 3})), *b = P(hb, C(2, {0, 1, 2, 3}));
  auto *f = K(frac(a, b));
  for (int i = 1; i <= f->GetNbinsX(); i++)
    if (b->GetBinContent(i) < 100) f->SetBinContent(i, 0), f->SetBinError(i, 0);
  style(f, kRed + 1);
  f->SetTitle("");
  f->GetYaxis()->SetTitle("fraction no xing-0 Si");
  f->SetMinimum(0);
  f->SetMaximum(0.4);
  f->Draw("pe");
  label("no-Si fraction vs GL1 bunch (all raw p_{T})");
  // print empty-ish bunches
  double nAll = b->Integral();
  printf("bunches with jets: ");
  for (int i = 1; i <= b->GetNbinsX(); i++)
    if (b->GetBinContent(i) > 0 && b->GetBinContent(i) < 0.002 * nAll) printf("[%d: %.0f jets, noSi %.2f] ", i - 1, b->GetBinContent(i), f->GetBinContent(i));
  printf("\n");
  flush();
}

// before the vertex selection
void s16Pre()
{
  printf("\n== no-Si fraction by event-selection status (raw >= 10) ==\n");
  const char *stN[6] = {"no xing-0 MBD vertex", "|z_{MBD}| > cut", "no track vertex", "vertex-MBD mismatch", "|z_{vtx}| > cut", "selected"};
  page(2, 2);
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(sim + 1);
    auto *h = (TH3 *) get(sim, "h16_preSel");
    auto *n = K(new TH1D(Form("ps%d", sim), ";;fraction no xing-0 Si", 6, -0.5, 5.5));
    auto *j = K(new TH1D(Form("pj%d", sim), ";;fraction of jets", 6, -0.5, 5.5));
    const double tot = I3(h, {0, 1});
    for (int s = 0; s < 6; s++)
    {
      const double a = I3(h, {0}, 0, -1, s + 1, s + 1), b = I3(h, {0, 1}, 0, -1, s + 1, s + 1);
      n->SetBinContent(s + 1, b > 0 ? a / b : 0);
      j->SetBinContent(s + 1, b / tot);
      n->GetXaxis()->SetBinLabel(s + 1, stN[s]);
      printf("%s %-22s: jets %.4g (%.3f of all), no Si %.4f\n", sim ? "sim " : "data", stN[s], b, b / tot, b > 0 ? a / b : 0);
    }
    style(n, kRed + 1);
    n->SetMinimum(0);
    n->SetMaximum(1);
    n->Draw("p hist");
    style(j, kGray + 2, 24, 2);
    j->Draw("hist same");
    auto *l = leg(0.15, 0.7, 0.5, 0.88);
    l->AddEntry(n, "no-Si fraction", "p");
    l->AddEntry(j, "share of all jets", "l");
    l->Draw();
    label(Form("%s: raw jets #geq 10 GeV in every triggered event", sim ? "sim" : "data"));
  }
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(sim + 3);
    auto *h = (TH3 *) get(sim, "h16_preMbdZ");
    auto *a = P(h, {0}, 'x', 1, 4), *b = P(h, {0, 1}, 'x', 1, 4);
    a->Rebin(2);
    b->Rebin(2);
    auto *f = K(frac(a, b));
    for (int i = 1; i <= f->GetNbinsX(); i++)
      if (b->GetEffectiveEntries() > 0 && b->GetBinContent(i) < 1e-3 * b->Integral()) f->SetBinContent(i, 0), f->SetBinError(i, 0);
    style(f, kRed + 1);
    f->SetTitle("");
    f->GetYaxis()->SetTitle("fraction no xing-0 Si");
    f->SetMinimum(0);
    f->SetMaximum(1);
    f->Draw("pe");
    auto *bb = K((TH1 *) b->Clone(Form("bb%d", sim)));
    bb->Scale(0.8 / bb->GetMaximum());
    style(bb, kGray + 1, 1, 1);
    bb->Draw("hist same");
    label(Form("%s: no-Si fraction vs z_{MBD} (grey: jets, a.u.; -249 = no MBD vertex)", sim ? "sim" : "data"));
    for (double zc : {-200., -100., -50., -20., 0., 20., 50., 100., 200.})
    {
      const int i = f->FindFixBin(zc);
      printf("%s zMBD %.0f: noSi %.3f (jets %.3g)\n", sim ? "sim " : "data", zc, f->GetBinContent(i), b->GetBinContent(i));
    }
  }
  flush();
}

// sim truth content of the cones
void s16Truth()
{
  printf("\n== sim truth: charged primaries pT > 0.5 in the cone ==\n");
  page(2, 2);
  for (int si = 0; si < 2; si++)
  {
    gC->cd(si + 1);
    std::vector<TH1 *> hs;
    for (int pb = 0; pb < 4; pb++)
    {
      auto *h = (TH3 *) getS("h16_tTruth");
      auto *p = P(h, C(si, {pb}), 'x');
      norm(p);
      style(p, kBlack + pb + (pb ? 1 : 0), 20 + pb, 1);
      p->SetLineColor(std::vector<int>{kBlack, kRed + 1, kAzure + 2, kGreen + 2}[pb]);
      p->SetTitle("");
      hs.push_back(p);
      // matched fractions
      auto *hs2 = (TH3 *) getS("h16_tTruthSi");
      double nT = 0, nTpc = 0, nSi = 0, n0 = 0, nj = 0;
      for (int c : C(si, {pb}))
        for (int x = 1; x <= h->GetNbinsX(); x++)
          for (int y = 1; y <= h->GetNbinsY(); y++)
          {
            const double w = h->GetBinContent(x, y, c + 1), ws = hs2->GetBinContent(x, y, c + 1);
            nj += w;
            if (x == 1) n0 += w;
            nT += w * (x - 1);
            nTpc += w * (y - 1);
            nSi += ws * (y - 1);
          }
      printf("sim %s %s: <nTruth> %.2f, no truth charged %.3f, with TPC seed %.3f, with xing-0 Si seed %.3f\n", kSiN[si], kPb[pb], nT / nj, n0 / nj, nTpc / nT, nSi / nT);
    }
    drawAll(hs, "hist", 0, 1.2 * maxOf(hs));
    auto *l = leg();
    for (int pb = 0; pb < 4; pb++) l->AddEntry(hs[pb], kPb[pb], "l");
    l->Draw();
    label(Form("sim %s jets: truth charged primaries p_{T} > 0.5 in the cone", kSiN[si]));
  }
  // fraction with a TPC / Si seed vs nTruth, no-Si jets
  for (int k = 0; k < 2; k++)
  {
    gC->cd(k + 3);
    std::vector<TH1 *> hs;
    for (int si = 0; si < 2; si++)
    {
      auto *h = (TH3 *) getS(k ? "h16_tTruthSi" : "h16_tTruth");
      auto *m = P2(h, C(si, {0, 1, 2, 3}), "yx");  // x nTruth, y matched
      auto *e = K(new TH1D(Form("te%d%d", k, uid++), ";truth charged primaries p_{T} > 0.5 in the cone;matched fraction", 21, -0.5, 20.5));
      for (int x = 2; x <= 21; x++)
      {
        double s = 0, sw = 0;
        for (int y = 1; y <= 21; y++) s += m->GetBinContent(x, y) * (y - 1), sw += m->GetBinContent(x, y);
        if (sw > 0) e->SetBinContent(x, s / sw / (x - 1));
      }
      style(e, kCol[si], 20 + si);
      hs.push_back(e);
      delete m;
    }
    drawAll(hs, "p", 0, 1.1);
    auto *l = leg(0.55, 0.2, 0.88, 0.4);
    l->AddEntry(hs[0], "sim no Si jets", "p");
    l->AddEntry(hs[1], "sim Si jets", "p");
    l->Draw();
    label(Form("fraction of truth charged primaries with a %s", k ? "crossing-0 Si seed" : "TPC seed"));
  }
  flush();
}

// raw jets >= 4 GeV: data, sim, pile-up by origin
void s16Low()
{
  printf("\n== raw jets >= 4 GeV: no-Si fraction ==\n");
  page(2, 2);
  auto *hd = (TH3 *) getD("h16_lowJet"), *hs = (TH3 *) getS("h16_lowJet");
  TH3 *hp = gPU ? (TH3 *) gPU->Get("h16_lowJet") : nullptr;
  const int rb = 4;
  auto nsf = [&](TH3 *h, int o1, int o2, int col, int ms, double w = 1) -> TH1D *
  {
    auto *a = P(h, {0, 1, 2}, 'x', o1, o2), *b = P(h, {0, 1, 2, 3, 4, 5}, 'x', o1, o2);
    a->Rebin(rb);
    b->Rebin(rb);
    auto *f = frac(a, b);
    for (int i = 1; i <= f->GetNbinsX(); i++)
      if (b->GetEffectiveEntries() <= 0 || b->GetBinContent(i) <= 0 || (b->GetBinError(i) > 0 && std::pow(b->GetBinContent(i) / b->GetBinError(i), 2) < 10)) f->SetBinContent(i, -1), f->SetBinError(i, 0);
    style(f, col, ms);
    f->SetTitle("");
    f->GetYaxis()->SetTitle("fraction no xing-0 Si");
    return f;
  };
  gC->cd(1);
  std::vector<TH1 *> fs = {nsf(hd, 0, -1, kBlack, 20), nsf(hs, 0, -1, kGray + 2, 24)};
  const char *oN[6] = {"signal", "in-time |dz|<25", "in-time |dz|#geq25", "out-of-time", "no truth in cone", "no truth"};
  if (hp)
  {
    fs.push_back(nsf(hp, 1, 1, kAzure + 2, 21));
    fs.push_back(nsf(hp, 4, 4, kRed + 1, 22));
    fs.push_back(nsf(hp, 2, 4, kGreen + 2, 23));
  }
  drawAll(fs, "pe", 0, 1);
  auto *l = leg(0.45, 0.6, 0.88, 0.88);
  l->AddEntry(fs[0], "data", "p");
  l->AddEntry(fs[1], "sim jet + MB (no pile-up)", "p");
  if (hp)
  {
    l->AddEntry(fs[2], "pile-up MB: signal-collision jets", "p");
    l->AddEntry(fs[3], "pile-up MB: out-of-time jets", "p");
    l->AddEntry(fs[4], "pile-up MB: in-time + out-of-time other", "p");
  }
  l->Draw();
  label("raw jets #geq 4 GeV (all events): no-Si fraction vs raw p_{T}");
  for (int i = 0; i < (int) fs.size(); i++)
  {
    printf("curve %d:", i);
    for (double pt : {5., 7., 9., 11., 15., 21.}) printf(" [%.0f] %.3f", pt, fs[i]->GetBinContent(fs[i]->FindFixBin(pt)));
    printf("\n");
  }
  if (hp)
  {
    printf("pile-up MB origins (weighted jets, noSi frac, TPC classes of noSi: none / at vtx / displaced):\n");
    for (int o = 0; o < 6; o++)
    {
      const double a = I3(hp, {0, 1, 2, 3, 4, 5}, 0, -1, o + 1, o + 1), n0 = I3(hp, {0, 1, 2}, 0, -1, o + 1, o + 1);
      if (a <= 0) continue;
      printf("  %-20s jets %.4g (raw counts %.0f) noSi %.3f, TPC %.3f %.3f %.3f\n", oN[o], a, a / gWPU, n0 / a, I3(hp, {0}, 0, -1, o + 1, o + 1) / std::max(n0, 1e-30), I3(hp, {1}, 0, -1, o + 1, o + 1) / std::max(n0, 1e-30),
             I3(hp, {2}, 0, -1, o + 1, o + 1) / std::max(n0, 1e-30));
    }
    // and for Si jets
    for (int o = 0; o < 6; o++)
    {
      const double s = I3(hp, {3, 4, 5}, 0, -1, o + 1, o + 1);
      if (s <= 0) continue;
      printf("  Si jets %-20s TPC %.3f %.3f %.3f\n", oN[o], I3(hp, {3}, 0, -1, o + 1, o + 1) / s, I3(hp, {4}, 0, -1, o + 1, o + 1) / s, I3(hp, {5}, 0, -1, o + 1, o + 1) / s);
    }
  }
  // TPC classes of no-Si jets vs pT: data, sim, (pile-up out-of-time)
  const char *tcN[3] = {"no TPC seed", "TPC median at vertex", "TPC median displaced (#geq 10 cm)"};
  for (int tc = 0; tc < 3; tc++)
  {
    gC->cd(tc + 2);
    std::vector<TH1 *> gs;
    std::vector<std::pair<TH3 *, std::pair<int, int>>> src = {{hd, {0, -1}}, {hs, {0, -1}}};
    if (hp) src.push_back({hp, {4, 4}}), src.push_back({hp, {1, 1}});
    const int col[4] = {kBlack, kGray + 2, kRed + 1, kAzure + 2}, ms[4] = {20, 24, 22, 21};
    for (int k = 0; k < (int) src.size(); k++)
    {
      auto *a = P(src[k].first, {tc}, 'x', src[k].second.first, src[k].second.second), *b = P(src[k].first, {0, 1, 2}, 'x', src[k].second.first, src[k].second.second);
      a->Rebin(rb);
      b->Rebin(rb);
      auto *f = frac(a, b);
      for (int i = 1; i <= f->GetNbinsX(); i++)
        if (b->GetBinContent(i) <= 0 || (b->GetBinError(i) > 0 && std::pow(b->GetBinContent(i) / b->GetBinError(i), 2) < 10)) f->SetBinContent(i, -1), f->SetBinError(i, 0);
      style(f, col[k], ms[k]);
      f->SetTitle("");
      f->GetYaxis()->SetTitle("fraction of no-Si jets");
      gs.push_back(f);
      printf("noSi TPC class '%s' src %d:", tcN[tc], k);
      for (double pt : {5., 7., 9., 11., 15., 21.}) printf(" [%.0f] %.3f", pt, f->GetBinContent(f->FindFixBin(pt)));
      printf("\n");
    }
    drawAll(gs, "pe", 0, 1);
    auto *l2 = leg(0.45, 0.65, 0.88, 0.88);
    l2->AddEntry(gs[0], "data", "p");
    l2->AddEntry(gs[1], "sim (no pile-up)", "p");
    if (hp) l2->AddEntry(gs[2], "pile-up: out-of-time jets", "p"), l2->AddEntry(gs[3], "pile-up: signal jets", "p");
    l2->Draw();
    label(Form("no-Si raw jets: %s", tcN[tc]));
  }
  flush();
}

void plotV16(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v16/merged", const char *pdf = "v16_plots.pdf", const char *pngDir = "")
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
  }
  {
    auto *f = TFile::Open(Form("%s/simPoly_mb_nopileup.root", dir));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  if (!gSystem->AccessPathName(Form("%s/simPoly_mb200_pileup200khz.root", dir)))
  {
    gPU = TFile::Open(Form("%s/simPoly_mb200_pileup200khz.root", dir));
    gWPU = 1.0 / ((TH1 *) gPU->Get("h_sampleNorm"))->GetBinContent(1);
  }
  gNevD = getD("h_evtCutflow")->GetBinContent(5);
  gNevS = getS("h_evtCutflow")->GetBinContent(5);
  printf("[evt] data selected %.0f, sim selected (weighted) %.4g\n", gNevD, gNevS);

  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 800);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v16: what are the selected jets with no crossing-0 Si seed (p_{T} > 0.5) in the cone? (docs/v16_plan.md)",
            "Data: Jet10 + MBD, ana581 tracks, one instance, no OHCal single-tower cut. Sim: PYTHIA jet10-50 + MB (no pile-up).",
            "Pile-up: PYTHIA8 MB Detroit 200 kHz (signal collision + 10-17 others over #pm60 #mus), raw jets #geq 4 GeV only.",
            "Jets selected on RAW p_{T} #geq 10 GeV; classes: no Si (red) / Si (blue); full = data, open/dashed = sim.",
            "TPC seeds p_{T} > 0.5 enter the cone by their #eta seen from the event vertex at the jet's calo radius, using their own z_{0}",
            "  (crossing 0 assumed): a displaced collision's seeds land on its calo energy. Perp cone = same #eta, #phi + #pi/2.",
            "Seed status: 0 no Si candidate, 1 Si candidates only at non-zero crossing, 2 a crossing-0 Si candidate.",
            "Pages: classes | TPC seeds cone, perp, means by status | z_{0} - z_{vtx}, per-jet median, #eta | #Sigma p_{T} TPC / jet |",
            "  MBD timing | rate, bunch | before the vertex selection | sim truth | raw jets #geq 4 GeV incl. pile-up"});
  s16Classes();
  s16TpcN();
  s16Dz();
  s16Frac();
  s16Mbd();
  s16Rate();
  s16Pre();
  s16Truth();
  s16Low();
  // findings (numbers from this macro's printout and the cone - perp split by |z0 - zvtx| < 10 cm)
  pageText({"v16 summary: the data no-Si jets are vertex jets whose charged particles are seen by the TPC but not as crossing-0 Si seeds (H1)",
            "#bullet No-Si fraction (selected, raw 10-15 / 15-20 / 20-30): data 0.21 / 0.10 / 0.08; sim jet samples 0.03 / 0.02 / 0.01 (with MB 0.09: MB no-Si jets are neutral).",
            "#bullet TPC seeds cone - perp per no-Si jet, raw 10-15: data 0.87, sim 0.13 (jets only 0.73); ALL the excess is at |z_{0} - z_{vtx}| < 10 cm,",
            "   the displaced (> 10 cm) excess is 0.02-0.1 per jet. Far medians = data TPC background (2.3 seeds / perp cone, 89% displaced; sim 0.08).",
            "   Tight displaced clusters (|median| > 25, half-IQR < 5 cm): 0.7% of no-Si jets. => H2a (in-time displaced collision) and H2b (beam-gas) excluded.",
            "#bullet Of the data excess, 0.50 per jet (15-20: 1.05) are TPC seeds paired with a crossing-0 Si candidate, yet no crossing-0 Si seed p_{T}>0.5 is in the cone:",
            "   45% (10-15), 63% (15-20), 72% (20-30) of data no-Si jets have such a seed in the cone vs 13% in the perp cone. Sim no-Si jets: 0.02 per jet.",
            "   The Si partner fails the jet-level test (its own crossing != 0 or unassigned, Si-only p_{T} #leq 0.5, or outside the cone): a Si-side / definition effect.",
            "#bullet No luminosity dependence: no-Si 0.20-0.24 between 220 and 540 kHz MBD N&S (pile-up would double); flat in bunch (rms 0.018 = statistical).",
            "#bullet MBD hit-time RMS / gap identical for no-Si and Si jets (0.22 vs 0.21 ns): no second collision in the crossing.",
            "#bullet Before the vertex selection no-Si is geometric and the same in data and sim: |z_{MBD}| > cut 0.76 vs 0.79. The excess is in central events",
            "   (z_{MBD} 0-10: 0.33 vs 0.12) and gone at 10-20 cm (0.59 vs 0.57).",
            "#bullet Sim no-Si jets are neutral: 70% have no truth charged primary p_{T} > 0.5 in the cone (MB no-Si: 100%); data no-Si jets have 0.87 vertex TPC seeds.",
            "#bullet Pile-up sim (200 kHz): signal-collision raw jets no-Si 0.33 (5 GeV) -> 0.13 (11 GeV), like no pile-up; out-of-time-collision jets 0.73.",
            "Next: per-jet properties of the Si partner of the in-cone crossing-0-paired TPC seeds in no-Si jets (own crossing, n INTT / MVTX clusters, Si p_{T}, #DeltaR),",
            "   and whether counting the matched-track crossing (instead of the Si seed crossing) removes the data/sim difference."});
  gC->Print(Form("%s]", pdf));
}
