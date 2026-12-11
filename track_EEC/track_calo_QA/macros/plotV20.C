// plotV20.C: pages for the trackCaloQA v20 histograms (h20_*; docs/v20_plan.md): what are the extra close all-cut
// track pairs in data? Cleanup variants of the all-cut (C0) tracks pT > 0.5 in good-jet cones (R < 0.4):
// C1 one track per Si seed (lowest chi2/ndf), C1b one per Si seed (smallest TPC-Si seed mismatch), C2 = C1 + no shared
// TPC clusters (>= 30% of the shorter track), C3 = C1 + conversion veto (unlike-sign, m_ee < 0.05, 3D angle < 0.05),
// T = sim truth charged primaries pT > 0.5 around the matched truth jet. Pair categories: 0 same TPC seed, 1 same Si seed,
// 2 shared Si clusters, 3 >= 3 shared TPC clusters, 4 disjoint. Sim = PYTHIA jet10-50 no pile-up, 1/N per sample.
// root -l -b -q 'plotV20.C+("<merged dir>", "v20_plots.pdf", "<png dir>")'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace
{
  TFile *gD = nullptr, *gP = nullptr, *gPF = nullptr;  // data, mb200 pile-up, mb200f pile-up jet-filtered
  std::vector<std::pair<TFile *, double>> gSJ;         // sim jet samples, 1 / N
  TCanvas *gC = nullptr;
  std::string gPdf, gPng;
  int uid = 0, gPage = 0;
  std::vector<TObject *> keep;
  FILE *gLog = stdout;

  const char *kJB[4] = {"raw 10-15 GeV", "raw 15-20 GeV", "raw 20-30 GeV", "raw #geq 30 GeV"};
  const char *kPC[3] = {"min p_{T} 0.5-1", "min p_{T} 1-2", "min p_{T} > 2"};
  const char *kSt[6] = {"probe", "Si candidate", "fitted", "xing 0 + vtx + DCA", "+ hits", "+ quality (all cuts)"};
  const char *kSrc[4] = {"data", "sim", "pile-up MB (all)", "pile-up MB (jet filt.)"};
  const int kCol[4] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2};
  const int kMk[4] = {20, 24, 25, 26};

  template <class T>
  T *K(T *o)
  {
    keep.push_back(o);
    return o;
  }
  TH1 *clone(TH1 *h, const char *n)
  {
    auto *c = (TH1 *) h->Clone(Form("%s_%d", n, uid++));
    c->SetDirectory(nullptr);
    return c;
  }
  TH1 *getF(TFile *f, const char *n)
  {
    if (!f) return nullptr;
    auto *h = (TH1 *) f->Get(n);
    if (!h)
    {
      printf("missing %s in %s\n", n, f->GetName());
      return nullptr;
    }
    return clone(h, n);
  }
  TH1 *getSJ(const char *n)
  {
    TH1 *sum = nullptr;
    for (auto &[f, w] : gSJ)
    {
      auto *h = (TH1 *) f->Get(n);
      if (!h) return nullptr;
      if (!sum)
      {
        sum = clone(h, n);
        sum->Reset();
      }
      sum->Add(h, w);
    }
    return sum;
  }
  // src: 0 data, 1 sim jets, 2 mb200, 3 mb200f
  TH1 *get(int src, const char *n)
  {
    static std::map<std::string, TH1 *> cache;
    const std::string k = std::to_string(src) + n;
    if (cache.count(k)) return cache[k];
    TH1 *h = src == 0 ? getF(gD, n) : (src == 1 ? getSJ(n) : getF(src == 2 ? gP : gPF, n));
    cache[k] = h;
    return h;
  }

  // x projection of a TH3 over the z values zs (bin = v + 1) and y bins [ylo, yhi] (yhi < 0: all incl. overflow)
  TH1D *PX(TH3 *h, const std::vector<int> &zs, int ylo = 0, int yhi = -1)
  {
    if (yhi < 0) yhi = h->GetNbinsY() + 1;
    TH1D *o = nullptr;
    for (int z : zs)
    {
      auto *p = h->ProjectionX(Form("px%d", uid++), ylo, yhi, z + 1, z + 1, "e");
      p->SetDirectory(nullptr);
      if (!o)
        o = p;
      else
      {
        o->Add(p);
        delete p;
      }
    }
    return o;
  }
  double I(TH1 *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6)); }

  std::vector<int> zPair(int s, std::vector<int> pcs, std::vector<int> jbs)
  {
    std::vector<int> o;
    for (int pc : pcs)
      for (int jb : jbs) o.push_back((s * 3 + pc) * 4 + jb);
    return o;
  }
  const std::vector<int> kAllPC = {0, 1, 2}, kAllJB = {0, 1, 2, 3};

  // ratio num / den with binomial errors (approximate for weighted sim)
  TH1D *ratio(TH1D *num, TH1D *den)
  {
    auto *r = (TH1D *) num->Clone(Form("r%d", uid++));
    r->SetDirectory(nullptr);
    r->Divide(num, den, 1, 1, "B");
    return r;
  }
  void style(TH1 *h, int src)
  {
    h->SetLineColor(kCol[src]);
    h->SetMarkerColor(kCol[src]);
    h->SetMarkerStyle(kMk[src]);
    h->SetMarkerSize(0.8);
    h->SetLineWidth(2);
  }

  // A: survival of pairs at stage s vs |dphi|; |deta| bins [ylo, yhi]; normalised to its value at |dphi| 0.6-2 if norm.
  // plat (out): the plateau value; core (out): S at |dphi| < 0.3 / plateau
  TH1D *surv(int src, const char *hn, int s, std::vector<int> pcs, std::vector<int> jbs, int ylo, int yhi, int rebin,
             bool norm, double *plat = nullptr, double *core = nullptr)
  {
    auto *h = (TH3 *) get(src, hn);
    if (!h) return nullptr;
    auto *num = PX(h, zPair(s, pcs, jbs), ylo, yhi), *den = PX(h, zPair(0, pcs, jbs), ylo, yhi);
    const double dP = I(den, 0.6, 2), nP = I(num, 0.6, 2), dC = I(den, 0, 0.3), nC = I(num, 0, 0.3);
    const double p = dP > 0 ? nP / dP : 0;
    if (plat) *plat = p;
    if (core) *core = (dC > 0 && p > 0) ? nC / dC / p : 0;
    num->Rebin(rebin);
    den->Rebin(rebin);
    auto *r = ratio(num, den);
    if (norm && p > 0) r->Scale(1 / p);
    style(r, src);
    return r;
  }

  void newPage(int nx, int ny)
  {
    gC->Clear();
    for (auto *o : keep) delete o;
    keep.clear();
    gC->Divide(nx, ny, 0.002, 0.002);
  }
  void print(const char *tag)
  {
    gC->Print(gPdf.c_str(), Form("Title:%s", tag));
    if (!gPng.empty()) gC->Print(Form("%s/v20_%02d_%s.png", gPng.c_str(), gPage, tag));
    gPage++;
  }
  void label(const char *t, double x = 0.15, double y = 0.92, double sz = 0.045)
  {
    auto *l = K(new TLatex(x, y, t));
    l->SetNDC();
    l->SetTextSize(sz);
    l->Draw();
  }
  TLegend *leg(double x1 = 0.55, double y1 = 0.15, double x2 = 0.88, double y2 = 0.35)
  {
    auto *l = K(new TLegend(x1, y1, x2, y2));
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(0.04);
    return l;
  }
  void hline(double x1, double x2, double y)
  {
    auto *l = K(new TLine(x1, y, x2, y));
    l->SetLineStyle(2);
    l->SetLineColor(kGray + 1);
    l->Draw();
  }
  void frame(double x1, double y1, double x2, double y2, const char *tx, const char *ty, bool logx = false)
  {
    if (logx) gPad->SetLogx();
    auto *f = gPad->DrawFrame(x1, y1, x2, y2);
    f->GetXaxis()->SetTitle(tx);
    f->GetYaxis()->SetTitle(ty);
    f->GetXaxis()->SetTitleSize(0.05);
    f->GetYaxis()->SetTitleSize(0.05);
    f->GetYaxis()->SetTitleOffset(1.2);
  }

  void pageText(const std::vector<std::string> &lines)
  {
    newPage(1, 1);
    gC->cd(1);
    double y = 0.93;
    for (auto &s : lines)
    {
      label(s.c_str(), 0.04, y, 0.026);
      y -= 0.05;
    }
    print("title");
  }

  // ---------------------------------------------------------------- v20
  const char *kVar[6] = {"C0 all cuts", "C1 one per Si seed (#chi^{2})", "C1b one per Si seed (mismatch)", "C2 C1 + no shared TPC cl.",
                         "C3 C1 + conversion veto", "sim truth"};
  const int kVCol[6] = {kBlack, kBlue + 1, kAzure + 7, kGreen + 2, kOrange + 7, kMagenta + 1};
  const char *kCat[5] = {"same TPC seed", "same Si seed", "shared Si clusters", "#geq 3 shared TPC cl.", "disjoint"};
  const int kCCol[5] = {kRed + 1, kBlue + 1, kGreen + 2, kOrange + 7, kGray + 2};

  double nJets(int src, std::vector<int> jbs)
  {
    auto *h = get(src, "h20_nJet");
    double s = 0;
    for (int jb : jbs) s += h->GetBinContent(jb + 1);
    return s;
  }
  // pairs per good jet vs R_L for variant v (w: EEC-weighted), jet bins jbs
  TH1D *rlVar(int src, int v, int w, std::vector<int> jbs)
  {
    auto *h = (TH3 *) get(src, "h20_eecRL");
    if (!h) return nullptr;
    auto *p = PX(h, jbs, v * 2 + w + 1, v * 2 + w + 1);
    if (p->Integral() <= 0) return nullptr;
    p->Scale(1 / nJets(src, jbs), "width");
    return K(p);
  }
  void drawV(TH1D *h, int v, bool open)
  {
    h->SetLineColor(kVCol[v]);
    h->SetMarkerColor(kVCol[v]);
    h->SetMarkerStyle(open ? 24 : 20);
    h->SetMarkerSize(0.7);
    h->SetLineWidth(2);
    h->Draw("same e");
  }
  TH1D *div(TH1D *a, TH1D *b)
  {
    auto *r = (TH1D *) a->Clone(Form("d%d", uid++));
    r->SetDirectory(nullptr);
    r->Divide(b);
    return K(r);
  }
  // shape: normalised to R_L 0.1-0.2
  TH1D *shape(TH1D *h)
  {
    auto *s = (TH1D *) h->Clone(Form("s%d", uid++));
    s->SetDirectory(nullptr);
    const double r = I(h, 0.1, 0.2);
    if (r > 0) s->Scale(1 / r);
    return K(s);
  }

  void pRLVar(int w)
  {
    const std::vector<int> all = {0, 1, 2, 3};
    const char *wt = w ? " (EEC-weighted)" : "";
    newPage(2, 2);
    // pad 1: pairs per jet, data and sim, C0 and C1 and truth
    gC->cd(1);
    gPad->SetLogy();
    frame(0.01, w ? 1e-4 : 1e-1, 0.8, w ? 1 : 1e3, "R_{L}", w ? "EEC-weighted pairs / jet / dR_{L}" : "pairs / jet / dR_{L}", true);
    auto *l = leg(0.45, 0.62, 0.93, 0.88);
    for (int v : {0, 1, 4, 5})
      for (int src = 0; src < 2; src++)
      {
        if (v == 5 && src == 0) continue;
        auto *h = rlVar(src, v, w, all);
        if (!h) continue;
        drawV(h, v, src == 1);
        l->AddEntry(h, Form("%s %s", kSrc[src], kVar[v]), "lp");
      }
    l->Draw();
    label(Form("all good jets%s", wt));
    // pad 2: data / sim per variant
    gC->cd(2);
    frame(0.01, 0.4, 0.8, 8, "R_{L}", "data / sim (pairs per jet)", true);
    gPad->SetLogy();
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.62, 0.93, 0.88);
    for (int v = 0; v < 5; v++)
    {
      auto *d = rlVar(0, v, w, all), *s = rlVar(1, v, w, all);
      if (!d || !s) continue;
      auto *r = div(d, s);
      drawV(r, v, false);
      l->AddEntry(r, kVar[v], "lp");
    }
    l->Draw();
    label("data / sim, per good jet");
    // pad 3: shape ratio (each normalised at R_L 0.1-0.2)
    gC->cd(3);
    frame(0.01, 0.4, 0.8, 8, "R_{L}", "data / sim, shapes normalised at R_{L} 0.1-0.2", true);
    gPad->SetLogy();
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.62, 0.93, 0.88);
    fprintf(gLog, "\n== pairs per jet%s, data / sim shape (norm. R_L 0.1-0.2) at R_L 0.01-0.03 / 0.03-0.05 / 0.05-0.1, and raw data / sim at 0.2-0.4\n", wt);
    for (int v = 0; v < 5; v++)
    {
      auto *d = rlVar(0, v, w, all), *s = rlVar(1, v, w, all);
      if (!d || !s) continue;
      auto *r = div(shape(d), shape(s));
      drawV(r, v, false);
      l->AddEntry(r, kVar[v], "lp");
      auto R = [&](TH1D *a, TH1D *b, double lo, double hi) { return (I(a, lo, hi) / I(a, 0.1, 0.2)) / (I(b, lo, hi) / I(b, 0.1, 0.2)); };
      fprintf(gLog, "  %-34s %.3f / %.3f / %.3f   raw 0.2-0.4 %.3f\n", kVar[v], R(d, s, 0.01, 0.03), R(d, s, 0.03, 0.05), R(d, s, 0.05, 0.1),
              I(d, 0.2, 0.4) / I(s, 0.2, 0.4));
    }
    l->Draw();
    label("data / sim shape");
    // pad 4: variant / C0 (what each cleanup removes), data full, sim open
    gC->cd(4);
    frame(0.01, 0.2, 0.8, 1.05, "R_{L}", "variant / C0", true);
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.15, 0.93, 0.42);
    fprintf(gLog, "  variant / C0 at R_L < 0.03 / 0.03-0.05 / 0.2-0.4 (data | sim):\n");
    for (int v = 1; v < 5; v++)
    {
      fprintf(gLog, "  %-34s", kVar[v]);
      for (int src = 0; src < 2; src++)
      {
        auto *a = rlVar(src, v, w, all), *b = rlVar(src, 0, w, all);
        if (!a || !b) continue;
        auto *r = div(a, b);
        drawV(r, v, src == 1);
        if (src == 0) l->AddEntry(r, kVar[v], "lp");
        fprintf(gLog, " %.3f / %.3f / %.3f |", I(a, 0.01, 0.03) / I(b, 0.01, 0.03), I(a, 0.03, 0.05) / I(b, 0.03, 0.05), I(a, 0.2, 0.4) / I(b, 0.2, 0.4));
      }
      fprintf(gLog, "\n");
    }
    l->Draw();
    label("fraction kept by the cleanup (full data, open sim)");
    print(w ? "rlVarW" : "rlVar");

    // per jet bin: data / sim shape for C0, C1, C2, C3; and sim reco C0 / truth shape
    newPage(2, 2);
    fprintf(gLog, "  per jet bin, data / sim shape at R_L < 0.05 (C0 C1 C1b C2 C3), and sim C0 / truth shape at R_L < 0.05:\n");
    for (int jb = 0; jb < 4; jb++)
    {
      gC->cd(jb + 1);
      frame(0.01, 0.1, 0.8, 10, "R_{L}", "data / sim shape (norm. R_{L} 0.1-0.2)", true);
      gPad->SetLogy();
      hline(0.01, 0.8, 1);
      l = leg(0.45, 0.62, 0.93, 0.88);
      fprintf(gLog, "  %-16s", kJB[jb]);
      for (int v = 0; v < 5; v++)
      {
        auto *d = rlVar(0, v, w, {jb}), *s = rlVar(1, v, w, {jb});
        if (!d || !s) continue;
        if (v != 2)
        {
          auto *r = div(shape(d), shape(s));
          drawV(r, v, false);
          l->AddEntry(r, kVar[v], "lp");
        }
        fprintf(gLog, " %.3f", (I(d, 0.01, 0.05) / I(d, 0.1, 0.2)) / (I(s, 0.01, 0.05) / I(s, 0.1, 0.2)));
      }
      auto *s0 = rlVar(1, 0, w, {jb}), *st = rlVar(1, 5, w, {jb});
      if (s0 && st)
      {
        auto *r = div(shape(s0), shape(st));
        drawV(r, 5, true);
        l->AddEntry(r, "sim C0 / sim truth", "lp");
        fprintf(gLog, "   sim/truth %.3f", (I(s0, 0.01, 0.05) / I(s0, 0.1, 0.2)) / (I(st, 0.01, 0.05) / I(st, 0.1, 0.2)));
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("%s%s", kJB[jb], wt));
    }
    print(w ? "rlVarJBW" : "rlVarJB");
  }

  // pair categories vs R_L: fractions and per-jet yields, like / unlike sign
  void pPairCat()
  {
    newPage(3, 2);
    fprintf(gLog, "\n== all-cut pair categories (unweighted, all jet bins): fraction at R_L < 0.03 / 0.03-0.05 / 0.1-0.2, and pairs per jet at R_L < 0.05\n");
    for (int like = 0; like < 2; like++)
    {
      std::vector<int> zs;
      for (int jb = 0; jb < 4; jb++) zs.push_back((jb * 2 + like) * 2);
      TH1D *cat[2][5] = {}, *tot[2] = {};
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, "h20_pairCat");
        for (int c = 0; c < 5; c++)
        {
          cat[src][c] = K(PX(h, zs, c + 1, c + 1));
          cat[src][c]->Scale(1 / nJets(src, {0, 1, 2, 3}), "width");
          if (!tot[src])
          {
            tot[src] = (TH1D *) cat[src][c]->Clone(Form("t%d", uid++));
            K(tot[src]);
          }
          else
            tot[src]->Add(cat[src][c]);
        }
      }
      // fractions
      gC->cd(like * 3 + 1);
      frame(0.01, 0, 0.8, 1.05, "R_{L}", "fraction of all-cut pairs", true);
      auto *l = leg(0.15, 0.55, 0.6, 0.88);
      for (int c = 0; c < 5; c++)
        for (int src = 0; src < 2; src++)
        {
          auto *r = div(cat[src][c], tot[src]);
          r->SetLineColor(kCCol[c]);
          r->SetMarkerColor(kCCol[c]);
          r->SetMarkerStyle(src ? 24 : 20);
          r->SetMarkerSize(0.7);
          r->Draw("same e");
          if (src == 0) l->AddEntry(r, kCat[c], "lp");
          fprintf(gLog, "  %-11s %-22s %-5s %.3f / %.3f / %.3f   per jet R_L<0.05 %.4g\n", like ? "like-sign" : "unlike-sign", kCat[c], kSrc[src],
                  I(cat[src][c], 0.01, 0.03) / I(tot[src], 0.01, 0.03), I(cat[src][c], 0.03, 0.05) / I(tot[src], 0.03, 0.05),
                  I(cat[src][c], 0.1, 0.2) / I(tot[src], 0.1, 0.2), cat[src][c]->Integral(1, cat[src][c]->FindBin(0.0499), "width"));
        }
      l->Draw();
      label(Form("%s pairs (full data, open sim)", like ? "like-sign" : "unlike-sign"));
      // per-jet yields per category, data and sim
      gC->cd(like * 3 + 2);
      gPad->SetLogy();
      frame(0.01, 1e-3, 0.8, 1e3, "R_{L}", "pairs / jet / dR_{L}", true);
      for (int c = 0; c < 5; c++)
        for (int src = 0; src < 2; src++)
        {
          cat[src][c]->SetLineColor(kCCol[c]);
          cat[src][c]->SetMarkerColor(kCCol[c]);
          cat[src][c]->SetMarkerStyle(src ? 24 : 20);
          cat[src][c]->SetMarkerSize(0.7);
          cat[src][c]->Draw("same e");
        }
      label("per good jet");
      // data / sim per category
      gC->cd(like * 3 + 3);
      gPad->SetLogy();
      frame(0.01, 0.1, 0.8, 30, "R_{L}", "data / sim (pairs per jet)", true);
      hline(0.01, 0.8, 1);
      for (int c = 0; c < 5; c++)
      {
        auto *r = div(cat[0][c], cat[1][c]);
        r->SetLineColor(kCCol[c]);
        r->SetMarkerColor(kCCol[c]);
        r->SetMarkerStyle(20);
        r->SetMarkerSize(0.7);
        r->Draw("same e");
      }
      label("data / sim per category");
    }
    print("pairCat");
  }

  // D: TPC-Si seed match
  void pSiMatch()
  {
    const char *kRk[3] = {"Si seed unique", "shared, best #chi^{2}", "shared, other"};
    newPage(3, 2);
    fprintf(gLog, "\n== TPC-Si seed match, crossing-0 tracks pT > 0.5 in good-jet cones at all cuts: rank fractions, RMS q dphi / deta, |q dphi| > 0.02 tail\n");
    for (int rk = 0; rk < 3; rk++)
      for (int ax = 0; ax < 2; ax++)
      {
        gC->cd(ax * 3 + rk + 1);
        frame(-0.1, ax ? 1e-4 : 1e-4, 0.1, 1, ax ? "#eta_{TPC seed} - #eta_{Si seed}" : "q (#phi_{TPC seed} - #phi_{Si seed})", "fraction", false);
        gPad->SetLogy();
        auto *l = leg(0.6, 0.75, 0.93, 0.88);
        for (int src = 0; src < 2; src++)
        {
          auto *h = (TH3 *) get(src, "h20_siMatch");
          TH1D *p = nullptr;
          for (int pc = 0; pc < 3; pc++)
          {
            const int z = ((1 * 3 + rk) * 2 + 1) * 3 + pc + 1;
            auto *q = ax ? h->ProjectionY(Form("y%d", uid++), 0, -1, z, z, "e") : h->ProjectionX(Form("x%d", uid++), 0, -1, z, z, "e");
            q->SetDirectory(nullptr);
            if (!p)
              p = q;
            else
              p->Add(q);
          }
          const double n = p->Integral();
          if (n <= 0) continue;
          if (ax == 0)
          {
            // rank fraction among all in-cone all-cut tracks
            double tot = 0;
            for (int r2 = 0; r2 < 3; r2++)
              for (int pc = 0; pc < 3; pc++)
              {
                const int z = ((1 * 3 + r2) * 2 + 1) * 3 + pc + 1;
                tot += h->Integral(0, -1, 0, -1, z, z);
              }
            fprintf(gLog, "  %-22s %-5s frac %.3f  RMS q dphi %.4f  |q dphi| > 0.02: %.3f", kRk[rk], kSrc[src], n / tot, p->GetRMS(),
                    1 - p->Integral(p->FindBin(-0.0199), p->FindBin(0.0199)) / n);
          }
          else
            fprintf(gLog, "  RMS deta %.4f  |deta| > 0.02: %.3f\n", p->GetRMS(), 1 - p->Integral(p->FindBin(-0.0199), p->FindBin(0.0199)) / n);
          p->Scale(1 / n);
          style(p, src);
          K(p)->Draw("same e");
          l->AddEntry(p, kSrc[src], "lp");
        }
        l->Draw();
        label(Form("in jet cones, all cuts: %s", kRk[rk]));
      }
    print("siMatch");

    // q/pT mismatch, all cuts, in cones, by rank
    newPage(3, 1);
    fprintf(gLog, "  q/pT mismatch (q/pT_Si - q/pT_TPC)/|q/pT_TPC|: RMS, fraction |x| > 0.5 (in cones, all cuts)\n");
    for (int rk = 0; rk < 3; rk++)
    {
      gC->cd(rk + 1);
      gPad->SetLogy();
      frame(-2, 1e-4, 2, 1, "(q/p_{T,Si} - q/p_{T,TPC}) / |q/p_{T,TPC}|", "fraction");
      auto *l = leg(0.6, 0.75, 0.93, 0.88);
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, "h20_siMatchQ");
        const int z = (1 * 3 + rk) * 2 + 1 + 1;
        auto *p = h->ProjectionX(Form("q%d", uid++), 0, -1, z, z, "e");
        p->SetDirectory(nullptr);
        const double n = p->Integral();
        if (n <= 0) continue;
        fprintf(gLog, "  %-22s %-5s RMS %.3f  |x| > 0.5: %.3f\n", kRk[rk], kSrc[src], p->GetRMS(), 1 - p->Integral(p->FindBin(-0.499), p->FindBin(0.499)) / n);
        p->Scale(1 / n);
        style(p, src);
        K(p)->Draw("same e");
        l->AddEntry(p, kSrc[src], "lp");
      }
      l->Draw();
      label(Form("in jet cones, all cuts: %s", kRk[rk]));
    }
    print("siMatchQ");
  }

  // Si seeds: hit content and crossing assignment, pT and z0
  void pSiSeed()
  {
    const char *kX[3] = {"crossing 0", "non-zero crossing", "unset crossing"};
    newPage(3, 2);
    fprintf(gLog, "\n== Si seeds per event (h20_siSeed / events): by own crossing; MVTX/INTT hit content of crossing-0 seeds\n");
    // data: per event (h_sampleNorm bin 1); sim is cross-section weighted, so only fractions are meaningful there
    const double nevD = get(0, "h_sampleNorm")->GetBinContent(1);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h20_siSeed");
      fprintf(gLog, "  %-5s", kSrc[src]);
      const double all = h->Integral(0, -1, 0, -1, 0, -1);
      for (int x = 0; x < 3; x++) fprintf(gLog, "  %s frac %.3f", kX[x], h->Integral(0, -1, 0, -1, x + 1, x + 1) / all);
      if (src == 0) fprintf(gLog, "  (data: %.1f Si seeds per event)", all / nevD);
      fprintf(gLog, "\n        crossing-0 (nMVTX, nINTT) fractions:");
      const double t0 = h->Integral(0, -1, 0, -1, 1, 1);
      for (int m = 0; m < 5; m++)
        for (int i = 0; i < 4; i++)
        {
          const double f = h->GetBinContent(m + 1, i + 1, 1) / t0;
          if (f > 0.01) fprintf(gLog, " (%d,%d) %.3f", m, i, f);
        }
      fprintf(gLog, "\n");
    }
    for (int x = 0; x < 3; x++)
    {
      // pT
      gC->cd(x + 1);
      gPad->SetLogy();
      frame(0, 1e-4, 5, 1, "Si seed p_{T} [GeV]", "fraction");
      auto *l = leg(0.6, 0.75, 0.93, 0.88);
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, "h20_siSeedPtZ");
        auto *p = h->ProjectionX(Form("p%d", uid++), 0, -1, x + 1, x + 1, "e");
        p->SetDirectory(nullptr);
        if (p->Integral() <= 0) continue;
        p->Scale(1 / p->Integral());
        style(p, src);
        K(p)->Draw("same e");
        l->AddEntry(p, kSrc[src], "lp");
      }
      l->Draw();
      label(kX[x]);
      // nMVTX * nINTT composition as a 1D index
      gC->cd(x + 4);
      frame(-0.5, 0, 19.5, 0.8, "n_{MVTX} * 4 + n_{INTT}", "fraction");
      l = leg(0.15, 0.75, 0.5, 0.88);
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, "h20_siSeed");
        auto *p = K(new TH1D(Form("c%d", uid++), "", 20, -0.5, 19.5));
        for (int m = 0; m < 5; m++)
          for (int i = 0; i < 4; i++) p->SetBinContent(m * 4 + i + 1, h->GetBinContent(m + 1, i + 1, x + 1));
        if (p->Integral() <= 0) continue;
        p->Scale(1 / p->Integral());
        style(p, src);
        p->Draw("same hist p");
        l->AddEntry(p, kSrc[src], "p");
      }
      l->Draw();
      label(kX[x]);
    }
    print("siSeed");
  }
}  // namespace

void plotV20(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v20/merged", const char *pdf = "v20_plots.pdf",
             const char *pngDir = "", const char *logFile = "")
{
  gPng = pngDir;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
  if (logFile && *logFile) gLog = fopen(logFile, "w");
  gStyle->SetOptStat(0);
  gStyle->SetPadRightMargin(0.04);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetPadBottomMargin(0.12);
  TH1::AddDirectory(false);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  const char *sn[6] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"};
  for (int s = 0; s < 6; s++)
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, sn[s]));
    gSJ.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 900);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v20: what are the extra close all-cut track pairs in data? (docs/v20_plan.md)",
            "Data: Jet10 + MBD, ana581. Sim: PYTHIA jet10-50, no pile-up (1/N per sample). Good jets, raw p_{T} bins 10-15, 15-20, 20-30, #geq 30.",
            "Pairs of all-cut tracks p_{T} > 0.5 within R < 0.4 of a good jet (#eta_{det} with the track z_{0}), per good jet.",
            "C0 all cuts; C1 one track per Si seed (lowest #chi^{2}/ndf); C1b one per Si seed (smallest TPC-Si seed mismatch);",
            "C2 = C1 + no shared TPC clusters (#geq 30% of the shorter track: drop the shorter); C3 = C1 + conversion veto (unlike-sign, m_{ee} < 0.05, angle < 0.05).",
            "Sim truth: charged primaries p_{T} > 0.5 within R < 0.4 of the matched truth jet.",
            "Pair categories: same TPC seed, same Si seed, shared Si clusters, #geq 3 shared TPC clusters, disjoint.",
            "TPC-Si match: crossing-0 tracks p_{T} > 0.5, TPC seed vs Si seed #phi, #eta, q/p_{T}; Si rank = unique / shared best #chi^{2} / shared other.",
            "Black full = data, red open = sim; in the variant plots full = data, open = sim.",
            "Note: the first R_{L} bin (0.010-0.012) also holds all pairs with R_{L} < 0.01."});
  for (auto *src : {"h20_nJet"})
    for (int s = 0; s < 2; s++)
    {
      auto *h = get(s, src);
      fprintf(gLog, "%-5s good jets per bin:", kSrc[s]);
      for (int b = 0; b < 4; b++) fprintf(gLog, " %.4g", h->GetBinContent(b + 1));
      fprintf(gLog, "  (entries %.0f)\n", h->GetEntries());
    }
  pRLVar(0);
  pRLVar(1);
  pPairCat();
  pSiMatch();
  pSiSeed();
  gC->Print(Form("%s]", pdf));
  if (gLog != stdout) fclose(gLog);
}
