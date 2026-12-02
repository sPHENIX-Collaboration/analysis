// plotV21.C: pages for the trackCaloQA v21 histograms (h21_*; docs/v21_plan.md): track-level cleanup of tracks that
// share silicon and what it costs. Variants on the all-cut (C0) tracks pT > 0.5: T0 all; T1 >= 2 shared Si clusters,
// keep lowest chi2/ndf; T2 >= 2, keep smallest TPC-Si seed mismatch; T3 >= 2, keep most TPC clusters; T4 >= 1, keep
// lowest chi2/ndf; T5 >= 2, drop every member. Sim = PYTHIA jet10-50 no pile-up, 1/N per sample, reweighted to the
// data good-jet raw-pT spectrum (4 bins) where per-jet quantities are summed over jet bins.
// root -l -b -q 'plotV21.C+("<merged dir>", "v21_plots.pdf", "<png dir>", "<log>")'
#include <TGraphErrors.h>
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
    if (!gPng.empty()) gC->Print(Form("%s/v21_%02d_%s.png", gPng.c_str(), gPage, tag));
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

  // ---------------------------------------------------------------- v21
  const char *kVar[7] = {"T0 all cuts", "T1 #geq2 shared, keep best #chi^{2}", "T2 #geq2, keep best seed match", "T3 #geq2, keep most TPC cl.",
                         "T4 #geq1 shared, keep best #chi^{2}", "T5 #geq2, drop whole group", "sim truth"};
  const char *kVarS[7] = {"T0", "T1", "T2", "T3", "T4", "T5", "truth"};
  const int kVCol[7] = {kBlack, kBlue + 1, kAzure + 7, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 1};
  const int kVMkF[7] = {20, 21, 22, 23, 33, 34, 29};
  const int kVMkO[7] = {24, 25, 26, 32, 27, 28, 30};
  double gJW[4] = {0, 0, 0, 0};  // data good-jet fraction per raw-pT bin

  double nJets(int src, std::vector<int> jbs)
  {
    auto *h = get(src, "h20_nJet");
    double s = 0;
    for (int jb : jbs) s += h->GetBinContent(jb + 1);
    return s;
  }
  // per good jet, sim reweighted to the data jet spectrum over the bins jbs: sum_jb w_jb X_jb / N_jb with w_jb the data fraction
  double jbScale(int src, int jb, const std::vector<int> &jbs)
  {
    double wsum = 0;
    for (int b : jbs) wsum += gJW[b];
    const double n = nJets(src, {jb});
    return n > 0 && wsum > 0 ? gJW[jb] / wsum / n : 0;
  }
  // pairs per good jet vs R_L for variant v (6 = sim truth), w EEC-weighted
  TH1D *rl21(int src, int v, int w, std::vector<int> jbs = kAllJB)
  {
    auto *h = (TH3 *) get(src, "h21_eecRL");
    if (!h) return nullptr;
    TH1D *o = nullptr;
    for (int jb : jbs)
    {
      auto *p = PX(h, {jb}, v * 2 + w + 1, v * 2 + w + 1);
      p->Scale(jbScale(src, jb, jbs));
      if (!o)
        o = p;
      else
      {
        o->Add(p);
        delete p;
      }
    }
    if (!o || o->Integral() <= 0) return nullptr;
    o->Scale(1, "width");
    return K(o);
  }
  // tracks per good jet (h21_trkPt / h21_trkR) for variant v
  TH1D *trk21(int src, const char *hn, int v)
  {
    auto *h = (TH3 *) get(src, hn);
    TH1D *o = nullptr;
    for (int jb : kAllJB)
    {
      auto *p = PX(h, {jb}, v + 1, v + 1);
      p->Scale(jbScale(src, jb, kAllJB));
      if (!o)
        o = p;
      else
      {
        o->Add(p);
        delete p;
      }
    }
    return K(o);
  }
  void drawV(TH1 *h, int v, bool open, const char *opt = "same e")
  {
    h->SetLineColor(kVCol[v]);
    h->SetMarkerColor(kVCol[v]);
    h->SetMarkerStyle(open ? kVMkO[v] : kVMkF[v]);
    h->SetMarkerSize(open ? 1.0 : 0.9);
    h->SetLineWidth(2);
    h->Draw(opt);
  }
  TH1D *div(TH1D *a, TH1D *b, bool binom = false)
  {
    auto *r = (TH1D *) a->Clone(Form("d%d", uid++));
    r->SetDirectory(nullptr);
    if (binom)
      r->Divide(a, b, 1, 1, "B");
    else
      r->Divide(b);
    return K(r);
  }
  TH1D *shape(TH1D *h)
  {
    auto *s = (TH1D *) h->Clone(Form("s%d", uid++));
    s->SetDirectory(nullptr);
    const double r = I(h, 0.1, 0.2);
    if (r > 0) s->Scale(1 / r);
    return K(s);
  }
  double Iw(TH1D *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6), "width"); }
  double shR(TH1D *a, TH1D *b, double lo, double hi) { return (Iw(a, lo, hi) / Iw(a, 0.1, 0.2)) / (Iw(b, lo, hi) / Iw(b, 0.1, 0.2)); }

  // ---- pairs vs R_L per variant
  void pRL(int w)
  {
    const char *wt = w ? " (EEC-weighted)" : "";
    newPage(2, 2);
    gC->cd(1);
    gPad->SetLogy();
    frame(0.01, w ? 1e-4 : 1e-1, 0.8, w ? 3 : 3e3, "R_{L}", w ? "EEC-weighted pairs / jet / dR_{L}" : "pairs / jet / dR_{L}", true);
    auto *l = leg(0.40, 0.66, 0.93, 0.90);
    l->SetNColumns(2);
    for (int v : {0, 1, 4, 5, 6})
      for (int src = 0; src < 2; src++)
      {
        if (v == 6 && src == 0) continue;
        auto *h = rl21(src, v, w);
        if (!h) continue;
        drawV(h, v, src == 1);
        l->AddEntry(h, Form("%s %s", kSrc[src], kVarS[v]), "p");
      }
    l->Draw();
    label(Form("good jets, sim reweighted to the data jet p_{T}%s", wt), 0.15, 0.92, 0.04);

    gC->cd(2);
    frame(0.01, 0.5, 0.8, 8, "R_{L}", "data / sim, shapes normalised at R_{L} 0.1-0.2", true);
    gPad->SetLogy();
    hline(0.01, 0.8, 1);
    l = leg(0.40, 0.62, 0.93, 0.90);
    fprintf(gLog, "\n== pairs per jet%s: data / sim shape (norm. R_L 0.1-0.2) at R_L 0.01-0.02 / 0.02-0.05 / 0.05-0.1; data and sim pairs per jet at R_L < 0.02; raw data / sim 0.1-0.2\n", wt);
    for (int v = 0; v < 6; v++)
    {
      auto *d = rl21(0, v, w), *s = rl21(1, v, w);
      if (!d || !s) continue;
      auto *r = div(shape(d), shape(s));
      drawV(r, v, false);
      l->AddEntry(r, kVar[v], "p");
      fprintf(gLog, "  %-38s %.3f / %.3f / %.3f   pairs/jet R_L<0.02 data %.4g sim %.4g   raw 0.1-0.2 %.3f\n", kVar[v], shR(d, s, 0.01, 0.02), shR(d, s, 0.02, 0.05),
              shR(d, s, 0.05, 0.1), Iw(d, 0.01, 0.02), Iw(s, 0.01, 0.02), Iw(d, 0.1, 0.2) / Iw(s, 0.1, 0.2));
    }
    l->Draw();
    label("data / sim shape", 0.15, 0.92, 0.04);

    gC->cd(3);
    frame(0.01, 0.0, 0.8, 1.1, "R_{L}", "variant / T0", true);
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.15, 0.93, 0.40);
    fprintf(gLog, "  variant / T0 at R_L 0.01-0.02 / 0.02-0.05 / 0.1-0.2 / 0.2-0.4 (data | sim):\n");
    for (int v = 1; v < 6; v++)
    {
      fprintf(gLog, "  %-38s", kVar[v]);
      for (int src = 0; src < 2; src++)
      {
        auto *a = rl21(src, v, w), *b = rl21(src, 0, w);
        if (!a || !b) continue;
        auto *r = div(a, b);
        drawV(r, v, src == 1);
        if (src == 0) l->AddEntry(r, kVarS[v], "p");
        fprintf(gLog, " %.3f / %.3f / %.3f / %.3f |", Iw(a, 0.01, 0.02) / Iw(b, 0.01, 0.02), Iw(a, 0.02, 0.05) / Iw(b, 0.02, 0.05), Iw(a, 0.1, 0.2) / Iw(b, 0.1, 0.2),
                Iw(a, 0.2, 0.4) / Iw(b, 0.2, 0.4));
      }
      fprintf(gLog, "\n");
    }
    l->Draw();
    label("pairs kept (full data, open sim)", 0.15, 0.92, 0.04);

    gC->cd(4);
    frame(0.01, 0.3, 0.8, 1.3, "R_{L}", "sim reco / sim truth", true);
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.15, 0.93, 0.40);
    auto *t = rl21(1, 6, w);
    fprintf(gLog, "  sim reco / truth (absolute, per jet) at R_L 0.01-0.02 / 0.02-0.05 / 0.1-0.2:\n");
    for (int v = 0; v < 6; v++)
    {
      auto *s = rl21(1, v, w);
      if (!s || !t) continue;
      auto *r = div(s, t);
      drawV(r, v, true);
      l->AddEntry(r, kVarS[v], "p");
      fprintf(gLog, "  %-38s %.3f / %.3f / %.3f\n", kVar[v], Iw(s, 0.01, 0.02) / Iw(t, 0.01, 0.02), Iw(s, 0.02, 0.05) / Iw(t, 0.02, 0.05), Iw(s, 0.1, 0.2) / Iw(t, 0.1, 0.2));
    }
    l->Draw();
    label("sim closure: reco pairs / truth pairs per jet", 0.15, 0.92, 0.04);
    print(w ? "rlW" : "rl");
  }

  // ---- data / sim shape per jet bin
  void pRLJB(int w)
  {
    newPage(2, 2);
    fprintf(gLog, "\n== per jet bin%s: data / sim shape at R_L 0.01-0.02 / 0.02-0.05 for T0 T1 T4 T5\n", w ? " (EEC-weighted)" : "");
    for (int jb = 0; jb < 4; jb++)
    {
      gC->cd(jb + 1);
      frame(0.01, 0.5, 0.8, 8, "R_{L}", "data / sim shape", true);
      gPad->SetLogy();
      hline(0.01, 0.8, 1);
      auto *l = leg(0.50, 0.66, 0.93, 0.90);
      fprintf(gLog, "  %-16s", kJB[jb]);
      for (int v : {0, 1, 4, 5})
      {
        auto *d = rl21(0, v, w, {jb}), *s = rl21(1, v, w, {jb});
        if (!d || !s) continue;
        auto *r = div(shape(d), shape(s));
        drawV(r, v, false);
        l->AddEntry(r, kVarS[v], "p");
        fprintf(gLog, "  %s %.2f / %.2f", kVarS[v], shR(d, s, 0.01, 0.02), shR(d, s, 0.02, 0.05));
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("jet %s%s", kJB[jb], w ? ", EEC-weighted" : ""), 0.15, 0.92, 0.045);
    }
    print(w ? "rlJBW" : "rlJB");
  }

  // ---- single tracks
  void pTracks()
  {
    newPage(2, 2);
    fprintf(gLog, "\n== in-cone tracks per good jet (pT > 0.5) and fraction removed (data | sim)\n");
    for (int v = 0; v < 6; v++)
    {
      double a[2], b[2];
      for (int src = 0; src < 2; src++)
      {
        a[src] = trk21(src, "h21_trkPt", v)->Integral(0, -1);
        b[src] = trk21(src, "h21_trkPt", 0)->Integral(0, -1);
      }
      fprintf(gLog, "  %-38s %.4f (removed %.4f) | %.4f (removed %.4f)\n", kVar[v], a[0], 1 - a[0] / b[0], a[1], 1 - a[1] / b[1]);
    }
    const char *hn[2] = {"h21_trkPt", "h21_trkR"};
    const char *tx[2] = {"track p_{T} [GeV]", "distance to the jet axis"};
    for (int x = 0; x < 2; x++)
    {
      gC->cd(x + 1);
      if (x == 0) gPad->SetLogx();
      frame(x == 0 ? 0.5 : 0, 0.85, x == 0 ? 30 : 0.4, 1.01, tx[x], "tracks kept / T0", false);
      hline(x == 0 ? 0.5 : 0, x == 0 ? 30 : 0.4, 1);
      auto *l = leg(0.45, 0.15, 0.93, 0.40);
      for (int v = 1; v < 6; v++)
        for (int src = 0; src < 2; src++)
        {
          auto *r = div(trk21(src, hn[x], v), trk21(src, hn[x], 0), true);
          drawV(r, v, src == 1);
          if (src == 0) l->AddEntry(r, kVarS[v], "p");
        }
      l->Draw();
      label("tracks kept per variant (full data, open sim)", 0.15, 0.92, 0.04);
    }
    // fraction in a Si-sharing group vs pT and vs tracks in the cone
    gC->cd(3);
    frame(0.5, 0, 12.5, 0.3, "track p_{T} [GeV]", "fraction of in-cone C0 tracks", false);
    auto *l = leg(0.40, 0.70, 0.93, 0.90);
    fprintf(gLog, "  in-cone C0 tracks sharing Si: max 1 cluster / in a >= 2 group (data | sim):");
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h21_grp");
      TH1D *all = nullptr, *g[3] = {};
      for (int s = 0; s < 3; s++)
      {
        g[s] = K(PX(h, kAllJB, s + 1, s + 1));
        if (!all)
          all = (TH1D *) K(g[s]->Clone(Form("a%d", uid++)));
        else
          all->Add(g[s]);
      }
      for (int s = 1; s < 3; s++)
      {
        auto *r = div(g[s], all, true);
        r->SetLineColor(kCol[src]);
        r->SetMarkerColor(kCol[src]);
        r->SetMarkerStyle(s == 2 ? (src ? 24 : 20) : (src ? 25 : 21));
        r->SetLineStyle(s == 2 ? 1 : 2);
        r->Draw("same e");
        l->AddEntry(r, Form("%s, %s", kSrc[src], s == 2 ? "in a #geq2-cluster group" : "shares exactly 1 cluster"), "p");
      }
      fprintf(gLog, "  %.4f / %.4f |", g[1]->Integral() / all->Integral(), g[2]->Integral() / all->Integral());
    }
    fprintf(gLog, "\n");
    l->Draw();
    label("Si sharing vs p_{T}", 0.15, 0.92, 0.04);
    gC->cd(4);
    frame(0, 0, 25, 0.4, "C0 tracks in the cone", "fraction in a #geq2-cluster group", false);
    l = leg(0.20, 0.75, 0.6, 0.88);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH2 *) get(src, "h21_grpN");
      auto *a = K(h->ProjectionX(Form("ga%d", uid++), 1, 3, "e"));
      auto *g = K(h->ProjectionX(Form("gg%d", uid++), 3, 3, "e"));
      auto *r = div(g, a, true);
      style(r, src);
      r->Draw("same e");
      l->AddEntry(r, kSrc[src], "p");
    }
    l->Draw();
    label("Si sharing vs cone multiplicity", 0.15, 0.92, 0.04);
    print("tracks");
  }

  // ---- sim truth: what is removed, efficiency, response
  void pSimCost()
  {
    newPage(2, 2);
    gC->cd(1);
    auto *rc = (TH3 *) get(1, "h21_rmClass");
    const char *kCls[3] = {"duplicate of a kept track", "other primary particle", "no primary match"};
    const int kClC[3] = {kGreen + 2, kRed + 1, kGray + 2};
    const int kClM[3] = {20, 21, 22};
    frame(0.5, 0, 5.5, 1.0, "variant", "fraction of removed in-cone tracks", false);
    auto *l = leg(0.20, 0.72, 0.7, 0.90);
    fprintf(gLog, "\n== sim: removed in-cone C0 tracks by truth class (fractions dup / other primary / no primary; pT 0.5-1, 1-2, 2-4, >4 summed)\n");
    for (int c = 0; c < 3; c++)
    {
      auto *p = K(new TH1D(Form("cl%d", uid++), "", 5, 0.5, 5.5));
      for (int v = 1; v <= 5; v++)
      {
        const double tot = rc->Integral(v, v, 1, 3, 1, 4);
        p->SetBinContent(v, tot > 0 ? rc->Integral(v, v, c + 1, c + 1, 1, 4) / tot : 0);
      }
      p->SetMarkerColor(kClC[c]);
      p->SetLineColor(kClC[c]);
      p->SetMarkerStyle(kClM[c]);
      p->SetMarkerSize(1.4);
      p->Draw("same p");
      l->AddEntry(p, kCls[c], "p");
    }
    for (int v = 1; v <= 5; v++)
    {
      const double tot = rc->Integral(v, v, 1, 3, 1, 4);
      fprintf(gLog, "  %-38s %.3f / %.3f / %.3f   per pT bin dup frac:", kVar[v], rc->Integral(v, v, 1, 1, 1, 4) / tot, rc->Integral(v, v, 2, 2, 1, 4) / tot,
              rc->Integral(v, v, 3, 3, 1, 4) / tot);
      for (int b = 1; b <= 4; b++)
      {
        const double t = rc->Integral(v, v, 1, 3, b, b);
        fprintf(gLog, " %.2f", t > 0 ? rc->Integral(v, v, 1, 1, b, b) / t : 0);
      }
      fprintf(gLog, "\n");
    }
    l->Draw();
    label("sim: what the removed tracks are (bins T1-T5)", 0.15, 0.92, 0.04);

    // efficiency vs nearest-neighbour distance and vs pT, relative to T0
    auto *ef = (TH3 *) get(1, "h21_eff");
    auto proj = [&](int axis, int z)
    {
      TH1D *p = axis == 0 ? ef->ProjectionX(Form("ex%d", uid++), 0, -1, z + 1, z + 1, "e") : ef->ProjectionY(Form("ey%d", uid++), 0, -1, z + 1, z + 1, "e");
      p->SetDirectory(nullptr);
      return K(p);
    };
    fprintf(gLog, "  sim truth track efficiency (one-to-one matched and kept), all / nearest neighbour < 0.02 / 0.02-0.05 / > 0.1:\n");
    for (int v = 0; v < 6; v++)
    {
      auto *a = proj(1, 0), *k = proj(1, v + 1);
      fprintf(gLog, "  %-38s %.4f / %.4f / %.4f / %.4f\n", kVar[v], k->Integral(0, -1) / a->Integral(0, -1), I(k, 0.002, 0.02) / I(a, 0.002, 0.02), I(k, 0.02, 0.05) / I(a, 0.02, 0.05),
              I(k, 0.1, 0.5) / I(a, 0.1, 0.5));
    }
    for (int axis = 1; axis >= 0; axis--)
    {
      gC->cd(axis == 1 ? 2 : 3);
      gPad->SetLogx();
      frame(axis ? 0.002 : 0.5, 0.85, axis ? 0.5 : 30, 1.01, axis ? "distance to the nearest truth charged particle" : "truth p_{T} [GeV]", "efficiency(Tv) / efficiency(T0)", false);
      hline(axis ? 0.002 : 0.5, axis ? 0.5 : 30, 1);
      l = leg(0.45, 0.15, 0.93, 0.40);
      for (int v = 1; v < 6; v++)
      {
        auto *r = div(proj(axis, v + 1), proj(axis, 1), true);
        drawV(r, v, true);
        l->AddEntry(r, kVarS[v], "p");
      }
      // absolute T0 efficiency for reference
      auto *e0 = div(proj(axis, 1), proj(axis, 0), true);
      e0->SetLineColor(kGray + 1);
      e0->SetLineStyle(2);
      e0->Draw("same hist");
      l->AddEntry(e0, "T0 efficiency (absolute)", "l");
      l->Draw();
      label(axis ? "sim: track efficiency vs neighbour distance" : "sim: track efficiency vs p_{T}", 0.15, 0.92, 0.04);
    }
    // truth pair efficiency vs R_L
    gC->cd(4);
    gPad->SetLogx();
    frame(0.01, 0.6, 0.8, 1.02, "truth R_{L}", "pair efficiency(Tv) / pair efficiency(T0)", false);
    hline(0.01, 0.8, 1);
    l = leg(0.45, 0.15, 0.93, 0.40);
    auto *tr = (TH3 *) get(1, "h21_truthRL");
    auto pr = [&](int z, int w)
    {
      auto *p = tr->ProjectionX(Form("tp%d", uid++), z + 1, z + 1, w + 1, w + 1, "e");
      p->SetDirectory(nullptr);
      return K(p);
    };
    fprintf(gLog, "  sim truth-pair efficiency relative to T0 at R_L 0.01-0.02 / 0.02-0.05 / 0.1-0.2 (unweighted | EEC-weighted); T0 absolute first:\n");
    for (int v = 0; v < 6; v++)
    {
      fprintf(gLog, "  %-38s", kVar[v]);
      for (int w = 0; w < 2; w++)
      {
        auto *a = pr(v + 1, w), *b = pr(v == 0 ? 0 : 1, w);
        fprintf(gLog, " %.3f / %.3f / %.3f |", I(a, 0.01, 0.02) / I(b, 0.01, 0.02), I(a, 0.02, 0.05) / I(b, 0.02, 0.05), I(a, 0.1, 0.2) / I(b, 0.1, 0.2));
        if (v > 0 && w == 0)
        {
          auto *r = div(a, b, true);
          drawV(r, v, true);
          l->AddEntry(r, kVarS[v], "p");
        }
      }
      fprintf(gLog, "\n");
    }
    l->Draw();
    label("sim: truth pairs with both tracks kept", 0.15, 0.92, 0.04);
    print("simCost");

    // response of kept tracks
    newPage(2, 1);
    auto *rs = (TH3 *) get(1, "h21_resp");
    fprintf(gLog, "  sim pT response of kept in-cone tracks (reco/truth): mean, RMS, fraction |r-1| > 0.1; groups (sharing 2) | no sharing (0)\n");
    for (int g : {2, 0})
    {
      gC->cd(g == 2 ? 1 : 2);
      gPad->SetLogy();
      frame(0, 1e-4, 2, 1, "reco p_{T} / truth p_{T}", "normalised", false);
      l = leg(0.60, 0.65, 0.93, 0.90);
      for (int v = 0; v < 6; v++)
      {
        auto *p = rs->ProjectionX(Form("rp%d", uid++), v + 1, v + 1, g + 1, g + 1, "e");
        p->SetDirectory(nullptr);
        K(p);
        if (p->Integral() <= 0) continue;
        const double tot = p->Integral(0, -1);
        if (g == 2 || v == 0)
          fprintf(gLog, "  sharing %d %-38s mean %.3f RMS %.3f tail %.3f (sum w %.4g)\n", g, kVar[v], p->GetMean(), p->GetStdDev(), 1 - I(p, 0.9, 1.1) / tot, tot);
        p->Scale(1 / tot);
        drawV(p, v, true, "same hist p");
        l->AddEntry(p, kVarS[v], "p");
      }
      l->Draw();
      label(g == 2 ? "sim: kept tracks that were in a #geq2-cluster group" : "sim: tracks with no shared Si cluster", 0.15, 0.92, 0.04);
    }
    print("resp");
  }

  // ---- TPC - Si seed residuals: mean and RMS vs a variable
  void resProf(TH3 *h, int q, int cone, TH1D *&m, TH1D *&r)
  {
    const int ny = h->GetNbinsY();
    m = K(new TH1D(Form("m%d", uid++), "", ny, h->GetYaxis()->GetXmin(), h->GetYaxis()->GetXmax()));
    r = (TH1D *) K(m->Clone(Form("r%d", uid++)));
    for (int y = 1; y <= ny; y++)
    {
      TH1D *p = nullptr;
      for (int c : (cone < 0 ? std::vector<int>{0, 1} : std::vector<int>{cone}))
      {
        auto *pp = h->ProjectionX(Form("rq%d", uid++), y, y, q * 2 + c + 1, q * 2 + c + 1, "e");
        pp->SetDirectory(nullptr);
        if (!p)
          p = pp;
        else
        {
          p->Add(pp);
          delete pp;
        }
      }
      if (p->GetEffectiveEntries() > 20)
      {
        m->SetBinContent(y, p->GetMean());
        m->SetBinError(y, p->GetMeanError());
        r->SetBinContent(y, p->GetStdDev());
        r->SetBinError(y, p->GetStdDevError());
      }
      delete p;
    }
  }
  void pRes(const char *hn, const char *tx, const char *tag)
  {
    newPage(2, 2);
    const char *kQ[2] = {"q#Delta#phi", "#Delta#eta"};
    fprintf(gLog, "\n== TPC-Si seed residual vs %s (all-cut crossing-0 tracks pT > 0.5): RMS data | sim per bin, q dphi then deta\n", tag);
    for (int q = 0; q < 2; q++)
      for (int k = 0; k < 2; k++)
      {
        gC->cd(q * 2 + k + 1);
        auto *h0 = (TH3 *) get(0, hn);
        const double x1 = h0->GetYaxis()->GetXmin(), x2 = h0->GetYaxis()->GetXmax();
        frame(x1, k ? 0 : -0.012, x2, k ? 0.04 : 0.012, tx, Form("%s %s (TPC seed - Si seed)", k ? "RMS of" : "mean", kQ[q]), false);
        if (!k) hline(x1, x2, 0);
        auto *l = leg(0.55, 0.72, 0.93, 0.90);
        TH1D *keepH[2][2] = {};
        for (int src = 0; src < 2; src++)
          for (int cone : {-1, 1})
          {
            TH1D *m, *r;
            resProf((TH3 *) get(src, hn), q, cone, m, r);
            auto *h = k ? r : m;
            style(h, src);
            if (cone == 1)
            {
              h->SetMarkerStyle(src ? 25 : 21);
              h->SetLineStyle(2);
            }
            h->Draw("same e");
            l->AddEntry(h, Form("%s, %s", kSrc[src], cone == 1 ? "in jet cones" : "all"), "p");
            keepH[src][cone == 1] = r;
          }
        l->Draw();
        if (k)
        {
          fprintf(gLog, "  %s:", kQ[q]);
          for (int b = 1; b <= keepH[0][0]->GetNbinsX(); b++) fprintf(gLog, " %.4f|%.4f", keepH[0][0]->GetBinContent(b), keepH[1][0]->GetBinContent(b));
          fprintf(gLog, "\n");
        }
      }
    print(Form("res_%s", tag));
  }

  void pRun()
  {
    auto *h = (TH2 *) get(0, "h21_run");
    std::vector<double> x, mp, rp, me, re, tp, te, ll;
    int idx = 0;
    fprintf(gLog, "\n== per run (data): run n mean/RMS q dphi, mean/RMS deta, tail frac |q dphi| > 0.02, layLo >= 20 frac\n");
    for (int b = 1; b <= h->GetNbinsX(); b++)
    {
      const double n = h->GetBinContent(b, 1);
      if (n < 50) continue;
      const double m1 = h->GetBinContent(b, 2) / n, m2 = h->GetBinContent(b, 4) / n;
      x.push_back(idx++);
      mp.push_back(m1);
      rp.push_back(std::sqrt(std::max(0., h->GetBinContent(b, 3) / n - m1 * m1)));
      me.push_back(m2);
      re.push_back(std::sqrt(std::max(0., h->GetBinContent(b, 5) / n - m2 * m2)));
      tp.push_back(h->GetBinContent(b, 6) / n);
      te.push_back(h->GetBinContent(b, 7) / n);
      ll.push_back(h->GetBinContent(b, 8) > 0 ? h->GetBinContent(b, 9) / h->GetBinContent(b, 8) : 0);
      fprintf(gLog, "  %.0f %6.0f  %+.4f %.4f  %+.4f %.4f  %.3f  %.3f\n", h->GetXaxis()->GetBinCenter(b), n, m1, rp.back(), m2, re.back(), tp.back(), ll.back());
    }
    newPage(2, 2);
    const char *yt[4] = {"mean (TPC - Si seed)", "RMS (TPC - Si seed)", "fraction |residual| > 0.02", "fraction of TPC seeds starting at layer #geq 20"};
    const double y1[4] = {-0.01, 0, 0, 0}, y2[4] = {0.01, 0.04, 0.6, 0.4};
    std::vector<double> *ys[4][2] = {{&mp, &me}, {&rp, &re}, {&tp, &te}, {&ll, nullptr}};
    for (int p = 0; p < 4; p++)
    {
      gC->cd(p + 1);
      frame(-1, y1[p], idx, y2[p], "run index (ordered by run number)", yt[p], false);
      auto *l = leg(0.55, 0.78, 0.93, 0.90);
      for (int q = 0; q < 2; q++)
      {
        if (!ys[p][q]) continue;
        auto *g = K(new TGraph(idx, x.data(), ys[p][q]->data()));
        g->SetMarkerStyle(q ? 24 : 20);
        g->SetMarkerSize(0.6);
        g->SetMarkerColor(q ? kRed + 1 : kBlack);
        g->Draw("p same");
        l->AddEntry(g, p == 3 ? "all-cut tracks with a TPC seed" : (q ? "#Delta#eta" : "q#Delta#phi"), "p");
      }
      l->Draw();
    }
    print("run");
  }

  void pLayer()
  {
    newPage(2, 2);
    fprintf(gLog, "\n== first TPC layer of all-cut tracks pT > 0.5 with a TPC seed\n");
    gC->cd(1);
    gPad->SetLogy();
    frame(-0.5, 1e-4, 55.5, 1, "first TPC layer", "normalised", false);
    auto *l = leg(0.55, 0.75, 0.93, 0.90);
    for (int src = 0; src < 2; src++)
      for (int cone = 0; cone < 2; cone++)
      {
        auto *h = (TH3 *) get(src, "h21_layLo");
        auto *p = K(h->ProjectionX(Form("ll%d", uid++), 0, -1, cone + 1, cone + 1, "e"));
        p->SetDirectory(nullptr);
        const double t = p->Integral();
        fprintf(gLog, "  %s %s: fraction layLo >= 20 %.4f, layLo 21-25 %.4f\n", kSrc[src], cone ? "in cones" : "outside cones", I(p, 19.5, 55.5) / t, I(p, 20.5, 25.5) / t);
        p->Scale(1 / t);
        style(p, src);
        if (cone) p->SetMarkerStyle(src ? 25 : 21);
        p->Draw("same e");
        l->AddEntry(p, Form("%s, %s", kSrc[src], cone ? "in jet cones" : "outside"), "p");
      }
    l->Draw();
    label("where TPC seeds of all-cut tracks start", 0.15, 0.92, 0.04);
    gC->cd(2);
    frame(-0.5, 0, 23.5, 0.4, "TPC side #times 12 + sector", "fraction starting at layer #geq 20", false);
    l = leg(0.55, 0.80, 0.93, 0.90);
    fprintf(gLog, "  layLo >= 20 fraction per side*12+sector (data | sim):");
    TH1D *fr[2];
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h21_layLo");
      auto *a = K(h->ProjectionY(Form("la%d", uid++), 1, 56, 1, 2, "e"));
      auto *g = K(h->ProjectionY(Form("lg%d", uid++), h->GetXaxis()->FindBin(20), 56, 1, 2, "e"));
      fr[src] = div(g, a, true);
      style(fr[src], src);
      fr[src]->Draw("same e");
      l->AddEntry(fr[src], kSrc[src], "p");
    }
    for (int b = 1; b <= 24; b++) fprintf(gLog, " %.3f|%.3f", fr[0]->GetBinContent(b), fr[1]->GetBinContent(b));
    fprintf(gLog, "\n");
    l->Draw();
    gC->cd(3);
    frame(-30, 0, 30, 0.4, "track z_{0} [cm]", "fraction starting at layer #geq 20", false);
    l = leg(0.55, 0.80, 0.93, 0.90);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH2 *) get(src, "h21_layZ");
      auto *a = K(h->ProjectionX(Form("za%d", uid++), 1, 56, "e"));
      auto *g = K(h->ProjectionX(Form("zg%d", uid++), h->GetYaxis()->FindBin(20), 56, "e"));
      auto *r = div(g, a, true);
      style(r, src);
      r->Draw("same e");
      l->AddEntry(r, kSrc[src], "p");
    }
    l->Draw();
    gC->cd(4);
    frame(0, 0, 3, 0.05, "Si sharing (0 none, 1 one cluster, 2 #geq2 group)", "RMS of q#Delta#phi (TPC - Si seed)", false);
    l = leg(0.20, 0.70, 0.7, 0.90);
    fprintf(gLog, "  residual RMS q dphi | deta by layLo < 20 / >= 20 and Si sharing 0, 1, 2 (data, sim):\n");
    for (int src = 0; src < 2; src++)
      for (int lay = 0; lay < 2; lay++)
      {
        auto *h = (TH3 *) get(src, "h21_layRes");
        auto *g = K(new TH1D(Form("lr%d", uid++), "", 3, 0, 3));
        fprintf(gLog, "  %s layLo %s:", kSrc[src], lay ? ">= 20" : "< 20");
        for (int s = 0; s < 3; s++)
        {
          double rq[2];
          for (int q = 0; q < 2; q++)
          {
            auto *p = h->ProjectionX(Form("lp%d", uid++), lay + 1, lay + 1, q * 3 + s + 1, q * 3 + s + 1, "e");
            rq[q] = p->GetStdDev();
            if (q == 0 && p->GetEffectiveEntries() > 20)
            {
              g->SetBinContent(s + 1, rq[0]);
              g->SetBinError(s + 1, p->GetStdDevError());
            }
            if (q == 0) fprintf(gLog, "  [%d] n %.4g", s, p->Integral());
            delete p;
          }
          fprintf(gLog, " %.4f|%.4f", rq[0], rq[1]);
        }
        fprintf(gLog, "\n");
        style(g, src);
        if (lay) g->SetMarkerStyle(src ? 25 : 21);
        g->Draw("same e");
        l->AddEntry(g, Form("%s, first layer %s", kSrc[src], lay ? "#geq 20" : "< 20"), "p");
      }
    l->Draw();
    print("layer");
  }
}  // namespace

void plotV21(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v21/merged", const char *pdf = "v21_plots.pdf",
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
  {
    auto *h = get(0, "h20_nJet");
    double t = 0;
    for (int b = 0; b < 4; b++) t += h->GetBinContent(b + 1);
    for (int b = 0; b < 4; b++) gJW[b] = h->GetBinContent(b + 1) / t;
  }
  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 900);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v21: track-level cleanup of tracks sharing silicon, and its cost (docs/v21_plan.md)",
            "Data: Jet10 + MBD, ana581. Sim: PYTHIA jet10-50, no pile-up, reweighted to the data good-jet raw-p_{T} spectrum.",
            "Tracks: all cuts, p_{T} > 0.5 (C0), within R < 0.4 of a good jet. Links: same Si seed, or Si seeds sharing #geq N clusters; groups = connected sets.",
            "T0 all; T1 N=2, keep lowest #chi^{2}/ndf; T2 N=2, keep smallest TPC-Si seed mismatch; T3 N=2, keep most TPC clusters;",
            "T4 N=1, keep lowest #chi^{2}/ndf; T5 N=2, remove every group member.",
            "Sim truth: charged primaries p_{T} > 0.5 within R < 0.4 of the matched truth jet; efficiency = one-to-one matched C0 track kept.",
            "Residuals: TPC seed minus Si seed (q#Delta#phi, #Delta#eta) for crossing-0 all-cut tracks p_{T} > 0.5 with both seeds.",
            "Full markers = data, open = sim. The first R_{L} bin also holds pairs with R_{L} < 0.01."});
  for (int s = 0; s < 2; s++)
  {
    auto *h = get(s, "h20_nJet");
    fprintf(gLog, "%-5s good jets per bin:", kSrc[s]);
    for (int b = 0; b < 4; b++) fprintf(gLog, " %.4g", h->GetBinContent(b + 1));
    fprintf(gLog, "  (entries %.0f)\n", h->GetEntries());
  }
  pRL(0);
  pRL(1);
  pRLJB(0);
  pRLJB(1);
  pTracks();
  pSimCost();
  pRes("h21_resSec", "TPC side #times 12 + sector", "sector");
  pRes("h21_resZ", "track z_{0} [cm]", "z0");
  pRes("h21_resPt", "p_{T} bin (0.5-1, 1-2, 2-4, > 4 GeV)", "pt");
  pRes("h21_resEta", "track #eta", "eta");
  pRun();
  pLayer();
  gC->Print(Form("%s]", pdf));
  if (gLog != stdout) fclose(gLog);
}
