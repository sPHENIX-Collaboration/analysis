// plotV19.C: pages for the trackCaloQA v19 histograms (h19_*; docs/v19_plan.md): close-pair losses in jet cores.
// Probe seeds = TPC seeds pT > 0.5, |eta| < 1.1, >= 20 TPC clusters, |z0 - z_lead| < 2 cm, DCA_xy < 1 cm.
// Stages (cumulative): 0 probe, 1 >= 1 Si candidate, 2 fitted track, 3 + crossing 0, lead vertex, DCA, 4 + n_INTT,
// n_MVTX, n_TPC, 5 + chi2/ndf < 10 (all analysis cuts). Jet bins = raw pT 10-15, 15-20, 20-30, >= 30 (good jets).
// A: pair survival S_s(|dphi|) = pairs at stage s / pairs at stage 0 in jet strips, normalised at |dphi| 0.6-2.
// B: shared Si candidates, Si-seed reuse, lost seeds next to a kept neighbour; Si seeds per event and candidates.
// C: single-seed efficiency vs the nearest other probe seed. D: EEC-weighted pair survival vs R_L.
// E: sim truth pair efficiency vs truth R_L (one-to-one and many-to-one matching), compared with D.
// Sim = PYTHIA jet10-50 (no pile-up, 1/N per sample) unless noted; "pile-up" = Detroit MB 200 kHz (mb200: all events,
// segments 0-999; mb200f: raw-jet pre-filter 9.5 GeV, all 10000 segments).
// root -l -b -q 'plotV19.C+("<merged dir>", "v19_plots.pdf", "<png dir>")'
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
    if (!gPng.empty()) gC->Print(Form("%s/v19_%02d_%s.png", gPng.c_str(), gPage, tag));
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

  // ---------------------------------------------------------------- counts, candidates, Si occupancy
  void pCounts()
  {
    fprintf(gLog, "\n== jets (h19_nJet; sim weighted)\n");
    for (int src = 0; src < 4; src++)
    {
      auto *h = get(src, "h19_nJet");
      if (!h) continue;
      fprintf(gLog, "  %-24s good jets:", kSrc[src]);
      for (int b = 0; b < 4; b++) fprintf(gLog, " %10.4g", h->GetBinContent(b + 1));
      fprintf(gLog, "   truth jets:");
      for (int b = 4; b < 9; b++) fprintf(gLog, " %10.4g", h->GetBinContent(b + 1));
      fprintf(gLog, "   entries %.0f\n", h->GetEntries());
    }
    // h19_pair entries (unweighted counts) of stage-0 pairs per jet bin
    fprintf(gLog, "  stage-0 strip pairs (unweighted entries are not stored per bin; weighted sums):\n");
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h19_pair");
      fprintf(gLog, "  %-6s", kSrc[src]);
      for (int jb = 0; jb < 4; jb++) fprintf(gLog, " %10.4g", PX(h, zPair(0, kAllPC, {jb}))->Integral(0, -1));
      fprintf(gLog, "   (entries %.0f)\n", h->GetEntries());
    }

    newPage(3, 1);
    // candidates per probe (distinct Si seeds)
    const char *rowN[4] = {"crossing-0 candidate pairs", "non-zero crossing pairs", "unset crossing pairs", "distinct Si candidates"};
    fprintf(gLog, "\n== Si candidates per probe seed (mean): rows = %s / %s / %s / %s\n", rowN[0], rowN[1], rowN[2], rowN[3]);
    for (int pad = 0; pad < 2; pad++)
    {
      gC->cd(pad + 1);
      gPad->SetLogy();
      frame(-0.5, 1e-5, 20.5, 1, pad ? "crossing-0 candidate pairs per probe" : "distinct Si candidates per probe seed", "fraction of probes");
      auto *l = leg(0.5, 0.65, 0.88, 0.88);
      for (int src = 0; src < 4; src++)
      {
        auto *h = (TH2 *) get(src, "h19_candX");
        if (!h) continue;
        auto *p = K(h->ProjectionX(Form("cx%d", uid++), pad ? 1 : 4, pad ? 1 : 4));
        p->SetDirectory(nullptr);
        if (p->Integral() <= 0) continue;
        p->Scale(1 / p->Integral());
        style(p, src);
        p->Draw("same hist e");
        l->AddEntry(p, Form("%s, mean %.2f", kSrc[src], p->GetMean()), "lp");
      }
      l->Draw();
    }
    for (int src = 0; src < 4; src++)
    {
      auto *h = (TH2 *) get(src, "h19_candX");
      if (!h) continue;
      fprintf(gLog, "  %-24s", kSrc[src]);
      for (int r = 1; r <= 4; r++) fprintf(gLog, " %6.2f", h->ProjectionX(Form("q%d", uid++), r, r)->GetMean());
      fprintf(gLog, "\n");
    }
    // Si seeds per event
    gC->cd(3);
    gPad->SetLogy();
    gPad->SetLogx();
    frame(1, 1e-5, 1000, 1, "Si seeds per event, own crossing 0 (solid) / non-zero (dashed)", "fraction of events", true);
    auto *l = leg(0.15, 0.15, 0.6, 0.35);
    fprintf(gLog, "\n== Si seeds per event (mean): crossing 0 / non-zero / unset\n");
    for (int src = 0; src < 4; src++)
    {
      auto *h = (TH2 *) get(src, "h19_siOcc");
      if (!h) continue;
      fprintf(gLog, "  %-24s", kSrc[src]);
      for (int c = 0; c < 3; c++)
      {
        auto *p = K(h->ProjectionX(Form("so%d", uid++), c + 1, c + 1));
        p->SetDirectory(nullptr);
        fprintf(gLog, " %7.1f", p->GetMean());
        if (c == 2 || p->Integral() <= 0) continue;
        p->Scale(1 / p->Integral());
        style(p, src);
        p->SetLineStyle(c ? 2 : 1);
        p->Draw("same hist");
        if (!c) l->AddEntry(p, kSrc[src], "l");
      }
      fprintf(gLog, "\n");
    }
    l->Draw();
    print("candidates");
  }

  // ---------------------------------------------------------------- A: pair survival
  void pSurvStages(const char *hn, const char *tag, const char *what)
  {
    newPage(3, 2);
    fprintf(gLog, "\n== A %s: pair survival, all jet bins and pT classes. plateau (|dphi| 0.6-2) and core (|dphi| < 0.3, / plateau)\n", what);
    for (int s = 1; s <= 5; s++)
    {
      gC->cd(s);
      frame(0, 0.5, 2, 1.25, "|#Delta#phi| of the seed pair", Form("S_{%d} / plateau", s));
      hline(0, 2, 1);
      auto *l = leg();
      fprintf(gLog, "  stage %d %-22s", s, kSt[s]);
      for (int src = 0; src < 2; src++)
      {
        double p, c;
        auto *r = surv(src, hn, s, kAllPC, kAllJB, 0, -1, 1, true, &p, &c);
        if (!r) continue;
        K(r)->Draw("same e");
        l->AddEntry(r, Form("%s (plateau %.3f)", kSrc[src], p), "lp");
        fprintf(gLog, "   %s plateau %.3f core %.3f", kSrc[src], p, c);
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("%s: %s", what, kSt[s]), 0.15, 0.92, 0.045);
    }
    gC->cd(6);
    label("pairs of probe seeds both reaching stage s", 0.05, 0.8, 0.05);
    label("/ pairs of probe seeds (stage 0),", 0.05, 0.72, 0.05);
    label("normalised to its mean at |#Delta#phi| 0.6-2", 0.05, 0.64, 0.05);
    label("|#Delta#eta| < 0.8, all jet bins, all pair p_{T}", 0.05, 0.52, 0.05);
    label("Si matching window: |#Delta#phi| < 0.15", 0.05, 0.40, 0.05);
    print(tag);
  }

  // per jet bin (data: >= 30 merged into 20-30 as an extra curve) at stages 2 and 5
  void pSurvJet()
  {
    for (int s : {2, 3, 5})
    {
      newPage(2, 2);
      fprintf(gLog, "\n== A by jet bin, stage %d (%s): plateau / core\n", s, kSt[s]);
      for (int jb = 0; jb < 4; jb++)
      {
        gC->cd(jb + 1);
        frame(0, 0.4, 2, 1.3, "|#Delta#phi| of the seed pair", Form("S_{%d} / plateau", s));
        hline(0, 2, 1);
        auto *l = leg();
        fprintf(gLog, "  %-16s", kJB[jb]);
        for (int src = 0; src < 2; src++)
        {
          double p, c;
          auto *r = surv(src, "h19_pair", s, kAllPC, {jb}, 0, -1, 2, true, &p, &c);
          if (!r) continue;
          K(r)->Draw("same e");
          l->AddEntry(r, Form("%s (plateau %.3f)", kSrc[src], p), "lp");
          fprintf(gLog, "   %s %.3f / %.3f", kSrc[src], p, c);
        }
        fprintf(gLog, "\n");
        l->Draw();
        label(Form("%s, stage %d: %s", kJB[jb], s, kSt[s]));
      }
      print(Form("survJet_s%d", s));
    }
  }

  // per pT class and per |deta| slice, stage 5
  void pSurvPt()
  {
    newPage(3, 2);
    fprintf(gLog, "\n== A by pair pT class (top) and |deta| slice (bottom), stage 5: plateau / core\n");
    for (int pc = 0; pc < 3; pc++)
    {
      gC->cd(pc + 1);
      frame(0, 0.4, 2, 1.3, "|#Delta#phi| of the seed pair", "S_{5} / plateau");
      hline(0, 2, 1);
      auto *l = leg();
      fprintf(gLog, "  %-16s", kPC[pc]);
      for (int src = 0; src < 2; src++)
      {
        double p, c;
        auto *r = surv(src, "h19_pair", 5, {pc}, kAllJB, 0, -1, 2, true, &p, &c);
        if (!r) continue;
        K(r)->Draw("same e");
        l->AddEntry(r, Form("%s (plateau %.3f)", kSrc[src], p), "lp");
        fprintf(gLog, "   %s %.3f / %.3f", kSrc[src], p, c);
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("%s, all cuts", kPC[pc]));
    }
    // |deta| bins of 0.1: [1,1] < 0.1, [2,3] 0.1-0.3, [4,8] 0.3-0.8
    const int ylo[3] = {1, 2, 4}, yhi[3] = {1, 3, 8};
    const char *dn[3] = {"|#Delta#eta| < 0.1", "|#Delta#eta| 0.1-0.3", "|#Delta#eta| 0.3-0.8"};
    for (int d = 0; d < 3; d++)
    {
      gC->cd(4 + d);
      frame(0, 0.4, 2, 1.3, "|#Delta#phi| of the seed pair", "S_{5} / plateau");
      hline(0, 2, 1);
      auto *l = leg();
      fprintf(gLog, "  %-22s", dn[d]);
      for (int src = 0; src < 2; src++)
      {
        double p, c;
        auto *r = surv(src, "h19_pair", 5, kAllPC, kAllJB, ylo[d], yhi[d], 2, true, &p, &c);
        if (!r) continue;
        K(r)->Draw("same e");
        l->AddEntry(r, Form("%s (plateau %.3f)", kSrc[src], p), "lp");
        fprintf(gLog, "   %s %.3f / %.3f", kSrc[src], p, c);
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("%s, all cuts", dn[d]));
    }
    print("survPt");
  }

  // like / unlike sign, stage 5 vs stage 0 (h19_pairQ: (like * 2 + at stage 5) * 4 + jb)
  void pSurvQ()
  {
    newPage(2, 1);
    fprintf(gLog, "\n== A by charge combination, stage 5: plateau / core\n");
    for (int like = 0; like < 2; like++)
    {
      gC->cd(like + 1);
      frame(0, 0.4, 2, 1.3, "|#Delta#phi| of the seed pair", "S_{5} / plateau");
      hline(0, 2, 1);
      auto *l = leg();
      fprintf(gLog, "  %-12s", like ? "like-sign" : "unlike-sign");
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, "h19_pairQ");
        std::vector<int> z0, z5;
        for (int jb = 0; jb < 4; jb++)
        {
          z0.push_back((like * 2 + 0) * 4 + jb);
          z5.push_back((like * 2 + 1) * 4 + jb);
        }
        auto *num = PX(h, z5), *den = PX(h, z0);
        const double p = I(num, 0.6, 2) / I(den, 0.6, 2), c = I(num, 0, 0.3) / I(den, 0, 0.3) / p;
        num->Rebin(2);
        den->Rebin(2);
        auto *r = K(ratio(num, den));
        r->Scale(1 / p);
        style(r, src);
        r->Draw("same e");
        l->AddEntry(r, Form("%s (plateau %.3f)", kSrc[src], p), "lp");
        fprintf(gLog, "   %s %.3f / %.3f", kSrc[src], p, c);
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(like ? "like-sign pairs, all cuts" : "unlike-sign pairs, all cuts");
    }
    print("survQ");
  }

  // ---------------------------------------------------------------- B: sharing
  // h19_pairShare z = ((sh * 3 + out) * 3 + pc) * 4 + jb
  std::vector<int> zShare(std::vector<int> shs, std::vector<int> outs)
  {
    std::vector<int> o;
    for (int sh : shs)
      for (int out : outs)
        for (int pc = 0; pc < 3; pc++)
          for (int jb = 0; jb < 4; jb++) o.push_back(((sh * 3 + out) * 3 + pc) * 4 + jb);
    return o;
  }
  void pShare()
  {
    newPage(3, 1);
    fprintf(gLog, "\n== B pair sharing: fraction of stage-0 pairs sharing a Si candidate (|dphi| < 0.15 / 0.15-0.3 / > 0.6);"
                  " P(both kept | shared / not shared) at |dphi| < 0.3\n");
    gC->cd(1);
    frame(0, 0, 2, 1, "|#Delta#phi| of the seed pair", "fraction of pairs sharing a Si candidate");
    auto *l = leg(0.55, 0.7, 0.88, 0.88);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h19_pairShare");
      auto *num = PX(h, zShare({1}, {0, 1, 2})), *den = PX(h, zShare({0, 1}, {0, 1, 2}));
      fprintf(gLog, "  %-6s shared fraction %.3f / %.3f / %.3f", kSrc[src], I(num, 0, 0.15) / I(den, 0, 0.15), I(num, 0.15, 0.3) / I(den, 0.15, 0.3),
              I(num, 0.6, 2) / I(den, 0.6, 2));
      for (const char *hn : {"h19_pairShare", "h19_pairShareFit"})
      {
        auto *hh = (TH3 *) get(src, hn);
        for (int sh = 0; sh < 2; sh++)
        {
          auto *k = PX(hh, zShare({sh}, {0})), *a = PX(hh, zShare({sh}, {0, 1, 2}));
          fprintf(gLog, "  %s P(both|sh=%d) %.3f", hn + 13, sh, I(k, 0, 0.3) / I(a, 0, 0.3));
        }
      }
      fprintf(gLog, "\n");
      auto *r = K(ratio(num, den));
      style(r, src);
      r->Draw("same e");
      l->AddEntry(r, kSrc[src], "lp");
    }
    l->Draw();
    label("stage-0 seed pairs in jet strips");
    // P(both kept at all cuts | shared or not) and at stage 2
    for (int pad = 0; pad < 2; pad++)
    {
      gC->cd(2 + pad);
      frame(0, 0, 2, 1.1, "|#Delta#phi| of the seed pair", pad ? "P(both fitted)" : "P(both pass all cuts)");
      auto *l2 = leg(0.4, 0.15, 0.88, 0.38);
      for (int src = 0; src < 2; src++)
      {
        auto *h = (TH3 *) get(src, pad ? "h19_pairShareFit" : "h19_pairShare");
        for (int sh = 0; sh < 2; sh++)
        {
          auto *k = PX(h, zShare({sh}, {0})), *a = PX(h, zShare({sh}, {0, 1, 2}));
          k->Rebin(2);
          a->Rebin(2);
          auto *r = K(ratio(k, a));
          style(r, src);
          r->SetLineStyle(sh ? 1 : 2);
          if (!sh) r->SetMarkerStyle(src ? 26 : 22);
          r->Draw("same e");
          l2->AddEntry(r, Form("%s, %s", kSrc[src], sh ? "sharing a Si candidate" : "no shared candidate"), "lp");
        }
      }
      l2->Draw();
      label(pad ? "outcome at stage 2 (fitted track)" : "outcome at stage 5 (all cuts)");
    }
    print("share");
  }

  // h19_siUse: x pT class, y flags, z jb * 2 + all cuts; h19_lost: x stage reached, y code, z pc * 4 + jb
  void pSiUse()
  {
    newPage(2, 1);
    fprintf(gLog, "\n== B Si-seed use of fitted strip probes: fraction with flag / P(all cuts | flag)\n");
    const char *fn[4] = {"own Si seed not shared", "Si seed = candidate of another probe", "Si seed used by #geq 2 tracks", "both"};
    gC->cd(1);
    frame(-0.5, 0, 3.5, 1.1, "flags (0 none, 1 cand. of another probe, 2 used by #geq 2 tracks, 3 both)", "P(all cuts | fitted, flags)");
    auto *l = leg(0.15, 0.15, 0.6, 0.35);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h19_siUse");
      std::vector<int> zA, zP;
      for (int jb = 0; jb < 4; jb++)
      {
        zA.push_back(jb * 2);
        zA.push_back(jb * 2 + 1);
        zP.push_back(jb * 2 + 1);
      }
      // project on y (flags): use ProjectionY over all x
      auto py = [&](const std::vector<int> &zs)
      {
        TH1D *o = nullptr;
        for (int z : zs)
        {
          auto *p = h->ProjectionY(Form("py%d", uid++), 0, -1, z + 1, z + 1, "e");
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
      };
      auto *a = py(zA), *p = py(zP);
      fprintf(gLog, "  %-6s", kSrc[src]);
      for (int f = 0; f < 4; f++)
        fprintf(gLog, "  [%s] %.3f / %.3f", fn[f], a->GetBinContent(f + 1) / a->Integral(), a->GetBinContent(f + 1) > 0 ? p->GetBinContent(f + 1) / a->GetBinContent(f + 1) : 0);
      fprintf(gLog, "\n");
      auto *r = K(ratio(p, a));
      style(r, src);
      r->Draw("same e");
      l->AddEntry(r, kSrc[src], "lp");
    }
    l->Draw();
    label("fitted probe seeds in jet strips");

    fprintf(gLog, "\n== B lost seeds: code (0-3 kept neighbour within |dphi| < 0.3: +1 its Si seed among my candidates, +2 I am fitted with it; 4 none)\n"
                  "   fraction of probes per code, and P(reach all cuts | code)\n");
    gC->cd(2);
    frame(-0.5, 0, 4.5, 1.1, "code (0-3: kept neighbour; +1 its Si seed is my candidate, +2 I use it; 4: no kept neighbour)", "P(all cuts | code)");
    auto *l2 = leg(0.15, 0.15, 0.6, 0.35);
    for (int src = 0; src < 2; src++)
    {
      auto *h = (TH3 *) get(src, "h19_lost");
      std::vector<int> zs;
      for (int z = 0; z < 12; z++) zs.push_back(z);
      TH1D *all = nullptr, *pass = nullptr;
      for (int z : zs)
      {
        auto *a = h->ProjectionY(Form("la%d", uid++), 0, -1, z + 1, z + 1, "e");
        auto *p = h->ProjectionY(Form("lp%d", uid++), 6, 6, z + 1, z + 1, "e");
        a->SetDirectory(nullptr);
        p->SetDirectory(nullptr);
        if (!all)
        {
          all = a;
          pass = p;
        }
        else
        {
          all->Add(a);
          pass->Add(p);
        }
      }
      fprintf(gLog, "  %-6s", kSrc[src]);
      for (int c = 0; c < 5; c++)
        fprintf(gLog, "  code %d: %.3f / %.3f", c, all->GetBinContent(c + 1) / all->Integral(), all->GetBinContent(c + 1) > 0 ? pass->GetBinContent(c + 1) / all->GetBinContent(c + 1) : 0);
      fprintf(gLog, "\n");
      auto *r = K(ratio(pass, all));
      style(r, src);
      r->Draw("same e");
      l2->AddEntry(r, kSrc[src], "lp");
    }
    l2->Draw();
    label("probe seeds in jet strips");
    print("siUse");
  }

  // ---------------------------------------------------------------- C: nearest neighbour
  // h19_seedNN: x dR_NN, y stage reached, z pc * 5 + region
  void pNN()
  {
    for (const char *hn : {"h19_seedNN", "h19_seedNNphi"})
    {
      const bool phi = std::string(hn) == "h19_seedNNphi";
      newPage(3, 2);
      fprintf(gLog, "\n== C %s: P(all cuts) at NN < 0.05 / 0.05-0.1 / 0.2-max\n", hn);
      for (int pad = 0; pad < 6; pad++)
      {
        // pads 0-3: jet bins (strip), all pT; 4: away from jets; 5: away from jets, pile-up
        gC->cd(pad + 1);
        const double xmax = phi ? 1.0 : 0.5;
        frame(0, 0.2, xmax, 1.0, phi ? "|#Delta#phi| to nearest probe seed (|#Delta#eta| < 0.9)" : "#DeltaR to nearest probe seed", "P(all cuts)");
        auto *l = leg(0.45, 0.15, 0.88, 0.38);
        const int reg = pad < 4 ? pad : 4;
        for (int src = 0; src < 4; src++)
        {
          if (pad < 5 && src > 1) continue;
          auto *h = (TH3 *) get(src, hn);
          if (!h) continue;
          std::vector<int> zs = {0 * 5 + reg, 1 * 5 + reg, 2 * 5 + reg};
          auto *a = PX(h, zs), *p = PX(h, zs, 6, 6);
          if (a->Integral() <= 0) continue;
          fprintf(gLog, "  %-16s %-24s %.3f / %.3f / %.3f\n", pad < 4 ? kJB[pad] : "away from jets", kSrc[src], I(p, 0, 0.05) / I(a, 0, 0.05),
                  I(p, 0.05, 0.1) / I(a, 0.05, 0.1), I(p, 0.2, xmax) / I(a, 0.2, xmax));
          a->Rebin(phi ? 5 : 2);
          p->Rebin(phi ? 5 : 2);
          auto *r = K(ratio(p, a));
          style(r, src);
          r->Draw("same e");
          l->AddEntry(r, kSrc[src], "lp");
        }
        l->Draw();
        label(pad < 4 ? Form("jet strips, %s", kJB[pad]) : (pad == 4 ? "#DeltaR > 1 from every jet" : "#DeltaR > 1 from every jet, with pile-up"));
      }
      print(phi ? "nnPhi" : "nn");
    }
  }

  // ---------------------------------------------------------------- D: R_L
  // h19_pairRL: x R_L, y stage, z w * 4 + jb. Returns stage-5 / stage-0 (weighted if w)
  TH1D *rlSurv(int src, int w, std::vector<int> jbs, int s = 5)
  {
    auto *h = (TH3 *) get(src, "h19_pairRL");
    if (!h) return nullptr;
    std::vector<int> zs;
    for (int jb : jbs) zs.push_back(w * 4 + jb);
    auto *num = PX(h, zs, s + 1, s + 1), *den = PX(h, zs, 1, 1);
    if (den->Integral() <= 0) return nullptr;
    num->Rebin(2);
    den->Rebin(2);
    auto *r = ratio(num, den);
    style(r, src);
    return r;
  }
  // E: h19_truthRL: x R_L, y status * 2 + weighted, z side * 5 + bin. status 1 = one-to-one, 2 = many-to-one
  TH1D *truthEff(int status, int w, int side, std::vector<int> bins)
  {
    auto *h = (TH3 *) get(1, "h19_truthRL");
    if (!h) return nullptr;
    std::vector<int> zs;
    for (int b : bins) zs.push_back(side * 5 + b);
    auto *num = PX(h, zs, status * 2 + w + 1, status * 2 + w + 1), *den = PX(h, zs, w + 1, w + 1);
    if (den->Integral() <= 0) return nullptr;
    num->Rebin(2);
    den->Rebin(2);
    return ratio(num, den);
  }
  void pRL()
  {
    newPage(2, 2);
    fprintf(gLog, "\n== D EEC-weighted pair survival (stage 5 / stage 0) vs R_L: R_L < 0.03 / 0.03-0.1 / 0.2-0.4 (sim E one-to-one truth eff. matched reco jet bin)\n");
    for (int jb = 0; jb < 4; jb++)
    {
      gC->cd(jb + 1);
      frame(0.01, 0.0, 0.8, 1.1, "R_{L}", "S_{5}^{EEC} (all cuts / probe, EEC weight)", true);
      auto *l = leg(0.15, 0.15, 0.7, 0.4);
      fprintf(gLog, "  %-16s", kJB[jb]);
      for (int src = 0; src < 2; src++)
      {
        auto *r = rlSurv(src, 1, {jb});
        if (!r) continue;
        K(r)->Draw("same e");
        l->AddEntry(r, Form("%s: probe-seed pairs (D)", kSrc[src]), "lp");
        fprintf(gLog, "  %s %.3f / %.3f / %.3f", kSrc[src], r->GetBinContent(r->FindBin(0.02)), r->GetBinContent(r->FindBin(0.06)), r->GetBinContent(r->FindBin(0.3)));
      }
      for (int st = 1; st <= 2; st++)
      {
        auto *t = truthEff(st, 1, 1, {jb});
        if (!t) continue;
        t->SetLineColor(st == 1 ? kMagenta + 1 : kOrange + 7);
        t->SetMarkerColor(t->GetLineColor());
        t->SetMarkerStyle(st == 1 ? 21 : 27);
        t->SetMarkerSize(0.8);
        K(t)->Draw("same e");
        l->AddEntry(t, st == 1 ? "sim truth pairs, one-to-one (E)" : "sim truth pairs, many-to-one (E)", "lp");
        if (st == 1) fprintf(gLog, "  E %.3f / %.3f / %.3f", t->GetBinContent(t->FindBin(0.02)), t->GetBinContent(t->FindBin(0.06)), t->GetBinContent(t->FindBin(0.3)));
      }
      fprintf(gLog, "\n");
      l->Draw();
      label(kJB[jb]);
    }
    print("rl");

    // normalised to R_L 0.2-0.4: the R_L shape of the loss; data/sim ratio
    newPage(2, 2);
    fprintf(gLog, "\n== D shape: (stage 5 / stage 0, weighted) / its value at R_L 0.2-0.4; data / sim at R_L < 0.05\n");
    for (int jb = 0; jb < 4; jb++)
    {
      gC->cd(jb + 1);
      frame(0.01, 0.4, 0.8, 1.3, "R_{L}", "S_{5}^{EEC} / S_{5}^{EEC}(R_{L} 0.2-0.4)", true);
      hline(0.01, 0.8, 1);
      auto *l = leg(0.15, 0.15, 0.7, 0.35);
      double sm[2] = {0, 0};
      for (int src = 0; src < 2; src++)
      {
        auto *hh = (TH3 *) get(src, "h19_pairRL");
        std::vector<int> zs = {4 + jb};
        auto *num = PX(hh, zs, 6, 6), *den = PX(hh, zs, 1, 1);
        const double ref = I(num, 0.2, 0.4) / I(den, 0.2, 0.4);
        sm[src] = I(num, 0.01, 0.05) / I(den, 0.01, 0.05) / ref;
        auto *r = rlSurv(src, 1, {jb});
        if (!r || ref <= 0) continue;
        r->Scale(1 / ref);
        K(r)->Draw("same e");
        l->AddEntry(r, Form("%s (R_{L} < 0.05: %.3f)", kSrc[src], sm[src]), "lp");
      }
      fprintf(gLog, "  %-16s data %.3f sim %.3f  data/sim %.3f\n", kJB[jb], sm[0], sm[1], sm[1] > 0 ? sm[0] / sm[1] : 0);
      l->Draw();
      label(kJB[jb]);
    }
    print("rlShape");

    // E by truth jet pT
    newPage(3, 2);
    const char *kTB[5] = {"truth jet 10-15 GeV", "15-20 GeV", "20-30 GeV", "30-40 GeV", "#geq 40 GeV"};
    fprintf(gLog, "\n== E truth pair efficiency (weighted) by truth jet pT: one-to-one / many-to-one at R_L < 0.03, 0.2-0.4\n");
    for (int tb = 0; tb < 5; tb++)
    {
      gC->cd(tb + 1);
      frame(0.01, 0, 0.8, 1.1, "truth R_{L}", "pair efficiency (EEC weight)", true);
      auto *l = leg(0.15, 0.15, 0.7, 0.35);
      fprintf(gLog, "  %-20s", kTB[tb]);
      for (int st = 1; st <= 2; st++)
        for (int w = 0; w < 2; w++)
        {
          auto *t = truthEff(st, w, 0, {tb});
          if (!t) continue;
          t->SetLineColor(st == 1 ? kMagenta + 1 : kOrange + 7);
          t->SetMarkerColor(t->GetLineColor());
          t->SetMarkerStyle(w ? (st == 1 ? 21 : 27) : 1);
          t->SetLineStyle(w ? 1 : 2);
          K(t)->Draw(w ? "same e" : "same hist");
          if (w)
          {
            l->AddEntry(t, st == 1 ? "one-to-one" : "many-to-one", "lp");
            fprintf(gLog, "  %s %.3f %.3f", st == 1 ? "1:1" : "n:1", t->GetBinContent(t->FindBin(0.02)), t->GetBinContent(t->FindBin(0.3)));
          }
        }
      fprintf(gLog, "\n");
      l->Draw();
      label(Form("%s (dashed: unweighted)", kTB[tb]));
    }
    print("truthRL");
  }
}  // namespace

void plotV19(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v19/merged", const char *pdf = "v19_plots.pdf",
             const char *pngDir = "")
{
  gPng = pngDir;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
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
  gP = TFile::Open(Form("%s/simPoly_mb200_pileup200khz.root", dir));
  gPF = TFile::Open(Form("%s/simPoly_mb200f_pileup200khz_jetfilt.root", dir));
  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 900);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v19: close-pair losses in jet cores (docs/v19_plan.md)",
            "Data: Jet10 + MBD, ana581. Sim: PYTHIA jet10-50, no pile-up (1/N per sample). Pile-up: Detroit MB 200 kHz (all events / raw-jet filter 9.5 GeV).",
            "Probe seeds: TPC seeds p_{T} > 0.5, |#eta| < 1.1, #geq 20 TPC clusters, |z_{0} - z_{lead}| < 2 cm, DCA_{xy} < 1 cm.",
            "Stages: 0 probe, 1 #geq 1 Si candidate, 2 fitted track, 3 + crossing 0, lead vertex, DCA, 4 + n_{INTT}, n_{MVTX}, n_{TPC}, 5 + #chi^{2}/ndf < 10.",
            "Jet strips: |#Delta#eta_{det}| < 0.4, |#Delta#phi| < 1 of a good jet (charged core); jet bins raw p_{T} 10-15, 15-20, 20-30, #geq 30.",
            "A: pair survival S_{s}(|#Delta#phi|) = pairs both at stage s / pairs at stage 0, normalised at |#Delta#phi| 0.6-2 (the notch = dip at < 0.3).",
            "B: Si candidates and Si seeds per event; shared candidates; Si-seed reuse; lost seeds next to a kept neighbour.",
            "C: P(all cuts) vs distance to the nearest other probe seed.  D: EEC-weighted pair survival vs R_{L} in R < 0.4.",
            "E: sim truth pairs (p_{T} > 0.5, R < 0.4 of a truth jet) both matched at all cuts; one-to-one vs many-to-one matching.",
            "Black full = data, red open = sim."});
  pCounts();
  pSurvStages("h19_pair", "survStages", "jet strip");
  pSurvStages("h19_pairPerp", "survStagesPerp", "perp. strip");
  pSurvJet();
  pSurvPt();
  pSurvQ();
  pShare();
  pSiUse();
  pNN();
  pRL();
  gC->Print(Form("%s]", pdf));
}
