// slides20.C: sPHENIX-style figures for the v20 close-pair result (tracking-group slides; docs/v20_plan.md).
// All-cut track pairs pT > 0.5 GeV within R < 0.4 of a good calo jet. Sim (PYTHIA8 jet10-50, no pile-up) is reweighted
// to the data good-jet raw-pT spectrum (4 bins) and, where stated, scaled to data at R_L 0.1-0.2.
// Pair categories used: same Si seed, shared Si clusters (different Si seeds), no shared silicon (the "disjoint" category).
// The same-TPC-seed and >= 3 shared TPC cluster categories are empty and are left out.
// root -l -b -q 'slides20.C+("<merged dir>", "<png dir>")'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdio>
#include <string>
#include <vector>

#include "/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/release/release_new/new.6/rootmacros/sPhenixStyle.C"

namespace
{
  TFile *gD = nullptr;
  std::vector<std::pair<TFile *, double>> gS;  // sim samples, 1/N
  std::string gOut;
  int uid = 0;
  double gJD[4], gJS[4];  // good jets per raw-pT bin, data and sim (1/N weighted)

  TH3 *h3(TFile *f, const char *n) { return (TH3 *) f->Get(n); }
  // per-jet yield vs R_L from a TH3 (x R_L) for the z bins of one jet bin, summed over y bins ys
  TH1D *proj(TH3 *h, const std::vector<int> &ys, const std::vector<int> &zs)
  {
    TH1D *o = nullptr;
    for (int y : ys)
      for (int z : zs)
      {
        auto *p = h->ProjectionX(Form("p%d", uid++), y + 1, y + 1, z + 1, z + 1, "e");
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
  // data: pairs per good jet; sim: sum over jet bins of f_data(jb) * pairs(jb) / jets(jb)
  // zOf(jb) gives the z bins for that jet bin
  TH1D *yield(bool sim, const char *hn, const std::vector<int> &ys, const std::function<std::vector<int>(int)> &zOf)
  {
    double nD = 0;
    for (double x : gJD) nD += x;
    TH1D *tot = nullptr;
    for (int jb = 0; jb < 4; jb++)
    {
      TH1D *p = nullptr;
      if (!sim)
        p = proj(h3(gD, hn), ys, zOf(jb));
      else
        for (auto &[f, w] : gS)
        {
          auto *q = proj(h3(f, hn), ys, zOf(jb));
          q->Scale(w);
          if (!p)
            p = q;
          else
          {
            p->Add(q);
            delete q;
          }
        }
      if (sim)
        p->Scale(gJS[jb] > 0 ? (gJD[jb] / nD) / gJS[jb] : 0);
      else
        p->Scale(1 / nD);
      if (!tot)
        tot = p;
      else
      {
        tot->Add(p);
        delete p;
      }
    }
    tot->Scale(1, "width");
    // the first R_L bin also holds all pairs below R_L = 0.01: drop it
    tot->SetBinContent(1, 0);
    tot->SetBinError(1, 0);
    return tot;
  }
  double I(TH1 *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6), "width"); }
  void sty(TH1 *h, int col, int mk, double sz = 1.4)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(sz);
    h->SetLineWidth(2);
  }
  void tag(double x, double y, const std::vector<std::string> &extra, double sz = 0.045)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(sz);
    l.DrawLatex(x, y, "#it{#bf{sPHENIX}} Internal");
    l.SetTextSize(sz * 0.85);
    double yy = y - 0.06;
    for (auto &s : extra)
    {
      l.DrawLatex(x, yy, s.c_str());
      yy -= 0.055;
    }
  }
  void save(TCanvas *c, const char *n)
  {
    c->SaveAs(Form("%s/%s.png", gOut.c_str(), n));
    c->SaveAs(Form("%s/%s.pdf", gOut.c_str(), n));
  }
  const char *kPP = "p+p #sqrt{s} = 200 GeV";
  const char *kJet = "anti-k_{T} R = 0.4 calo jets, raw p_{T} > 10 GeV";
  const char *kTrk = "track pairs, p_{T} > 0.5 GeV, within R < 0.4 of the jet";

  auto zCat = [](int jb) { return std::vector<int>{(jb * 2 + 0) * 2, (jb * 2 + 1) * 2}; };  // pairCat, both charges, unweighted

  // ---- figure 1: pairs per jet vs R_L, data and scaled sim, with ratio
  void fig1()
  {
    auto *d = yield(false, "h20_pairCat", {0, 1, 2, 3, 4}, zCat), *s = yield(true, "h20_pairCat", {0, 1, 2, 3, 4}, zCat);
    const double k = I(d, 0.1, 0.2) / I(s, 0.1, 0.2);
    s->Scale(k);
    printf("fig1: k = %.3f\n", k);
    auto *c = new TCanvas("c1", "", 800, 800);
    auto *p1 = new TPad("p1", "", 0, 0.32, 1, 1), *p2 = new TPad("p2", "", 0, 0, 1, 0.32);
    p1->SetBottomMargin(0.02);
    p2->SetTopMargin(0.03);
    p2->SetBottomMargin(0.35);
    p1->Draw();
    p2->Draw();
    p1->cd();
    p1->SetLogx();
    p1->SetLogy();
    auto *f = p1->DrawFrame(0.0116, 0.15, 0.8, 30);
    f->GetYaxis()->SetTitle("pairs per jet / dR_{L}");
    f->GetXaxis()->SetLabelSize(0);
    f->GetYaxis()->SetTitleOffset(1.2);
    sty(d, kBlack, 20);
    sty(s, kRed + 1, 25);
    s->Draw("same e1");
    d->Draw("same e1");
    tag(0.2, 0.86, {kPP, kJet, kTrk}, 0.04);
    auto *l = new TLegend(0.2, 0.52, 0.6, 0.64);
    l->SetTextSize(0.038);
    l->AddEntry(d, "data", "p");
    l->AddEntry(s, "PYTHIA8 + GEANT4, scaled to data at R_{L} 0.1-0.2", "p");
    l->Draw();
    p2->cd();
    p2->SetLogx();
    auto *g = p2->DrawFrame(0.0116, 0.5, 0.8, 5.5);
    g->GetXaxis()->SetTitle("R_{L} (angular distance between the two tracks)");
    g->GetYaxis()->SetTitle("data / sim");
    for (auto *ax : {g->GetXaxis(), g->GetYaxis()})
    {
      ax->SetTitleSize(0.1);
      ax->SetLabelSize(0.1);
    }
    g->GetYaxis()->SetTitleOffset(0.55);
    g->GetYaxis()->SetNdivisions(505);
    g->GetXaxis()->SetTitleOffset(1.3);
    auto *r = (TH1D *) d->Clone("r1");
    r->Divide(s);
    sty(r, kBlack, 20);
    r->Draw("same e1");
    TLine one(0.0116, 1, 0.8, 1);
    one.SetLineStyle(2);
    one.Draw();
    save(c, "fig1_rl");
  }

  // ---- figure 2: per category, data full and sim open (common scale k)
  void fig2()
  {
    auto *dA = yield(false, "h20_pairCat", {0, 1, 2, 3, 4}, zCat), *sA = yield(true, "h20_pairCat", {0, 1, 2, 3, 4}, zCat);
    const double k = I(dA, 0.1, 0.2) / I(sA, 0.1, 0.2);
    struct C
    {
      int y, col, mkD, mkS;
      const char *n;
    };
    std::vector<C> cats = {{4, kBlack, 20, 24, "no shared silicon"}, {1, kAzure + 2, 22, 26, "same Si seed"}, {2, kOrange + 7, 33, 27, "shared Si clusters"}};
    auto *c = new TCanvas("c2", "", 800, 800);
    auto *p1 = new TPad("p1", "", 0, 0.32, 1, 1), *p2 = new TPad("p2", "", 0, 0, 1, 0.32);
    p1->SetBottomMargin(0.02);
    p2->SetTopMargin(0.03);
    p2->SetBottomMargin(0.35);
    p1->Draw();
    p2->Draw();
    p1->cd();
    p1->SetLogx();
    p1->SetLogy();
    auto *f = p1->DrawFrame(0.0116, 3e-3, 0.8, 300);
    f->GetYaxis()->SetTitle("pairs per jet / dR_{L}");
    f->GetXaxis()->SetLabelSize(0);
    f->GetYaxis()->SetTitleOffset(1.2);
    auto *l = new TLegend(0.55, 0.66, 0.93, 0.92);
    l->SetTextSize(0.034);
    l->SetNColumns(2);
    std::vector<TH1D *> rat;
    for (auto &ct : cats)
    {
      auto *d = yield(false, "h20_pairCat", {ct.y}, zCat), *s = yield(true, "h20_pairCat", {ct.y}, zCat);
      s->Scale(k);
      sty(d, ct.col, ct.mkD, ct.mkD == 33 ? 1.9 : 1.4);
      sty(s, ct.col, ct.mkS, ct.mkS == 27 ? 1.9 : 1.4);
      s->Draw("same e1");
      d->Draw("same e1");
      l->AddEntry(d, Form("data: %s", ct.n), "p");
      l->AddEntry(s, "sim", "p");
      auto *r = (TH1D *) d->Clone(Form("r%d", uid++));
      r->Divide(s);
      sty(r, ct.col, ct.mkD, ct.mkD == 33 ? 1.9 : 1.4);
      rat.push_back(r);
    }
    l->Draw();
    tag(0.2, 0.86, {kPP, kJet}, 0.04);
    p2->cd();
    p2->SetLogx();
    p2->SetLogy();
    auto *g = p2->DrawFrame(0.0116, 0.3, 0.8, 40);
    g->GetXaxis()->SetTitle("R_{L} (angular distance between the two tracks)");
    g->GetYaxis()->SetTitle("data / sim");
    for (auto *ax : {g->GetXaxis(), g->GetYaxis()})
    {
      ax->SetTitleSize(0.1);
      ax->SetLabelSize(0.1);
    }
    g->GetYaxis()->SetTitleOffset(0.55);
    g->GetXaxis()->SetTitleOffset(1.3);
    for (auto *r : rat) r->Draw("same e1");
    TLine one(0.0116, 1, 0.8, 1);
    one.SetLineStyle(2);
    one.Draw();
    save(c, "fig2_cat");
  }

  // ---- figure 3: data/sim, each normalized at R_L 0.1-0.2: all pairs, one track per Si seed, pairs with no shared silicon
  void fig3()
  {
    struct V
    {
      TH1D *d, *s;
      int col, mk;
      const char *n;
    };
    auto zVar = [](int jb) { return std::vector<int>{jb}; };
    std::vector<V> vs = {
        {yield(false, "h20_pairCat", {0, 1, 2, 3, 4}, zCat), yield(true, "h20_pairCat", {0, 1, 2, 3, 4}, zCat), kRed + 1, 21, "all pairs"},
        {yield(false, "h20_eecRL", {2}, zVar), yield(true, "h20_eecRL", {2}, zVar), kAzure + 2, 22, "one track kept per Si seed"},
        {yield(false, "h20_pairCat", {4}, zCat), yield(true, "h20_pairCat", {4}, zCat), kBlack, 20, "only pairs with no shared silicon"}};
    auto *c = new TCanvas("c3", "", 800, 600);
    c->SetLogx();
    auto *f = c->DrawFrame(0.0116, 0.5, 0.8, 5.5);
    f->GetXaxis()->SetTitle("R_{L} (angular distance between the two tracks)");
    f->GetYaxis()->SetTitle("data / sim (each normalized at R_{L} 0.1-0.2)");
    f->GetYaxis()->SetTitleSize(0.045);
    TLine one(0.0116, 1, 0.8, 1);
    one.SetLineStyle(2);
    one.Draw();
    auto *l = new TLegend(0.45, 0.42, 0.93, 0.62);
    l->SetTextSize(0.038);
    for (auto &v : vs)
    {
      v.d->Scale(1 / I(v.d, 0.1, 0.2));
      v.s->Scale(1 / I(v.s, 0.1, 0.2));
      auto *r = (TH1D *) v.d->Clone(Form("r%d", uid++));
      r->Divide(v.s);
      sty(r, v.col, v.mk);
      r->Draw("same e1");
      l->AddEntry(r, v.n, "p");
      printf("fig3 %-36s R_L 0.012-0.03: %.2f  0.03-0.05: %.2f\n", v.n, I(v.d, 0.0116, 0.03) / I(v.s, 0.0116, 0.03), I(v.d, 0.03, 0.05) / I(v.s, 0.03, 0.05));
    }
    l->Draw();
    tag(0.2, 0.87, {kPP, kJet}, 0.045);
    save(c, "fig3_cleanup");
  }

  // ---- figure 4: shared Si clusters of close pairs (t20, R_L < 0.05), data and scaled sim, per jet
  void fig4()
  {
    auto *hd = new TH1D("hd4", "", 7, -0.5, 6.5), *hs = new TH1D("hs4", "", 7, -0.5, 6.5), *rd = new TH1D("rd4", "", 1, 0, 1), *rs = new TH1D("rs4", "", 1, 0, 1);
    for (auto *h : {hd, hs, rd, rs}) h->Sumw2();
    double nD = 0;
    for (double x : gJD) nD += x;
    auto fill = [&](TFile *f, double norm, bool sim)
    {
      auto *t = (TTree *) f->Get("t20");
      int type, jb, nShSi;
      float w, RL;
      t->SetBranchStatus("*", 0);
      for (auto n : {"type", "jb", "nShSi", "w", "RL"}) t->SetBranchStatus(n, 1);
      t->SetBranchAddress("type", &type);
      t->SetBranchAddress("jb", &jb);
      t->SetBranchAddress("nShSi", &nShSi);
      t->SetBranchAddress("w", &w);
      t->SetBranchAddress("RL", &RL);
      for (Long64_t i = 0; i < t->GetEntries(); i++)
      {
        t->GetEntry(i);
        const double ww = sim ? w * norm * (gJS[jb] > 0 ? (gJD[jb] / nD) / gJS[jb] : 0) : w / nD;
        if (type == 0 && RL < 0.05) (sim ? hs : hd)->Fill(std::min(nShSi, 6), ww);
        if (type == 1 && RL > 0.1 && RL < 0.2) (sim ? rs : rd)->Fill(0.5, ww);
      }
    };
    fill(gD, 1, false);
    for (auto &[f, w] : gS) fill(f, w, true);
    const double k = rd->Integral() / rs->Integral();
    hs->Scale(k);
    printf("fig4: k = %.3f; R_L < 0.05 pairs per jet data %.4f sim %.4f\n", k, hd->Integral(), hs->Integral());
    auto *c = new TCanvas("c4", "", 800, 600);
    c->SetLeftMargin(0.2);
    auto *f = c->DrawFrame(-0.5, 0, 6.5, 0.03);
    f->GetXaxis()->SetTitle("Si clusters shared by the two tracks");
    f->GetYaxis()->SetTitle("pairs with R_{L} < 0.05 per jet");
    f->GetYaxis()->SetTitleOffset(1.9);
    f->GetXaxis()->SetNdivisions(7);
    sty(hd, kBlack, 20);
    sty(hs, kRed + 1, 25);
    hs->Draw("same e1");
    hd->Draw("same e1");
    auto *l = new TLegend(0.42, 0.55, 0.9, 0.68);
    l->SetTextSize(0.04);
    l->AddEntry(hd, "data", "p");
    l->AddEntry(hs, "sim, scaled to data at R_{L} 0.1-0.2", "p");
    l->SetTextSize(0.037);
    l->Draw();
    tag(0.45, 0.87, {kPP, "track pairs within R < 0.4 of the jet"}, 0.045);
    save(c, "fig4_nShSi");
  }

  // ---- figures 5, 6: TPC seed vs Si seed direction for all-cut tracks in jet cones
  void fig56()
  {
    for (int ax = 0; ax < 2; ax++)
    {
      TH1D *h[2] = {nullptr, nullptr};
      for (int src = 0; src < 2; src++)
      {
        std::vector<std::pair<TFile *, double>> fs = src ? gS : std::vector<std::pair<TFile *, double>>{{gD, 1.0}};
        for (auto &[fl, w] : fs)
        {
          auto *m = h3(fl, "h20_siMatch");
          for (int rk = 0; rk < 3; rk++)
            for (int pc = 0; pc < 3; pc++)
            {
              const int z = ((1 * 3 + rk) * 2 + 1) * 3 + pc + 1;
              auto *p = ax ? m->ProjectionY(Form("y%d", uid++), 0, -1, z, z, "e") : m->ProjectionX(Form("x%d", uid++), 0, -1, z, z, "e");
              p->SetDirectory(nullptr);
              p->Scale(w);
              if (!h[src])
                h[src] = p;
              else
                h[src]->Add(p);
            }
        }
        // first and last bins hold the clamped overflow: drop them
        for (int b : {1, h[src]->GetNbinsX()})
        {
          h[src]->SetBinContent(b, 0);
          h[src]->SetBinError(b, 0);
        }
        h[src]->Scale(1 / h[src]->Integral());
      }
      printf("fig%d: RMS data %.4f sim %.4f\n", 5 + ax, h[0]->GetRMS(), h[1]->GetRMS());
      auto *c = new TCanvas(Form("c5%d", ax), "", 800, 600);
      c->SetLogy();
      auto *f = c->DrawFrame(-0.1, 2e-4, 0.1, 2);
      f->GetXaxis()->SetTitle(ax ? "#eta_{TPC seed} #minus #eta_{Si seed}" : "q (#phi_{TPC seed} #minus #phi_{Si seed}) [rad]");
      f->GetYaxis()->SetTitle("fraction of tracks");
      f->GetXaxis()->SetNdivisions(505);
      sty(h[0], kBlack, 20, 1.1);
      sty(h[1], kRed + 1, 25, 1.1);
      h[1]->SetMarkerColor(kRed + 1);
      h[1]->Draw("same p");
      h[0]->Draw("same e1");
      auto *l = new TLegend(0.62, 0.58, 0.93, 0.7);
      l->SetTextSize(0.04);
      l->AddEntry(h[0], Form("data (RMS %.3f)", h[0]->GetRMS()), "p");
      l->AddEntry(h[1], Form("sim (RMS %.3f)", h[1]->GetRMS()), "p");
      l->Draw();
      tag(0.2, 0.87, {kPP, "tracks passing all cuts, in jets"}, 0.045);
      save(c, ax ? "fig6_deta" : "fig5_dphi");
    }
  }
}  // namespace

void slides20(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v20/merged", const char *out = "slides20_png")
{
  SetsPhenixStyle();
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  gOut = out;
  gSystem->mkdir(out, true);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  for (const char *s : {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"})
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, s));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  for (int b = 0; b < 4; b++)
  {
    gJD[b] = ((TH1 *) gD->Get("h20_nJet"))->GetBinContent(b + 1);
    gJS[b] = 0;
    for (auto &[f, w] : gS) gJS[b] += w * ((TH1 *) f->Get("h20_nJet"))->GetBinContent(b + 1);
  }
  fig1();
  fig2();
  fig3();
  fig4();
  fig56();
}
