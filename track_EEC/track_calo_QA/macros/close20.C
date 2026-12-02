// close20.C: trackCaloQA v20 close-pair tree (t20; docs/v20_plan.md). What are the extra close all-cut track pairs in data?
// type 0: all-cut track pairs pT > 0.5 in good-jet cones with R_L < 0.1; type 1: R_L 0.1-0.4 (1 in 10, w x 10);
// type 2: probe-seed pairs R_L < 0.05 whatever stage they reach.
// Sim jets are reweighted per raw jet-pT bin to the data good-jet counts (h20_nJet), then scaled by k so that the sim pairs
// per jet at R_L 0.1-0.2 match data. "Excess" = data - k sim at R_L < 0.05, shown per variable.
// Sim truth: sameT 1 = both tracks matched to the same particle (split / duplicate), 2 = different particles;
// tPrim 0 = matched only to a secondary (tPid, tParPid), -1 = no match.
// root -l -b -q 'close20.C+("<merged dir>", "close20.pdf", "<png dir>", "close20.log")'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace
{
  struct P
  {
    int type, jb, cat, nShSi, nShTpc, layOv, like, keep, sameT;
    float w, RL, dphi, deta, dz0, mee, ang, jetPt;
    float pt[2], eta[2], z0[2], chi2[2], dcaXY[2], dcaZ[2], dedx[2], ptS[2], ptT[2], etaS[2], etaT[2], phiS[2], phiT[2], tPt[2];
    int q[2], nMv[2], nIn[2], nTp[2], xSi[2], xTpc[2], siUsers[2], siRank[2], nCand[2], stage[2], level[2], hasTrk[2], tPid[2], tPrim[2],
        tParPid[2], layLo[2], layHi[2], side[2], sector[2];
  };
  struct Sample
  {
    std::vector<P> p;
    double nJet[4] = {0, 0, 0, 0};
  };
  Sample gD, gS;  // data, sim (per-sample 1/N applied)
  double gJW[4] = {1, 1, 1, 1}, gK = 1;  // sim jet-bin reweight, ref scale
  FILE *gLog = stdout;
  TCanvas *gC = nullptr;
  std::string gPdf, gPng;
  int gPage = 0, uid = 0;
  std::vector<TObject *> keepO;
  template <class T>
  T *K(T *o)
  {
    keepO.push_back(o);
    return o;
  }

  void load(const char *fn, double norm, Sample &s)
  {
    TFile f(fn);
    auto *nj = (TH1 *) f.Get("h20_nJet");
    for (int b = 0; b < 4; b++) s.nJet[b] += nj->GetBinContent(b + 1) * norm;
    auto *t = (TTree *) f.Get("t20");
    if (!t) return;
    P p{};
    int run, evt, jcls, tId[2], ndf[2], xTrk[2], nKin[2], tOO[2];
    float jetEta, jetPhi, eecW, phi[2], tDist[2];
    std::map<std::string, void *> a = {{"type", &p.type},   {"jb", &p.jb},         {"cat", &p.cat},       {"nShSi", &p.nShSi},     {"nShTpc", &p.nShTpc},
                                       {"layOv", &p.layOv}, {"like", &p.like},     {"keep", &p.keep},     {"sameT", &p.sameT},     {"w", &p.w},
                                       {"RL", &p.RL},       {"dphi", &p.dphi},     {"deta", &p.deta},     {"dz0", &p.dz0},         {"mee", &p.mee},
                                       {"ang", &p.ang},     {"jetPt", &p.jetPt},   {"pt", p.pt},          {"eta", p.eta},          {"z0", p.z0},
                                       {"chi2", p.chi2},    {"dcaXY", p.dcaXY},    {"dcaZ", p.dcaZ},      {"dedx", p.dedx},        {"ptS", p.ptS},
                                       {"ptT", p.ptT},      {"etaS", p.etaS},      {"etaT", p.etaT},      {"phiS", p.phiS},        {"phiT", p.phiT},
                                       {"tPt", p.tPt},      {"q", p.q},            {"nMv", p.nMv},        {"nIn", p.nIn},          {"nTp", p.nTp},
                                       {"xSi", p.xSi},      {"xTpc", p.xTpc},      {"siUsers", p.siUsers}, {"siRank", p.siRank},   {"nCand", p.nCand},
                                       {"stage", p.stage},  {"level", p.level},    {"hasTrk", p.hasTrk},  {"tPid", p.tPid},        {"tPrim", p.tPrim},
                                       {"tParPid", p.tParPid}, {"layLo", p.layLo}, {"layHi", p.layHi},    {"side", p.side},        {"sector", p.sector},
                                       {"run", &run},       {"evt", &evt},         {"jcls", &jcls},       {"tId", tId},            {"ndf", ndf},
                                       {"xTrk", xTrk},      {"nKin", nKin},        {"tOO", tOO},          {"jetEta", &jetEta},     {"jetPhi", &jetPhi},
                                       {"eecW", &eecW},     {"phi", phi},          {"tDist", tDist}};
    for (auto &[n, ptr] : a) t->SetBranchAddress(n.c_str(), ptr);
    const Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; i++)
    {
      t->GetEntry(i);
      p.w *= norm;
      s.p.push_back(p);
    }
  }
  double wt(const P &p, bool sim) { return sim ? p.w * gJW[p.jb] * gK : p.w; }
  double nJ(const Sample &s, bool sim)
  {
    double n = 0;
    for (int b = 0; b < 4; b++) n += s.nJet[b] * (sim ? gJW[b] : 1);
    return n;
  }
  // per-jet sum over all-cut pairs (types 0, 1) passing sel
  double sum(const Sample &s, bool sim, const std::function<bool(const P &)> &sel)
  {
    double v = 0;
    for (const auto &p : s.p)
      if (p.type < 2 && sel(p)) v += wt(p, sim);
    return v / nJ(s, sim);
  }

  void newPage(int nx, int ny)
  {
    gC->Clear();
    for (auto *o : keepO) delete o;
    keepO.clear();
    gC->Divide(nx, ny, 0.002, 0.002);
  }
  void print(const char *tag)
  {
    gC->Print(gPdf.c_str(), Form("Title:%s", tag));
    if (!gPng.empty()) gC->Print(Form("%s/close20_%02d_%s.png", gPng.c_str(), gPage, tag));
    gPage++;
  }
  void label(const char *t, double x = 0.15, double y = 0.92, double sz = 0.045)
  {
    auto *l = K(new TLatex(x, y, t));
    l->SetNDC();
    l->SetTextSize(sz);
    l->Draw();
  }

  struct Var
  {
    std::string name, title;
    int nb;
    double lo, hi;
    std::function<double(const P &)> f;
  };
  const double kClose = 0.05;
  auto isClose = [](const P &p) { return p.type == 0 && p.RL < kClose; };
  auto isRef = [](const P &p) { return p.type == 1 && p.RL > 0.1 && p.RL < 0.2; };

  // one pad: data close, k*sim close (per jet), excess = data - k sim; data ref shape (scaled to the close data integral)
  void padVar(const Var &v, const std::function<bool(const P &)> &extra = nullptr)
  {
    auto *hd = K(new TH1D(Form("d%d", uid++), "", v.nb, v.lo, v.hi)), *hs = K(new TH1D(Form("s%d", uid++), "", v.nb, v.lo, v.hi)),
         *hr = K(new TH1D(Form("r%d", uid++), "", v.nb, v.lo, v.hi)), *hrs = K(new TH1D(Form("rs%d", uid++), "", v.nb, v.lo, v.hi));
    for (auto *h : {hd, hs, hr, hrs}) h->Sumw2();
    auto fill = [&](TH1D *h, const Sample &s, bool sim, const std::function<bool(const P &)> &sel)
    {
      for (const auto &p : s.p)
        if (sel(p) && (!extra || extra(p)))
        {
          const double x = v.f(p);
          if (std::isfinite(x)) h->Fill(std::clamp(x, v.lo + 1e-6 * (v.hi - v.lo), v.hi - 1e-6 * (v.hi - v.lo)), wt(p, sim));
        }
      h->Scale(1 / nJ(s, sim));
    };
    fill(hd, gD, false, isClose);
    fill(hs, gS, true, isClose);
    fill(hr, gD, false, isRef);
    fill(hrs, gS, true, isRef);
    auto *ex = (TH1D *) K(hd->Clone(Form("e%d", uid++)));
    ex->Add(hs, -1);
    const double mx = std::max({hd->GetMaximum(), hs->GetMaximum()}) * 1.35;
    if (hr->Integral() > 0) hr->Scale(hd->Integral() / hr->Integral());
    if (hrs->Integral() > 0) hrs->Scale(hs->Integral() / hrs->Integral());
    auto *fr = gPad->DrawFrame(v.lo, std::min(0.0, ex->GetMinimum() * 1.2), v.hi, mx);
    fr->GetXaxis()->SetTitle(v.title.c_str());
    fr->GetYaxis()->SetTitle("pairs per jet");
    fr->GetXaxis()->SetTitleSize(0.05);
    fr->GetYaxis()->SetTitleSize(0.05);
    fr->GetYaxis()->SetTitleOffset(1.3);
    hd->SetMarkerStyle(20);
    hd->SetMarkerSize(0.7);
    hd->SetLineColor(kBlack);
    hs->SetLineColor(kRed + 1);
    hs->SetMarkerColor(kRed + 1);
    hs->SetMarkerStyle(24);
    hs->SetMarkerSize(0.7);
    ex->SetLineColor(kBlue + 1);
    ex->SetFillColorAlpha(kBlue - 9, 0.5);
    hr->SetLineColor(kGray + 2);
    hr->SetLineStyle(2);
    hrs->SetLineColor(kRed - 7);
    hrs->SetLineStyle(3);
    ex->Draw("same hist");
    hr->Draw("same hist");
    hrs->Draw("same hist");
    hs->Draw("same e");
    hd->Draw("same e");
    auto *z = K(new TLine(v.lo, 0, v.hi, 0));
    z->SetLineStyle(2);
    z->Draw();
    label(v.name.c_str(), 0.15, 0.92, 0.045);
    fprintf(gLog, "  %-28s data %.4g  k*sim %.4g  excess %.4g  | excess fraction per bin:", v.name.c_str(), hd->Integral(), hs->Integral(), ex->Integral());
    for (int b = 1; b <= v.nb; b++)
      if (hd->GetBinContent(b) > 0.03 * hd->Integral()) fprintf(gLog, " [%.3g,%.3g) %.2f", ex->GetXaxis()->GetBinLowEdge(b), ex->GetXaxis()->GetBinUpEdge(b), ex->GetBinContent(b) / ex->Integral());
    fprintf(gLog, "\n");
  }
  void legendPage()
  {
    auto *l = K(new TLegend(0.05, 0.3, 0.95, 0.9));
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(0.06);
    auto *a = K(new TH1D(Form("l%d", uid++), "", 1, 0, 1)), *b = K(new TH1D(Form("l%d", uid++), "", 1, 0, 1)), *c = K(new TH1D(Form("l%d", uid++), "", 1, 0, 1)),
         *d = K(new TH1D(Form("l%d", uid++), "", 1, 0, 1)), *e = K(new TH1D(Form("l%d", uid++), "", 1, 0, 1));
    a->SetMarkerStyle(20);
    b->SetMarkerStyle(24);
    b->SetMarkerColor(kRed + 1);
    b->SetLineColor(kRed + 1);
    c->SetFillColorAlpha(kBlue - 9, 0.5);
    c->SetLineColor(kBlue + 1);
    d->SetLineStyle(2);
    d->SetLineColor(kGray + 2);
    e->SetLineStyle(3);
    e->SetLineColor(kRed - 7);
    l->AddEntry(a, Form("data, R_{L} < %.2f", kClose), "lp");
    l->AddEntry(b, Form("k #times sim, R_{L} < %.2f", kClose), "lp");
    l->AddEntry(c, "excess = data - k sim", "f");
    l->AddEntry(d, "data R_{L} 0.1-0.2 (shape)", "l");
    l->AddEntry(e, "sim R_{L} 0.1-0.2 (shape)", "l");
    l->Draw();
  }

  int absPid(int x) { return std::abs(x); }
}  // namespace

void close20(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v20/merged", const char *pdf = "close20.pdf", const char *pngDir = "",
             const char *logFile = "")
{
  gPng = pngDir;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
  if (logFile && *logFile) gLog = fopen(logFile, "w");
  gStyle->SetOptStat(0);
  gStyle->SetPadRightMargin(0.04);
  gStyle->SetPadLeftMargin(0.14);
  gStyle->SetPadBottomMargin(0.13);
  TH1::AddDirectory(false);
  load(Form("%s/data_Jet10MBD_ana581.root", dir), 1.0, gD);
  const char *sn[6] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"};
  for (int s = 0; s < 6; s++)
  {
    const std::string fn = Form("%s/simPoly_%s_nopileup.root", dir, sn[s]);
    TFile f(fn.c_str());
    const double norm = 1.0 / ((TH1 *) f.Get("h_sampleNorm"))->GetBinContent(1);
    f.Close();
    load(fn.c_str(), norm, gS);
  }
  fprintf(gLog, "t20 entries: data %zu, sim %zu\n", gD.p.size(), gS.p.size());
  for (int b = 0; b < 4; b++) gJW[b] = gS.nJet[b] > 0 ? (gD.nJet[b] / nJ(gD, false)) / (gS.nJet[b] / [&] { double n = 0; for (double x : gS.nJet) n += x; return n; }()) : 0;
  fprintf(gLog, "good jets data %.0f; sim jet-bin reweight %.3f %.3f %.3f %.3f\n", nJ(gD, false), gJW[0], gJW[1], gJW[2], gJW[3]);
  gK = 1;
  {
    const double d = sum(gD, false, isRef), s = sum(gS, true, isRef);
    gK = d / s;
    fprintf(gLog, "pairs per jet at R_L 0.1-0.2: data %.4g, sim %.4g -> k = %.3f\n", d, s, gK);
  }

  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 900);
  gC->Print(Form("%s[", pdf));

  // ---- 1: per-jet counts by R_L and category; excess fraction per category
  fprintf(gLog, "\n== all-cut pairs per jet (sim reweighted, x k): data / k sim / excess, by R_L and category\n");
  const double rlE[5] = {0, 0.02, 0.05, 0.1, 0.2};
  const char *kCat[7] = {"same TPC seed", "same Si seed", "shared Si clusters", ">= 3 shared TPC cl.", "disjoint", "probe, shared Si cand.", "probe, no shared cand."};
  for (int r = 0; r < 4; r++)
  {
    auto inR = [&](const P &p) { return p.RL >= rlE[r] && p.RL < rlE[r + 1] && (r < 3 ? p.type == 0 : p.type == 1); };
    const double d = sum(gD, false, inR), s = sum(gS, true, inR);
    fprintf(gLog, "  R_L %.2f-%.2f: data %.4g  k sim %.4g  data/k sim %.3f\n", rlE[r], rlE[r + 1], d, s, d / s);
    for (int c = 0; c < 5; c++)
    {
      auto sel = [&](const P &p) { return inR(p) && p.cat == c; };
      for (int like = 0; like < 2; like++)
      {
        auto sl = [&](const P &p) { return sel(p) && p.like == like; };
        const double dd = sum(gD, false, sl), ss = sum(gS, true, sl);
        fprintf(gLog, "     %-22s %-6s data %.4g k sim %.4g excess %.4g (%.0f%% of R_L-bin excess)\n", kCat[c], like ? "like" : "unlike", dd, ss, dd - ss,
                d - s != 0 ? 100 * (dd - ss) / (d - s) : 0);
      }
    }
  }

  // ---- 2: variable pages
  std::vector<Var> V = {
      {"|#Delta#phi|", "|#Delta#phi|", 25, 0, 0.05, [](const P &p) { return std::abs(p.dphi); }},
      {"|#Delta#eta|", "|#Delta#eta|", 25, 0, 0.05, [](const P &p) { return std::abs(p.deta); }},
      {"|#Deltaz_{0}|", "|#Deltaz_{0}| [cm]", 25, 0, 1, [](const P &p) { return std::abs(p.dz0); }},
      {"p_{T} min / max", "p_{T,min} / p_{T,max}", 20, 0, 1, [](const P &p) { return std::min(p.pt[0], p.pt[1]) / std::max(p.pt[0], p.pt[1]); }},
      {"p_{T,min}", "p_{T,min} [GeV]", 20, 0.5, 4.5, [](const P &p) { return std::min(p.pt[0], p.pt[1]); }},
      {"like-sign", "like-sign", 2, -0.5, 1.5, [](const P &p) { return (double) p.like; }},
      {"category", "category (0 TPC, 1 Si seed, 2 Si cl., 3 TPC cl., 4 disj.)", 5, -0.5, 4.5, [](const P &p) { return (double) p.cat; }},
      {"shared TPC clusters", "shared TPC clusters", 25, -0.5, 49.5, [](const P &p) { return (double) p.nShTpc; }},
      {"shared Si clusters", "shared Si clusters", 7, -0.5, 6.5, [](const P &p) { return (double) p.nShSi; }},
      {"TPC layer overlap", "TPC layers in common range", 25, -0.5, 49.5, [](const P &p) { return (double) p.layOv; }},
      {"max Si users", "max(Si seed users)", 6, 0.5, 6.5, [](const P &p) { return (double) std::max(p.siUsers[0], p.siUsers[1]); }},
      {"m_{ee} (unlike)", "m_{ee} [GeV]", 25, 0, 0.25, [](const P &p) { return p.like ? NAN : p.mee; }},
      {"max #chi^{2}/ndf", "max #chi^{2}/ndf", 20, 0, 10, [](const P &p) { return std::max(p.chi2[0], p.chi2[1]); }},
      {"max |DCA_{xy}|", "max |DCA_{xy}| [cm]", 20, 0, 0.5, [](const P &p) { return std::max(std::abs(p.dcaXY[0]), std::abs(p.dcaXY[1])); }},
      {"min n_{TPC}", "min n_{TPC}", 25, -0.5, 49.5, [](const P &p) { return (double) std::min(p.nTp[0], p.nTp[1]); }},
      {"min n_{MVTX}", "min n_{MVTX}", 5, -0.5, 4.5, [](const P &p) { return (double) std::min(p.nMv[0], p.nMv[1]); }},
      {"min n_{INTT}", "min n_{INTT}", 4, -0.5, 3.5, [](const P &p) { return (double) std::min(p.nIn[0], p.nIn[1]); }},
      {"max layLo", "max(first TPC layer)", 24, 6.5, 54.5, [](const P &p) { return (double) std::max(p.layLo[0], p.layLo[1]); }},
      {"min layHi", "min(last TPC layer)", 24, 6.5, 54.5, [](const P &p) { return (double) std::min(p.layHi[0], p.layHi[1]); }},
      {"same TPC sector", "same TPC side & sector", 2, -0.5, 1.5, [](const P &p) { return (double) (p.side[0] == p.side[1] && p.sector[0] == p.sector[1]); }},
      {"max |q/p_{T} Si-TPC|", "max |(q/p_{T,Si} - q/p_{T,TPC}) / q/p_{T,TPC}|", 20, 0, 2,
       [](const P &p)
       {
         double m = 0;
         for (int i = 0; i < 2; i++)
           if (p.ptS[i] > 0 && p.ptT[i] > 0) m = std::max(m, (double) std::abs(p.ptT[i] / p.ptS[i] - 1));
         return m;
       }},
      {"max |#eta_{TPC}-#eta_{Si}|", "max |#eta_{TPC seed} - #eta_{Si seed}|", 20, 0, 0.05,
       [](const P &p) { return std::max(std::abs(p.etaT[0] - p.etaS[0]), std::abs(p.etaT[1] - p.etaS[1])); }},
      {"min dE/dx ratio", "dE/dx_{min} / dE/dx_{max}", 20, 0, 1,
       [](const P &p) { return std::isfinite(p.dedx[0]) && std::isfinite(p.dedx[1]) ? std::min(p.dedx[0], p.dedx[1]) / std::max(p.dedx[0], p.dedx[1]) : NAN; }},
      {"jet raw p_{T}", "jet raw p_{T} [GeV]", 20, 10, 50, [](const P &p) { return p.jetPt; }},
      {"Si seed crossing", "Si seed crossing (both 0 = 0, else 1)", 2, -0.5, 1.5, [](const P &p) { return (double) (p.xSi[0] != 0 || p.xSi[1] != 0); }},
      {"keep bits", "kept by (bit 0 C0, 1 C1, 2 C1b, 3 C2, 4 C3)", 32, -0.5, 31.5, [](const P &p) { return (double) p.keep; }},
  };
  fprintf(gLog, "\n== R_L < %.2f all-cut pairs per jet: data, k sim, excess, and where the excess sits\n", kClose);
  for (size_t i = 0; i < V.size(); i += 5)
  {
    newPage(3, 2);
    gC->cd(1);
    legendPage();
    for (size_t k = i; k < std::min(V.size(), i + 5); k++)
    {
      gC->cd(k - i + 2);
      padVar(V[k]);
    }
    print(Form("vars%zu", i / 5));
  }

  // ---- 3: sim truth of close pairs vs reference
  fprintf(gLog, "\n== sim truth of all-cut pairs (fractions of k sim per jet): R_L < 0.02 / 0.02-0.05 / 0.1-0.2\n");
  struct TC
  {
    const char *n;
    std::function<bool(const P &)> f;
  };
  auto conv = [](const P &p, int m) { return p.tPrim[m] == 0 && absPid(p.tPid[m]) == 11 && p.tParPid[m] == 22; };
  std::vector<TC> tcl = {
      {"same particle (split/dup.)", [](const P &p) { return p.sameT == 1; }},
      {"two primaries", [](const P &p) { return p.sameT == 2 && p.tPrim[0] == 1 && p.tPrim[1] == 1; }},
      {"conversion e^{#pm} member", [&](const P &p) { return p.sameT != 1 && (conv(p, 0) || conv(p, 1)); }},
      {"other secondary member", [&](const P &p) { return p.sameT != 1 && !conv(p, 0) && !conv(p, 1) && (p.tPrim[0] == 0 || p.tPrim[1] == 0); }},
      {"unmatched member", [](const P &p) { return p.sameT != 1 && p.tPrim[0] != 0 && p.tPrim[1] != 0 && (p.tPrim[0] < 0 || p.tPrim[1] < 0); }},
  };
  const std::vector<std::function<bool(const P &)>> rb = {[](const P &p) { return p.type == 0 && p.RL < 0.02; },
                                                         [](const P &p) { return p.type == 0 && p.RL >= 0.02 && p.RL < 0.05; }, isRef};
  newPage(2, 1);
  gC->cd(1);
  auto *frm = gPad->DrawFrame(-0.5, 0, 4.5, 1);
  frm->GetXaxis()->SetTitle("truth class");
  frm->GetYaxis()->SetTitle("fraction of sim all-cut pairs");
  const int rc[3] = {kRed + 1, kOrange + 7, kGray + 2};
  for (int r = 0; r < 3; r++)
  {
    const double tot = sum(gS, true, rb[r]);
    auto *h = K(new TH1D(Form("tc%d", uid++), "", 5, -0.5, 4.5));
    fprintf(gLog, "  R_L bin %d (tot %.4g):", r, tot);
    for (size_t c = 0; c < tcl.size(); c++)
    {
      const double f = sum(gS, true, [&](const P &p) { return rb[r](p) && tcl[c].f(p); }) / tot;
      h->SetBinContent(c + 1, f);
      fprintf(gLog, "  %s %.3f", tcl[c].n, f);
    }
    fprintf(gLog, "\n");
    h->SetLineColor(rc[r]);
    h->SetLineWidth(2);
    h->Draw("same hist");
  }
  for (size_t c = 0; c < tcl.size(); c++)
  {
    auto *t = K(new TLatex(c - 0.4, 0.02 + 0.05 * (c % 2), tcl[c].n));
    t->SetTextSize(0.025);
    t->Draw();
  }
  label("sim: red R_{L} < 0.02, orange 0.02-0.05, grey 0.1-0.2");
  // truth classes by reco category at R_L < 0.05
  gC->cd(2);
  frm = gPad->DrawFrame(-0.5, 0, 4.5, 1);
  frm->GetXaxis()->SetTitle("reco category (0 TPC, 1 Si seed, 2 Si cl., 3 TPC cl., 4 disj.)");
  frm->GetYaxis()->SetTitle("fraction 'same particle' (sim)");
  fprintf(gLog, "  R_L < 0.05 by reco category: fraction same particle / conversion member / two primaries\n");
  auto *hs = K(new TH1D(Form("sp%d", uid++), "", 5, -0.5, 4.5));
  for (int c = 0; c < 5; c++)
  {
    auto sel = [&](const P &p) { return isClose(p) && p.cat == c; };
    const double tot = sum(gS, true, sel);
    if (tot <= 0) continue;
    const double f0 = sum(gS, true, [&](const P &p) { return sel(p) && tcl[0].f(p); }) / tot;
    hs->SetBinContent(c + 1, f0);
    fprintf(gLog, "    %-22s %.3f / %.3f / %.3f\n", kCat[c], f0, sum(gS, true, [&](const P &p) { return sel(p) && tcl[2].f(p); }) / tot,
            sum(gS, true, [&](const P &p) { return sel(p) && tcl[1].f(p); }) / tot);
  }
  hs->SetLineWidth(2);
  hs->Draw("same hist");
  label("sim, R_{L} < 0.05");
  print("simTruth");

  // ---- 4: probe-seed pairs (type 2): how far both members get
  fprintf(gLog, "\n== probe-seed pairs R_L < 0.05 in cones (type 2), per jet: both fitted / both all cuts / one fitted / none; shared-candidate fraction\n");
  for (int src = 0; src < 2; src++)
  {
    const Sample &s = src ? gS : gD;
    double n[5] = {0, 0, 0, 0, 0};
    for (const auto &p : s.p)
    {
      if (p.type != 2) continue;
      const double w = wt(p, src == 1);
      n[0] += w;
      const int nf = (p.stage[0] >= 2) + (p.stage[1] >= 2);
      if (nf == 2) n[1] += w;
      if (p.stage[0] >= 5 && p.stage[1] >= 5) n[2] += w;
      if (nf == 1) n[3] += w;
      if (p.cat == 5 || p.cat < 2) n[4] += w;
    }
    const double nj = nJ(s, src == 1);
    fprintf(gLog, "  %-4s probe pairs per jet %.4g: both fitted %.3f, both all cuts %.3f, one fitted %.3f; share Si seed/cand. %.3f\n", src ? "sim" : "data", n[0] / nj,
            n[1] / n[0], n[2] / n[0], n[3] / n[0], n[4] / n[0]);
  }

  // ---- 5: same pages restricted to unlike-sign and like-sign close pairs, a few key variables
  for (int like = 0; like < 2; like++)
  {
    fprintf(gLog, "\n== %s only\n", like ? "like-sign" : "unlike-sign");
    newPage(3, 2);
    gC->cd(1);
    legendPage();
    label(like ? "like-sign pairs" : "unlike-sign pairs", 0.15, 0.95);
    int pad = 2;
    for (const char *nm : {"|#Deltaz_{0}|", "p_{T} min / max", "category", "m_{ee} (unlike)", "max Si users"})
    {
      if (like && std::string(nm) == "m_{ee} (unlike)") nm = "shared TPC clusters";
      for (const auto &v : V)
        if (v.name == nm)
        {
          gC->cd(pad++);
          padVar(v, [like](const P &p) { return p.like == like; });
        }
    }
    print(like ? "like" : "unlike");
  }

  gC->Print(Form("%s]", pdf));
  if (gLog != stdout) fclose(gLog);
}
