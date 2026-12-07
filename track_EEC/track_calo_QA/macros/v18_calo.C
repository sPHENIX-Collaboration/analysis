// v18_calo.C: v17_calo.C on the v18 outputs with the full MB sample included in sim (gUseMB). The likelihood ratio is still trained and tested on the jet samples only. Otherwise unchanged.
// v17_calo.C: tree-based part of trackCaloQA v17 (docs/v17_plan.md B5, B6).
//  B5: can calorimeter-only quantities flag the selected jets with no crossing-0 Si seed (d1)? ROC of each variable
//      (data no-d1 = "background", data d1 = "signal"), cut at 95% data-d1 efficiency, its sim efficiency; a binned
//      likelihood ratio of the calo variables trained on even events and tested on odd events.
//  B6: raw and calibrated jet spectra, data vs sim (jet samples + MB), for the selections all / d1 / d2 / d3 / calo LR cut,
//      compared with the PYTHIA truth jet spectrum; sim jets carry the data JES (AntiKt_Tower_r04_calibData).
//      Shapes normalised to the jets with calibrated p_T 20-35 GeV (truth: truth p_T 20-35).
// root -l -b -q 'v17_calo.C+("<merged dir>", "v17_calo.pdf", "<png dir>")'
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
#include <cstdio>
#include <cmath>
#include <functional>

namespace
{
  // ---- jets
  enum
  {
    vOhF,
    vEmF,
    vIhF,
    vLeadFrac,
    vTop2,
    vLead3x3,
    vFront,
    vDeep,
    vIhOh,
    vEtaRms,
    vPhiRms,
    vWidth,
    vTRmsEM,
    vTRmsOH,
    vTLead,
    vJetT,
    vLeadT,
    vLeadChi2,
    vFlag,
    vNCl,
    vClLead,
    vClSum,
    vNTwEM,
    vNTwIH,
    vNTwOH,
    vTrgOwn,
    vLeadOH,
    NV
  };
  const char *kVN[NV] = {"OHCal fraction", "EMCal fraction", "IHCal fraction", "hottest tower / E", "top-2 towers / E", "OHCal lead / 3x3",
                         "EM+IH in front of OH lead / lead", "deep-only OHCal E / E", "IH/OH at hottest OH", "tower #eta RMS", "tower #phi RMS",
                         "E-weighted #DeltaR", "EMCal time RMS", "OHCal time RMS", "t_{lead} - <t>", "jet time", "lead tower time",
                         "log10 lead tower #chi^{2}", "flagged E share", "n EMCal clusters", "lead cluster / E", "#Sigma clusters / E",
                         "n EMCal towers > 0.3", "n IHCal towers > 0.3", "n OHCal towers > 0.3", "own patch / raw p_{T}", "lead tower in OHCal"};
  struct J
  {
    float rawPt, calPt, w, tPt, nTrk, trgMax;
    int def, sample, evt;
    float v[NV];
    float lr;  // likelihood ratio (log), filled later
    int pb() const { return rawPt < 15 ? 0 : (rawPt < 20 ? 1 : (rawPt < 30 ? 2 : 3)); }
    int lb() const { return rawPt < 15 ? 0 : 1; }  // likelihood bins: raw 10-15, >= 15
    bool has(int d) const { return (def >> d) & 1; }
  };
  std::vector<J> gD, gSim;  // sample: 0 data, 1-6 jet10..50, 7 MB
  bool gUseMB = true;  // v18: include the MB sample (all 10000 Detroit segments, jet pre-filter) in sim
  const char *kPb[4] = {"raw 10-15", "raw 15-20", "raw 20-30", "raw #geq 30"};
  // B5 target: 0 = jets lacking d1; 1 = jets lacking both d1 and d2 (no charged content). Signal = d1 jets.
  int gTarget = 1;
  const char *kTgt[2] = {"no-d1", "no-d1 & no-d2"};
  bool isSig(const J &j) { return j.has(0); }
  bool isBkg(const J &j) { return gTarget == 0 ? !j.has(0) : (!j.has(0) && !j.has(1)); }

  void readTree(const char *fn, int sample, double norm, std::vector<J> &out)
  {
    auto *f = TFile::Open(fn);
    auto *t = (TTree *) f->Get("jet17");
    if (!t)
    {
      printf("no jet17 in %s\n", fn);
      return;
    }
    int siDef, leadCal, nTwr03[3], nCl, evt;
    float w, rawPt, calPt, emF, ihF, ohF, jetT, leadFrac, leadT, leadChi2, lead3x3, front, top2, etaRms, phiRms, width, tRms[3], tLead, deep, ihoh, flagShare, clLead, clSum, trgOwn, trgMax, tPt;
    int nTrk;
    t->SetBranchAddress("siDef", &siDef);
    t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("leadCal", &leadCal);
    t->SetBranchAddress("nTwr03", nTwr03);
    t->SetBranchAddress("nCl", &nCl);
    t->SetBranchAddress("w", &w);
    t->SetBranchAddress("rawPt", &rawPt);
    t->SetBranchAddress("calPt", &calPt);
    t->SetBranchAddress("emF", &emF);
    t->SetBranchAddress("ihF", &ihF);
    t->SetBranchAddress("ohF", &ohF);
    t->SetBranchAddress("jetT", &jetT);
    t->SetBranchAddress("leadFrac", &leadFrac);
    t->SetBranchAddress("leadT", &leadT);
    t->SetBranchAddress("leadChi2", &leadChi2);
    t->SetBranchAddress("lead3x3", &lead3x3);
    t->SetBranchAddress("front", &front);
    t->SetBranchAddress("top2", &top2);
    t->SetBranchAddress("etaRms", &etaRms);
    t->SetBranchAddress("phiRms", &phiRms);
    t->SetBranchAddress("width", &width);
    t->SetBranchAddress("tRms", tRms);
    t->SetBranchAddress("tLead", &tLead);
    t->SetBranchAddress("deep", &deep);
    t->SetBranchAddress("ihoh", &ihoh);
    t->SetBranchAddress("flagShare", &flagShare);
    t->SetBranchAddress("clLead", &clLead);
    t->SetBranchAddress("clSum", &clSum);
    t->SetBranchAddress("trgOwn", &trgOwn);
    t->SetBranchAddress("trgMax", &trgMax);
    t->SetBranchAddress("tPt", &tPt);
    t->SetBranchAddress("nTrk", &nTrk);
    const Long64_t n = t->GetEntries();
    out.reserve(out.size() + n);
    for (Long64_t i = 0; i < n; i++)
    {
      t->GetEntry(i);
      J j;
      j.rawPt = rawPt;
      j.calPt = calPt;
      j.w = sample == 0 ? 1.0 : w * norm;
      j.tPt = tPt;
      j.nTrk = nTrk;
      j.trgMax = trgMax;
      j.def = siDef;
      j.sample = sample;
      j.evt = evt;
      j.lr = 0;
      float *v = j.v;
      v[vOhF] = ohF;
      v[vEmF] = emF;
      v[vIhF] = ihF;
      v[vLeadFrac] = leadFrac;
      v[vTop2] = top2;
      v[vLead3x3] = leadCal == 2 ? lead3x3 : NAN;
      v[vFront] = leadCal == 2 ? front : NAN;
      v[vDeep] = deep;
      v[vIhOh] = ihoh;
      v[vEtaRms] = etaRms;
      v[vPhiRms] = phiRms;
      v[vWidth] = width;
      v[vTRmsEM] = tRms[0];
      v[vTRmsOH] = tRms[2];
      v[vTLead] = tLead;
      v[vJetT] = jetT;
      v[vLeadT] = leadT;
      v[vLeadChi2] = leadChi2 > 0 ? std::log10(leadChi2) : NAN;
      v[vFlag] = flagShare;
      v[vNCl] = nCl;
      v[vClLead] = clLead;
      v[vClSum] = clSum;
      v[vNTwEM] = nTwr03[0];
      v[vNTwIH] = nTwr03[1];
      v[vNTwOH] = nTwr03[2];
      v[vTrgOwn] = trgOwn >= 0 && rawPt > 0 ? trgOwn / rawPt : NAN;
      v[vLeadOH] = leadCal == 2 ? 1 : 0;
      out.push_back(j);
    }
    printf("read %lld jets from %s (norm %.4g)\n", n, fn, norm);
    f->Close();
  }

  // ---- drawing
  TCanvas *gC = nullptr;
  std::string gPdf, gPng;
  int gPage = 0, uid = 0;
  std::vector<TObject *> keep;
  template <class T>
  T *K(T *o)
  {
    if (std::find(keep.begin(), keep.end(), (TObject *) o) == keep.end()) keep.push_back(o);
    return o;
  }
  void page(int nx, int ny)
  {
    for (auto *o : keep) delete o;
    keep.clear();
    gC->Clear();
    gC->Divide(nx, ny, 0.004, 0.004);
  }
  void flush()
  {
    gC->Print(gPdf.c_str());
    gPage++;
    if (!gPng.empty()) gC->Print(Form("%s/p%02d.png", gPng.c_str(), gPage));
  }
  TLegend *leg(double x1, double y1, double x2, double y2, double ts = 0.035)
  {
    auto *l = K(new TLegend(x1, y1, x2, y2));
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(ts);
    return l;
  }
  void label(const char *t, double x = 0.13, double y = 0.94, double sz = 0.04)
  {
    auto *l = K(new TLatex(x, y, t));
    l->SetNDC();
    l->SetTextSize(sz);
    l->Draw();
  }
  void vline(double x, double y1, double y2, int col = kGray + 1, int st = 2)
  {
    auto *l = K(new TLine(x, y1, x, y2));
    l->SetLineStyle(st);
    l->SetLineColor(col);
    l->Draw();
  }
  void hline(double y, double x1, double x2)
  {
    auto *l = K(new TLine(x1, y, x2, y));
    l->SetLineStyle(2);
    l->SetLineColor(kGray + 1);
    l->Draw();
  }
  void style(TH1 *h, int col, int ms = 20, int ls = 1)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetLineStyle(ls);
    h->SetLineWidth(2);
    h->SetMarkerStyle(ms);
    h->SetMarkerSize(0.8);
  }
  void pageText(const std::vector<std::string> &lines, double sz = 0.026)
  {
    page(1, 1);
    gC->cd(1);
    double y = 0.95;
    for (const auto &s : lines)
    {
      label(s.c_str(), 0.04, y, sz);
      y -= sz * 1.55;
    }
    flush();
  }

  // ---- ROC
  struct Roc
  {
    double auc, rej95, cut, effSim, effSimNo;
    int dir;  // +1: keep v < cut (no-d1 jets have larger v), -1: keep v > cut
    TGraph *g;
  };
  // signal = data d1 jets, background = data no-d1 jets, both in the selection sel; missing values: kept (never cut)
  Roc roc(int iv, const std::function<bool(const J &)> &sel, const std::vector<J> &sim)
  {
    std::vector<std::pair<float, int>> x;  // value, 1 = signal
    double nS = 0, nB = 0, mS = 0, mB = 0;
    for (const auto &j : gD)
    {
      if (!sel(j) || !(isSig(j) || isBkg(j))) continue;
      const bool s = isSig(j);
      (s ? nS : nB)++;
      if (!std::isfinite(j.v[iv]))
      {
        (s ? mS : mB)++;
        continue;
      }
      x.push_back({j.v[iv], s ? 1 : 0});
    }
    std::sort(x.begin(), x.end());
    // dir 0: keep v < c (the first k sorted values + missing); dir 1: keep v > c (the last k + missing). Cuts only between distinct values.
    TGraph *gg[2] = {new TGraph(), new TGraph()};
    double auc = 0, prevS = mS / nS, prevB = mB / nB;
    double best[2] = {0, 0}, bestCut[2] = {NAN, NAN};
    const int N = x.size();
    for (int dir = 0; dir < 2; dir++)
    {
      double cS = mS, cB = mB;
      for (int k = 1; k < N; k++)
      {
        const auto &p = dir == 0 ? x[k - 1] : x[N - k];
        (p.second ? cS : cB)++;
        const auto &q = dir == 0 ? x[k] : x[N - k - 1];
        const double eS = cS / nS, eB = cB / nB;
        if (p.first == q.first) continue;  // cut only between distinct values
        gg[dir]->SetPoint(gg[dir]->GetN(), eS, 1 - eB);
        if (dir == 0)
        {
          auc += (eS - prevS) * (1 - 0.5 * (eB + prevB));
          prevS = eS;
          prevB = eB;
        }
        if (eS >= 0.95 && 1 - eB > best[dir])
        {
          best[dir] = 1 - eB;
          bestCut[dir] = 0.5 * (p.first + q.first);
        }
      }
    }
    auc += (1 - prevS) * (1 - 0.5 * (1 + prevB));
    // AUC of "keep v < c"; if < 0.5 the other direction separates better
    const int d = best[0] >= best[1] ? 0 : 1;
    Roc r;
    r.auc = std::max(auc, 1 - auc);
    r.rej95 = best[d];
    r.cut = bestCut[d];
    r.dir = d == 0 ? +1 : -1;
    r.g = gg[d];
    delete gg[1 - d];
    double sA = 0, sK = 0, sNA = 0, sNK = 0;
    for (const auto &j : sim)
    {
      if (!sel(j) || (!gUseMB && j.sample == 7)) continue;
      const bool keepJ = !std::isfinite(j.v[iv]) || !std::isfinite(r.cut) || (r.dir > 0 ? j.v[iv] < r.cut : j.v[iv] > r.cut);
      sA += j.w;
      if (keepJ) sK += j.w;
      if (isBkg(j))
      {
        sNA += j.w;
        if (keepJ) sNK += j.w;
      }
    }
    r.effSim = sA > 0 ? sK / sA : NAN;
    r.effSimNo = sNA > 0 ? sNK / sNA : NAN;
    return r;
  }

  // ---- likelihood ratio: binned pdfs of each variable per raw pT bin for data d1 / no-d1 jets of even events
  const std::vector<int> kLRVars = {vOhF, vEmF, vLeadFrac, vTop2, vLead3x3, vFront, vDeep, vIhOh, vEtaRms, vPhiRms, vWidth, vTRmsOH, vTLead, vNCl, vClSum, vNTwEM, vNTwIH, vNTwOH, vTrgOwn};
  struct Pdf
  {
    double lo, hi;
    int n;
    std::vector<double> s, b;  // bin 0 = missing, 1..n, with under/overflow folded
    int bin(float v) const
    {
      if (!std::isfinite(v)) return 0;
      int i = 1 + (int) std::floor((v - lo) / (hi - lo) * n);
      return std::clamp(i, 1, n);
    }
  };
  std::vector<std::vector<Pdf>> gPdfs;  // [pb][k]
  void trainLR()
  {
    gPdfs.assign(2, {});
    for (int pb = 0; pb < 2; pb++)
    {
      for (int iv : kLRVars)
      {
        // range from the 1st / 99th percentiles of the data in this bin
        std::vector<float> xs;
        for (const auto &j : gD)
          if (j.lb() == pb && std::isfinite(j.v[iv])) xs.push_back(j.v[iv]);
        Pdf p;
        p.n = 20;
        if (xs.size() < 50)
        {
          p.lo = 0;
          p.hi = 1;
        }
        else
        {
          std::sort(xs.begin(), xs.end());
          p.lo = xs[xs.size() / 100];
          p.hi = xs[xs.size() * 99 / 100];
          if (!(p.hi > p.lo)) p.hi = p.lo + 1;
          // integer variables: one bin per value
          if (iv == vNCl || iv == vNTwEM || iv == vNTwIH || iv == vNTwOH || iv == vLeadOH)
          {
            p.lo = std::floor(p.lo) - 0.5;
            p.hi = std::ceil(p.hi) + 0.5;
            p.n = std::max(1, (int) std::lround(p.hi - p.lo));
          }
        }
        p.s.assign(p.n + 1, 0.5);  // +0.5 per bin: no empty bins
        p.b.assign(p.n + 1, 0.5);
        for (const auto &j : gD)
        {
          if (j.lb() != pb || (j.evt & 1) || !(isSig(j) || isBkg(j))) continue;
          (isSig(j) ? p.s : p.b)[p.bin(j.v[iv])] += 1;
        }
        const double ts = std::accumulate(p.s.begin(), p.s.end(), 0.0), tb = std::accumulate(p.b.begin(), p.b.end(), 0.0);
        for (auto &x : p.s) x /= ts;
        for (auto &x : p.b) x /= tb;
        gPdfs[pb].push_back(p);
      }
    }
  }
  double lrOf(const J &j)
  {
    const auto &ps = gPdfs[j.lb()];
    double s = 0;
    for (size_t k = 0; k < kLRVars.size(); k++)
    {
      const int b = ps[k].bin(j.v[kLRVars[k]]);
      s += std::log(ps[k].b[b] / ps[k].s[b]);
    }
    return s;  // large = no-d1 like
  }
  // LR cut per raw pT bin at 95% efficiency for data d1 jets of odd events
  double gLRCut[2];
  const char *kLb[2] = {"raw 10-15", "raw #geq 15"};

  // ---- spectra
  const double kBins[] = {10, 12, 14, 16, 18, 20, 23, 26, 30, 35, 40, 50, 60};
  const int kNB = sizeof(kBins) / sizeof(double) - 1;
  TH1D *spec(const char *nm, bool sim, bool cal, const std::function<bool(const J &)> &keepJ, bool withMB = gUseMB)
  {
    auto *h = new TH1D(Form("%s_%d", nm, uid++), "", kNB, kBins);
    h->Sumw2();
    h->SetDirectory(nullptr);
    for (const auto &j : sim ? gSim : gD)
    {
      if (!withMB && j.sample == 7) continue;
      if (!keepJ(j)) continue;
      h->Fill(cal ? j.calPt : j.rawPt, j.w);
    }
    return h;
  }
  // normalisation: weight of jets with calibrated pT in [lo, hi)
  double normCal(bool sim, const std::function<bool(const J &)> &keepJ, double lo = 20, double hi = 35)
  {
    double s = 0;
    for (const auto &j : sim ? gSim : gD)
      if ((gUseMB || j.sample != 7) && keepJ(j) && j.calPt >= lo && j.calPt < hi) s += j.w;
    return s;
  }
  void scaleW(TH1 *h, double n)
  {
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      const double w = h->GetBinWidth(i);
      h->SetBinContent(i, h->GetBinContent(i) / w / n);
      h->SetBinError(i, h->GetBinError(i) / w / n);
    }
  }
  TH1D *rebinTruth(TH1 *t)
  {
    auto *h = new TH1D(Form("tr_%d", uid++), "", kNB, kBins);
    h->Sumw2();
    h->SetDirectory(nullptr);
    for (int i = 1; i <= t->GetNbinsX(); i++)
    {
      const double x = t->GetBinCenter(i);
      const int b = h->FindFixBin(x);
      if (b < 1 || b > kNB) continue;
      h->SetBinContent(b, h->GetBinContent(b) + t->GetBinContent(i));
      h->SetBinError(b, std::hypot(h->GetBinError(b), t->GetBinError(i)));
    }
    return h;
  }
  double integ(TH1 *t, double lo, double hi)
  {
    return t->Integral(t->FindFixBin(lo + 1e-4), t->FindFixBin(hi - 1e-4));
  }
  TH1D *hDiv(TH1 *a, TH1 *b)
  {
    auto *r = (TH1D *) a->Clone(Form("r_%d", uid++));
    r->SetDirectory(nullptr);
    r->Divide(b);
    return r;
  }
}  // namespace

void v18_calo(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged", const char *pdf = "v18_calo.pdf", const char *pngDir = "")
{
  gStyle->SetOptStat(0);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetPadRightMargin(0.05);
  TH1::AddDirectory(false);
  gPdf = pdf;
  gPng = pngDir;
  readTree(Form("%s/data_Jet10MBD_ana581.root", dir), 0, 1, gD);
  // sim: tree weight w = cross section; divide by the sample's processed events. Truth spectra summed the same way.
  TH1 *tSpec[2] = {nullptr, nullptr};  // truth jets: 0 every event after the sample cuts, 1 selected events
  const char *sn[7] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"};
  for (int s = 0; s < 7; s++)
  {
    const char *fn = Form("%s/simPoly_%s_nopileup.root", dir, sn[s]);
    auto *f = TFile::Open(fn);
    const double nEv = ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    auto *ts = (TH2 *) f->Get("h17_truthSpec");
    for (int k = 0; k < 2; k++)
    {
      auto *p = ts->ProjectionX(Form("ts%d_%d", k, s), k + 1, k + 1, "e");
      p->SetDirectory(nullptr);
      if (!tSpec[k])
      {
        tSpec[k] = (TH1 *) p->Clone(Form("tSpec%d", k));
        tSpec[k]->SetDirectory(nullptr);
        tSpec[k]->Reset();
      }
      if (s < 6 || gUseMB) tSpec[k]->Add(p, 1.0 / nEv);  // v18: MB included by default (full 10M-event MB sample)
      delete p;
    }
    f->Close();
    readTree(fn, s + 1, 1.0 / nEv, gSim);
  }
  printf("data jets %zu, sim jets %zu\n", gD.size(), gSim.size());

  gC = new TCanvas("c", "", 1500, 800);
  gC->Print(Form("%s[", pdf));
  pageText({"trackCaloQA v17, tree part (macros/v17_calo.C): calo-side identification of the no-Si jets (B5), spectra vs truth (B6)",
            "Selected jets, raw p_{T} #geq 10 GeV. Data Jet10 + MBD ana581; sim PYTHIA jet10-50 (MB: full 10M events, included unless gUseMB = false), no pile-up, weighted by #sigma / N_{events}.",
            "d1: crossing-0 Si seed p_{T} > 0.5 in R 0.4 (the v16 class). d2: vertex TPC seed paired at crossing 0. d3: crossing-0 track with MVTX.",
            "B5: per calo variable, signal = data d1 jets, background = data no-d1 jets, or jets lacking d1 AND d2 (no charged). Cut at 95% d1 eff.: rejection,",
            "  and the efficiency of the same cut for sim jets. A binned likelihood ratio of 19 calo variables (raw 10-15 and #geq 15), d1 vs no-charged,",
            "  is trained on even and tested on odd event numbers. Missing values (e.g. no OHCal lead tower) have their own bin.",
            "B6: raw and calibrated (data JES on both) spectra for the selections, normalised to the jets with calibrated p_{T} 20-35 GeV.",
            "  Truth = all R 0.4 truth jets |#eta| < 1.1 in the selected sim events (also every event), normalised at truth p_{T} 20-35.",
            "  Trigger: the emulated Jet10 turn-on in sim (event-max patch above the data threshold) is marked where it reaches 95%."});

  // =============== B5: single-variable ROC ===============
  for (int tg = 0; tg < 2; tg++)
  for (int pr = 0; pr < 2; pr++)
  {
    gTarget = tg;
    auto sel = [pr](const J &j) { return pr == 0 ? j.pb() == 0 : (j.pb() == 1 || j.pb() == 2); };
    printf("\n== B5 ROC %s: data d1 (signal) vs data %s (background) ==\n", pr == 0 ? "raw 10-15" : "raw 15-30", kTgt[tg]);
    std::vector<std::pair<double, int>> order;
    std::vector<Roc> rs(NV);
    for (int iv = 0; iv < NV; iv++)
    {
      rs[iv] = roc(iv, sel, gSim);
      order.push_back({-rs[iv].rej95, iv});
    }
    std::sort(order.begin(), order.end());
    std::vector<std::string> lines = {Form("B5 single calo variables, %s: rejection of data %s jets at 95%% data-d1 efficiency", pr == 0 ? "raw 10-15" : "raw 15-30", kTgt[tg]),
                                      Form("variable | AUC | %s rejected | cut | sim jets kept (jet samples) | sim %s kept", kTgt[tg], kTgt[tg])};
    for (auto &[r, iv] : order)
    {
      const Roc &x = rs[iv];
      printf("  %-36s AUC %.3f  rej@95 %.3f  cut %s %.3g  sim eff %.3f  sim target eff %.3f\n", kVN[iv], x.auc, x.rej95, x.dir > 0 ? "<" : ">", x.cut, x.effSim, x.effSimNo);
      lines.push_back(Form("%s | %.3f | %.3f | keep %s %.3g | %.3f | %.3f", kVN[iv], x.auc, x.rej95, x.dir > 0 ? "<" : ">", x.cut, x.effSim, x.effSimNo));
    }
    pageText(lines, 0.022);
    page(1, 1);
    gC->cd(1);
    auto *fr = K(new TH1D(Form("fr%d_%d", tg, pr), Form(";data d1 efficiency;data %s rejection", kTgt[tg]), 10, 0, 1));
    fr->SetMaximum(1);
    fr->SetMinimum(0);
    fr->Draw();
    auto *l = leg(0.15, 0.15, 0.55, 0.5, 0.03);
    const int cols[8] = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kGray + 2, kViolet + 1};
    for (int k = 0; k < 8; k++)
    {
      auto *g = K(rs[order[k].second].g);
      g->SetLineColor(cols[k]);
      g->SetLineWidth(2);
      g->Draw("l");
      l->AddEntry(g, Form("%s (AUC %.2f)", kVN[order[k].second], rs[order[k].second].auc), "l");
    }
    vline(0.95, 0, 1);
    l->Draw();
    label(Form("%s, target %s: ROC of the 8 best single calo variables", pr == 0 ? "raw 10-15" : "raw 15-30", kTgt[tg]));
    flush();
    for (int iv = 0; iv < NV; iv++)
      if (rs[iv].g && std::find_if(order.begin(), order.begin() + 8, [&](auto &o) { return o.second == iv; }) == order.begin() + 8) delete rs[iv].g;
  }

  // =============== B5: likelihood ratio ===============
  gTarget = 1;  // trained on d1 jets vs jets lacking d1 and d2
  trainLR();
  for (auto &j : gD) j.lr = lrOf(j);
  for (auto &j : gSim) j.lr = lrOf(j);
  printf("\n== B5 likelihood ratio, d1 vs %s (trained on even events, tested on odd) ==\n", kTgt[1]);
  std::vector<std::string> lrLines = {Form("B5 combined: binned likelihood ratio of 19 calo variables, d1 jets vs %s jets (test = odd events)", kTgt[1]),
                                      "raw bin | AUC (test) | data no-d1&no-d2 rejected @95% d1 | data no-d1 rejected | LR cut | sim jets kept | sim no-d1&no-d2 kept"};
  page(2, 1);
  for (int lb = 0; lb < 2; lb++)
  {
    std::vector<std::pair<double, int>> x;
    double nS = 0, nB = 0, nN = 0;
    for (const auto &j : gD)
      if (j.lb() == lb && (j.evt & 1) && (isSig(j) || isBkg(j)))
      {
        x.push_back({j.lr, isSig(j) ? 1 : 0});
        (isSig(j) ? nS : nB)++;
      }
    std::sort(x.begin(), x.end());
    double cS = 0, cB = 0, auc = 0, pS = 0, pB = 0, cut = 1e9, rej = 0;
    for (size_t k = 0; k < x.size(); k++)
    {
      (x[k].second ? cS : cB)++;
      if (k + 1 < x.size() && x[k + 1].first == x[k].first) continue;
      const double eS = cS / nS, eB = cB / nB;
      auc += (eS - pS) * (1 - 0.5 * (eB + pB));
      pS = eS;
      pB = eB;
      if (eS >= 0.95 && cut > 1e8)
      {
        cut = x[k].first + 1e-9;
        rej = 1 - eB;
      }
    }
    gLRCut[lb] = cut;
    // all no-d1 jets (odd events) rejected by the same cut
    double rejNo = 0;
    for (const auto &j : gD)
      if (j.lb() == lb && (j.evt & 1) && !j.has(0))
      {
        nN++;
        if (j.lr >= cut) rejNo++;
      }
    double sA = 0, sK = 0, sNA = 0, sNK = 0;
    for (const auto &j : gSim)
    {
      if (j.lb() != lb || j.sample == 7) continue;
      const bool k = j.lr < cut;
      sA += j.w;
      if (k) sK += j.w;
      if (isBkg(j))
      {
        sNA += j.w;
        if (k) sNK += j.w;
      }
    }
    printf("  %s: AUC %.3f  rej@95 %.3f  all no-d1 rej %.3f  cut %.3f  sim eff %.3f  sim no-d1&no-d2 eff %.3f\n", kLb[lb], auc, rej, rejNo / nN, cut, sK / sA, sNK / sNA);
    lrLines.push_back(Form("%s | %.3f | %.3f | %.3f | %.2f | %.3f | %.3f", kLb[lb], auc, rej, rejNo / nN, cut, sK / sA, sNK / sNA));
    gC->cd(lb + 1);
    TH1D *h[4];
    const char *hn[4] = {"data d1 (odd)", "data no-d1 & no-d2 (odd)", "sim d1", "sim no-d1 & no-d2"};
    for (int q = 0; q < 4; q++)
    {
      h[q] = K(new TH1D(Form("lr%d_%d", lb, q), ";log likelihood ratio (no-charged / d1);fraction of jets", 60, -15, 15));
      h[q]->Sumw2();
      style(h[q], q % 2 == 0 ? kAzure + 2 : kRed + 1, q < 2 ? 20 : 24, q < 2 ? 1 : 2);
    }
    for (const auto &j : gD)
      if (j.lb() == lb && (j.evt & 1) && (isSig(j) || isBkg(j))) h[isSig(j) ? 0 : 1]->Fill(std::clamp(j.lr, -14.99f, 14.99f));
    for (const auto &j : gSim)
      if (j.lb() == lb && j.sample != 7 && (isSig(j) || isBkg(j))) h[isSig(j) ? 2 : 3]->Fill(std::clamp(j.lr, -14.99f, 14.99f), j.w);
    double mx = 0;
    for (auto *q : h)
    {
      if (q->Integral() > 0) q->Scale(1.0 / q->Integral());
      mx = std::max(mx, q->GetMaximum());
    }
    for (int q = 0; q < 4; q++) h[q]->Draw(q ? "hist same" : "hist");
    h[0]->SetMaximum(1.3 * mx);
    vline(cut, 0, 1.2 * mx, kBlack);
    auto *l = leg(0.6, 0.62, 0.93, 0.88);
    for (int q = 0; q < 4; q++) l->AddEntry(h[q], hn[q], "l");
    l->Draw();
    label(Form("%s: AUC %.2f, rejects %.0f%% of no-charged at 95%% d1 (sim keeps %.0f%%)", kLb[lb], auc, 100 * rej, 100 * sK / sA), 0.13, 0.94, 0.035);
  }
  flush();
  pageText(lrLines);

  // =============== B6: spectra ===============
  // trigger: data threshold on the event-max patch = 1st percentile of data trgMax; sim turn-on vs calibrated pT
  double thr = 10;
  {
    std::vector<float> m;
    for (const auto &j : gD)
      if (j.trgMax > 0) m.push_back(j.trgMax);
    std::sort(m.begin(), m.end());
    if (!m.empty()) thr = m[m.size() / 100];
  }
  double pt95 = NAN;
  {
    auto *a = new TH1D("ta", "", kNB, kBins), *p = new TH1D("tp", "", kNB, kBins);
    for (const auto &j : gSim)
    {
      a->Fill(j.calPt, j.w);
      if (j.trgMax >= thr) p->Fill(j.calPt, j.w);
    }
    printf("\n== trigger: data event-max patch 1st percentile %.2f GeV; sim efficiency vs calibrated pT:", thr);
    for (int i = 1; i <= kNB; i++)
    {
      const double e = a->GetBinContent(i) > 0 ? p->GetBinContent(i) / a->GetBinContent(i) : 0;
      printf(" %.0f:%.3f", kBins[i - 1], e);
      if (!std::isfinite(pt95) && e >= 0.95) pt95 = kBins[i - 1];
    }
    printf("\n   95%% reached at calibrated %.0f GeV\n", pt95);
    delete a;
    delete p;
  }

  struct Sel
  {
    const char *name;
    std::function<bool(const J &)> f;
    int col;
  };
  std::vector<Sel> sels = {{"all jets", [](const J &) { return true; }, kBlack},
                           {"d1 required", [](const J &j) { return j.has(0); }, kRed + 1},
                           {"d2 required", [](const J &j) { return j.has(1); }, kOrange + 7},
                           {"d3 required", [](const J &j) { return j.has(2); }, kGreen + 2},
                           {"d1 or d2", [](const J &j) { return j.has(0) || j.has(1); }, kMagenta + 1},
                           {"calo LR cut", [](const J &j) { return j.lr < gLRCut[j.lb()]; }, kBlue + 1}};
  auto *tSel = rebinTruth(tSpec[1]), *tAll = rebinTruth(tSpec[0]);
  const double tN = integ(tSel, 20, 35), tNA = integ(tAll, 20, 35);
  scaleW(tSel, tN);
  scaleW(tAll, tNA);
  style(tSel, kGreen + 3, 1, 1);
  style(tAll, kGreen + 3, 1, 3);
  // per selection: raw and calibrated spectra + ratios
  std::vector<TH1D *> rDT(sels.size()), rST(sels.size()), rDS(sels.size()), rDSraw(sels.size()), fKeepD(sels.size()), fKeepS(sels.size());
  for (size_t is = 0; is < sels.size(); is++)
  {
    const auto &S = sels[is];
    printf("\n== B6 %s ==\n", S.name);
    page(2, 2);
    TH1D *hd[2], *hs[2];
    for (int cal = 0; cal < 2; cal++)
    {
      hd[cal] = spec("d", false, cal, S.f);
      hs[cal] = spec("s", true, cal, S.f);
      scaleW(hd[cal], normCal(false, S.f));
      scaleW(hs[cal], normCal(true, S.f));
      style(hd[cal], kBlack, 20);
      style(hs[cal], kRed + 1, 24, 2);
      gC->cd(1 + cal);
      gPad->SetLogy();
      K(hd[cal]);
      K(hs[cal]);
      hd[cal]->SetTitle(Form(";%s jet p_{T} [GeV];dN/dp_{T}, normalised at cal. 20-35 GeV", cal ? "calibrated (data JES)" : "raw"));
      hd[cal]->SetMinimum(1e-4);
      hd[cal]->SetMaximum(5);
      hd[cal]->Draw("p e");
      hs[cal]->Draw("hist e same");
      tSel->Draw("hist same");
      tAll->Draw("hist same");
      if (cal && std::isfinite(pt95)) vline(pt95, 1e-4, 5, kMagenta + 1);
      auto *l = leg(0.5, 0.62, 0.93, 0.88);
      l->AddEntry(hd[cal], "data", "p");
      l->AddEntry(hs[cal], "sim (jet samples)", "l");
      l->AddEntry(tSel, "truth, selected events (vs truth p_{T})", "l");
      l->AddEntry(tAll, "truth, every event", "l");
      l->Draw();
      label(Form("%s, %s", S.name, cal ? "calibrated" : "raw"));
      gC->cd(3 + cal);
      auto *a = K(hDiv(hd[cal], tSel)), *b = K(hDiv(hs[cal], tSel)), *c = K(hDiv(hd[cal], hs[cal]));
      style(a, kBlack, 20);
      style(b, kRed + 1, 24, 2);
      style(c, kBlue + 1, 21);
      a->SetTitle(Form(";%s jet p_{T} [GeV];ratio", cal ? "calibrated" : "raw"));
      a->SetMinimum(0);
      a->SetMaximum(cal ? 2.5 : 6);
      a->Draw("p e");
      b->Draw("p e same");
      c->Draw("p e same");
      hline(1, kBins[0], kBins[kNB]);
      if (cal && std::isfinite(pt95)) vline(pt95, 0, 2.5, kMagenta + 1);
      auto *l2 = leg(0.5, 0.7, 0.93, 0.88);
      l2->AddEntry(a, "data / truth", "p");
      l2->AddEntry(b, "sim / truth", "p");
      l2->AddEntry(c, "data / sim", "p");
      l2->Draw();
      printf("%s: bin | data/truth | sim/truth | data/sim\n", cal ? "calibrated" : "raw");
      for (int i = 1; i <= kNB; i++)
        printf("   %4.0f-%-4.0f  %6.3f  %6.3f  %6.3f +- %.3f\n", kBins[i - 1], kBins[i], a->GetBinContent(i), b->GetBinContent(i), c->GetBinContent(i), c->GetBinError(i));
      if (cal)
      {
        rDT[is] = (TH1D *) a->Clone(Form("rdt%zu", is));
        rST[is] = (TH1D *) b->Clone(Form("rst%zu", is));
        rDS[is] = (TH1D *) c->Clone(Form("rds%zu", is));
      }
      else
        rDSraw[is] = (TH1D *) c->Clone(Form("rdsr%zu", is));
    }
    // normalisation stability: data/sim at calibrated 15-20 with norm at 15-25
    {
      auto *d = spec("dn", false, true, S.f), *s = spec("sn", true, true, S.f);
      scaleW(d, normCal(false, S.f, 15, 25));
      scaleW(s, normCal(true, S.f, 15, 25));
      printf("norm at cal 15-25: data/sim cal 10-12 %.3f, 12-14 %.3f, 14-16 %.3f, 30-35 %.3f\n", d->GetBinContent(1) / s->GetBinContent(1), d->GetBinContent(2) / s->GetBinContent(2),
             d->GetBinContent(3) / s->GetBinContent(3), d->GetBinContent(9) / s->GetBinContent(9));
      delete d;
      delete s;
    }
    flush();
    // fraction of jets kept vs raw pT
    auto *ad = spec("ad", false, false, sels[0].f), *kd = spec("kd", false, false, S.f);
    auto *as = spec("as", true, false, sels[0].f, false), *ks = spec("ks", true, false, S.f, false);
    fKeepD[is] = hDiv(kd, ad);
    fKeepS[is] = hDiv(ks, as);
    delete ad;
    delete kd;
    delete as;
    delete ks;
  }
  // overview of the selections: calibrated data / sim and data / truth, kept fractions
  page(2, 2);
  const char *ovT[4] = {"calibrated data / sim", "calibrated data / truth (sim / truth dashed)", "fraction of data jets kept", "fraction of sim jets kept (jet samples)"};
  for (int q = 0; q < 4; q++)
  {
    gC->cd(q + 1);
    auto *l = leg(0.5, 0.6, 0.93, 0.88);
    for (size_t is = 0; is < sels.size(); is++)
    {
      TH1D *h = q == 0 ? rDS[is] : q == 1 ? rDT[is] : q == 2 ? fKeepD[is] : fKeepS[is];
      K(h);
      style(h, sels[is].col, 20 + (int) is);
      h->SetTitle(Form(";%s jet p_{T} [GeV];%s", q < 2 ? "calibrated" : "raw", ovT[q]));
      h->SetMinimum(q < 2 ? 0 : 0.5);
      h->SetMaximum(q < 2 ? 2.5 : 1.05);
      h->Draw(is ? "p e same" : "p e");
      if (q == 1)
      {
        K(rST[is]);
        style(rST[is], sels[is].col, 1, 2);
        rST[is]->Draw("hist same");
      }
      l->AddEntry(h, sels[is].name, "p");
    }
    hline(1, kBins[0], kBins[kNB]);
    if (q < 2 && std::isfinite(pt95)) vline(pt95, 0, 2.5, kMagenta + 1);
    l->Draw();
    label(ovT[q]);
  }
  flush();
  printf("\n== kept fractions (raw pT bins) ==\n");
  for (size_t is = 0; is < sels.size(); is++)
  {
    printf("%-12s data:", sels[is].name);
    for (int i = 1; i <= 8; i++) printf(" %.3f", fKeepD[is]->GetBinContent(i));
    printf("\n%-12s sim :", "");
    for (int i = 1; i <= 8; i++) printf(" %.3f", fKeepS[is]->GetBinContent(i));
    printf("\n");
  }
  // matched truth: which truth jets the selections remove (sim, jet samples + MB)
  page(2, 1);
  gC->cd(1);
  {
    auto *l = leg(0.45, 0.15, 0.93, 0.45);
    TH1D *base = nullptr;
    for (size_t is = 0; is < sels.size(); is++)
    {
      auto *h = K(new TH1D(Form("mt%zu", is), ";matched truth jet p_{T} [GeV];fraction of matched jets kept", kNB, kBins));
      h->Sumw2();
      for (const auto &j : gSim)
        if (j.tPt > 0 && sels[is].f(j)) h->Fill(j.tPt, j.w);
      if (is == 0)
      {
        base = (TH1D *) h->Clone("mtbase");
        base->SetDirectory(nullptr);
        continue;
      }
      h->Divide(base);
      style(h, sels[is].col, 20 + (int) is);
      h->SetMinimum(0.5);
      h->SetMaximum(1.05);
      h->Draw(is == 1 ? "p e" : "p e same");
      l->AddEntry(h, sels[is].name, "p");
      printf("matched truth kept %-12s:", sels[is].name);
      for (int i = 1; i <= kNB; i++) printf(" %.0f:%.3f", kBins[i - 1], h->GetBinContent(i));
      printf("\n");
    }
    l->Draw();
    label("sim: truth jets matched (#DeltaR < 0.3) to selected reco jets");
    delete base;
  }
  // per-jet all-cut track count data / sim vs raw pT, per selection
  gC->cd(2);
  {
    auto *l = leg(0.45, 0.15, 0.93, 0.45);
    for (size_t is = 0; is < sels.size(); is++)
    {
      double sd[kNB] = {0}, nd[kNB] = {0}, ss[kNB] = {0}, ns[kNB] = {0}, s2d[kNB] = {0};
      for (const auto &j : gD)
      {
        if (!sels[is].f(j)) continue;
        const int b = std::upper_bound(kBins, kBins + kNB + 1, j.rawPt) - kBins - 1;
        if (b < 0 || b >= kNB) continue;
        sd[b] += j.nTrk;
        s2d[b] += j.nTrk * j.nTrk;
        nd[b]++;
      }
      for (const auto &j : gSim)
      {
        if (!sels[is].f(j) || (!gUseMB && j.sample == 7)) continue;
        const int b = std::upper_bound(kBins, kBins + kNB + 1, j.rawPt) - kBins - 1;
        if (b < 0 || b >= kNB) continue;
        ss[b] += j.w * j.nTrk;
        ns[b] += j.w;
      }
      auto *h = K(new TH1D(Form("trk%zu", is), ";raw jet p_{T} [GeV];<all-cut tracks> data / sim", kNB, kBins));
      printf("tracks data/sim %-12s:", sels[is].name);
      for (int b = 0; b < kNB; b++)
      {
        if (nd[b] < 5 || ns[b] <= 0) continue;
        const double md = sd[b] / nd[b], ms = ss[b] / ns[b];
        const double ed = std::sqrt(std::max(0.0, s2d[b] / nd[b] - md * md) / nd[b]);
        h->SetBinContent(b + 1, md / ms);
        h->SetBinError(b + 1, ed / ms);
        printf(" %.0f:%.3f", kBins[b], md / ms);
      }
      printf("\n");
      style(h, sels[is].col, 20 + (int) is);
      h->SetMinimum(0.5);
      h->SetMaximum(1.3);
      h->Draw(is ? "p e same" : "p e");
      l->AddEntry(h, sels[is].name, "p");
    }
    hline(1, kBins[0], kBins[kNB]);
    l->Draw();
    label("all-cut tracks p_{T} > 0.5 per jet, data / sim (jet samples)");
  }
  flush();
  gC->Print(Form("%s]", pdf));
}
