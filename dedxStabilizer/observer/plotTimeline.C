// plotTimeline.C - dE/dx peak of pions and protons in every sampled segment of every run, relative to the reference
// runs: before the time correction, after a single gain factor per segment, and after gain + offset (the values
// DedxStabilizer applies). One strip, p+p runs then O+O runs.
//
//   root -b -q -l 'plotTimeline.C+("<pp table>","<pp sum2 dirs>","<O+O table>","<O+O sum2 dirs>","<out base>","ana591",5.0)'
//   (sum2 dirs comma-separated; leave the O+O pair empty for one system)
//
// Inputs per system: the calibration table (TTree segs: run seg g_s delta_s flag; TNamed reference) and the observer
// summaries it was made from (sum2_*.root, TTree pts: run seg sp bin r er emean; peak M = r * emean).
// Outlier points are dropped exactly as makeDedxTable does (outlierCut robust sigmas from the rolling median of +-10 sampled
// segments of the same run, species and bin; 0 = off): the plot shows the points the table was fitted to.
// Reference per (species, p bin) = median over the reference runs' segments.
// Shown: pions 0.40-0.50 GeV/c (sp 0, bin 3), protons 0.45-0.50 GeV/c (sp 2, bin 1).
// Gain only: per segment a fit M = g0 * M_ref through the origin over all pion and proton bins (0.5% floor per point),
//   averaged over +-3 sampled segments of the same run, as the table smooths g and delta.
// Gain + offset: (M - delta_s) / g_s with the table's values.
// Grey: runs with no calibrated segment (rate limit, fit quality or excluded). Light blue: O+O.
// Each series is drawn as steps (one per sampled segment), broken between runs; with smooth > 0 each step is the
// weighted mean over +-smooth sampled segments of the same run (the quoted spreads are of single segments). Writes <out base>.pdf and .png.
#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TError.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace timeline
{
  bool inRuns(const std::string &spec, int run)  // "79509-79516" or "82630,82640-82642"
  {
    std::stringstream ss(spec);
    for (std::string t; std::getline(ss, t, ',');)
    {
      const auto d = t.find('-');
      const int a = std::stoi(t.substr(0, d)), b = d == std::string::npos ? a : std::stoi(t.substr(d + 1));
      if (run >= a && run <= b) return true;
    }
    return false;
  }
  // robust spread: interquartile range / 1.349 (= sigma for a Gaussian); a few % of single-segment proton peak estimates
  // fail (far off, small error) and would dominate a plain rms - the table's outlier cut drops them, the plot shows them
  double spread(std::vector<double> v)
  {
    if (v.size() < 4) return NAN;
    std::sort(v.begin(), v.end());
    return (v[(3 * v.size()) / 4] - v[v.size() / 4]) / 1.349;
  }

  struct Seg
  {
    int run = 0, seg = 0, flag = -1;
    double g = NAN, d = NAN, g0 = NAN, g0s = NAN;
    std::map<int, std::pair<double, double>> pts;  // sp*10+bin -> (M, error of M)
  };
  struct Sys
  {
    std::string label, refRuns;
    std::vector<Seg> segs;  // run/segment order, only segments in the table with summaries
    std::map<int, double> ref;
    size_t nFiles = 0;
  };

  bool load(Sys &S, const char *table, const char *sum2Dirs, double outlierCut)
  {
    TFile ft(table);
    auto *segs = (TTree *) ft.Get("segs");
    auto *refN = (TNamed *) ft.Get("reference");
    if (!segs || !refN)
    {
      std::printf("plotTimeline: %s has no segs tree or reference\n", table);
      return false;
    }
    S.refRuns = refN->GetTitle();
    if (S.refRuns.rfind("runs ", 0) == 0) S.refRuns = S.refRuns.substr(5);
    int run = 0, seg = 0, flag = 0;
    double gs = 0, ds = 0;
    segs->SetBranchAddress("run", &run);
    segs->SetBranchAddress("seg", &seg);
    segs->SetBranchAddress("flag", &flag);
    segs->SetBranchAddress("g_s", &gs);
    segs->SetBranchAddress("delta_s", &ds);
    std::map<std::pair<int, int>, Seg> T;
    for (Long64_t i = 0; i < segs->GetEntries(); ++i)
    {
      segs->GetEntry(i);
      Seg &s = T[{run, seg}];
      s.run = run;
      s.seg = seg;
      s.flag = flag;
      s.g = gs;
      s.d = ds;
    }
    std::stringstream ss(sum2Dirs);
    for (std::string dir; std::getline(ss, dir, ',');)
    {
      void *dd = gSystem->OpenDirectory(dir.c_str());
      if (!dd) continue;
      std::vector<std::string> files;
      while (const char *e = gSystem->GetDirEntry(dd))
      {
        const std::string n = e;
        if (n.rfind("sum2_", 0) == 0 && n.size() > 5 && n.substr(n.size() - 5) == ".root") files.push_back(dir + "/" + n);
      }
      gSystem->FreeDirectory(dd);
      for (auto &fn : files)
      {
        TFile f(fn.c_str());
        auto *t = (TTree *) f.Get("pts");
        if (!t) continue;
        ++S.nFiles;
        int r2 = 0, s2 = 0, sp = 0, bin = 0;
        double r = 0, er = 0, em = 0;
        t->SetBranchAddress("run", &r2);
        t->SetBranchAddress("seg", &s2);
        t->SetBranchAddress("sp", &sp);
        t->SetBranchAddress("bin", &bin);
        t->SetBranchAddress("r", &r);
        t->SetBranchAddress("er", &er);
        t->SetBranchAddress("emean", &em);
        for (Long64_t i = 0; i < t->GetEntries(); ++i)
        {
          t->GetEntry(i);
          if ((sp != 0 && sp != 2) || !std::isfinite(r) || r <= 0 || !std::isfinite(er) || er <= 0) continue;
          auto it = T.find({r2, s2});
          if (it != T.end()) it->second.pts[sp * 10 + bin] = {r * em, er * em};
        }
      }
    }
    for (auto &[k, s] : T)
      if (!s.pts.empty()) S.segs.push_back(s);
    // outliers: as makeDedxTable
    long nAll = 0, nCut = 0;
    if (outlierCut > 0)
    {
      std::map<std::pair<int, int>, std::vector<size_t>> grp;  // (run, key) -> segment indices in order
      for (size_t i = 0; i < S.segs.size(); ++i)
        for (auto &[k, p] : S.segs[i].pts) grp[{S.segs[i].run, k}].push_back(i);
      std::vector<std::pair<size_t, int>> drop;
      for (auto &[key, v] : grp)
      {
        const size_t n = v.size();
        nAll += n;
        if (n < 20) continue;
        auto val = [&](size_t j) { return S.segs[v[j]].pts.at(key.second); };
        std::vector<double> pull(n);
        for (size_t i = 0; i < n; ++i)
        {
          std::vector<double> w;
          for (size_t j = (i >= 10 ? i - 10 : 0); j <= std::min(n - 1, i + 10); ++j) w.push_back(val(j).first);
          std::nth_element(w.begin(), w.begin() + w.size() / 2, w.end());
          const auto p = val(i);
          pull[i] = (p.first - w[w.size() / 2]) / std::hypot(p.second, 0.005 * p.first);
        }
        std::vector<double> sp = pull;
        std::sort(sp.begin(), sp.end());
        const double rs = std::max(1.0, (sp[3 * n / 4] - sp[n / 4]) / 1.349);
        for (size_t i = 0; i < n; ++i)
          if (std::abs(pull[i]) > outlierCut * rs) drop.push_back({v[i], key.second});
      }
      for (auto &[i, k] : drop) S.segs[i].pts.erase(k);
      nCut = drop.size();
    }
    // reference: median over the reference runs' segments, per (species, bin)
    std::map<int, std::vector<double>> v;
    for (auto &s : S.segs)
      if (inRuns(S.refRuns, s.run))
        for (auto &[k, p] : s.pts) v[k].push_back(p.first);
    for (auto &[k, vv] : v)
      if (vv.size() >= 10)
      {
        std::sort(vv.begin(), vv.end());
        S.ref[k] = vv[vv.size() / 2];
      }
    // gain only: weighted fit through the origin, then +-3 sampled segments of the same run
    for (auto &s : S.segs)
    {
      double sxy = 0, sxx = 0;
      for (auto &[k, p] : s.pts)
      {
        auto it = S.ref.find(k);
        if (it == S.ref.end()) continue;
        const double e2 = p.second * p.second + std::pow(0.005 * p.first, 2), x = it->second;
        sxy += x * p.first / e2;
        sxx += x * x / e2;
      }
      if (sxx > 0) s.g0 = sxy / sxx;
    }
    for (size_t i = 0; i < S.segs.size(); ++i)
    {
      double a = 0;
      int n = 0;
      for (int j = -3; j <= 3; ++j)
      {
        const long k = (long) i + j;
        if (k < 0 || k >= (long) S.segs.size() || S.segs[k].run != S.segs[i].run || !std::isfinite(S.segs[k].g0)) continue;
        a += S.segs[k].g0;
        ++n;
      }
      if (n) S.segs[i].g0s = a / n;
    }
    std::printf("plotTimeline %s: %zu summary files, %zu segments, reference runs %s, %zu reference bins, outlier points dropped %ld of %ld\n",
                S.label.c_str(), S.nFiles, S.segs.size(), S.refRuns.c_str(), S.ref.size(), nCut, nAll);
    return true;
  }
}  // namespace timeline

void plotTimeline(const char *tablePP, const char *sum2PP, const char *tableOO, const char *sum2OO, const char *outBase, const char *prod = "ana591",
                  double outlierCut = 5.0, int smooth = 3)
{
  using namespace timeline;
  gStyle->SetOptStat(0);
  gErrorIgnoreLevel = kWarning;
  std::vector<Sys> S;
  for (int k = 0; k < 2; ++k)
  {
    const char *t = k ? tableOO : tablePP, *d = k ? sum2OO : sum2PP;
    if (!t || !*t) continue;
    Sys s;
    s.label = k ? "O+O" : "p+p";
    if (!load(s, t, d, outlierCut)) return;
    S.push_back(std::move(s));
  }
  if (S.empty()) return;

  // one x axis: segments of all systems in order
  const int kKey[2] = {3, 21};  // pion bin 3 (0.40-0.50), proton bin 1 (0.45-0.50)
  struct Pt
  {
    double x, v[3][2], w[2];
    bool ok;
    int run;
  };
  std::vector<Pt> P;
  std::map<int, std::pair<int, int>> runRange;
  std::map<int, bool> runOk;
  std::vector<std::pair<int, int>> sysRange;
  std::vector<double> spr[2][2];  // [before/after][species], calibrated segments
  int x = 0;
  for (auto &s : S)
  {
    const int x0 = x;
    for (auto &g : s.segs)
    {
      Pt p{(double) x, {}, {0, 0}, g.flag == 0, g.run};
      for (int sp = 0; sp < 2; ++sp)
      {
        auto it = g.pts.find(kKey[sp]);
        auto ir = s.ref.find(kKey[sp]);
        const bool have = it != g.pts.end() && ir != s.ref.end();
        const double m = have ? it->second.first : NAN, m0 = have ? ir->second : NAN;
        p.v[0][sp] = m / m0;
        p.w[sp] = have ? 1. / std::pow(std::hypot(it->second.second, 0.005 * m), 2) : 0;
        p.v[1][sp] = m / g.g0s / m0;
        p.v[2][sp] = (m - g.d) / g.g / m0;
        if (p.ok && have)
        {
          spr[0][sp].push_back(p.v[0][sp]);
          spr[1][sp].push_back(p.v[2][sp]);
        }
      }
      if (!runRange.count(g.run)) runRange[g.run] = {x, x};
      runRange[g.run].second = x;
      runOk[g.run] = runOk[g.run] || g.flag == 0;
      P.push_back(p);
      ++x;
    }
    sysRange.push_back({x0, x - 1});
  }
  // drawn: weighted mean over +-smooth sampled segments of the same run (the table's g, delta are such means too);
  // the spreads above are of single segments
  std::vector<Pt> D = P;
  if (smooth > 0)
    for (size_t i = 0; i < P.size(); ++i)
      for (int m = 0; m < 3; ++m)
        for (int sp = 0; sp < 2; ++sp)
        {
          double sw = 0, swv = 0;
          for (int j = -smooth; j <= smooth; ++j)
          {
            const long k = (long) i + j;
            if (k < 0 || k >= (long) P.size() || P[k].run != P[i].run || !std::isfinite(P[k].v[m][sp])) continue;
            sw += P[k].w[sp];
            swv += P[k].w[sp] * P[k].v[m][sp];
          }
          D[i].v[m][sp] = std::isfinite(P[i].v[m][sp]) && sw > 0 ? swv / sw : NAN;
        }
  std::printf("plotTimeline: calibrated segments, spread (IQR/1.349): pion %.2f%% -> %.2f%%, proton %.2f%% -> %.2f%%\n", 100 * spread(spr[0][0]),
              100 * spread(spr[1][0]), 100 * spread(spr[0][1]), 100 * spread(spr[1][1]));

  const double xMax = x, yLo = 0.85, yHi = 1.12;
  TCanvas c("cT", "", 2000, 1300);
  std::string refs;
  for (auto &s : S) refs += (refs.empty() ? "" : ", ") + s.label + " " + s.refRuns;
  const std::string ttl[3] = {
      "BEFORE: segment peak / reference peak (z/angle-corrected dE/dx, no time correction)",
      "AFTER gain only (one factor per segment)",
      Form("AFTER gain + offset (as applied by DedxStabilizer): spread of calibrated segments: pions %.1f%% to %.1f%%, protons %.1f%% to %.1f%%", 100 * spread(spr[0][0]),
           100 * spread(spr[1][0]), 100 * spread(spr[0][1]), 100 * spread(spr[1][1]))};
  std::vector<std::unique_ptr<TPad>> pads;
  for (int m = 0; m < 3; ++m)
  {
    pads.emplace_back(new TPad(Form("p%d", m), "", 0, 1 - (m + 1) / 3., 1, 1 - m / 3.));
    TPad &pd = *pads.back();
    pd.SetLeftMargin(0.04);
    pd.SetRightMargin(0.008);
    pd.SetTopMargin(0.085);
    pd.SetBottomMargin(0.12);
    c.cd();
    pd.Draw();
    pd.cd();
    auto *h = new TH1D(Form("fr%d", m), ";;ratio", 10, -0.5, xMax - 0.5);
    h->SetMinimum(yLo);
    h->SetMaximum(yHi);
    h->GetXaxis()->SetLabelSize(0);
    h->GetXaxis()->SetTickLength(0);
    h->GetYaxis()->SetLabelSize(0.06);
    h->GetYaxis()->SetTitleSize(0.06);
    h->GetYaxis()->SetTitleOffset(0.3);
    h->GetYaxis()->SetNdivisions(505);
    h->GetYaxis()->SetTickLength(0.006);
    h->Draw();
    if (S.size() > 1)  // light blue under the O+O runs
    {
      auto *b = new TBox(sysRange[1].first - 0.5, yLo, sysRange[1].second + 0.5, yHi);
      b->SetFillColor(TColor::GetColor("#a6cdf5"));
      b->SetLineWidth(0);
      b->Draw();
    }
    for (auto &[rn, rr] : runRange)
    {
      if (!runOk[rn])
      {
        auto *b = new TBox(rr.first - 0.5, yLo, rr.second + 0.5, yHi);
        b->SetFillColor(kGray);
        b->SetLineWidth(0);
        b->Draw();
      }
      auto *sep = new TLine(rr.first - 0.5, yLo, rr.first - 0.5, yHi);  // run boundaries
      sep->SetLineColor(kGray + 1);
      sep->SetLineWidth(1);
      sep->Draw();
    }
    auto *one = new TLine(-0.5, 1, xMax - 0.5, 1);
    one->SetLineColor(kGray + 2);
    one->Draw();
    // one step per sampled segment (HIST look), line width 1, broken between runs and at missing points; protons first
    for (int sp = 1; sp >= 0; --sp)
      for (auto &[rn, rr] : runRange)
      {
        TGraph *g = nullptr;
        auto flush = [&]()
        {
          if (g && g->GetN()) g->Draw("L same");
          g = nullptr;
        };
        for (int i = rr.first; i <= rr.second; ++i)
        {
          const double v = D[i].v[m][sp];
          if (!std::isfinite(v))
          {
            flush();
            continue;
          }
          if (!g)
          {
            g = new TGraph();
            g->SetLineColor(sp == 0 ? kBlack : kRed + 1);
            g->SetLineWidth(1);
          }
          g->SetPoint(g->GetN(), P[i].x - 0.5, v);
          g->SetPoint(g->GetN(), P[i].x + 0.5, v);
        }
        flush();
      }
    h->Draw("axis same");
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.065);
    t.SetTextAlign(11);
    t.DrawLatex(0.04, 0.935, ttl[m].c_str());
    // run labels: every run, vertical, small, inside the bottom of the frame
    TLatex rl;
    rl.SetTextFont(42);
    rl.SetTextAngle(90);
    rl.SetTextAlign(12);
    rl.SetTextSize(std::min(0.04, 2.6 / std::max<size_t>(runRange.size(), 1)));
    for (auto &[rn, rr] : runRange) rl.DrawLatex(0.5 * (rr.first + rr.second), yLo + 0.004, Form("%d", rn));
    if (m == 0)
    {
      TLatex lg;  // legend, right end of the title line
      lg.SetNDC();
      lg.SetTextFont(42);
      lg.SetTextSize(0.06);
      lg.SetTextAlign(31);
      lg.SetTextColor(kRed + 1);
      lg.DrawLatex(0.992, 0.935, "protons 0.45 < p < 0.50 GeV/c");
      lg.SetTextColor(kBlack);
      lg.DrawLatex(0.80, 0.935, "pions 0.40 < p < 0.50 GeV/c,");
      TLatex sys;
      sys.SetTextFont(62);
      sys.SetTextColor(kGray + 2);
      sys.SetTextSize(0.12);
      sys.SetTextAlign(23);
      for (size_t k = 0; k < S.size(); ++k)
        sys.DrawLatex(k == 0 ? 0.6 * sysRange[0].second : 0.5 * (sysRange[k].first + sysRange[k].second), yHi - 0.006,
                      Form("%s Run3", S[k].label.c_str()));
    }
    if (m == 1)
    {
      TLatex pr;
      pr.SetNDC();
      pr.SetTextFont(42);
      pr.SetTextSize(0.06);
      pr.SetTextAlign(31);
      pr.DrawLatex(0.992, 0.935, (std::string(prod) + ", reference runs " + refs).c_str());
    }
  }
  c.Print(Form("%s.pdf", outBase));
  c.Print(Form("%s.eps", outBase));  // for a cropped high-resolution PNG: gs -dEPSCrop -r300 -sDEVICE=png16m
  c.Print(Form("%s.png", outBase));
}
