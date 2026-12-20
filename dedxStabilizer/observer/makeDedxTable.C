// makeDedxTable.C - calibration table for the dE/dx Stabilizer + segment status for job building (2026-12-16).
//
// Input (observer prepass of one production, summarised per run):
//   <sum2Dirs>/sum2_*.root     per segment x species x p bin: peak of dE/dx / expected (summarizeObs2.C); comma-separated
//                              directories, every sum2_*.root file in them is read (per run or per job chunk)
//   <sumDirs>/sum_<run>.root   per run: per-cluster z-curves north/south, all and per |tan lambda| bin (summarizeObs.C);
//                              comma-separated, the first directory holding the run wins
//   <rateFile>                 "run MBD10_kHz duration_min" per run
// Method (../README.md):
//   Only runs runLo..runHi are used (one collision system per table: <sys> goes in the file names).
//   reference = weighted peak per (species, p bin) over the reference runs refRuns ("79509-79516" or "82630,82640-82642") (pions + protons; bins whose
//   segment-to-segment RMS in the reference exceeds 5% are not used). Per sampled segment a weighted straight-line fit
//   M_seg = g * M_ref + delta over all bins (0.5% floor per point). Corrected dE/dx = (dE/dx - delta) / g.
// Flags (per sampled segment): 1 = run MBD10 >= rateCut, 2 = rolling median (+-2 sampled segments, same run) of the fit
//   chi2/ndf > chi2Cut, 3 = no fit. A run with more than runFitFrac of its sampled segments at flag 2 is flagged 2 as a
//   whole. excludeRuns ("82526" or "82526,82530"): runs left out by hand, flag 4. Run not in the rate file: rate flag not applied (O+O; say so in the log).
// Smoothing: a single segment's g is only good to ~1% (g and delta correlated); the Stabilizer uses g_s, delta_s = mean
//   over the run's sampled segments within +-smoothWin samples (finite fits, flag 0 or 2 not mixed with ok ones: ok segments
//   average only ok neighbours), interpolated linearly in segment number between sampled segments.
//
// Output:
//   <out>/dedxStabilizer_<tag>_<sys>.root : TNamed "tag", "system", "reference", "created", "settings"; TTree "segs"
//       (run seg g delta g_s delta_s chi2ndf chi2med flag); TGraphErrors "zcurve_<run>_<north|south>_tl<0-4>" (<cluster>/<cluster at 80-105 cm>
//       vs |z_c|; tl0 = all |tan lambda|).
//   <out>/dedxStatus_<tag>_<sys>.txt : "run segLo segHi status" ranges covering every segment of every table run
//       (segHi -1 = open end). A segment between two sampled segments is ok only if both are ok; before the first /
//       after the last sampled segment it takes that segment's status. status 0 = ok, else the flag. Runs not listed
//       have no calibration: consumers must skip them (no fallback).
//
// With the z/angle correction: give corrMap = the cluster map + track factor file the calibration pass applied (observer
//   with corrMap and corrWithTrack), and sum2 inputs from that pass (summarizeObs2 corrected = true). Every corr_* object of
//   corrMap is copied into the table, with TNamed "corrmap" (source path + md5) and "version". The Stabilizer then takes
//   the maps from the table file itself and refuses any other map file, and refuses a map with a table that has none:
//   table and map cannot be mismatched.
// Usage (ana591 p+p and O+O, as in tables/v002):
//   root -b -q -l 'makeDedxTable.C+("ana591_2026p007_v001","pp","<calib sum2 dir>","<sum dir>","<rate file>","out",
//                  "79509-79516",79000,81999,650,3.0,0.3,3,"<map file>","v002",false,5.0)'
//   root -b -q -l 'makeDedxTable.C+("ana591_2026p007_v001","oo","<calib sum2 dir>","<sum dir>","<O+O rate file>","out",
//                  "82630",82000,83999,220,3.0,0.3,3,"<map file>","v002",false,5.0,"82526")'

#include <TFile.h>
#include <TGraphErrors.h>
#include <TKey.h>
#include <memory>
#include <set>
#include <tuple>
#include <TMD5.h>
#include <TNamed.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace dedxtable
{
  struct Pt
  {
    int sp, bin;
    double r, er, E;
  };
  struct Seg
  {
    int run, seg;
    std::vector<Pt> pts;
    double g = NAN, d = NAN, chi = NAN, chiMed = NAN, gs = NAN, ds = NAN;
    int flag = 0;
  };

  std::map<int, double> readRates(const std::string &file)
  {
    std::map<int, double> m;
    std::ifstream in(file);
    for (std::string l; std::getline(in, l);)
    {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream is(l);
      int r;
      double k;
      if (is >> r >> k) m[r] = k;
    }
    return m;
  }

  std::vector<std::string> split(const std::string &s, char c)
  {
    std::vector<std::string> v;
    std::stringstream ss(s);
    for (std::string x; std::getline(ss, x, c);)
      if (!x.empty()) v.push_back(x);
    return v;
  }

  std::vector<std::string> filesIn(const std::string &dir, const std::string &prefix)
  {
    std::vector<std::string> v;
    TSystemDirectory sd("d", dir.c_str());
    if (auto *l = sd.GetListOfFiles())
      for (auto *f : *l)
      {
        std::string n = f->GetName();
        if (n.rfind(prefix, 0) == 0 && n.size() > prefix.size() + 5 && n.substr(n.size() - 5) == ".root") v.push_back(dir + "/" + n);
      }
    std::sort(v.begin(), v.end());
    return v;
  }

  // "79509-79516" or "82630,82640-82642"
  bool inRuns(const std::string &spec, int run)
  {
    for (auto &x : split(spec, ','))
    {
      auto d = x.find('-');
      const int lo = std::stoi(x.substr(0, d)), hi = d == std::string::npos ? lo : std::stoi(x.substr(d + 1));
      if (run >= lo && run <= hi) return true;
    }
    return false;
  }
}  // namespace dedxtable
using namespace dedxtable;

void makeDedxTable(const char *tag, const char *sys, const char *sum2Dirs, const char *sumDirs, const char *rateFile, const char *outDir,
                   const char *refRuns, int runLo, int runHi, double rateCut = 650, double chi2Cut = 3.0, double runFitFrac = 0.3,
                   int smoothWin = 3, const char *corrMap = "", const char *version = "v001",
                   bool pooledFit = false, double outlierCut = 0, const char *excludeRuns = "")
{
  std::unique_ptr<TFile> fmap;
  if (corrMap && *corrMap)
  {
    fmap.reset(TFile::Open(corrMap));
    if (!fmap || fmap->IsZombie())
    {
      std::printf("makeDedxTable: cannot open correction map %s - no table written\n", corrMap);
      return;
    }
  }
  const auto rates = readRates(rateFile);

  // ---- read segments (pions sp 0 and protons sp 2; kaons are not used)
  std::map<std::pair<int, int>, Seg> S;
  int nFiles = 0;
  std::vector<std::string> inputs;
  for (auto &dir : split(sum2Dirs, ','))
    for (auto &fn : filesIn(dir, "sum2_")) inputs.push_back(fn);
  for (auto &fn : inputs)
  {
    TFile f(fn.c_str());
    ++nFiles;
    auto *t = (TTree *) f.Get("pts");
    if (!t) continue;
    int rr, seg, sp, bin;
    double r, er, em;
    t->SetBranchAddress("run", &rr);
    t->SetBranchAddress("seg", &seg);
    t->SetBranchAddress("sp", &sp);
    t->SetBranchAddress("bin", &bin);
    t->SetBranchAddress("r", &r);
    t->SetBranchAddress("er", &er);
    t->SetBranchAddress("emean", &em);
    for (long i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      if (rr < runLo || rr > runHi) continue;
      auto &o = S[{rr, seg}];
      o.run = rr;
      o.seg = seg;
      if (sp != 1 && std::isfinite(r) && er > 0 && er < 0.05) o.pts.push_back({sp, bin, r, er, em});
    }
  }
  if (S.empty())
  {
    std::printf("makeDedxTable: no input for runs %d-%d in %s\n", runLo, runHi, sum2Dirs);
    return;
  }

  // ---- outlier points (table v002: on corrected seeds only, a segment has few protons and 5-10% of its proton peaks are
  //      failed estimates with small errors, pulls up to 100). Per run and (species, bin): residual to the rolling median
  //      of +-10 sampled segments (follows real drift), in units of the point error; a point more than outlierCut robust
  //      sigmas (IQR/1.349 of those pulls) out is dropped. outlierCut 0 = off.
  if (outlierCut > 0)
  {
    std::map<std::tuple<int, int, int>, std::vector<std::pair<Seg *, size_t>>> grp;  // (run, sp, bin) -> points in segment order
    for (auto &[k, o] : S)
      for (size_t i = 0; i < o.pts.size(); ++i) grp[{o.run, o.pts[i].sp, o.pts[i].bin}].push_back({&o, i});
    long nAll = 0, nCut = 0;
    std::set<std::pair<Seg *, size_t>> drop;
    for (auto &[key, v] : grp)
    {
      const size_t n = v.size();
      nAll += n;
      if (n < 20) continue;
      std::vector<double> pull(n);
      for (size_t i = 0; i < n; ++i)
      {
        std::vector<double> w;
        for (size_t j = (i >= 10 ? i - 10 : 0); j <= std::min(n - 1, i + 10); ++j) w.push_back(v[j].first->pts[v[j].second].r);
        std::nth_element(w.begin(), w.begin() + w.size() / 2, w.end());
        const Pt &p = v[i].first->pts[v[i].second];
        pull[i] = (p.r - w[w.size() / 2]) / std::hypot(p.er, 0.005 * p.r);
      }
      std::vector<double> sp = pull;
      std::sort(sp.begin(), sp.end());
      const double rs = std::max(1.0, (sp[3 * n / 4] - sp[n / 4]) / 1.349);
      for (size_t i = 0; i < n; ++i)
        if (std::abs(pull[i]) > outlierCut * rs) drop.insert(v[i]);
    }
    for (auto &[k, o] : S)
    {
      std::vector<Pt> keep;
      for (size_t i = 0; i < o.pts.size(); ++i)
        if (!drop.count({&o, i})) keep.push_back(o.pts[i]);
      nCut += o.pts.size() - keep.size();
      o.pts.swap(keep);
    }
    std::printf("makeDedxTable: outlier points (> %.1f robust sigma from the rolling median) dropped: %ld of %ld\n", outlierCut, nCut, nAll);
  }

  // ---- reference peaks
  std::map<int, double> M0;
  {
    std::map<int, std::array<double, 6>> acc;  // sw, swr, sr, srr, n, sE
    for (auto &[k, o] : S)
      if (inRuns(refRuns, o.run))
        for (auto &p : o.pts)
        {
          auto &a = acc[p.sp * 10 + p.bin];
          const double w = 1 / (p.er * p.er);
          a[0] += w;
          a[1] += w * p.r;
          a[2] += p.r;
          a[3] += p.r * p.r;
          a[4] += 1;
          a[5] += p.E;
        }
    for (auto &[k, a] : acc)
    {
      if (a[4] < 20) continue;
      const double m = a[2] / a[4], rms = std::sqrt(std::max(0., a[3] / a[4] - m * m)) / m;
      if (rms > 0.05) continue;
      M0[k] = a[1] / a[0] * a[5] / a[4];
    }
  }
  if (M0.size() < 4)
  {
    std::printf("makeDedxTable: only %zu reference bins from runs %s - no table written\n", M0.size(), refRuns);
    return;
  }

  // ---- gain + offset fit of a set of points (one segment, or a window of segments)
  auto fitPts = [&](const std::vector<const Pt *> &pts, double &g, double &d, double &chi) {
    double Sw = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
    std::vector<std::array<double, 3>> xyw;
    for (auto *pp : pts)
    {
      const Pt &p = *pp;
      auto it = M0.find(p.sp * 10 + p.bin);
      if (it == M0.end()) continue;
      const double x = it->second, y = p.r * p.E, e = std::hypot(p.er, 0.005 * p.r) * p.E, w = 1 / (e * e);
      Sw += w;
      Sx += w * x;
      Sy += w * y;
      Sxx += w * x * x;
      Sxy += w * x * y;
      xyw.push_back({x, y, w});
    }
    const double D = Sw * Sxx - Sx * Sx;
    if (xyw.size() < 3 || !(D > 0)) return false;
    g = (Sw * Sxy - Sx * Sy) / D;
    d = (Sxx * Sy - Sx * Sxy) / D;
    double c2 = 0;
    for (auto &[x, y, w] : xyw) c2 += w * (y - g * x - d) * (y - g * x - d);
    chi = c2 / (xyw.size() - 2);
    return true;
  };
  // ---- per segment: gain + offset fit
  for (auto &[k, o] : S)
  {
    std::vector<const Pt *> pts;
    for (auto &p : o.pts) pts.push_back(&p);
    fitPts(pts, o.g, o.d, o.chi);
  }

  // ---- flags
  std::map<int, std::vector<Seg *>> byRun;
  for (auto &[k, o] : S) byRun[o.run].push_back(&o);
  int nNoRate = 0;
  for (auto &[run, v] : byRun)
  {
    const bool hasRate = rates.count(run);
    if (!hasRate) ++nNoRate;
    for (size_t i = 0; i < v.size(); ++i)
    {
      std::vector<double> w;
      for (long j = std::max<long>(0, (long) i - 2); j <= std::min<long>((long) v.size() - 1, (long) i + 2); ++j)
        if (std::isfinite(v[j]->chi)) w.push_back(v[j]->chi);
      std::sort(w.begin(), w.end());
      v[i]->chiMed = w.empty() ? NAN : w[w.size() / 2];
      if (!std::isfinite(v[i]->g))
        v[i]->flag = 3;
      else if (hasRate && rates.at(run) >= rateCut)
        v[i]->flag = 1;
      else if (!(v[i]->chiMed <= chi2Cut))
        v[i]->flag = 2;
    }
    // a run where more than runFitFrac of the sampled segments fail the fit flag is left out as a whole
    int nFit = 0;
    for (auto *o : v) nFit += (o->flag == 2);
    if (nFit > runFitFrac * v.size())
    {
      std::printf("  run %d: %d/%zu sampled segments fail the fit flag -> whole run flagged\n", run, nFit, v.size());
      for (auto *o : v)
        if (o->flag == 0) o->flag = 2;
    }
  }
  // runs left out by hand (flag 4), e.g. a run whose per-segment fits pass chi2 but cannot separate g from delta
  // (O+O 82526, 16.7 kHz: ~10x fewer seeds per segment, corr(g, delta) = -1, applied correction scatters 5.5%)
  std::set<int> excl;
  {
    std::string e = excludeRuns;
    for (char &c : e) if (c == ',') c = ' ';
    std::istringstream is(e);
    for (int r; is >> r;) excl.insert(r);
  }
  for (auto &[run, v] : byRun)
    if (excl.count(run))
    {
      std::printf("  run %d: excluded by hand -> whole run flagged 4\n", run);
      for (auto *o : v) o->flag = 4;
    }

  // ---- smoothing: mean g, delta over +-smoothWin sampled segments of the same run with a finite fit and the same
  //      ok / not-ok state (ok segments never average in flagged neighbours)
  for (auto &[run, v] : byRun)
    for (size_t i = 0; i < v.size(); ++i)
    {
      if (!std::isfinite(v[i]->g)) continue;
      double sg = 0, sd = 0;
      int n = 0;
      std::vector<const Pt *> pool;  // pooledFit: one fit to all points of the window (table v002: a single corrected-seeds
                                     // segment has too few proton points to fix g and delta separately)
      for (long j = std::max<long>(0, (long) i - smoothWin); j <= std::min<long>((long) v.size() - 1, (long) i + smoothWin); ++j)
        if (std::isfinite(v[j]->g) && ((v[j]->flag == 0) == (v[i]->flag == 0)))
        {
          sg += v[j]->g;
          sd += v[j]->d;
          ++n;
          for (auto &p : v[j]->pts) pool.push_back(&p);
        }
      v[i]->gs = sg / n;
      v[i]->ds = sd / n;
      double gp, dp, cp;
      if (pooledFit && fitPts(pool, gp, dp, cp))
      {
        v[i]->gs = gp;
        v[i]->ds = dp;
      }
    }

  // ---- ROOT table
  gSystem->mkdir(outDir, true);
  const std::string rootName = Form("%s/dedxStabilizer_%s_%s.root", outDir, tag, sys);
  TFile fo(rootName.c_str(), "RECREATE");
  std::time_t now = std::time(nullptr);
  char when[64];
  std::strftime(when, sizeof when, "%Y-%m-%d %H:%M", std::localtime(&now));
  TNamed("tag", tag).Write();
  TNamed("system", sys).Write();
  TNamed("reference", Form("runs %s", refRuns)).Write();
  TNamed("created", when).Write();
  TNamed("version", version).Write();
  TNamed("inputs", sum2Dirs).Write();
  TNamed("settings", Form("rateCut %.0f kHz MBD10, chi2Cut %.2f (rolling median of 5 sampled segments), run flagged if > %.0f%% fit-flagged, smoothing +-%d samples (%s), outlier cut %.1f robust sigma (0 = off), runs excluded by hand (flag 4): %s, corrected = (dEdx - delta_s)/g_s",
                          rateCut, chi2Cut, 100 * runFitFrac, smoothWin, pooledFit ? "one fit to the pooled points of the window" : "mean of the segment fits", outlierCut,
                          *excludeRuns ? excludeRuns : "none")).Write();
  TTree t("segs", "per sampled segment: corrected dE/dx = (dE/dx - delta_s) / g_s");
  int run, seg, flag;
  double g, d, gs, ds, chi, chiMed;
  t.Branch("run", &run);
  t.Branch("seg", &seg);
  t.Branch("g", &g);
  t.Branch("delta", &d);
  t.Branch("g_s", &gs);
  t.Branch("delta_s", &ds);
  t.Branch("chi2ndf", &chi);
  t.Branch("chi2med", &chiMed);
  t.Branch("flag", &flag);
  for (auto &[k, o] : S)
  {
    run = o.run;
    seg = o.seg;
    g = o.g;
    d = o.d;
    gs = o.gs;
    ds = o.ds;
    chi = o.chi;
    chiMed = o.chiMed;
    flag = o.flag;
    t.Fill();
  }
  t.Write();
  if (fmap)
  {
    // the correction the calibration pass applied travels with the table (Stabilizer reads it from here)
    int nMap = 0;
    std::set<int> mapRuns;
    for (auto *k : *fmap->GetListOfKeys())
    {
      auto *key = static_cast<TKey *>(k);
      const std::string nm = key->GetName();
      if (nm.rfind("corr_", 0) != 0) continue;
      std::unique_ptr<TObject> o(key->ReadObj());
      fo.cd();
      o->Write(nm.c_str());
      ++nMap;
      int r = 0;
      if (std::sscanf(nm.c_str(), "corr_%d_trk", &r) == 1 && nm == Form("corr_%d_trk", r)) mapRuns.insert(r);
    }
    std::unique_ptr<TMD5> md5(TMD5::FileChecksum(corrMap));
    const std::string mapPath = gSystem->IsAbsoluteFileName(corrMap) ? std::string(corrMap) : Form("%s/%s", gSystem->WorkingDirectory(), corrMap);
    TNamed("corrmap", Form("%s md5 %s (%d objects); per cluster map x track factor R(|eta|) applied before (g, delta)", mapPath.c_str(),
                           md5 ? md5->AsString() : "?", nMap))
        .Write();
    int nMiss = 0;
    for (auto &[r, v] : byRun)
      if (!mapRuns.count(r))
      {
        std::printf("  run %d: in the table but no corr_%d_trk in %s\n", r, r, corrMap);
        ++nMiss;
      }
    std::printf("makeDedxTable: correction map %s copied (%d objects, %zu runs with track factor; %d table runs without)\n", corrMap, nMap,
                mapRuns.size(), nMiss);
  }
  int nZ = 0;
  for (auto &[r, v] : byRun)
  {
    std::string zn;
    for (auto &dir : split(sumDirs, ','))
      if (!gSystem->AccessPathName(Form("%s/sum_%d.root", dir.c_str(), r)))
      {
        zn = Form("%s/sum_%d.root", dir.c_str(), r);
        break;
      }
    if (zn.empty())
    {
      std::printf("  run %d: no z-curves\n", r);
      continue;
    }
    TFile fz(zn.c_str());
    for (const char *side : {"north", "south"})
      for (int tl = 0; tl <= 4; ++tl)
        if (auto *gz = (TGraphErrors *) fz.Get(Form("g_zcurve_%s_tl%d", side, tl)))
        {
          fo.cd();
          gz->Write(Form("zcurve_%d_%s_tl%d", r, side, tl));
          ++nZ;
        }
  }
  fo.Close();

  // ---- status ranges
  const std::string txtName = Form("%s/dedxStatus_%s_%s.txt", outDir, tag, sys);
  FILE *ft = std::fopen(txtName.c_str(), "w");
  std::fprintf(ft, "# tag %s\n# system %s, reference runs %s, created %s\n", tag, sys, refRuns, when);
  std::fprintf(ft, "# run segLo segHi status   (segHi -1 = open end; status 0 ok, 1 MBD10 >= %.0f kHz, 2 fit chi2/ndf median > %.2f, 3 no fit, 4 excluded by hand)\n",
               rateCut, chi2Cut);
  std::fprintf(ft, "# runs not listed have no calibration: skip them\n");
  int nOkRange = 0, nBadRange = 0;
  for (auto &[r, v] : byRun)
  {
    // ranges: [.., s0] -> status(s0); (s_i, s_i+1) -> ok only if both ok (else the worse flag); [s_last, ..) -> status(s_last)
    std::vector<std::array<int, 3>> R;  // lo, hi, status
    R.push_back({0, v[0]->seg, v[0]->flag});
    for (size_t i = 0; i + 1 < v.size(); ++i)
    {
      const int a = v[i]->seg, b = v[i + 1]->seg;
      if (b - a > 1) R.push_back({a + 1, b - 1, std::max(v[i]->flag, v[i + 1]->flag)});
      R.push_back({b, b, v[i + 1]->flag});
    }
    R.push_back({v.back()->seg + 1, -1, v.back()->flag});
    // merge neighbours with the same status
    std::vector<std::array<int, 3>> M;
    for (auto &x : R)
      if (!M.empty() && M.back()[2] == x[2] && M.back()[1] != -1 && M.back()[1] + 1 == x[0])
        M.back()[1] = x[1];
      else
        M.push_back(x);
    for (auto &x : M)
    {
      std::fprintf(ft, "%d %d %d %d\n", r, x[0], x[1], x[2]);
      (x[2] ? nBadRange : nOkRange)++;
    }
  }
  std::fclose(ft);

  std::array<int, 5> nf{};
  for (auto &[k, o] : S) nf[o.flag]++;
  std::printf("makeDedxTable %s %s: %d input files, %zu runs, %zu sampled segments (ok %d, rate %d, fit %d, no fit %d, excluded %d), %zu reference bins, %d z-curves\n", tag, sys, nFiles,
              byRun.size(), S.size(), nf[0], nf[1], nf[2], nf[3], nf[4], M0.size(), nZ);
  if (nNoRate) std::printf("  %d run(s) not in the rate file: rate flag not applied to them\n", nNoRate);
  std::printf("  wrote %s\n  wrote %s (%d ok / %d flagged ranges)\n", rootName.c_str(), txtName.c_str(), nOkRange, nBadRange);
}
