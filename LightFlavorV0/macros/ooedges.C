// ooedges.C -- seed-class edges of the O+O analysis, population-matched to the 5% centrality classes.
// Input list: lines "run ev-file nss-file" of the seed-class stage (prod/oo). Events: MB trigger (GL1 scaled bit 12 or 14),
// |z_MBD| < 10 cm, centrality centile available. Seed count of an event = na_dd of its crossing-0 vertex with the most tracks
// (0 if there is none). Centrality class k = centile in (5k, 5k+5] %. Edge e_k = the integer seed count n for which the fraction of
// events with na_dd >= n is closest to the fraction of events in centrality classes 0..k; seed class k = e_k <= na_dd < e_(k-1).
// Classes that integers cannot separate are merged (reported), never split at random. Prints per-class and per-run tables.
#include <TFile.h>
#include <TH2D.h>
#include <TLeaf.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
#include <vector>
namespace { const int NC = 20, NM = 600; struct RunSum { long nmb = 0, nnoc = 0, nnov = 0, nflag = 0, nz2 = 0, nmulti = 0, n = 0; std::vector<long> c = std::vector<long>(NC, 0), s = std::vector<long>(NM + 1, 0); }; }
void ooedges(const char *list, const char *out, const char *outroot = "")
{
  std::ifstream in(list); int run; std::string fe, fn; std::map<int, RunSum> R; long nfile = 0, nbadf = 0, nlow = 0, nhigh = 0; double cmin = 9, cmax = -9;
  std::vector<std::vector<long>> cs(NC, std::vector<long>(NM + 1, 0));
  while (in >> run >> fe >> fn)
  {
    TFile *A = TFile::Open(fe.c_str()), *B = TFile::Open(fn.c_str()); TTree *ev = A && !A->IsZombie() ? (TTree *) A->Get("ev") : nullptr, *tv = B && !B->IsZombie() ? (TTree *) B->Get("vtx") : nullptr;
    if (!ev || !tv) { nbadf++; if (A) { A->Close(); } if (B) { B->Close(); } continue; } nfile++;
    tv->SetBranchStatus("*", false); for (const char *b : {"evt", "cross", "ntrk", "na_dd", "z"}) { tv->SetBranchStatus(b, true); }
    TLeaf *le = tv->GetLeaf("evt"), *lc = tv->GetLeaf("cross"), *ln = tv->GetLeaf("ntrk"), *la = tv->GetLeaf("na_dd"), *lz = tv->GetLeaf("z");
    struct V { int ntrk = 0, nadd = 0, nv = 0; double z = -999; }; std::map<long, V> m;
    for (long i = 0, n = tv->GetEntries(); i < n; i++) { tv->GetEntry(i); if ((int) lc->GetValue() != 0) { continue; } V &v = m[(long) le->GetValue()]; v.nv++; const int nt = (int) ln->GetValue(); if (v.nv == 1 || nt > v.ntrk) { v.ntrk = nt; v.nadd = (int) la->GetValue(); v.z = lz->GetValue(); } }
    int evt, mb; ULong64_t scaled; float zmbd, centile;
    ev->SetBranchAddress("evt", &evt); ev->SetBranchAddress("mb", &mb); ev->SetBranchAddress("scaled", &scaled); ev->SetBranchAddress("zmbd", &zmbd); ev->SetBranchAddress("centile", &centile);
    RunSum &r = R[run];
    for (long i = 0, n = ev->GetEntries(); i < n; i++)
    {
      ev->GetEntry(i); if (!(((scaled >> 12) & 1U) || ((scaled >> 14) & 1U)) || !(std::fabs(zmbd) < 10)) { continue; }
      r.nmb++; auto it = m.find(evt); const bool hv = it != m.end(); const int na = hv ? std::min(NM, std::max(0, it->second.nadd)) : 0;
      if (!hv) { r.nnov++; } else { if (it->second.nv >= 2) { r.nmulti++; } if (std::fabs(it->second.z - zmbd) < 2) { r.nz2++; } } if (mb == 1) { r.nflag++; }
      if (centile < 0) { r.nnoc++; continue; }
      cmin = std::min<double>(cmin, centile); cmax = std::max<double>(cmax, centile); int c100 = (int) std::lround(100. * centile) - 1; if (c100 < 0) { nlow++; c100 = 0; } if (c100 > 99) { nhigh++; c100 = 99; }
      const int c = c100 / 5; r.n++; r.c[c]++; r.s[na]++; cs[c][na]++;
    }
    A->Close(); B->Close();
  }
  FILE *F = fopen(out, "w"); if (!F) { printf("EDGES cannot write %s\n", out); return; }
  auto P = [&](const char *fmt, auto... a) { fprintf(F, fmt, a...); printf(fmt, a...); };
  std::vector<long> C(NC, 0), S(NM + 1, 0); long N = 0, NMB = 0, NNOC = 0; for (auto &[rn, r] : R) { N += r.n; NMB += r.nmb; NNOC += r.nnoc; for (int c = 0; c < NC; c++) { C[c] += r.c[c]; } for (int n = 0; n <= NM; n++) { S[n] += r.s[n]; } }
  P("EDGES files read %ld, unreadable %ld, runs %zu | MB (bit 12 or 14) and |z_MBD|<10: %ld, without centile %ld, used %ld | centile min %.3f max %.3f, below first class %ld, above last %ld | na_dd = 0: %ld, at the cap %d: %ld\n", nfile, nbadf, R.size(), NMB, NNOC, N, cmin, cmax, nlow, nhigh, S[0], NM, S[NM]);
  if (N < 1) { P("EDGES no events\n"); fclose(F); return; }
  std::vector<double> G(NM + 2, 0); for (int n = NM; n >= 0; n--) { G[n] = G[n + 1] + (double) S[n] / N; } // G[n] = fraction with na_dd >= n
  auto edge = [&](double T) { int b = 0; double d = 9; for (int n = 0; n <= NM; n++) { const double x = std::fabs(G[n] - T); if (x < d) { d = x; b = n; } } return b; };
  std::vector<int> e(NC, 0); double T = 0; for (int k = 0; k < NC - 1; k++) { T += (double) C[k] / N; e[k] = edge(T); if (k > 0 && e[k] > e[k - 1]) { e[k] = e[k - 1]; } } e[NC - 1] = 0;
  P("EDGES class | centrality %% | events | fraction | cumulative | edge: na_dd >= | reached cumulative | seed class na_dd | seed-class fraction | mean centrality %% in seed class | mean na_dd in centrality class\n");
  T = 0; int nmerged = 0;
  for (int k = 0; k < NC; k++)
  {
    T += (double) C[k] / N; const int lo = e[k], hi = k ? e[k - 1] : NM + 1; long ns = 0; double sc = 0, sn = 0; long nn = 0;
    for (int c = 0; c < NC; c++) { for (int n = lo; n < hi && n <= NM; n++) { ns += cs[c][n]; sc += cs[c][n] * (5. * c + 2.5); } } for (int n = 0; n <= NM; n++) { sn += (double) cs[k][n] * n; nn += cs[k][n]; }
    const bool mg = lo >= hi; if (mg) { nmerged++; }
    if (mg) { P("EDGES %2d | %3d-%3d | %7ld | %.4f | %.4f | %3d | %.4f | merged with the class above (integer seed counts) | - | - | %.1f\n", k, 5 * k, 5 * k + 5, C[k], (double) C[k] / N, T, lo, G[lo], nn ? sn / nn : 0.); }
    else { P("EDGES %2d | %3d-%3d | %7ld | %.4f | %.4f | %3d | %.4f | %3d-%3d | %.4f | %.1f | %.1f\n", k, 5 * k, 5 * k + 5, C[k], (double) C[k] / N, T, lo, G[lo], lo, hi - 1, (double) ns / N, ns ? sc / ns : 0., nn ? sn / nn : 0.); }
  }
  P("EDGES classes merged: %d | edges (na_dd >=, classes 0-18):", nmerged); for (int k = 0; k < NC - 1; k++) { P(" %d", e[k]); } P("\n");
  P("EDGES per run, with the edges above | run | MB events | no centile | no crossing-0 vertex | >= 2 crossing-0 vertices | vertex within 2 cm of MBD (of events with vertex) | MinimumBiasInfo true | centrality fractions 0-20 / 20-40 / 40-60 / 60-80 / 80-100 %% | seed-class fractions, classes 0-3 / 4-7 / 8-11 / 12-15 / 16-19 | largest |seed - centrality| over the 20 cumulative fractions | median na_dd\n");
  for (auto &[rn, r] : R)
  {
    if (r.n < 1) { P("EDGES run %d: MB events %ld, none with centile\n", rn, r.nmb); continue; }
    double fc[5] = {0, 0, 0, 0, 0}, fs[5] = {0, 0, 0, 0, 0}, dmax = 0, cc = 0; for (int c = 0; c < NC; c++) { fc[c / 4] += (double) r.c[c] / r.n; }
    std::vector<double> g(NM + 2, 0); for (int n = NM; n >= 0; n--) { g[n] = g[n + 1] + (double) r.s[n] / r.n; }
    for (int k = 0; k < NC; k++) { cc += (double) r.c[k] / r.n; dmax = std::max(dmax, std::fabs(g[e[k]] - cc)); const int lo = e[k], hi = k ? e[k - 1] : NM + 1; for (int n = lo; n < hi && n <= NM; n++) { fs[k / 4] += (double) r.s[n] / r.n; } }
    int med = 0; for (int n = NM; n >= 0; n--) { if (g[n] >= 0.5) { med = n; break; } } const long nv = r.nmb - r.nnov;
    P("EDGES run %d | %ld | %.4f | %.4f | %.4f | %.4f | %.4f | %.3f %.3f %.3f %.3f %.3f | %.3f %.3f %.3f %.3f %.3f | %.4f | %d\n", rn, r.nmb, (double) r.nnoc / r.nmb, (double) r.nnov / r.nmb, (double) r.nmulti / r.nmb, nv ? (double) r.nz2 / nv : 0., (double) r.nflag / r.nmb, fc[0], fc[1], fc[2], fc[3], fc[4], fs[0], fs[1], fs[2], fs[3], fs[4], dmax, med);
  }
  if (outroot[0]) { TFile *O = TFile::Open(outroot, "RECREATE"); TH2D *h = new TH2D("cent_nadd", "all runs;centrality (%);na_dd of the most-track crossing-0 vertex", NC, 0, 100, NM + 1, -0.5, NM + 0.5); for (int c = 0; c < NC; c++) { for (int n = 0; n <= NM; n++) { h->SetBinContent(c + 1, n + 1, cs[c][n]); } } h->Write();
    for (auto &[rn, r] : R) { TH1D *a = new TH1D(Form("nadd_%d", rn), Form("run %d;na_dd;events", rn), NM + 1, -0.5, NM + 0.5), *b = new TH1D(Form("cent_%d", rn), Form("run %d;centrality (%%);events", rn), NC, 0, 100); for (int n = 0; n <= NM; n++) { a->SetBinContent(n + 1, r.s[n]); } for (int c = 0; c < NC; c++) { b->SetBinContent(c + 1, r.c[c]); } a->Write(); b->Write(); } O->Close(); }
  P("EDGES END\n"); fclose(F);
}
