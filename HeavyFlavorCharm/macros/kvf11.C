// [hf-p007 ks] kvf11.C (2026-12-27; user "redraw the two-panel rapidity figure with titles on vertical axes") = kvf10.C with a figure change only (text output
// identical): on a page with fewer than six variables (wide pads) the left margin is wider and the offset of the vertical-axis title is scaled with the pad
// width, so that the title lies inside the pad. Usage: kvf11(dir, hw = 0.020, figtag = "kv", ymax = 0.5).
// [hf-p007 ks] kvf10.C (2026-12-27; user "add K0S and daughter y distribution comparison plots, keep both |y|<0.5 and |y|<1.0 comparison plots") = kvf9.C with
// two more variables (kvb4.h): the K0S rapidity y and the daughter rapidity ty, calculated when the trees are read (the trees must hold the branch tp = pT of
// track 1 and 2: kvd4.C, kve4.C, kvm4.C). A sixth figure page <figtag>_rap.png holds them; the data-overlay pages hold 4 x 4 variables. The lines of the first 30
// variables are those of kvf9.C. Usage: kvf10(dir, hw = 0.020, figtag = "kv", ymax = 0.5).
// [hf-p007 ks] kvf9.C (2026-12-27; user "update the data, embedding and MDC2 comparison plots with |y|<0.5 cut") = kvf8.C with a cut on the K0S rapidity, the
// same for every sample: |y| < ymax, y from the reconstructed pT and pseudorapidity of the candidate (variables pt and eta of the trees) and the PDG K0S mass
// 0.497611 GeV (not the candidate mass, so that peak and sidebands are cut alike). Applied when the trees are read; pT weights, sideband subtraction and all
// comparisons are then made on the candidates that pass. Line KVY: candidates read and kept per tree. With ymax >= 10 no cut is applied and the output equals
// that of kvf8.C. Usage: kvf9(dir, hw = 0.020, figtag = "kv", ymax = 0.5).
// [hf-p007 ks] kvf8.C (2026-12-27) = kvf7.C with the vertical range of the distribution rows set by the data and the two embeddings only: several MDC2
// distributions pile up in the first or last bin of ranges chosen for data (track ndf, error estimates) and compressed the other samples; MDC2 points above
// the frame are not drawn. Text output unchanged. Usage: kvf8(dir, hw, figtag).
// [hf-p007 ks] kvf7.C (2026-12-27) = kvf6.C with the MDC2 window centre 0.4975 GeV instead of 0.4965 GeV: with the MVTX requirement of kvm2.C the MDC2 peak
// (mass histogram in kvm2/kvmgo.txt, mean of the bins 0.490-0.506 GeV = 0.4977 GeV) is narrower and higher than in the first pass (kvm.C). Usage: kvf7(dir, hw, figtag).
// [hf-p007 ks] kvf6.C (2026-12-26; user "yes": MDC2 K0S as a fourth sample) = kvf5.C plus the MDC2 simulation: source e_mdc (<dir>/e_mdc_<run>.root, the SAME
// tree of kvm.C linked under both run numbers: the simulation has no run, it is compared with the data of each run), window centre 0.4965 GeV, sample types
// mdc (as generated) and mdcw (weighted per run to the data pT spectrum like the embedding). Lines of the other samples are unchanged; new KVN / KVW / KVE /
// KVM / KVS lines for the MDC2 types and two more fields in the KVB lines. No KVR / KVRR lines for MDC2 (one sample, no run dependence).
// Figures <figtag>_<page>.png: MDC2 (as generated) drawn as a fourth sample in the distribution and ratio rows; the two data-overlay figures are unchanged.
// Usage: kvf6(dir, hw = 0.020, figtag = "kv").
// [hf-p007 ks] kvf5.C (2026-12-26) = kvf4.C with the header of the two data-overlay figures shortened so that it does not run into the legend.
// [hf-p007 ks] kvf4.C (2026-12-26; user "overlay the data distributions from the two runs") = kvf3.C plus two figures <figtag>d_a.png, <figtag>d_b.png: for every
// variable the data distributions of run 80908 and run 81556 in one panel and their ratio below. Printed lines and the five kvf3 figures are unchanged.
// Usage: kvf4(dir, hw = 0.020, figtag = "kv").
// [hf-p007 ks] kvf3.C (2026-12-26) = kvf2.C with (1) a second condition for a bin to enter a chi2 on its own: its share must be at least 8 / (effective entries
// of the sample), because a weighted sample can have a bin filled only by low-weight candidates, whose error is then far too small (a missing high-weight
// candidate carries no error); such bins go into the pooled bin; (2) header in the figure not clipped. Usage: kvf3(dir, hw = 0.020, figtag = "kv").
// [hf-p007 ks] kvf2.C (2026-12-26) = kvf.C with (1) the binning of kvb2.h, (2) pT weights interpolated log-linearly between the centres of the weight bins
// (the binned weights left the flat single-K0S spectrum too hard inside the wide high-pT bins), (3) the window half-width as an argument (sidebands stay at
// 30-50 MeV and are scaled by hw / 20 MeV), (4) figure header layout. Usage: kvf2(dir, hw = 0.020, figtag = "kv"); an empty figtag draws no figures.
// [hf-p007 ks] kvf.C (2026-12-26; user "compare the K0S kinematic, tracking and analysis cut variable distributions among data, pT-reweighted single K0S
// embedding, pythia K0S embedding, from the two runs separately and between the two runs"): distributions of the variables of kvb.h.
// Input <dir>/d_<run>.root (kvd.C), <dir>/e_ks_<run>.root, <dir>/e_pyks_<run>.root (kve.C); runs 80908 (low rate) and 81556 (high rate).
// Signal distributions by sideband subtraction in the K0S mass, the same for data and embedding: window |m - c| < 20 MeV minus the sidebands
// 30 <= |m - c| < 50 MeV (same total width), c = 0.495 GeV (data) and 0.498 GeV (embedding; its peak is 3.5-4 MeV higher).
// pT weights: per run, in the NWB bins of the reconstructed K0S pT, weight = data signal share / embedding signal share (the weighted embedding has the
// data's reconstructed pT spectrum by construction). Sample types: data, ksw (single K0S, weighted), pyks (PYTHIA K0S, as generated), ks (single K0S,
// unweighted), pyksw (PYTHIA K0S, weighted). Errors: sqrt(sum of squared weights); for per-track variables (two entries per candidate) x sqrt(2);
// the statistical error of the weights themselves is NOT included. Distributions are normalised to unit sum (share per bin).
// Lines:
//   KVN <source> <run> ... : candidates in the window and sidebands;  KVW : the pT weights;  KVE : effective entries
//   KVM <var> <run> <type> mean +- : mean of the binned distribution (values outside the range sit in the first / last bin)
//   KVS <var> <run> <type> vs data : chi2 between the shares (bins with fewer than 8 effective entries in either sample are pooled into one), largest pull
//   KVR <var> <type> : run 81556 against run 80908 for one sample type;  KVRR <var> <type> : the 81556 / 80908 ratio of the embedding against that of the data
//   KVB <var> <run> <lo> <hi> | <type> share err ... : the distributions
#include "kvb4.h"
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TGraphErrors.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMarker.h>
#include <TStyle.h>
#include <TMath.h>
#include <vector>
#include <string>
#include <cstring>
static const int NV = kv4::NV, NV0 = kv::NV; static const kv::Var* const V = kv4::V;
struct Cand { float m, pt, a[NV], b[NV]; };
static const int NR = 2, RUN[NR] = {80908, 81556}; static const char* RT[NR] = {"run 80908 (low)", "run 81556 (high)"};
static const int NS = 4; static const char* SRC[NS] = {"d", "e_ks", "e_pyks", "e_mdc"}; static const double CEN[NS] = {0.495, 0.498, 0.498, 0.4975};
static const int NT = 7, NT0 = 5; static const char* TN[NT] = {"data", "ksw", "pyks", "ks", "pyksw", "mdc", "mdcw"}; static const int TS[NT] = {0, 1, 2, 1, 2, 3, 3}; static const bool TW[NT] = {false, true, false, false, true, false, true};  // types >= NT0: no run dependence
static const int NWB = 12; static const double WE[NWB + 1] = {0.5, 0.625, 0.75, 0.875, 1, 1.125, 1.25, 1.375, 1.5, 1.75, 2, 2.5, 3};
static const int NPG = 6, NCOL = 6; static const char* PGN[NPG] = {"kin", "trk", "vtx", "cut1", "cut2", "rap"};  // variable index = page * NCOL + column
static int wbin(double pt) { for (int i = 0; i < NWB; i++) if (pt >= WE[i] && pt < WE[i + 1]) return i; return -1; }
static double HW = 0.020;  // half-width of the signal window (GeV)
static double YMAX = 0.5;  // |y| cut on the K0S (>= 10: none)
static double rap(double pt, double eta) { return asinh(pt * sinh(eta) / sqrt(0.497611 * 0.497611 + pt * pt)); }
static double rapm(double pt, double eta, double m) { return asinh(pt * sinh(eta) / sqrt(m * m + pt * pt)); }
static int region(double m, double c) { const double d = fabs(m - c); return d < HW ? 1 : ((d >= 0.030 && d < 0.050) ? -1 : 0); }
static double wsm(const double* w, double pt) {  // log-linear interpolation of the binned weights between the bin centres (extrapolated in the two outer half bins)
  int i = 0; while (i < NWB - 2 && pt > 0.5 * (WE[i + 1] + WE[i + 2])) i++; if (w[i] <= 0 || w[i + 1] <= 0) { const int ib = wbin(pt); return ib >= 0 ? w[ib] : 0; }
  const double x0 = 0.5 * (WE[i] + WE[i + 1]), x1 = 0.5 * (WE[i + 1] + WE[i + 2]), f = (pt - x0) / (x1 - x0); return exp(log(w[i]) + f * (log(w[i + 1]) - log(w[i]))); }
static bool load(const char* fn, std::vector<Cand>& v) { TFile* f = TFile::Open(fn); TTree* t = (f && !f->IsZombie()) ? (TTree*) f->Get("kv") : nullptr; if (!t) { printf("KVF STOP no tree kv in %s\n", fn); return false; }
  if (t->GetLeaf("a")->GetLen() != NV0 || !t->GetLeaf("tp")) { printf("KVF STOP %s has %d variables, kvb.h has %d, or no branch tp\n", fn, t->GetLeaf("a")->GetLen(), NV0); return false; }
  Cand c; t->SetBranchAddress("m", &c.m); t->SetBranchAddress("pt", &c.pt); t->SetBranchAddress("a", c.a); t->SetBranchAddress("b", c.b); float tp[2]; t->SetBranchAddress("tp", tp); Long64_t nk = 0; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (YMAX < 10 && !(fabs(rap(c.pt, c.a[1])) < YMAX)) continue; nk++;
    c.a[NV0] = rap(c.pt, c.a[1]); c.b[NV0] = -9999; c.a[NV0 + 1] = rapm(tp[0], c.a[5], 0.13957); c.b[NV0 + 1] = rapm(tp[1], c.b[5], 0.13957); v.push_back(c); }
  printf("KVY %s candidates %lld | |y| < %.2f %lld\n", fn, t->GetEntries(), YMAX, nk); f->Close(); return true; }
static TH1D* mk(const char* nm, int v) { TH1D* h = new TH1D(nm, "", V[v].nb, V[v].lo, V[v].hi); h->Sumw2(); h->SetDirectory(nullptr); return h; }
static void fillc(TH1D* h, int v, double x, double w) { const double bw = (V[v].hi - V[v].lo) / V[v].nb; h->Fill(std::min(std::max(x, V[v].lo + 0.5 * bw), V[v].hi - 0.5 * bw), w); }
static bool okb(const TH1D* h, int i) { const double c = h->GetBinContent(i), e = h->GetBinError(i); return c > 0 && e > 0 && c * c >= 8 * e * e && c >= h->GetBinContent(0); }  // bin 0 of a share histogram holds 8 / effective entries
struct Cmp { double chi2 = 0, pmax = 0, xmax = 0; int ndf = 0, nbin = 0; };
static void addp(Cmp& r, double x, double y, double ex2, double ey2, double xc) { if (ex2 + ey2 <= 0) return; const double p = (x - y) / sqrt(ex2 + ey2); r.chi2 += p * p; r.nbin++; if (fabs(p) > fabs(r.pmax)) { r.pmax = p; r.xmax = xc; } }
static Cmp cmpsh(const TH1D* a, const TH1D* b) {  // a against b (pull = (a - b) / error); normalised shares
  Cmp r; double pa = 0, pb = 0, ea = 0, eb = 0; bool pool = false;
  for (int i = 1; i <= a->GetNbinsX(); i++) { const double x = a->GetBinContent(i), y = b->GetBinContent(i), ex = a->GetBinError(i), ey = b->GetBinError(i);
    if (okb(a, i) && okb(b, i)) addp(r, x, y, ex * ex, ey * ey, a->GetBinCenter(i)); else { pool = true; pa += x; pb += y; ea += ex * ex; eb += ey * ey; } }
  if (pool && pa > 0 && pb > 0 && ea > 0 && eb > 0 && pa * pa >= 8 * ea && pb * pb >= 8 * eb && pa >= a->GetBinContent(0) && pb >= b->GetBinContent(0)) addp(r, pa, pb, ea, eb, -999);
  r.ndf = r.nbin - 1; return r; }
static Cmp cmprr(const TH1D* e1, const TH1D* e0, const TH1D* d1, const TH1D* d0) {  // e1 / e0 against d1 / d0
  Cmp r; for (int i = 1; i <= e1->GetNbinsX(); i++) { if (!(okb(e1, i) && okb(e0, i) && okb(d1, i) && okb(d0, i))) continue;
    const double re = e1->GetBinContent(i) / e0->GetBinContent(i), rd = d1->GetBinContent(i) / d0->GetBinContent(i);
    const double se = re * re * (pow(e1->GetBinError(i) / e1->GetBinContent(i), 2) + pow(e0->GetBinError(i) / e0->GetBinContent(i), 2)), sd = rd * rd * (pow(d1->GetBinError(i) / d1->GetBinContent(i), 2) + pow(d0->GetBinError(i) / d0->GetBinContent(i), 2));
    addp(r, re, rd, se, sd, e1->GetBinCenter(i)); }
  r.ndf = r.nbin; return r; }
static void meanh(const TH1D* p, double& m, double& e) { m = 0; for (int i = 1; i <= p->GetNbinsX(); i++) m += p->GetBinContent(i) * p->GetBinCenter(i); double s = 0; for (int i = 1; i <= p->GetNbinsX(); i++) s += pow(p->GetBinError(i) * (p->GetBinCenter(i) - m), 2); e = sqrt(s); }
static TH1D* rat(const TH1D* a, const TH1D* b, const char* nm) { TH1D* r = (TH1D*) a->Clone(nm); r->SetDirectory(nullptr);
  for (int i = 1; i <= a->GetNbinsX(); i++) { const double ca = a->GetBinContent(i), ea = a->GetBinError(i), cb = b->GetBinContent(i), eb = b->GetBinError(i);
    if (ca > 0 && cb > 0 && ea > 0 && eb > 0) { r->SetBinContent(i, ca / cb); r->SetBinError(i, ca / cb * sqrt(ea * ea / (ca * ca) + eb * eb / (cb * cb))); } else { r->SetBinContent(i, 0); r->SetBinError(i, 0); } } return r; }
static TGraphErrors* gr(const TH1D* h, double off, int col, int mks, double emax) { auto* g = new TGraphErrors(); const double bw = h->GetBinWidth(1);
  for (int i = 1; i <= h->GetNbinsX(); i++) { const double c = h->GetBinContent(i), e = h->GetBinError(i); if (e <= 0 || (emax > 0 && e >= emax)) continue; const int n = g->GetN(); g->SetPoint(n, h->GetBinCenter(i) + off * bw, c); g->SetPointError(n, 0, e); }
  g->SetMarkerStyle(mks); g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerSize(mks == 20 ? 0.8 : 1.0); return g; }
static double FO = 1;  // scale of the vertical-axis title offset (wide pads)
static void frame(TPad* pd, int v, double y0, double y1, const char* yt) { TH1F* f = pd->DrawFrame(V[v].lo, y0, V[v].hi, y1); f->GetXaxis()->SetLabelSize(0.06); f->GetYaxis()->SetLabelSize(0.06); f->GetXaxis()->SetNdivisions(506); f->GetYaxis()->SetNdivisions(506);
  f->GetXaxis()->SetTitle(V[v].t); f->GetXaxis()->SetTitleSize(0.065); f->GetXaxis()->SetTitleOffset(1.2); f->GetYaxis()->SetTitle(yt); f->GetYaxis()->SetTitleSize(0.06); f->GetYaxis()->SetTitleOffset(1.65 * FO); }
void kvf11(const char* dir, double hw = 0.020, const char* figtag = "kv", double ymax = 0.5) {
  HW = hw; YMAX = ymax; if (strcmp(kv::V[0].n, "pt") || strcmp(kv::V[1].n, "eta")) { printf("KVF STOP variables 0, 1 are not pt, eta\n"); return; } const std::string YS = ymax < 10 ? Form(", |y| < %.1f", ymax) : ""; const char* YT = YS.c_str(); const double SBS = hw / 0.020; for (int i = 0; i < NV0; i++) if (strcmp(kv::V[i].n, V[i].n) || kv::V[i].ne != V[i].ne) { printf("KVF STOP kvb4.h does not match kvb.h at variable %d\n", i); return; }
  if (strcmp(V[NV0].n, "y") || strcmp(V[NV0 + 1].n, "ty") || strcmp(V[5].n, "teta")) { printf("KVF STOP variables y, ty, teta not where expected\n"); return; }
  printf("KVF window half-width %.3f GeV, sidebands 0.030-0.050 GeV scaled by %.2f\n", hw, SBS);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetEndErrorSize(0);
  static std::vector<Cand> C[NS][NR]; for (int s = 0; s < NS; s++) for (int r = 0; r < NR; r++) if (!load(Form("%s/%s_%d.root", dir, SRC[s], RUN[r]), C[s][r])) return;
  static double sg[NS][NR][NWB], wt[NS][NR][NWB];
  for (int s = 0; s < NS; s++) for (int r = 0; r < NR; r++) { Long64_t nw = 0, nsb = 0; for (int i = 0; i < NWB; i++) sg[s][r][i] = 0;
    for (const Cand& c : C[s][r]) { const int rg = region(c.m, CEN[s]); if (!rg) continue; (rg > 0 ? nw : nsb)++; const int ib = wbin(c.pt); if (ib >= 0) sg[s][r][ib] += rg > 0 ? 1 : -SBS; }
    printf("KVN %s %d selected %zu | window %.3f-%.3f %lld | sidebands %lld | signal %.1f +- %.1f\n", SRC[s], RUN[r], C[s][r].size(), CEN[s] - hw, CEN[s] + hw, nw, nsb, nw - SBS * nsb, sqrt(nw + SBS * SBS * nsb)); }
  for (int s = 0; s < NS; s++) for (int r = 0; r < NR; r++) { double td = 0, te = 0; for (int i = 0; i < NWB; i++) { td += sg[0][r][i]; te += sg[s][r][i]; }
    for (int i = 0; i < NWB; i++) { wt[s][r][i] = s == 0 ? 1 : ((sg[s][r][i] > 0 && sg[0][r][i] > 0) ? (sg[0][r][i] / td) / (sg[s][r][i] / te) : 0);
      if (s) printf("KVW %s %d pT %.3f %.3f data share %.4f embedding share %.4f (signal entries %.0f) weight %.3f\n", SRC[s], RUN[r], WE[i], WE[i + 1], sg[0][r][i] / td, sg[s][r][i] / te, sg[s][r][i], wt[s][r][i]); } }
  static TH1D *H[NT][NR][NV], *P[NT][NR][NV];
  for (int t = 0; t < NT; t++) for (int r = 0; r < NR; r++) { const int s = TS[t]; double sw = 0, sw2 = 0; for (int v = 0; v < NV; v++) H[t][r][v] = mk(Form("h_%s_%d_%s", TN[t], RUN[r], V[v].n), v);
    for (const Cand& c : C[s][r]) { const int rg = region(c.m, CEN[s]); if (!rg) continue; const int ib = wbin(c.pt); const double w = TW[t] ? (ib >= 0 ? wsm(wt[s][r], c.pt) : 0) : 1; if (rg > 0) { sw += w; sw2 += w * w; }
      for (int v = 0; v < NV; v++) { const double ww = rg > 0 ? w : -SBS * w; fillc(H[t][r][v], v, c.a[v], ww); if (V[v].ne == 2) fillc(H[t][r][v], v, c.b[v], ww); } }
    printf("KVE %s %d weighted entries in the window %.1f effective entries %.1f\n", TN[t], RUN[r], sw, sw2 > 0 ? sw * sw / sw2 : 0);
    for (int v = 0; v < NV; v++) { TH1D* h = H[t][r][v]; if (V[v].ne == 2) for (int i = 1; i <= h->GetNbinsX(); i++) h->SetBinError(i, h->GetBinError(i) * sqrt(2.));
      P[t][r][v] = (TH1D*) h->Clone(Form("p_%s_%d_%s", TN[t], RUN[r], V[v].n)); P[t][r][v]->SetDirectory(nullptr); const double tot = h->Integral(1, h->GetNbinsX()); if (tot > 0) P[t][r][v]->Scale(1 / tot); P[t][r][v]->SetBinContent(0, sw2 > 0 ? 8 * sw2 / (sw * sw) : 1); P[t][r][v]->SetBinError(0, 0); } }
  for (int v = 0; v < NV; v++) { double m[NT][NR], e[NT][NR];
    for (int r = 0; r < NR; r++) for (int t = 0; t < NT; t++) { meanh(P[t][r][v], m[t][r], e[t][r]); printf("KVM %s %d %s mean %.5g +- %.3g\n", V[v].n, RUN[r], TN[t], m[t][r], e[t][r]); }
    for (int r = 0; r < NR; r++) for (int t = 1; t < NT; t++) { const Cmp q = cmpsh(P[t][r][v], P[0][r][v]); const double dm = m[t][r] - m[0][r], de = sqrt(e[t][r] * e[t][r] + e[0][r] * e[0][r]);
      printf("KVS %s %d %s vs data chi2 %.1f ndf %d prob %.3g maxpull %+.1f at %.4g | mean diff %+.4g +- %.3g (%+.1f sigma)\n", V[v].n, RUN[r], TN[t], q.chi2, q.ndf, q.ndf > 0 ? TMath::Prob(q.chi2, q.ndf) : -1, q.pmax, q.xmax, dm, de, de > 0 ? dm / de : 0); }
    for (int t = 0; t < NT0; t++) { const Cmp q = cmpsh(P[t][1][v], P[t][0][v]); const double dm = m[t][1] - m[t][0], de = sqrt(e[t][1] * e[t][1] + e[t][0] * e[t][0]);
      printf("KVR %s %s 81556 vs 80908 chi2 %.1f ndf %d prob %.3g maxpull %+.1f at %.4g | mean diff %+.4g +- %.3g (%+.1f sigma)\n", V[v].n, TN[t], q.chi2, q.ndf, q.ndf > 0 ? TMath::Prob(q.chi2, q.ndf) : -1, q.pmax, q.xmax, dm, de, de > 0 ? dm / de : 0); }
    for (int t = 1; t < NT0; t++) { const Cmp q = cmprr(P[t][1][v], P[t][0][v], P[0][1][v], P[0][0][v]);
      printf("KVRR %s %s (81556/80908) vs data (81556/80908) chi2 %.1f ndf %d prob %.3g maxpull %+.1f at %.4g\n", V[v].n, TN[t], q.chi2, q.ndf, q.ndf > 0 ? TMath::Prob(q.chi2, q.ndf) : -1, q.pmax, q.xmax); }
    for (int r = 0; r < NR; r++) for (int i = 1; i <= V[v].nb; i++) { printf("KVB %s %d %.4g %.4g", V[v].n, RUN[r], P[0][r][v]->GetBinLowEdge(i), P[0][r][v]->GetBinLowEdge(i + 1)); for (int t = 0; t < NT; t++) printf(" | %s %.5f %.5f", TN[t], P[t][r][v]->GetBinContent(i), P[t][r][v]->GetBinError(i)); printf("\n"); } }
  const int NK = 4, COL[NK] = {kBlack, kGreen + 3, kMagenta + 2, kOrange + 7}, MK[NK] = {20, 26, 24, 25}, FT[NK] = {0, 1, 2, 5}; const double OFF[NK] = {-0.1, -0.3, 0.1, 0.3}; const char* LB[NK] = {"data", "single", "PYTHIA", "MDC2"};
  for (int p = 0; p < NPG && figtag[0]; p++) { TCanvas* c = new TCanvas(Form("c%d", p), "", 2700, 2400); const double top = 0.062; c->cd(); TLatex hd; hd.SetNDC(); hd.SetTextSize(0.0115); hd.SetTextAlign(12);
    hd.DrawLatex(0.008, 0.989, Form("K^{0}_{S}: both tracks in one crossing 1-359 (MDC2: crossing 0), skim cuts, p_{T} 0.5-3 GeV/c%s; sideband-subtracted share per bin.", YT));
    hd.DrawLatex(0.008, 0.951, "Rows: 80908 (low rate);  simulation / data;  81556 (high rate);  simulation / data;  81556 / 80908.");
    const double mx[NK] = {0.012, 0.07, 0.34, 0.57}; const char* ml[NK] = {"data", "single K^{0}_{S} embedding, p_{T}-reweighted to the data", "PYTHIA K^{0}_{S} embedding, as generated", "MDC2 simulation (the same sample in both runs), as generated"};
    for (int k = 0; k < NK; k++) { TMarker* mm = new TMarker(mx[k], 0.970, MK[k]); mm->SetMarkerColor(COL[k]); mm->SetMarkerSize(1.6); mm->Draw(); hd.SetTextColor(COL[k]); hd.DrawLatex(mx[k] + 0.008, 0.970, ml[k]); } hd.SetTextColor(kBlack);
    hd.DrawLatex(0.50, 0.951, "#chi^{2}/ndf: simulation against data (rows 1, 3); run 81556 against run 80908 (row 5)");
    const int ncp = std::min(NCOL, NV - p * NCOL); const double fm = ncp / double(NCOL), fl = fm < 1 ? 1.25 * fm : 1; FO = fl;  // a page with fewer variables has wider pads
    for (int j = 0; j < ncp; j++) { const int v = p * NCOL + j; for (int i = 0; i < 5; i++) { c->cd();
      TPad* pd = new TPad(Form("p%d_%d_%d", p, i, j), "", j / double(ncp), (1 - top) * (1 - (i + 1) / 5.), (j + 1) / double(ncp), (1 - top) * (1 - i / 5.)); pd->SetLeftMargin(0.21 * fl); pd->SetRightMargin(0.045 * fm); pd->SetTopMargin(0.05); pd->SetBottomMargin(0.19); pd->Draw(); pd->cd();
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.055); TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 2);
      if (i == 0 || i == 2) { const int r = i / 2; double ymax = 0; for (int k = 0; k < 3; k++) for (int b = 1; b <= V[v].nb; b++) ymax = std::max(ymax, P[FT[k]][r][v]->GetBinContent(b) + P[FT[k]][r][v]->GetBinError(b));
        frame(pd, v, 0, 1.7 * ymax, Form("share per bin, %s", RT[r])); TH1D* hh = (TH1D*) P[0][r][v]->Clone(Form("hh%d_%d_%d", p, i, j)); hh->SetDirectory(nullptr); hh->SetLineColor(kGray + 1); hh->Draw("hist same");
        for (int k = NK - 1; k >= 0; k--) gr(P[FT[k]][r][v], OFF[k], COL[k], MK[k], 0)->Draw("P same");
        for (int k = 1; k < NK; k++) { const Cmp q = cmpsh(P[FT[k]][r][v], P[0][r][v]); tx.SetTextColor(COL[k]); tx.DrawLatex(0.04 + 0.21 * fl, 0.955 - 0.068 * k, Form("%s #chi^{2}/ndf %.0f/%d", LB[k], q.chi2, q.ndf)); } }
      else if (i == 1 || i == 3) { const int r = i / 2; frame(pd, v, 0, 2, Form("simulation / data, %d", RUN[r])); ln.DrawLine(V[v].lo, 1, V[v].hi, 1);
        for (int k = NK - 1; k >= 1; k--) gr(rat(P[FT[k]][r][v], P[0][r][v], Form("q%d_%d_%d_%d", p, i, j, k)), OFF[k], COL[k], MK[k], 0.25)->Draw("P same"); }
      else { frame(pd, v, 0.4, 1.9, "run 81556 / run 80908"); ln.DrawLine(V[v].lo, 1, V[v].hi, 1);
        for (int k = 2; k >= 0; k--) gr(rat(P[FT[k]][1][v], P[FT[k]][0][v], Form("q%d_%d_%d_%d", p, i, j, k)), OFF[k], COL[k], MK[k], 0.25)->Draw("P same");
        for (int k = 0; k < 3; k++) { const Cmp q = cmpsh(P[FT[k]][1][v], P[FT[k]][0][v]); tx.SetTextColor(COL[k]); tx.DrawLatex(0.04 + 0.21 * fl, 0.885 - 0.068 * k, Form("%s #chi^{2}/ndf %.0f/%d", LB[k], q.chi2, q.ndf)); } } } }
    c->SaveAs(Form("%s/%s_%s.png", dir, figtag, PGN[p])); }
  // [kvf4] data of the two runs overlaid, ratio below; NDC x NDR variables per page
  const int RC[2] = {kBlue + 1, kRed + 1}, RM[2] = {20, 21}; const int NDC = 4, NDR = 4, NDP = NDC * NDR;
  for (int p = 0; p * NDP < NV && figtag[0]; p++) { TCanvas* c = new TCanvas(Form("cd%d", p), "", 2500, 2300); const double top = 0.035; c->cd(); TLatex hd; hd.SetNDC(); hd.SetTextSize(0.015); hd.SetTextAlign(12);
    hd.DrawLatex(0.008, 0.983, Form("K^{0}_{S} in data%s: sideband-subtracted share per bin, with #chi^{2}/ndf between the two runs", YT));
    for (int r = 0; r < NR; r++) { TMarker* mm = new TMarker(0.64 + 0.18 * r, 0.983, RM[r]); mm->SetMarkerColor(RC[r]); mm->SetMarkerSize(1.8); mm->Draw(); hd.SetTextColor(RC[r]); hd.DrawLatex(0.65 + 0.18 * r, 0.983, r == 0 ? "run 80908 (low rate)" : "run 81556 (high rate)"); } hd.SetTextColor(kBlack);
    for (int k = 0; k < NDP && p * NDP + k < NV; k++) { const int v = p * NDP + k, col = k % NDC, row = k / NDC; const double x0 = col / double(NDC), x1 = (col + 1) / double(NDC), yt = (1 - top) * (1 - row / double(NDR)), yb = (1 - top) * (1 - (row + 1) / double(NDR)), ym = yb + 0.40 * (yt - yb);
      c->cd(); TPad* pu = new TPad(Form("du%d_%d", p, k), "", x0, ym, x1, yt); pu->SetLeftMargin(0.19); pu->SetRightMargin(0.04); pu->SetTopMargin(0.06); pu->SetBottomMargin(0.02); pu->Draw(); pu->cd();
      double ymax = 0; for (int r = 0; r < NR; r++) for (int b = 1; b <= V[v].nb; b++) ymax = std::max(ymax, P[0][r][v]->GetBinContent(b) + P[0][r][v]->GetBinError(b));
      TH1F* fu = pu->DrawFrame(V[v].lo, 0, V[v].hi, 1.3 * ymax); fu->GetXaxis()->SetLabelSize(0); fu->GetYaxis()->SetLabelSize(0.065); fu->GetYaxis()->SetNdivisions(506); fu->GetXaxis()->SetNdivisions(506); fu->GetYaxis()->SetTitle("share per bin"); fu->GetYaxis()->SetTitleSize(0.065); fu->GetYaxis()->SetTitleOffset(1.45);
      for (int r = 0; r < NR; r++) gr(P[0][r][v], r == 0 ? -0.12 : 0.12, RC[r], RM[r], 0)->Draw("P same");
      const Cmp q = cmpsh(P[0][1][v], P[0][0][v]); TLatex tx; tx.SetNDC(); tx.SetTextSize(0.065); tx.DrawLatex(0.24, 0.86, Form("#chi^{2}/ndf %.0f/%d", q.chi2, q.ndf));
      c->cd(); TPad* pl = new TPad(Form("dl%d_%d", p, k), "", x0, yb, x1, ym); pl->SetLeftMargin(0.19); pl->SetRightMargin(0.04); pl->SetTopMargin(0.03); pl->SetBottomMargin(0.34); pl->Draw(); pl->cd();
      TH1D* rr = rat(P[0][1][v], P[0][0][v], Form("dq%d_%d", p, k)); double y0 = 0.7, y1 = 1.3;
      for (int b = 1; b <= V[v].nb; b++) { const double e = rr->GetBinError(b), cc = rr->GetBinContent(b); if (e <= 0 || e >= 0.25) continue; y0 = std::min(y0, cc - e - 0.05); y1 = std::max(y1, cc + e + 0.05); } y0 = std::max(y0, 0.); y1 = std::min(y1, 3.5);
      TH1F* fl = pl->DrawFrame(V[v].lo, y0, V[v].hi, y1); fl->GetXaxis()->SetLabelSize(0.095); fl->GetYaxis()->SetLabelSize(0.095); fl->GetYaxis()->SetNdivisions(505); fl->GetXaxis()->SetNdivisions(506); fl->GetXaxis()->SetTitle(V[v].t); fl->GetXaxis()->SetTitleSize(0.09); fl->GetXaxis()->SetTitleOffset(1.45);
      fl->GetYaxis()->SetTitle("81556 / 80908"); fl->GetYaxis()->SetTitleSize(0.09); fl->GetYaxis()->SetTitleOffset(1.0);
      TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 2); ln.DrawLine(V[v].lo, 1, V[v].hi, 1); gr(rr, 0, kBlack, 20, 0.25)->Draw("P same"); }
    c->SaveAs(Form("%s/%sd_%c.png", dir, figtag, 'a' + p)); }
  printf("KVF done\n"); }
