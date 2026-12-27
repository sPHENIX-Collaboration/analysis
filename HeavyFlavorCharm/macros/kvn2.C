// [hf-p007 ks] kvn2.C (2026-12-27) = kvn.C with a figure change only (text output identical): the vertical range of the share panels is set by the two embedding
// samples, as in the other comparison figures; when the largest MDC2 share lies above the frame its value is written into the panel.
// [hf-p007 ks] kvn.C (2026-12-27; user "add comparison plots for the number of MVTX, INTT and TPC hits"): hit counts of the K0S daughter tracks in the single-K0S
// embedding, the PYTHIA K0S embedding and the simulation with the MDC2 conditions, runs 80908 and 81556. THE DATA ARE NOT IN THIS COMPARISON: the hit-count leaves
// of X. Dong's K0S data trees are not filled (lh.C). The reference sample of the chi2 and of the ratio panels is therefore the PYTHIA embedding as generated.
// Everything else is that of kvf9.C, whose helper functions and whose blocks for the signal counts, the pT weights and the histograms are copied unchanged:
// candidates and K0S rapidity cut, sideband subtraction, pT weights of the single-K0S sample to the reconstructed pT spectrum of the data (the data trees are
// read for these weights only), sample types, chi2 with pooled low-statistics bins. The lines KVY, KVN, KVW, KVE must therefore equal those of kvf9.C.
// Input <dir>/d_<run>.root (kvd.C trees, no hits), <dir>/e_ks_<run>.root, e_pyks_<run>.root (kve3.C), e_mdc_<run>.root (kvm3.C): branches ha[3], hb[3] = MVTX,
// INTT, TPC hits of track 1 and track 2. Both daughters enter each histogram (errors x sqrt(2)).
// Lines: KHM <var> <run> <type> mean; KHS <var> <run> <type> vs pyks (chi2); KHR <var> <type> 81556 vs 80908; KHB <var> <run> <lo> <hi> | <type> share err ...
// Usage: kvn(dir, hw = 0.020, figtag = "kvn", ymax = 0.5); an empty figtag draws no figure.
#include "kvb.h"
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
static const int NV = 3; static const kv::Var VH[NV] = {{"nmvtx", "MVTX hits of a daughter track", 7, -0.5, 6.5, 2}, {"nintt", "INTT hits of a daughter track", 6, -0.5, 5.5, 2}, {"ntpc", "TPC hits of a daughter track", 32, 18.5, 50.5, 2}}; static const kv::Var* const V = VH;
struct Cand { float m, pt, eta, a[NV], b[NV]; };
static const int NR = 2, RUN[NR] = {80908, 81556}; static const char* RT[NR] = {"run 80908 (low)", "run 81556 (high)"};
static const int NS = 4; static const char* SRC[NS] = {"d", "e_ks", "e_pyks", "e_mdc"}; static const double CEN[NS] = {0.495, 0.498, 0.498, 0.4975};
static const int NT = 7, NT0 = 5; static const char* TN[NT] = {"data", "ksw", "pyks", "ks", "pyksw", "mdc", "mdcw"}; static const int TS[NT] = {0, 1, 2, 1, 2, 3, 3}; static const bool TW[NT] = {false, true, false, false, true, false, true};  // types >= NT0: no run dependence
static const int NWB = 12; static const double WE[NWB + 1] = {0.5, 0.625, 0.75, 0.875, 1, 1.125, 1.25, 1.375, 1.5, 1.75, 2, 2.5, 3};
static const int NCOL = NV, REF = 2;  // reference sample type of the hit comparisons: pyks (the data trees hold no hit counts)
static int wbin(double pt) { for (int i = 0; i < NWB; i++) if (pt >= WE[i] && pt < WE[i + 1]) return i; return -1; }
static double HW = 0.020;  // half-width of the signal window (GeV)
static double YMAX = 0.5;  // |y| cut on the K0S (>= 10: none)
static double rap(double pt, double eta) { return asinh(pt * sinh(eta) / sqrt(0.497611 * 0.497611 + pt * pt)); }
static int region(double m, double c) { const double d = fabs(m - c); return d < HW ? 1 : ((d >= 0.030 && d < 0.050) ? -1 : 0); }
static double wsm(const double* w, double pt) {  // log-linear interpolation of the binned weights between the bin centres (extrapolated in the two outer half bins)
  int i = 0; while (i < NWB - 2 && pt > 0.5 * (WE[i + 1] + WE[i + 2])) i++; if (w[i] <= 0 || w[i + 1] <= 0) { const int ib = wbin(pt); return ib >= 0 ? w[ib] : 0; }
  const double x0 = 0.5 * (WE[i] + WE[i + 1]), x1 = 0.5 * (WE[i + 1] + WE[i + 2]), f = (pt - x0) / (x1 - x0); return exp(log(w[i]) + f * (log(w[i + 1]) - log(w[i]))); }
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
static void frame(TPad* pd, int v, double y0, double y1, const char* yt) { TH1F* f = pd->DrawFrame(V[v].lo, y0, V[v].hi, y1); f->GetXaxis()->SetLabelSize(0.06); f->GetYaxis()->SetLabelSize(0.06); f->GetXaxis()->SetNdivisions(506); f->GetYaxis()->SetNdivisions(506);
  f->GetXaxis()->SetTitle(V[v].t); f->GetXaxis()->SetTitleSize(0.065); f->GetXaxis()->SetTitleOffset(1.2); f->GetYaxis()->SetTitle(yt); f->GetYaxis()->SetTitleSize(0.06); f->GetYaxis()->SetTitleOffset(1.65); }
static bool load(const char* fn, std::vector<Cand>& v, bool hits) { TFile* f = TFile::Open(fn); TTree* t = (f && !f->IsZombie()) ? (TTree*) f->Get("kv") : nullptr; if (!t) { printf("KVF STOP no tree kv in %s\n", fn); return false; }
  if (t->GetLeaf("a")->GetLen() != kv::NV || (hits && (!t->GetLeaf("ha") || !t->GetLeaf("hb") || t->GetLeaf("ha")->GetLen() != NV))) { printf("KVF STOP %s: wrong variables or no hit branches\n", fn); return false; }
  Cand c; float a30[kv::NV]; t->SetBranchStatus("b", 0); t->SetBranchAddress("m", &c.m); t->SetBranchAddress("pt", &c.pt); t->SetBranchAddress("a", a30); if (hits) { t->SetBranchAddress("ha", c.a); t->SetBranchAddress("hb", c.b); } else for (int i = 0; i < NV; i++) c.a[i] = c.b[i] = -1;
  Long64_t nk = 0; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); c.eta = a30[1]; if (YMAX < 10 && !(fabs(rap(c.pt, c.eta)) < YMAX)) continue; nk++; v.push_back(c); }
  printf("KVY %s candidates %lld | |y| < %.2f %lld\n", fn, t->GetEntries(), YMAX, nk); f->Close(); return true; }
void kvn2(const char* dir, double hw = 0.020, const char* figtag = "kvn", double ymax = 0.5) {
  HW = hw; YMAX = ymax; if (strcmp(kv::V[1].n, "eta") || strcmp(TN[REF], "pyks")) { printf("KVF STOP variable 1 is not eta or the reference type is not pyks\n"); return; } const std::string YS = ymax < 10 ? Form(", |y| < %.1f", ymax) : ""; const char* YT = YS.c_str(); const double SBS = hw / 0.020;
  printf("KVF window half-width %.3f GeV, sidebands 0.030-0.050 GeV scaled by %.2f\n", hw, SBS);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetEndErrorSize(0);
  static std::vector<Cand> C[NS][NR]; for (int s = 0; s < NS; s++) for (int r = 0; r < NR; r++) if (!load(Form("%s/%s_%d.root", dir, SRC[s], RUN[r]), C[s][r], s > 0)) return;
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
  for (int s = 1; s < NS; s++) for (int r = 0; r < NR; r++) { Long64_t nlow[NV] = {0}, n = 0; for (const Cand& c : C[s][r]) { n++; for (int v = 0; v < NV; v++) if (c.a[v] < 0 || c.b[v] < 0) nlow[v]++; }
    printf("KHC %s %d candidates %lld | with a negative hit count: MVTX %lld INTT %lld TPC %lld\n", SRC[s], RUN[r], n, nlow[0], nlow[1], nlow[2]); }
  const int NC = 4, CT[NC] = {1, 3, 5, 6};
  for (int v = 0; v < NV; v++) { double m[NT][NR], e[NT][NR];
    for (int r = 0; r < NR; r++) for (int t = 1; t < NT; t++) { meanh(P[t][r][v], m[t][r], e[t][r]); printf("KHM %s %d %s mean %.5g +- %.3g\n", V[v].n, RUN[r], TN[t], m[t][r], e[t][r]); }
    for (int r = 0; r < NR; r++) for (int k = 0; k < NC; k++) { const int t = CT[k]; const Cmp q = cmpsh(P[t][r][v], P[REF][r][v]); const double dm = m[t][r] - m[REF][r], de = sqrt(e[t][r] * e[t][r] + e[REF][r] * e[REF][r]);
      printf("KHS %s %d %s vs pyks chi2 %.1f ndf %d prob %.3g maxpull %+.1f at %.4g | mean diff %+.4g +- %.3g (%+.1f sigma)\n", V[v].n, RUN[r], TN[t], q.chi2, q.ndf, q.ndf > 0 ? TMath::Prob(q.chi2, q.ndf) : -1, q.pmax, q.xmax, dm, de, de > 0 ? dm / de : 0); }
    for (int t = 1; t < NT0; t++) { const Cmp q = cmpsh(P[t][1][v], P[t][0][v]); const double dm = m[t][1] - m[t][0], de = sqrt(e[t][1] * e[t][1] + e[t][0] * e[t][0]);
      printf("KHR %s %s 81556 vs 80908 chi2 %.1f ndf %d prob %.3g maxpull %+.1f at %.4g | mean diff %+.4g +- %.3g (%+.1f sigma)\n", V[v].n, TN[t], q.chi2, q.ndf, q.ndf > 0 ? TMath::Prob(q.chi2, q.ndf) : -1, q.pmax, q.xmax, dm, de, de > 0 ? dm / de : 0); }
    for (int r = 0; r < NR; r++) for (int i = 1; i <= V[v].nb; i++) { printf("KHB %s %d %.4g %.4g", V[v].n, RUN[r], P[1][r][v]->GetBinLowEdge(i), P[1][r][v]->GetBinLowEdge(i + 1)); for (int t = 1; t < NT; t++) printf(" | %s %.5f %.5f", TN[t], P[t][r][v]->GetBinContent(i), P[t][r][v]->GetBinError(i)); printf("\n"); } }
  const int NK = 3, COL[NK] = {kMagenta + 2, kGreen + 3, kOrange + 7}, MK[NK] = {24, 26, 25}, FT[NK] = {2, 1, 5}; const double OFF[NK] = {0, -0.25, 0.25}; const char* LB[NK] = {"PYTHIA", "single", "MDC2"};
  if (figtag[0]) { TCanvas* c = new TCanvas("ch", "", 1500, 2400); const double top = 0.078; c->cd(); TLatex hd; hd.SetNDC(); hd.SetTextSize(0.0185); hd.SetTextAlign(12);
    hd.DrawLatex(0.010, 0.989, Form("K^{0}_{S} daughter tracks, hit counts; selection of the other comparison figures%s; share per bin.", YT));
    const double mx[NK] = {0.014, 0.37, 0.72}; const char* ml[NK] = {"PYTHIA K^{0}_{S} embedding (reference)", "single K^{0}_{S} embedding, reweighted", "MDC2-conditions simulation"};
    for (int k = 0; k < NK; k++) { TMarker* mm = new TMarker(mx[k], 0.971, MK[k]); mm->SetMarkerColor(COL[k]); mm->SetMarkerSize(1.6); mm->Draw(); hd.SetTextColor(COL[k]); hd.DrawLatex(mx[k] + 0.012, 0.971, ml[k]); } hd.SetTextColor(kBlack);
    hd.DrawLatex(0.010, 0.953, "Rows: 80908 (low rate);  sample / PYTHIA;  81556 (high rate);  sample / PYTHIA;  81556 / 80908.");
    hd.DrawLatex(0.010, 0.935, "No data: hit counts are not filled in the data trees.  #chi^{2}/ndf: against PYTHIA (rows 1, 3), between runs (row 5).");
    for (int j = 0; j < NCOL; j++) { const int v = j; for (int i = 0; i < 5; i++) { c->cd();
      TPad* pd = new TPad(Form("p_%d_%d", i, j), "", j / double(NCOL), (1 - top) * (1 - (i + 1) / 5.), (j + 1) / double(NCOL), (1 - top) * (1 - i / 5.)); pd->SetLeftMargin(0.21); pd->SetRightMargin(0.045); pd->SetTopMargin(0.05); pd->SetBottomMargin(0.19); pd->Draw(); pd->cd();
      TLatex tx; tx.SetNDC(); tx.SetTextSize(0.055); TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 2);
      if (i == 0 || i == 2) { const int r = i / 2; double ymax = 0; for (int k = 0; k < 2; k++) for (int b = 1; b <= V[v].nb; b++) ymax = std::max(ymax, P[FT[k]][r][v]->GetBinContent(b) + P[FT[k]][r][v]->GetBinError(b));
        frame(pd, v, 0, 1.7 * ymax, Form("share per bin, %s", RT[r])); TH1D* hh = (TH1D*) P[REF][r][v]->Clone(Form("hh_%d_%d", i, j)); hh->SetDirectory(nullptr); hh->SetLineColor(kGray + 1); hh->Draw("hist same");
        for (int k = NK - 1; k >= 0; k--) gr(P[FT[k]][r][v], OFF[k], COL[k], MK[k], 0)->Draw("P same");
        for (int k = 1; k < NK; k++) { const Cmp q = cmpsh(P[FT[k]][r][v], P[REF][r][v]); tx.SetTextColor(COL[k]); tx.DrawLatex(0.25, 0.955 - 0.068 * k, Form("%s #chi^{2}/ndf %.0f/%d", LB[k], q.chi2, q.ndf)); }
        const int bm = P[FT[2]][r][v]->GetMaximumBin(); if (P[FT[2]][r][v]->GetBinContent(bm) > 1.7 * ymax) { tx.SetTextColor(COL[2]); tx.DrawLatex(0.25, 0.955 - 0.068 * 3, Form("MDC2: %.0f%% at %.0f (above the frame)", 100 * P[FT[2]][r][v]->GetBinContent(bm), P[FT[2]][r][v]->GetBinCenter(bm))); } }
      else if (i == 1 || i == 3) { const int r = i / 2; frame(pd, v, 0, 2, Form("sample / PYTHIA, %d", RUN[r])); ln.DrawLine(V[v].lo, 1, V[v].hi, 1);
        for (int k = NK - 1; k >= 1; k--) gr(rat(P[FT[k]][r][v], P[REF][r][v], Form("q_%d_%d_%d", i, j, k)), OFF[k], COL[k], MK[k], 0.25)->Draw("P same"); }
      else { frame(pd, v, 0.4, 1.9, "run 81556 / run 80908"); ln.DrawLine(V[v].lo, 1, V[v].hi, 1);
        for (int k = 1; k >= 0; k--) gr(rat(P[FT[k]][1][v], P[FT[k]][0][v], Form("q_%d_%d_%d", i, j, k)), OFF[k], COL[k], MK[k], 0.25)->Draw("P same");
        for (int k = 0; k < 2; k++) { const Cmp q = cmpsh(P[FT[k]][1][v], P[FT[k]][0][v]); tx.SetTextColor(COL[k]); tx.DrawLatex(0.25, 0.885 - 0.068 * k, Form("%s #chi^{2}/ndf %.0f/%d", LB[k], q.chi2, q.ndf)); } } } }
    c->SaveAs(Form("%s/%s_hit.png", dir, figtag)); }
  printf("KVF done\n"); }
