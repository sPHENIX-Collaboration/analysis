// [hf-p007] dp9f.C (2026-12-26; user "Yes" to a D+- rate ratio from free-width fits): dp9c.C plus fits of the summed mass histograms of run groups
// with free mean and width. Selection, kappa correction, classes (E0 = one-vertex class, E1 = E0 without npv==1, E2 = E1 also crossing 0), histograms
// (90 bins 1.69-2.05) and fit function are those of dp9c.C (copied below, not changed).
// Usage: dp9f.C+(list, counts, groups, outdir); groups = lines "run g", g = 0..3 (vertices per event < 10, 10-13, 13-17, >= 17).
// Output 1, dp9f_fixed.txt: the lines of dp9c.C (all-run fit per class; per-run fits with mean and width fixed to it), for an identity check against dp9c.txt.
// Output 2, dp9f.txt:
//   DP9F E<e> <grp> runs n events n entries n | free N eN mu emu s es chi2 ndf ok | fixed N eN chi2 ndf
//     grp = g0..g3, lo (g0-g2), hi (g3), all; summed histogram of the group; "free": mean and width free (limits 1.83-1.91 GeV, 8-50 MeV), as dp8.C;
//     "fixed": mean and width fixed to the all-run fit of the class; mu, s in MeV; ok = fit status 0 and mean, width off their limits.
//   DP9FR E<e> <run> g <g> entries n | free N eN mu emu s es ok | fixed N eN : the same two fits for each run.
// Output 3: dp9f_hist.root (summed histograms), dp9f_mass.png (classes E0 and E1, low- and high-rate groups, free fits).
#include "c9.h"
#include <TChain.h>
#include <TFile.h>
#include <TTreeFormula.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <fstream>
#include <map>
#include <sstream>
static const int NB = 5; static const double E[NB + 1] = {1.5, 2, 3, 4, 6, 10};
static std::string nnmap7(int r) { const std::string M = getenv("HFC_NNMAP7") ? getenv("HFC_NNMAP7") : "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana591privateKFP_2026p007_v001_";
  const std::string p = r <= 80915 ? "run80904to80915" : (r <= 81566 ? "run81556to81566" : (r <= 81586 ? "run81575to81586" : "run81600to81609")); return M + p + "_20261215/kappa_lookup.csv"; }
struct FR { double N = 0, eN = 0, mu = 0, emu = 0, s = 0, es = 0, chi2 = 0; int ndf = 0; };
static FR fitit(TH1D* h, bool draw, double fmu = 0, double fs = 0) {
  FR r; if (h->GetEntries() < 10) return r; TF1 f("f", "[0]*0.004/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.87)+[5]*(x-1.87)^2", 1.70, 2.05);
  const double bk = std::max(1.0, h->Integral(h->FindBin(1.71), h->FindBin(1.78)) / 18.); f.SetParameters(std::max(10.0, 0.05 * h->Integral()), 1.858, 0.025, bk, 0, 0);
  f.SetParLimits(1, 1.83, 1.91); f.SetParLimits(2, 0.008, 0.05); if (fmu > 0) { f.FixParameter(1, fmu); f.FixParameter(2, fs); } h->Fit(&f, "LQRN0"); h->Fit(&f, "LQRN0");
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  if (draw) { h->SetMarkerStyle(20); h->SetMarkerSize(0.5); h->SetMinimum(0); h->Draw("E"); TF1* g = (TF1*) f.Clone(); g->SetLineColor(kRed); g->Draw("same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.15, 0.85, Form("N = %.0f #pm %.0f", r.N, r.eN)); t.DrawLatex(0.15, 0.79, Form("#mu = %.1f, #sigma = %.1f MeV", 1000 * r.mu, 1000 * r.s)); t.DrawLatex(0.15, 0.73, Form("#chi^{2}/ndf = %.0f/%d", r.chi2, r.ndf)); }
  return r; }

#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TStyle.h>
#include <TLine.h>
struct FQ9 { FR r; int st = -1; bool ok = false; TF1* fn = nullptr; };
// fitit() with the fit status kept (same start values, limits and options)
static FQ9 fitq9(TH1D* h, double fmu = 0, double fs = 0) {
  static int nf = 0; FQ9 q; if (h->GetEntries() < 10) return q; TF1 f(Form("fq%d", nf++), "[0]*0.004/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.87)+[5]*(x-1.87)^2", 1.70, 2.05);
  const double bk = std::max(1.0, h->Integral(h->FindBin(1.71), h->FindBin(1.78)) / 18.); f.SetParameters(std::max(10.0, 0.05 * h->Integral()), 1.858, 0.025, bk, 0, 0);
  f.SetParLimits(1, 1.83, 1.91); f.SetParLimits(2, 0.008, 0.05); if (fmu > 0) { f.FixParameter(1, fmu); f.FixParameter(2, fs); } h->Fit(&f, "LQRN0"); TFitResultPtr fr = h->Fit(&f, "LQRN0S"); q.st = (int) fr;
  FR& r = q.r; r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  q.ok = q.st == 0 && r.eN > 0 && (fmu > 0 || (r.mu > 1.8305 && r.mu < 1.9095 && r.s > 0.0082 && r.s < 0.0495)); q.fn = (TF1*) f.Clone(Form("fc%d", nf)); return q; }

void dp9f(const char* lst, const char* cnt, const char* grp, const char* od) {
  std::map<int, int> RG; { std::ifstream ig(grp); int r, g; while (ig >> r >> g) RG[r] = g; } printf("DP9F groups for %d runs\n", (int) RG.size());
  std::map<int, double> ev; { std::ifstream in(cnt); std::string a, f, k; double n; while (in >> a >> f >> k >> n) { std::string rest; std::getline(in, rest); if (a != "XC" || f == "TOTAL") continue; ev[atoi(f.substr(17, 8).c_str())] += n; } }
  const int NE = 3; std::map<int, TH1D*> H[NE]; TH1D* hall[NE]; for (int e = 0; e < NE; e++) { hall[e] = new TH1D(Form("hall%d", e), "", 90, 1.69, 2.05); hall[e]->SetDirectory(nullptr); }
  const c9::Ch9 G = c9::chan("dplus"); const c6::Ch& C = G.C; std::map<std::string, c6::Kappa*> KM;
  std::ifstream in(lst); std::string f;
  while (in >> f) { const int run = atoi(f.substr(f.find("_run") + 4, 8).c_str()); const std::string mf = nnmap7(run);
    if (!KM.count(mf)) { KM[mf] = new c6::Kappa; if (!KM[mf]->load(mf.c_str())) { printf("DP9 cannot load %s\n", mf.c_str()); return; } }
    for (int e = 0; e < NE; e++) if (!H[e].count(run)) { H[e][run] = new TH1D(Form("h%d_%d", e, run), Form("E%d run %d;M(K#pi#pi) (GeV/c^{2});counts / 4 MeV", e, run), 90, 1.69, 2.05); H[e][run]->SetDirectory(nullptr); }
    TFile F(f.c_str()); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) continue; c6::Reader R(C, t);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->LoadTree(i); c6::Cand c; R.fill(c, KM[mf]); const bool e1 = fabs(c.pvz) < 10 && c.xing == c.xingmin && c.xing >= 1 && c.xing <= 359, e2 = fabs(c.pvz) < 10 && c.xing == c.xingmin && c.xing >= 0 && c.xing <= 359, e0 = c6::inclass(c); if (!e2) continue; const double p = c.pt; if (p < 1.5 || p >= 10) continue; const bool lo = p < 2, hi = p >= 6;
      if (!(c.v[0] > 0.01 && c.v[1] > (lo ? 0.99 : 0.995) && c.v[2] > (lo ? 15 : 10) && c.v[3] < 10 && c.v[4] < (lo || hi ? 0.01 : 0.015))) continue;
      const bool in[NE] = {e0, e1, e2}; for (int e = 0; e < NE; e++) if (in[e]) { H[e][run]->Fill(c.m); hall[e]->Fill(c.m); } } printf("DP9 file %s done\n", f.c_str()); fflush(stdout); }
  for (int e = 0; e < NE; e++) for (auto& [r, h] : H[e]) if (!RG.count(r)) { printf("DP9F STOP: run %d has no group\n", r); return; }
  // 1) the lines of dp9c.C
  FILE* ft = fopen(Form("%s/dp9f_fixed.txt", od), "w"); FR A[NE];
  for (int e = 0; e < NE; e++) { A[e] = fitit(hall[e], false); fprintf(ft, "DP9C E%d all runs | entries %.0f | N %.1f +- %.1f | mu %.1f sigma %.1f MeV\n", e, hall[e]->GetEntries(), A[e].N, A[e].eN, 1000 * A[e].mu, 1000 * A[e].s);
    for (auto& [r, h] : H[e]) { FR q = fitit(h, false, A[e].mu, A[e].s); fprintf(ft, "DP9C E%d %d %.0f %.0f %.1f %.1f\n", e, r, ev[r], h->GetEntries(), q.N, q.eN); } }
  fclose(ft);
  // 2) run groups: summed histograms, free and fixed mean / width
  FILE* fg = fopen(Form("%s/dp9f.txt", od), "w"); TFile fo(Form("%s/dp9f_hist.root", od), "RECREATE");
  const int NGS = 7; const char* GN[NGS] = {"g0", "g1", "g2", "g3", "lo", "hi", "all"}; TH1D* SM[NE][NGS]; FQ9 QF[NE][NGS];
  for (int e = 0; e < NE; e++) for (int k = 0; k < NGS; k++) { TH1D* s = new TH1D(Form("s%d_%s", e, GN[k]), "", 90, 1.69, 2.05); s->SetDirectory(nullptr); int nr = 0; double nev = 0;
      for (auto& [r, h] : H[e]) { const int g = RG[r]; const bool sel = k < 4 ? g == k : (k == 4 ? g < 3 : (k == 5 ? g == 3 : true)); if (sel) { s->Add(h); nr++; nev += ev[r]; } }
      FQ9 w = fitq9(s), x = fitq9(s, A[e].mu, A[e].s); SM[e][k] = s; QF[e][k] = w; fo.cd(); s->Write();
      fprintf(fg, "DP9F E%d %-3s runs %d events %.0f entries %.0f | free N %.1f %.1f mu %.2f %.2f s %.2f %.2f chi2 %.1f %d ok %d | fixed N %.1f %.1f chi2 %.1f %d\n", e, GN[k], nr, nev, s->GetEntries(),
              w.r.N, w.r.eN, 1000 * w.r.mu, 1000 * w.r.emu, 1000 * w.r.s, 1000 * w.r.es, w.r.chi2, w.r.ndf, (int) w.ok, x.r.N, x.r.eN, x.r.chi2, x.r.ndf); }
  for (int e = 0; e < NE; e++) for (auto& [r, h] : H[e]) { FQ9 w = fitq9(h), x = fitq9(h, A[e].mu, A[e].s);
      fprintf(fg, "DP9FR E%d %d g %d entries %.0f | free N %.1f %.1f mu %.2f %.2f s %.2f %.2f ok %d | fixed N %.1f %.1f\n", e, r, RG[r], h->GetEntries(), w.r.N, w.r.eN, 1000 * w.r.mu, 1000 * w.r.emu, 1000 * w.r.s, 1000 * w.r.es, (int) w.ok, x.r.N, x.r.eN); }
  fclose(fg); fo.Close();
  // 3) figure: classes E0, E1 x low-, high-rate group
  gStyle->SetOptStat(0); gStyle->SetPadLeftMargin(0.14); gStyle->SetPadBottomMargin(0.14); gStyle->SetPadRightMargin(0.04); gStyle->SetPadTopMargin(0.05);
  TCanvas c("c", "", 1500, 1150); c.Divide(2, 2, 0.002, 0.002); const char* EN[2] = {"one-vertex class", "no one-vertex requirement"}; const char* RN[2] = {"low-rate runs", "high-rate runs"};
  for (int e = 0; e < 2; e++) for (int k = 0; k < 2; k++) { c.cd(1 + k + 2 * e); TH1D* s = SM[e][4 + k]; const FQ9& w = QF[e][4 + k]; s->SetTitle(";M(K#pi#pi) (GeV/c^{2});candidates / 4 MeV"); s->SetMarkerStyle(20); s->SetMarkerSize(0.8); s->SetLineColor(kBlack);
      s->GetXaxis()->SetTitleSize(0.055); s->GetYaxis()->SetTitleSize(0.055); s->GetXaxis()->SetLabelSize(0.048); s->GetYaxis()->SetLabelSize(0.048); s->GetYaxis()->SetTitleOffset(1.2); s->SetMinimum(0); s->SetMaximum(1.45 * s->GetMaximum()); s->Draw("E");
      if (w.fn) { w.fn->SetLineColor(kRed + 1); w.fn->SetLineWidth(2); w.fn->Draw("same"); }
      TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.18, 0.88, Form("%s, %s", EN[e], RN[k])); t.DrawLatex(0.18, 0.82, Form("N = %.0f #pm %.0f", w.r.N, w.r.eN));
      t.DrawLatex(0.18, 0.76, Form("#mu = %.1f #pm %.1f MeV, #sigma = %.1f #pm %.1f MeV", 1000 * w.r.mu, 1000 * w.r.emu, 1000 * w.r.s, 1000 * w.r.es)); t.DrawLatex(0.18, 0.70, Form("#chi^{2}/ndf = %.0f/%d", w.r.chi2, w.r.ndf)); }
  c.SaveAs(Form("%s/dp9f_mass.png", od)); printf("DP9F DONE\n"); }
