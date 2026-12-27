// [hf-p007] dp8.C (user 2026-12-17): dp7.C (selection A = p006 event class + reference cuts on X. Dong's merged ana591 KFP_Dplus files)
// with the ana591 momentum-scale (kappa) maps of H. Jheng (/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map, "ana591privateKFP" 2026-12-15
// versions: run80904to80915, run81556to81566, run81575to81586, run81600to81609; 80880 uses the 80904-80915 map). The D+ mass is recomputed
// from the daughters (PDG masses from track_N_PDG_ID) with kappa-corrected pT (c6::Reader::fill, as the p006 skims); pT bins in corrected pT.
// Also the recomputed mass without kappa (R) for reference. Usage: dp8.C+("file list", "xin_counts.txt", "outdir")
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
static const int NB = 5; static const double E[NB + 1] = {1.5, 2, 3, 4, 6, 10};
static std::string nnmap7(int r) { const std::string M = getenv("HFC_NNMAP7") ? getenv("HFC_NNMAP7") : "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana591privateKFP_2026p007_v001_";
  const std::string p = r <= 80915 ? "run80904to80915" : (r <= 81566 ? "run81556to81566" : (r <= 81586 ? "run81575to81586" : "run81600to81609")); return M + p + "_20261215/kappa_lookup.csv"; }
struct FR { double N = 0, eN = 0, mu = 0, emu = 0, s = 0, es = 0, chi2 = 0; int ndf = 0; };
static FR fitit(TH1D* h, bool draw) {
  FR r; if (h->GetEntries() < 30) return r; TF1 f("f", "[0]*0.004/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.87)+[5]*(x-1.87)^2", 1.70, 2.05);
  const double bk = std::max(1.0, h->Integral(h->FindBin(1.71), h->FindBin(1.78)) / 18.); f.SetParameters(std::max(10.0, 0.05 * h->Integral()), 1.858, 0.025, bk, 0, 0);
  f.SetParLimits(1, 1.83, 1.91); f.SetParLimits(2, 0.008, 0.05); h->Fit(&f, "LQRN0"); h->Fit(&f, "LQRN0");
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  if (draw) { h->SetMarkerStyle(20); h->SetMarkerSize(0.5); h->SetMinimum(0); h->Draw("E"); TF1* g = (TF1*) f.Clone(); g->SetLineColor(kRed); g->Draw("same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.15, 0.85, Form("N = %.0f #pm %.0f", r.N, r.eN)); t.DrawLatex(0.15, 0.79, Form("#mu = %.1f, #sigma = %.1f MeV", 1000 * r.mu, 1000 * r.s)); t.DrawLatex(0.15, 0.73, Form("#chi^{2}/ndf = %.0f/%d", r.chi2, r.ndf)); }
  return r; }
void dp8(const char* lst, const char* cnt, const char* od) {
  std::map<int, double> ev; { std::ifstream in(cnt); std::string a, f, k; double n; while (in >> a >> f >> k >> n) { std::string rest; std::getline(in, rest); if (a != "XC" || f == "TOTAL") continue; ev[atoi(f.substr(17, 8).c_str())] += n; } }
  double evtot = 0; for (auto& [r, n] : ev) evtot += n;
  const char* SN[2] = {"R_raw-recomputed", "K_kappa-corrected"};
  TH1D* h[2][NB + 1]; for (int k = 0; k < 2; k++) for (int b = 0; b <= NB; b++) { h[k][b] = new TH1D(Form("h%d_%d", k, b), Form("%s D^{+} %s GeV/c;M(K#pi#pi) (GeV/c^{2});counts / 4 MeV", SN[k], b < NB ? Form("%.1f-%.1f", E[b], E[b + 1]) : "1.5-10"), 90, 1.69, 2.05); h[k][b]->SetDirectory(nullptr); }
  const c9::Ch9 G = c9::chan("dplus"); const c6::Ch& C = G.C;  /* c6::chan has only lc, dstar; D+ is in c9 */ std::map<std::string, c6::Kappa*> KM; long nall = 0, nsel[2] = {0, 0};
  std::ifstream in(lst); std::string f;
  while (in >> f) { const int run = atoi(f.substr(f.find("_run") + 4, 8).c_str()); const std::string mf = nnmap7(run);
    if (!KM.count(mf)) { KM[mf] = new c6::Kappa; if (!KM[mf]->load(mf.c_str())) { printf("DP8 cannot load %s\n", mf.c_str()); return; } printf("DP8 map %s\n", mf.c_str()); }
    TFile F(f.c_str()); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) continue; c6::Reader R(C, t);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->LoadTree(i); nall++;
      for (int k = 0; k < 2; k++) { c6::Cand c; R.fill(c, k ? KM[mf] : nullptr); if (!c6::inclass(c)) continue; const double p = c.pt; if (p < 1.5 || p >= 10) continue; const bool lo = p < 2, hi = p >= 6;
        if (!(c.v[0] > 0.01 && c.v[1] > (lo ? 0.99 : 0.995) && c.v[2] > (lo ? 15 : 10) && c.v[3] < 10 && c.v[4] < (lo || hi ? 0.01 : 0.015))) continue;
        nsel[k]++; int b = 0; while (b < NB && p >= E[b + 1]) b++; h[k][b]->Fill(c.m); h[k][NB]->Fill(c.m); } } }
  TCanvas cv("cv", "", 2400, 900); cv.Divide(NB + 1, 2); FILE* ft = fopen(Form("%s/dp8.txt", od), "w"); auto out = [&](const char* s) { printf("%s", s); fprintf(ft, "%s", s); };
  out(Form("DP8 events %.0f | D+ candidates %ld | selected R %ld K %ld\n", evtot, nall, nsel[0], nsel[1]));
  for (int k = 0; k < 2; k++) for (int b = 0; b <= NB; b++) { cv.cd(k * (NB + 1) + b + 1); FR r = fitit(h[k][b], true);
    out(Form("DP8 %s pT %s | entries %.0f | N %.1f +- %.1f (%.1f sigma) | mu %.1f +- %.1f MeV sigma %.1f +- %.1f MeV | chi2/ndf %.0f/%d\n", SN[k], b < NB ? Form("%.1f-%.1f", E[b], E[b + 1]) : "1.5-10 ", h[k][b]->GetEntries(), r.N, r.eN, r.eN > 0 ? r.N / r.eN : 0, 1000 * r.mu, 1000 * r.emu, 1000 * r.s, 1000 * r.es, r.chi2, r.ndf)); }
  cv.SaveAs(Form("%s/dp8_mass.png", od)); fclose(ft); printf("DP8 DONE\n"); }
