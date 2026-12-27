// [hf-p007] dp9.C (user 2026-12-19): per-run D+- yield per single-vertex-crossing vertex from dp8.C selection K (kappa-corrected);
// per-run fit with mu/sigma fixed to the all-run fit; denominator = nEvP(run, xin_counts) x nvx1/evt (vcnt_runs sample). Usage: dp9.C+(list, counts, vcnt, outdir)
// Original: dp8.C (user 2026-12-17): dp7.C (selection A = p006 event class + reference cuts on X. Dong's merged ana591 KFP_Dplus files)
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

void dp9(const char* lst, const char* cnt, const char* vcnt, const char* od) {
  std::map<int, double> ev; { std::ifstream in(cnt); std::string a, f, k; double n; while (in >> a >> f >> k >> n) { std::string rest; std::getline(in, rest); if (a != "XC" || f == "TOTAL") continue; ev[atoi(f.substr(17, 8).c_str())] += n; } }
  std::map<int, double> nv1, nv; { std::ifstream in(vcnt); std::string l; while (std::getline(in, l)) { if (l.rfind("VCNT", 0) != 0) continue; std::istringstream ss(l); std::string t, w; int r; ss >> t >> r; while (ss >> w) { if (w == "nvx/evt") ss >> nv[r]; else if (w == "nvx1/evt") ss >> nv1[r]; } } }
  std::map<int, TH1D*> H; TH1D* hall = new TH1D("hall", "", 90, 1.69, 2.05); hall->SetDirectory(nullptr);
  const c9::Ch9 G = c9::chan("dplus"); const c6::Ch& C = G.C; std::map<std::string, c6::Kappa*> KM;
  std::ifstream in(lst); std::string f;
  while (in >> f) { const int run = atoi(f.substr(f.find("_run") + 4, 8).c_str()); const std::string mf = nnmap7(run);
    if (!KM.count(mf)) { KM[mf] = new c6::Kappa; if (!KM[mf]->load(mf.c_str())) { printf("DP9 cannot load %s\n", mf.c_str()); return; } }
    if (!H.count(run)) { H[run] = new TH1D(Form("h%d", run), Form("run %d;M(K#pi#pi) (GeV/c^{2});counts / 4 MeV", run), 90, 1.69, 2.05); H[run]->SetDirectory(nullptr); }
    TFile F(f.c_str()); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) continue; c6::Reader R(C, t);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->LoadTree(i); c6::Cand c; R.fill(c, KM[mf]); if (!c6::inclass(c)) continue; const double p = c.pt; if (p < 1.5 || p >= 10) continue; const bool lo = p < 2, hi = p >= 6;
      if (!(c.v[0] > 0.01 && c.v[1] > (lo ? 0.99 : 0.995) && c.v[2] > (lo ? 15 : 10) && c.v[3] < 10 && c.v[4] < (lo || hi ? 0.01 : 0.015))) continue;
      H[run]->Fill(c.m); hall->Fill(c.m); } printf("DP9 file %s done\n", f.c_str()); fflush(stdout); }
  FILE* ft = fopen(Form("%s/dp9.txt", od), "w"); auto out = [&](const char* s) { printf("%s", s); fprintf(ft, "%s", s); };
  FR A = fitit(hall, false); out(Form("DP9 all runs | entries %.0f | N %.1f +- %.1f | mu %.1f sigma %.1f MeV (fixed in per-run fits)\n", hall->GetEntries(), A.N, A.eN, 1000 * A.mu, 1000 * A.s));
  out("# run | events | nvx/evt nvx1/evt | entries | N eN (mu,sigma fixed) | N/(events*nvx1) x1e8 err | N free-fit eN mu sigma\n");
  const int nr = H.size(); const int nc = 6, nrow = (nr + nc - 1) / nc; TCanvas cv("cv", "", 400 * nc, 300 * nrow); cv.Divide(nc, nrow); int ip = 0;
  for (auto& [r, h] : H) { cv.cd(++ip); FR q = fitit(h, true, A.mu, A.s); FR fr = fitit(h, false); const double den = ev[r] * nv1[r];
    out(Form("%d | %.0f | %.3f %.3f | %.0f | %.1f %.1f | %.3f %.3f | %.1f %.1f %.1f %.1f\n", r, ev[r], nv[r], nv1[r], h->GetEntries(), q.N, q.eN, den > 0 ? 1e8 * q.N / den : -1, den > 0 ? 1e8 * q.eN / den : -1, fr.N, fr.eN, 1000 * fr.mu, 1000 * fr.s)); }
  cv.SaveAs(Form("%s/dp9_runs.png", od)); cv.SaveAs(Form("%s/dp9_runs.pdf", od)); fclose(ft); printf("DP9 DONE\n"); }
