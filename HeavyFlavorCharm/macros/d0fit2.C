// [hf-v2] d0fit2.C (2026-12-28): d0fit.C with one more cut set, A5 = set A with both daughters above pT 0.5 GeV/c (the cut of the D0 channel in
// X. Dong's second production; there set A is cut at 0.5 by the production and equals A5), and with two more starting points of the all-run
// fit: the result of another start is taken if its likelihood minimum is lower by more than 0.5 (line D0M). The fit of d0fit.C can end at the
// limits of mean and width (seen for set C, one-vertex class); a fit that still ends at a limit is flagged (line D0L). Fits with fixed mean and
// width are unchanged. High-rate runs: $HFC_HI_RUNS if set (probes.sh sets it to $HI_RUNS of the set), else the note's list. Usage as d0fit.C.
// [hf-p007] d0fit.C (user 2026-12-22, D0 -> K pi rate probe): per-run D0 yield per vertex from the d0slim trees, as dp9.C does for D+-.
// Cut sets on (v0 min |trk PV-DCA| cm, v1 DIRA, v2 L/sigma_L, v3 vtx chi2/ndf, v4 pair DCA cm, min daughter pT); D0 pT 1.5-10 GeV/c.
// Classes: E0 = one vertex in the crossing (npv == 1; normalised per N_ev x nvx1), E1 = no npv requirement (per N_ev x nvx).
// Fits: Gaussian + quadratic, likelihood, 1.70-2.05 (4 MeV bins); per-run fits with mean/width fixed to the all-run fit of the same set/class.
// Usage: d0fit.C+("slim file list", "xin_counts_v3.txt", "vcnt_runs_v2.txt", "outdir")
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <array>
#include <vector>
#include <cmath>
struct FR { double N = 0, eN = 0, mu = 0, emu = 0, s = 0, es = 0, chi2 = 0; int ndf = 0; int alt = 0; double fc0 = 0, fc = 0; };
static FR fitit(TH1D* h, bool draw, double fmu = 0, double fs = 0) {
  FR r; if (h->GetEntries() < 10) return r; TF1 f("f", "[0]*0.004/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.87)+[5]*(x-1.87)^2", 1.70, 2.05);
  const double bk = std::max(1.0, h->Integral(h->FindBin(1.71), h->FindBin(1.78)) / 18.); f.SetParameters(std::max(10.0, 0.02 * h->Integral()), 1.865, 0.02, bk, 0, 0);
  f.SetParLimits(1, 1.83, 1.91); f.SetParLimits(2, 0.008, 0.05); if (fmu > 0) { f.FixParameter(1, fmu); f.FixParameter(2, fs); } h->Fit(&f, "LQRN0"); double fc = h->Fit(&f, "LQRN0S")->MinFcnValue(); r.fc0 = fc;
  if (fmu <= 0) { const double n0 = std::max(10.0, 0.02 * h->Integral()); const double A[2][3] = {{0.8 * n0, 1.870, 0.027}, {1.45 * n0, 1.865, 0.025}};   // [hf-v2] two more starts
    for (int a = 0; a < 2; a++) { TF1 g(f); g.SetParameters(A[a][0], A[a][1], A[a][2], bk, 0, 0); h->Fit(&g, "LQRN0"); const double gc = h->Fit(&g, "LQRN0S")->MinFcnValue();
      if (gc < fc - 0.5) { for (int i = 0; i < 6; i++) { f.SetParameter(i, g.GetParameter(i)); f.SetParError(i, g.GetParError(i)); } f.SetChisquare(g.GetChisquare()); f.SetNDF(g.GetNDF()); fc = gc; r.alt = a + 1; } } }
  r.fc = fc;
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  if (draw) { h->SetMarkerStyle(20); h->SetMarkerSize(0.5); h->SetMinimum(0.7 * h->GetMinimum()); h->Draw("E"); TF1* g = (TF1*) f.Clone(); g->SetLineColor(kRed); g->Draw("same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.15, 0.85, Form("N = %.0f #pm %.0f", r.N, r.eN)); t.DrawLatex(0.15, 0.79, Form("#mu = %.1f, #sigma = %.1f MeV", 1000 * r.mu, 1000 * r.s)); t.DrawLatex(0.15, 0.73, Form("#chi^{2}/ndf = %.0f/%d", r.chi2, r.ndf)); }
  return r; }
static std::set<int> hfc_hi() { std::set<int> s = {80878, 80879, 81556, 81558, 81575, 81576, 81577, 81600, 81601}; const char* e = getenv("HFC_HI_RUNS");   // [hf-v2x]
  if (e) { s.clear(); std::istringstream ss(e); int r; while (ss >> r) s.insert(r); } return s; }   // high-rate runs: $HFC_HI_RUNS if set (probes.sh: $HI_RUNS), else the note's list
struct CS { const char* n; double v0, v1, v2, v3, v4, mp; };
static const int NS = 7; static const CS S[NS] = {{"A_Dpm-like", 0.010, 0.995, 10, 10, 0.015, 0.0}, {"A5_Dpm-like", 0.010, 0.995, 10, 10, 0.015, 0.5}, {"B", 0.008, 0.995, 5, 10, 0.010, 0.5}, {"C", 0.006, 0.990, 3, 10, 0.010, 0.6},
  {"D", 0.010, 0.998, 5, 10, 0.008, 0.7}, {"E", 0.012, 0.995, 8, 10, 0.010, 0.5}, {"F", 0.008, 0.998, 3, 5, 0.006, 0.8}};
void d0fit2(const char* lst, const char* cnt, const char* vcnt, const char* od) {
  const std::set<int> HI = hfc_hi();
  std::map<int, double> ev; { std::ifstream in(cnt); std::string a, f, k; double n; while (in >> a >> f >> k >> n) { std::string rest; std::getline(in, rest); if (a != "XC" || f == "TOTAL") continue; ev[atoi(f.substr(17, 8).c_str())] += n; } }
  std::map<int, double> nv1, nv; { std::ifstream in(vcnt); std::string l; while (std::getline(in, l)) { if (l.rfind("VCNT", 0) != 0) continue; std::istringstream ss(l); std::string t, w; int r; ss >> t >> r; while (ss >> w) { if (w == "nvx/evt") ss >> nv[r]; else if (w == "nvx1/evt") ss >> nv1[r]; } } }
  TChain ch("d"); { std::ifstream in(lst); std::string f; while (in >> f) ch.Add(f.c_str()); }
  float b[16]; ch.SetBranchAddress("b", b); const Long64_t n = ch.GetEntries();
  std::map<int, TH1D*> H[NS][2]; TH1D* hall[NS][2]; TH1D* hgr[NS][2][2]; double npid[2] = {0, 0};
  for (int s = 0; s < NS; s++) for (int c = 0; c < 2; c++) { hall[s][c] = new TH1D(Form("hall%d_%d", s, c), Form("set %s, class E%d, all runs;M(K#pi) (GeV/c^{2});counts / 4 MeV", S[s].n, c), 90, 1.69, 2.05); hall[s][c]->SetDirectory(nullptr);
    for (int g = 0; g < 2; g++) { hgr[s][c][g] = new TH1D(Form("hg%d_%d_%d", s, c, g), "", 90, 1.69, 2.05); hgr[s][c][g]->SetDirectory(nullptr); } }
  for (Long64_t i = 0; i < n; i++) { ch.GetEntry(i); const int run = (int) b[15]; if (b[1] < 1.5 || b[1] >= 10) continue; npid[b[14] > 0 ? 0 : 1]++;
    for (int s = 0; s < NS; s++) { if (!(b[3] > S[s].v0 && b[4] > S[s].v1 && b[5] > S[s].v2 && b[6] < S[s].v3 && b[7] < S[s].v4 && b[9] > S[s].mp)) continue;
      for (int c = 0; c < 2; c++) { if (c == 0 && b[8] != 1) continue; TH1D*& h = H[s][c][run]; if (!h) { h = new TH1D(Form("h%d_%d_%d", s, c, run), Form("run %d", run), 90, 1.69, 2.05); h->SetDirectory(nullptr); }
        h->Fill(b[0]); hall[s][c]->Fill(b[0]); hgr[s][c][HI.count(run) ? 1 : 0]->Fill(b[0]); } } }
  FILE* ft = fopen(Form("%s/d0fit.txt", od), "w"); auto out = [&](const char* s) { printf("%s", s); fprintf(ft, "%s", s); };
  out(Form("D0F slim entries %lld, pT 1.5-10: D0_PDG_ID > 0 %.0f, < 0 %.0f; runs with events %zu\n", n, npid[0], npid[1], ev.size()));
  TCanvas cv("cv", "", 1500, 300 * NS); cv.Divide(4, NS);
  for (int s = 0; s < NS; s++) for (int c = 0; c < 2; c++) {
    cv.cd(4 * s + 2 * c + 1); FR A = fitit(hall[s][c], true); cv.cd(4 * s + 2 * c + 2); FR Hh = fitit(hgr[s][c][1], true, A.mu, A.s); FR L = fitit(hgr[s][c][0], false, A.mu, A.s);
    out(Form("D0A set %s (PVDCA>%.3f DIRA>%.3f L/s>%.0f chi2<%.0f pairDCA<%.3f minpT>%.1f) class E%d | entries %.0f | N %.1f +- %.1f (%.1f sigma) | mu %.1f +- %.1f sigma %.1f +- %.1f MeV | chi2/ndf %.0f/%d\n", S[s].n, S[s].v0, S[s].v1, S[s].v2, S[s].v3, S[s].v4, S[s].mp, c,
             hall[s][c]->GetEntries(), A.N, A.eN, A.eN > 0 ? A.N / A.eN : 0, 1000 * A.mu, 1000 * A.emu, 1000 * A.s, 1000 * A.es, A.chi2, A.ndf));
    if (A.alt) out(Form("D0M set %s class E%d: all-run fit taken from start %d (minimum %.2f; the start of d0fit.C ends at %.2f)\n", S[s].n, c, A.alt, A.fc, A.fc0));
    if (fabs(A.mu - 1.83) < 1e-4 || fabs(A.mu - 1.91) < 1e-4 || fabs(A.s - 0.008) < 1e-5 || fabs(A.s - 0.05) < 1e-5) out(Form("D0L set %s class E%d: the all-run fit ends at a limit of mean or width; the yields of this set and class are not usable\n", S[s].n, c));
    double dl = 0, dh = 0, sw[2] = {0, 0}, swx[2] = {0, 0}, chi[2] = {0, 0}; int nr[2] = {0, 0}; std::vector<std::array<double, 3>> pts;
    for (auto& [r, h] : H[s][c]) { const double vx = c == 0 ? nv1[r] : nv[r]; const double den = ev[r] * vx; if (den <= 0) { out(Form("D0R %s E%d %d NO denominator\n", S[s].n, c, r)); continue; }
      FR q = fitit(h, false, A.mu, A.s); const int g = HI.count(r) ? 1 : 0; (g ? dh : dl) += den; const double y = 1e8 * q.N / den, e = 1e8 * q.eN / den;
      out(Form("D0R %s E%d %d | %.0f | %.3f %.3f | %.0f | %.1f %.1f | %.2f %.2f | %s\n", S[s].n, c, r, ev[r], nv[r], nv1[r], h->GetEntries(), q.N, q.eN, y, e, g ? "H" : "L"));
      if (e > 0) { sw[g] += 1 / (e * e); swx[g] += y / (e * e); nr[g]++; pts.push_back({double(g), y, e}); } }
    double m[2], em[2]; for (int g = 0; g < 2; g++) { m[g] = sw[g] > 0 ? swx[g] / sw[g] : 0; em[g] = sw[g] > 0 ? 1 / sqrt(sw[g]) : 0; } for (auto& p : pts) chi[int(p[0])] += pow((p[1] - m[int(p[0])]) / p[2], 2);
    const double rr = m[0] > 0 ? m[1] / m[0] : 0, er = m[0] > 0 && m[1] > 0 ? rr * hypot(em[0] / m[0], em[1] / m[1]) : 0;
    out(Form("D0G %s E%d per-run fits: low %.2f +- %.2f (%d runs, chi2 %.1f) high %.2f +- %.2f (%d runs, chi2 %.1f) x1e-8 per vertex | high/low %.3f +- %.3f\n", S[s].n, c, m[0], em[0], nr[0], chi[0], m[1], em[1], nr[1], chi[1], rr, er));
    const double yl = dl > 0 ? 1e8 * L.N / dl : 0, el = dl > 0 ? 1e8 * L.eN / dl : 0, yh = dh > 0 ? 1e8 * Hh.N / dh : 0, eh = dh > 0 ? 1e8 * Hh.eN / dh : 0;
    out(Form("D0S %s E%d summed hists (fixed mu/sigma): low N %.1f +- %.1f = %.2f +- %.2f, high N %.1f +- %.1f = %.2f +- %.2f x1e-8 per vertex | high/low %.3f +- %.3f\n", S[s].n, c, L.N, L.eN, yl, el, Hh.N, Hh.eN, yh, eh,
             yl > 0 ? yh / yl : 0, yl > 0 && yh > 0 ? yh / yl * hypot(el / yl, eh / yh) : 0)); }
  cv.SaveAs(Form("%s/d0fit_mass.png", od)); fclose(ft); printf("D0FIT DONE\n"); }
