// [hf-v2x] dstfit2.C (2026-12-29): dstfit.C with the high-rate runs from $HFC_HI_RUNS if set (probes.sh: $HI_RUNS of the set), else the note's
// list as in dstfit.C. Nothing else is changed. Usage: dstfit2.C+(...) as dstfit.C.
// [hf-p007] dstfit.C (user 2026-12-22 "D*", rate probe): D*+- yield per vertex, low-rate vs high-rate runs, from the dstslim trees.
// dm = m(K pi pi_s) - m(K pi), right sign. Fit: Gaussian + a (dm - m_pi)^b exp(c (dm - m_pi)), likelihood, 0.140-0.165 GeV, 0.25 MeV bins.
// All-run fit with free mean (144.5-146.5 MeV) and width (0.2-1.5 MeV); low-rate and high-rate summed histograms with mean/width fixed to it.
// Classes: E0 = one vertex in the crossing (per N_ev x nvx1), E1 = no npv requirement (per N_ev x nvx). Wrong sign: same cuts, null check.
// Cut sets on |m(K pi)-m_D0|, D0 DIRA, D0 L/sigma_L, D0 pair DCA (cm), min D0-daughter pT, min D0-daughter |PV-DCA| (cm). D* pT 3-10 GeV/c.
// Usage: dstfit.C+("slim file list", "xin_counts_v3.txt", "vcnt_runs_v2.txt", "outdir")
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <cmath>
struct FR { double N = 0, eN = 0, mu = 0, emu = 0, s = 0, es = 0, chi2 = 0; int ndf = 0; };
static const double BW = 0.00025;
static FR fitit(TH1D* h, bool draw, double fmu = 0, double fs = 0) {
  FR r; if (h->GetEntries() < 30) return r; TF1 f("f", Form("[0]*%g/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]*pow(x-0.13957039,[4])*exp([5]*(x-0.13957039))", BW), 0.1400, 0.165);
  const double hi = std::max(0.5, h->Integral(h->FindBin(0.158), h->FindBin(0.1619)) / 16.); f.SetParameters(0, 0.14543, 0.0006, hi / 0.095, 0.5, -20);
  f.SetParLimits(1, 0.1445, 0.1465); f.SetParLimits(2, 0.0002, 0.0015); f.SetParLimits(4, 0.05, 3); f.SetParLimits(5, -300, 100);
  if (fmu > 0) { f.FixParameter(1, fmu); f.FixParameter(2, fs); } h->Fit(&f, "LQRN0"); h->Fit(&f, "LQRN0");
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  if (draw) { h->SetMarkerStyle(20); h->SetMarkerSize(0.4); h->SetMinimum(0); h->Draw("E"); TF1* g = (TF1*) f.Clone(); g->SetLineColor(kRed); g->SetNpx(500); g->Draw("same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.15, 0.85, Form("N = %.0f #pm %.0f", r.N, r.eN)); t.DrawLatex(0.15, 0.79, Form("#mu = %.2f, #sigma = %.2f MeV", 1000 * r.mu, 1000 * r.s)); t.DrawLatex(0.15, 0.73, Form("#chi^{2}/ndf = %.0f/%d", r.chi2, r.ndf)); }
  return r; }
struct CS { const char* n; double w, dira, ls, pd, mp, dca; };
static const int NS = 5; static const CS S[NS] = {{"A", 0.040, 0.95, 1, 0.020, 0.3, 0}, {"B", 0.040, 0.98, 2, 0.010, 0.5, 0}, {"C", 0.030, 0.99, 3, 0.010, 0.5, 0}, {"D", 0.040, 0.99, 3, 0.010, 0.8, 0}, {"E", 0.040, 0.98, 2, 0.010, 0.5, 0.005}};
static const int NP = 4; static const double PB[NP + 1] = {2, 3, 4, 6, 10};
static std::set<int> hfc_hi() { std::set<int> s = {80878, 80879, 81556, 81558, 81575, 81576, 81577, 81600, 81601}; const char* e = getenv("HFC_HI_RUNS");   // [hf-v2x]
  if (e) { s.clear(); std::istringstream ss(e); int r; while (ss >> r) s.insert(r); } return s; }   // high-rate runs: $HFC_HI_RUNS if set (probes.sh: $HI_RUNS), else the note's list
void dstfit2(const char* lst, const char* cnt, const char* vcnt, const char* od) {
  const std::set<int> HI = hfc_hi(); const double MD = 1.86484;
  std::map<int, double> ev; { std::ifstream in(cnt); std::string a, f, k; double n; while (in >> a >> f >> k >> n) { std::string rest; std::getline(in, rest); if (a != "XC" || f == "TOTAL") continue; ev[atoi(f.substr(17, 8).c_str())] += n; } }
  std::map<int, double> nv1, nv; { std::ifstream in(vcnt); std::string l; while (std::getline(in, l)) { if (l.rfind("VCNT", 0) != 0) continue; std::istringstream ss(l); std::string t, w; int r; ss >> t >> r; while (ss >> w) { if (w == "nvx/evt") ss >> nv[r]; else if (w == "nvx1/evt") ss >> nv1[r]; } } }
  double den[2][2] = {{0, 0}, {0, 0}}; int nrun[2] = {0, 0}; for (auto& [r, n] : ev) { const int g = HI.count(r) ? 1 : 0; den[0][g] += n * nv1[r]; den[1][g] += n * nv[r]; nrun[g]++; if (!(nv1[r] > 0)) printf("DSF NO vertex count for run %d\n", r); }
  TChain ch("d"); { std::ifstream in(lst); std::string f; while (in >> f) ch.Add(f.c_str()); } float b[17]; ch.SetBranchAddress("b", b); const Long64_t n = ch.GetEntries();
  TH1D* H[NS][2][3]; TH1D* W[NS][2]; TH1D* P[NS][NP]; auto mk = [](const char* nm, const char* ti) { TH1D* h = new TH1D(nm, ti, 100, 0.140, 0.165); h->SetDirectory(nullptr); return h; };
  for (int s = 0; s < NS; s++) { for (int c = 0; c < 2; c++) { for (int g = 0; g < 3; g++) H[s][c][g] = mk(Form("h%d_%d_%d", s, c, g), Form("set %s E%d %s, p_{T} 3-10;#Deltam (GeV/c^{2});counts / 0.25 MeV", S[s].n, c, g == 0 ? "all runs" : (g == 1 ? "low rate" : "high rate")));
      W[s][c] = mk(Form("w%d_%d", s, c), Form("set %s E%d wrong sign;#Deltam (GeV/c^{2});counts / 0.25 MeV", S[s].n, c)); } for (int p = 0; p < NP; p++) P[s][p] = mk(Form("p%d_%d", s, p), ""); }
  std::set<int> seen;
  for (Long64_t i = 0; i < n; i++) { ch.GetEntry(i); const int run = (int) b[16]; seen.insert(run); const int g = HI.count(run) ? 1 : 0;
    for (int s = 0; s < NS; s++) { if (!(b[5] > S[s].dira && b[6] > S[s].ls && b[7] < S[s].pd && b[10] > S[s].mp && b[9] > S[s].dca)) continue;
      const bool rs = fabs(b[1] - MD) < S[s].w, ws = fabs(b[3] - MD) < S[s].w;
      if (rs) for (int p = 0; p < NP; p++) if (b[4] >= PB[p] && b[4] < PB[p + 1]) P[s][p]->Fill(b[0]);
      if (b[4] < 3) continue;
      for (int c = 0; c < 2; c++) { if (c == 0 && b[13] != 1) continue; if (rs) { H[s][c][0]->Fill(b[0]); H[s][c][1 + g]->Fill(b[0]); } if (ws) W[s][c]->Fill(b[2]); } } }
  FILE* ft = fopen(Form("%s/dstfit.txt", od), "w"); auto out = [&](const char* s) { printf("%s", s); fprintf(ft, "%s", s); };
  out(Form("DSF slim entries %lld, runs in slim %zu, runs with events %zu (low %d, high %d)\n", n, seen.size(), ev.size(), nrun[0], nrun[1]));
  TCanvas cv("cv", "", 1600, 300 * NS); cv.Divide(4, NS);
  for (int s = 0; s < NS; s++) { const char* cuts = Form("|mKpi-mD0|<%.3f DIRA>%.2f L/s>%.0f pairDCA<%.3f minpT>%.1f minDCA>%.3f", S[s].w, S[s].dira, S[s].ls, S[s].pd, S[s].mp, S[s].dca); const std::string cs(cuts);
    for (int c = 0; c < 2; c++) { cv.cd(4 * s + 2 * c + 1); FR A = fitit(H[s][c][0], true); cv.cd(4 * s + 2 * c + 2); FR Hh = fitit(H[s][c][2], true, A.mu, A.s); FR L = fitit(H[s][c][1], false, A.mu, A.s); FR Ws = fitit(W[s][c], false, A.mu, A.s);
      out(Form("DSA set %s (%s) class E%d pT 3-10 | entries %.0f | N %.1f +- %.1f (%.1f sigma) | mu %.3f +- %.3f sigma %.3f +- %.3f MeV | chi2/ndf %.0f/%d | wrong sign N %.1f +- %.1f (entries %.0f)\n", S[s].n, cs.c_str(), c, H[s][c][0]->GetEntries(), A.N, A.eN, A.eN > 0 ? A.N / A.eN : 0,
               1000 * A.mu, 1000 * A.emu, 1000 * A.s, 1000 * A.es, A.chi2, A.ndf, Ws.N, Ws.eN, W[s][c]->GetEntries()));
      const double yl = 1e8 * L.N / den[c][0], el = 1e8 * L.eN / den[c][0], yh = 1e8 * Hh.N / den[c][1], eh = 1e8 * Hh.eN / den[c][1]; const bool ok = yl > 0 && yh > 0;
      out(Form("DSR set %s class E%d (fixed mu/sigma): low N %.1f +- %.1f (chi2/ndf %.0f/%d) = %.2f +- %.2f, high N %.1f +- %.1f (chi2/ndf %.0f/%d) = %.2f +- %.2f x1e-8 per vertex | high/low %.3f +- %.3f\n", S[s].n, c, L.N, L.eN, L.chi2, L.ndf, yl, el,
               Hh.N, Hh.eN, Hh.chi2, Hh.ndf, yh, eh, ok ? yh / yl : 0, ok ? yh / yl * hypot(el / yl, eh / yh) : 0)); }
    for (int p = 0; p < NP; p++) { FR q = fitit(P[s][p], false); out(Form("DSP set %s class E1 pT %.0f-%.0f | entries %.0f | N %.1f +- %.1f | mu %.3f sigma %.3f MeV | chi2/ndf %.0f/%d\n", S[s].n, PB[p], PB[p + 1], P[s][p]->GetEntries(), q.N, q.eN, 1000 * q.mu, 1000 * q.s, q.chi2, q.ndf)); } }
  cv.SaveAs(Form("%s/dstfit_mass.png", od)); fclose(ft); printf("DSTFIT DONE\n"); }
