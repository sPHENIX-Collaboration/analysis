// [hf-p007] dvsfit.C (user 2026-12-22): per-run D+- yields for the merged-single-vertex classes E0m(d), d = 0 (= E0), 0.5, 1, 2, 3 cm,
// and E1 (no vertex requirement), from cand_e1.txt (dp9d) + DVC lookups (dvtxsplit mode 1). Same fit as dp9 (mu, sigma fixed per class).
#include <TH1D.h>
#include <TF1.h>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
struct FR { double N = 0, eN = 0, mu = 0, s = 0; };
static FR fitit(TH1D* h, double fmu = 0, double fs = 0) {
  FR r; if (h->GetEntries() < 10) return r; TF1 f("f", "[0]*0.004/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.87)+[5]*(x-1.87)^2", 1.70, 2.05);
  const double bk = std::max(1.0, h->Integral(h->FindBin(1.71), h->FindBin(1.78)) / 18.); f.SetParameters(std::max(10.0, 0.05 * h->Integral()), 1.858, 0.025, bk, 0, 0);
  f.SetParLimits(1, 1.83, 1.91); f.SetParLimits(2, 0.008, 0.05); if (fmu > 0) { f.FixParameter(1, fmu); f.FixParameter(2, fs); } h->Fit(&f, "LQRN0"); h->Fit(&f, "LQRN0");
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.s = f.GetParameter(2); return r; }
void dvsfit(const char* cand, const char* dvc, const char* out) {
  const int NC = 6; const char* CN[NC] = {"E0", "E0m0.5", "E0m1", "E0m2", "E0m3", "E1"};
  std::map<std::string, std::vector<int>> flag; { std::ifstream in(dvc); std::string l; while (std::getline(in, l)) { if (l.rfind("DVC ", 0) != 0 || l.find("NO") == 4) continue;
      const auto p = l.find('|'), q = l.rfind('|'); std::string key = l.substr(4, p - 5); std::istringstream ss(l.substr(q + 1)); std::vector<int> v(4); for (auto& x : v) ss >> x; flag[key] = v; } }
  std::map<int, TH1D*> H[NC]; TH1D* A[NC]; for (int c = 0; c < NC; c++) { A[c] = new TH1D(Form("a%d", c), "", 90, 1.69, 2.05); A[c]->SetDirectory(nullptr); }
  long nmiss = 0; std::ifstream in(cand); std::string l;
  while (std::getline(in, l)) { std::istringstream ss(l); int run, npv; double evt, xing, pvz, m; ss >> run >> evt >> xing >> pvz >> npv >> m;
    bool in_[NC]; in_[0] = npv == 1; in_[5] = true;
    if (npv == 1) for (int d = 0; d < 4; d++) in_[1 + d] = true; else { auto it = flag.find(l); if (it == flag.end()) { nmiss++; for (int d = 0; d < 4; d++) in_[1 + d] = false; } else for (int d = 0; d < 4; d++) in_[1 + d] = it->second[d] == 1; }
    for (int c = 0; c < NC; c++) if (in_[c]) { if (!H[c].count(run)) { H[c][run] = new TH1D(Form("h%d_%d", c, run), "", 90, 1.69, 2.05); H[c][run]->SetDirectory(nullptr); } H[c][run]->Fill(m); A[c]->Fill(m); } }
  FILE* f = fopen(out, "w"); printf("DVSFIT flags %zu, npv>1 candidates without lookup %ld\n", flag.size(), nmiss);
  for (int c = 0; c < NC; c++) { FR a = fitit(A[c]); fprintf(f, "DVSFIT %s all | entries %.0f N %.1f %.1f mu %.1f s %.1f\n", CN[c], A[c]->GetEntries(), a.N, a.eN, 1000 * a.mu, 1000 * a.s); printf("DVSFIT %s all | entries %.0f N %.1f +- %.1f mu %.1f s %.1f\n", CN[c], A[c]->GetEntries(), a.N, a.eN, 1000 * a.mu, 1000 * a.s);
    for (auto& [r, h] : H[c]) { FR q = fitit(h, a.mu, a.s); fprintf(f, "DVSFIT %s %d %.0f %.1f %.1f\n", CN[c], r, h->GetEntries(), q.N, q.eN); } }
  fclose(f); }
