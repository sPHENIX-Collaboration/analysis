// [lfv0-cutsys17] cutsys6.C for ana591_2026p007 (17 CV::PB bins), user decision 12-29 "cut variations: yes":
//  - daughter pT (user 12-29): nominal 0.20 GeV/c, tight 0.25, loose 0.15 (CS17_PT* macros; the first 12-29 run used 0.15 / 0.20 / none).
//    Other cuts as cutsys6.C.
//  - thin bins pooled: a bin whose nominal embedding effective entries (I^2/V) < NMIN (30) or whose nominal data signal is below
//    5 times its error is pooled with its upper neighbours (lower at the top) until both hold; the pooled result is printed for every
//    bin of the pool ("pool lo-hi"). Lambda / Lambda-bar bins below 0.4 GeV/c are skipped (not filled).
//  - otherwise identical to cutsys6.C (Barlow subset covariance, larger of tight/loose, quadrature sum; CUTSYS / CUTSUM lines).
// embper: tokens -> cv_<token>.root, "@" replaced by 0 (crossing 0) / x (crossings 1-359); tokens without "@" are used for both.
// Data: N-1 histograms (dirs x0 = crossing 0 + bit 12, x1 = crossings 1-359; signal region minus linear sidebands).
// Embedding: truth-matched N-1 histograms (cv_<token>.root), pT-weighted.
// Daughter cuts are booked per daughter: the candidate-level ratio is approximated by the square of the per-daughter ratio.
#include "cutvars.h"
#include <TFile.h>
#include <TH1D.h>
#include <sstream>
#ifndef CS17_PTN
#define CS17_PTN 0.20
#define CS17_PTT 0.25
#define CS17_PTL 0.15
#endif
struct CutDef { const char* var; bool ge; double nom, tight, loose; };  // loose < 0 for "ge" cuts with no loose variation: skipped
const std::vector<CutDef> CUTS = {
  {"dcapv", true, 0.02, 0.03, 0.013}, {"ptd", true, CS17_PTN, CS17_PTT, CS17_PTL}, {"tpc", true, 19.5, 24.5, 14.5}, {"dca12", false, 0.025, 0.015, 0.04},
  {"dca12xy", false, 1.25, 0.8, 2.0}, {"omdira", false, 0.01, 0.005, 0.02}, {"vvol", false, 1e-7, 5e-8, 2e-7}, {"svd", false, -0.15, -0.3, -0.05}};
const double NMIN = 30, ZMIN = 5;
static int vidx(const char* n) { for (size_t v = 0; v < CV::VARS.size(); v++) if (std::string(CV::VARS[v].name) == n) return v; return -1; }
static void passint(TH1* h, bool ge, double c, double& I, double& V) { I = V = 0; if (!h) return; const int n = h->GetNbinsX(); int ib = 1; double best = 1e30;
  for (int i = 1; i <= n + 1; i++) { double e = h->GetXaxis()->GetBinLowEdge(i); double d = fabs(e - c) / std::max(fabs(c), 1e-30); if (d < best) { best = d; ib = i; } }
  int a = ge ? ib : 0, b = ge ? n + 1 : ib - 1; for (int i = a; i <= b; i++) { I += h->GetBinContent(i); V += pow(h->GetBinError(i), 2); } }
void cutsys17(const char* fk, const char* fl, const char* embdir, const char* embper) {
  TFile* FD[2] = {TFile::Open(fk), TFile::Open(fl)}; std::vector<TFile*> FE[2]; { std::stringstream ss(embper); std::string p; while (ss >> p) for (int k = 0; k < 2; k++) { std::string q = p; size_t a = q.find("@"); if (a != std::string::npos) q.replace(a, 1, k ? "x" : "0"); FE[k].push_back(TFile::Open(Form("%s/cv_%s.root", embdir, q.c_str()))); } }
  const char* XN[2] = {"x0", "x1"}; printf("CUTSYS17 daughter pT nominal %.2f tight %.2f loose %.2f; pooling NMIN %.0f emb neff, data S > %.0f err\n", CUTS[1].nom, CUTS[1].tight, CUTS[1].loose, NMIN, ZMIN);
  static double SY[2][3][CV::NB + 1][16], DL[2][3][CV::NB + 1][16][2], SG[2][3][CV::NB + 1][16][2];
  for (int k = 0; k < 2; k++) for (int s = 0; s < 3; s++) { TFile* F = FD[s ? 1 : 0]; const double (*W)[2] = s ? CV::WL : CV::WK;
    double WS = W[0][1] - W[0][0], WLw = W[1][1] - W[1][0], WR = W[2][1] - W[2][0], mS = (W[0][0] + W[0][1]) / 2, mL = (W[1][0] + W[1][1]) / 2, mR = (W[2][0] + W[2][1]) / 2;
    double wR = WS * (mS - mL) / (WR * (mR - mL)), wL = (WS - wR * WR) / WLw; const double wr[3] = {1, -wL, -wR};
    // sums over a bin range [b1, b2] (b1 = b2 = NB: the all-pT histograms)
    auto data = [&](const CutDef& C, int b1, int b2, double c, double& I, double& V) { I = V = 0; for (int b = b1; b <= b2; b++) for (int r = 0; r < 3; r++) { TH1* h = (TH1*) F->Get(Form("%s/cv_%s_b%d_%s_r%d", XN[k], CV::SPN[s], b, C.var, r)); double i, vv; passint(h, C.ge, c, i, vv); I += wr[r] * i; V += wr[r] * wr[r] * vv; } };
    auto emb = [&](const CutDef& C, int b1, int b2, double c, double& I, double& V) { I = V = 0; for (int b = b1; b <= b2; b++) for (TFile* E : FE[k]) { if (!E) continue; TH1* h = (TH1*) E->Get(Form("cv_%s_b%d_%s_r0", CV::SPN[s], b, C.var)); double i, vv; passint(h, C.ge, c, i, vv); I += i; V += vv; } };
    // pools from the candidate-level cut (dca12, not a daughter cut) at nominal
    const CutDef& PC = CUTS[3]; const int b0 = s ? std::lower_bound(CV::PB, CV::PB + CV::NB, 0.399) - CV::PB : 0; std::vector<std::pair<int, int>> pool(CV::NB + 1, {-1, -1});
    auto ok = [&](int a, int c) { double D, VD, E, VE; data(PC, a, c, PC.nom, D, VD); emb(PC, a, c, PC.nom, E, VE); return VE > 0 && E * E / VE >= NMIN && VD > 0 && D > ZMIN * sqrt(VD); };
    for (int b = b0; b < CV::NB;) { int c = b; while (!ok(b, c) && c < CV::NB - 1) c++; if (!ok(b, c)) { int a = b; while (a > b0 && !ok(a, c)) a--; for (int q = a; q <= c; q++) pool[q] = {a, c}; break; } for (int q = b; q <= c; q++) pool[q] = {b, c}; b = c + 1; }
    pool[CV::NB] = {CV::NB, CV::NB};
    for (int b = b0; b <= CV::NB; b++) { const int p1 = pool[b].first, p2 = pool[b].second; if (p1 < 0) continue;
      const TString ptag = (b < CV::NB && p2 > p1) ? TString::Format(" | pool %.2f-%.2f", CV::PB[p1], CV::PB[p2 + 1]) : TString("");
      for (size_t ci = 0; ci < CUTS.size(); ci++) { const CutDef& C = CUTS[ci]; int v = vidx(C.var); if (v < 0) continue; const bool dau = CV::VARS[v].daughter;
        double Dn, VDn, En, VEn; data(C, p1, p2, C.nom, Dn, VDn); emb(C, p1, p2, C.nom, En, VEn); SY[k][s][b][ci] = 0; DL[k][s][b][ci][0] = DL[k][s][b][ci][1] = SG[k][s][b][ci][0] = SG[k][s][b][ci][1] = 0; if (!(Dn > 0 && En > 0)) continue;
        printf("CUTSYS %s %-10s b%-2d %.1f-%.1f %-8s", XN[k], CV::SPN[s], b, b < CV::NB ? CV::PB[b] : CV::PB[0], b < CV::NB ? CV::PB[b + 1] : CV::PB[CV::NB], C.var);
        for (int j = 0; j < 2; j++) { double c = j ? C.loose : C.tight; if (j && C.ge && c < 0) { printf(" | loose none"); continue; } double Dc, VDc, Ec, VEc; data(C, p1, p2, c, Dc, VDc); emb(C, p1, p2, c, Ec, VEc); if (!(Dc > 0 && Ec > 0)) { printf(" | %s n/a", j ? "loose" : "tight"); continue; }
          bool sub = (j == 0);
          double RD = Dc / Dn, RE = Ec / En; double vRD = RD * RD * std::max(0., VDc / (Dc * Dc) + VDn / (Dn * Dn) - 2 * (sub ? VDc : VDn) / (Dc * Dn)), vRE = RE * RE * std::max(0., VEc / (Ec * Ec) + VEn / (En * En) - 2 * (sub ? VEc : VEn) / (Ec * En));
          double R = RD / RE, sR = R * sqrt(vRD / (RD * RD) + vRE / (RE * RE)); if (dau) { sR *= 2 * R; R *= R; }
          double d = R - 1, sy = sqrt(std::max(0., d * d - sR * sR)); DL[k][s][b][ci][j] = d; SG[k][s][b][ci][j] = sR; SY[k][s][b][ci] = std::max(SY[k][s][b][ci], sy);
          printf(" | %s %.3g: RD %.4f RE %.4f delta %+.2f%% +- %.2f%%", j ? "loose" : "tight", c, RD, RE, 100 * d, 100 * sR); }
        printf(" | syst %.2f%%%s\n", 100 * SY[k][s][b][ci], ptag.Data()); } } }
  for (int k = 0; k < 2; k++) {
    for (int s = 0; s < 3; s++) { printf("CUTSUM %s %-10s total(quadrature) per bin:", XN[k], CV::SPN[s]); for (int b = 0; b <= CV::NB; b++) { double t = 0; for (size_t ci = 0; ci < CUTS.size(); ci++) t += pow(SY[k][s][b][ci], 2); printf(" %s:%.1f%%", b < CV::NB ? Form("%.1f", CV::PB[b]) : "all", 100 * sqrt(t)); } printf("\n");
      printf("CUTSUM %s %-10s per cut (all pT):", XN[k], CV::SPN[s]); for (size_t ci = 0; ci < CUTS.size(); ci++) printf(" %s %.1f%%", CUTS[ci].var, 100 * SY[k][s][CV::NB][ci]); printf("\n"); }
    for (int r = 0; r < 2; r++) { printf("CUTSUM %s %-10s total per bin:", XN[k], r ? "Lb/L" : "(L+Lb)/2K"); for (int b = 0; b <= CV::NB; b++) { double t = 0;
        for (size_t ci = 0; ci < CUTS.size(); ci++) { double m = 0; for (int j = 0; j < 2; j++) { double dK = DL[k][0][b][ci][j], dL = DL[k][1][b][ci][j], dA = DL[k][2][b][ci][j];
            double d = r ? (1 + dA) / (1 + dL) - 1 : (1 + 0.5 * (dL + dA)) / (1 + dK) - 1; double sg = r ? hypot(SG[k][1][b][ci][j], SG[k][2][b][ci][j]) : hypot(0.5 * hypot(SG[k][1][b][ci][j], SG[k][2][b][ci][j]), SG[k][0][b][ci][j]);
            m = std::max(m, sqrt(std::max(0., d * d - sg * sg))); } t += m * m; }
        printf(" %s:%.1f%%", b < CV::NB ? Form("%.1f", CV::PB[b]) : "all", 100 * sqrt(t)); } printf("\n"); } } }
