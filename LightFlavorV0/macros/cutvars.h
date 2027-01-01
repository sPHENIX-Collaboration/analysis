// [emb-cutv] N-1 distributions of the V0 selection quantities per species and reco pT bin, shared by data / sample (d) / embedding.
// For each candidate: compute every cut quantity, the pass flag of every cut; fill each quantity's histogram if all OTHER cuts pass.
// mode 0 = data (crossing window 1..359 both, vertex volume <= 1e-7), 1 = sample (d) (crossing 0 both, vertex volume <= 1e-7/k),
// 2 = embedding (no crossing requirement, vertex volume <= 1e-7; truth-matched candidates only, region forced to 0).
// Regions by mass: 0 = signal window, 1 = left sideband, 2 = right sideband (data-cut sidebands of config/cuts.h).
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TTreeFormula.h>
#include <TVector2.h>
#include <fstream>
#include <map>
#include <set>
#include "cuts.h"
namespace CV {
double gw = 1;  // [emb-ptw] candidate weight (embedding pT reweighting); 1 for data and sample (d)
// [lfv0-pblow] bins of the cut variations, mass-window fractions and PID efficiency: from 0.2 GeV/c (ana581_2026p005: NB = 13, from 0.6).
// Store / Eval::fill use a species only from its lowest spectrum edge (CV_PTKMIN, CV_PTLMIN below): the bins under it stay empty.
// macros/pid7eff.h tables are indexed by these bins: a table made with the 13 old bins must not be used with this header.
const int NB = 17; const double PB[NB + 1] = {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.4, 4.0};
const char* SPN[3] = {"K_S0", "Lambda0", "Lambda0bar"};
// mass windows [GeV/c^2]: signal, left sideband, right sideband
const double WK[3][2] = {{0.475, 0.520}, {0.40, 0.42}, {0.58, 0.64}};
const double WL[3][2] = {{1.108, 1.124}, {1.09, 1.105}, {1.13, 1.18}};
struct Var { const char* name; const char* title; int nb; double lo, hi; bool logx; bool daughter; };
// quantities (daughter ones are filled once per daughter)
const std::vector<Var> VARS = {
  {"mvtx", "MVTX hits (daughter)", 6, -0.5, 5.5, false, true}, {"intt", "INTT hits (daughter)", 5, -0.5, 4.5, false, true},
  {"tpc", "TPC hits (daughter)", 50, -0.5, 49.5, false, true}, {"dcapv", "|DCA_{xy}(PV)| daughter [cm]", 40, 1e-3, 10., true, true},
  {"ptd", "daughter p_{T} [GeV/c]", 40, 0., 2., false, true}, {"dca12", "DCA(d1,d2) [cm]", 40, 1e-5, 1., true, false},
  {"dca12xy", "DCA_{xy}(d1,d2) [cm]", 40, 1e-5, 10., true, false}, {"omdira", "1 - DIRA", 40, 1e-7, 0.1, true, false},
  {"vvol", "vertex volume", 40, 1e-14, 1e-5, true, false}, {"pvz", "PV z [cm]", 40, -20., 20., false, false},
  {"svd", "SV distance to layer 0 [cm]", 40, -3., 1., false, false}, {"mpipi", "m(#pi#pi) [GeV/c^{2}] (#Lambda)", 50, 0.25, 0.75, false, false},
  {"eta", "#eta (V0)", 30, -1.5, 1.5, false, false}, {"lxy", "L_{xy} [cm]", 40, 0., 4., false, false},
  {"ydau", "y (daughter, own mass)", 30, -1.5, 1.5, false, true}, {"etadau", "#eta (daughter)", 30, -1.5, 1.5, false, true}, {"phidau", "#phi (daughter)", 30, -M_PI, M_PI, false, true},
  {"y", "y (V0)", 24, -0.6, 0.6, false, false}, {"phi", "#phi (V0)", 30, -M_PI, M_PI, false, false}, {"ctau", "proper decay time t [ps]", 40, 0., 400., false, false}};
// cut index per quantity (-1 = no cut, monitor only); cut list order
enum { C_MVTX, C_INTT, C_TPC, C_DCAPV, C_PTD, C_DCA12, C_DCA12XY, C_DIRA, C_VVOL, C_PVZ, C_SVD, C_MPIPI, C_ETA, C_XING, C_Y, C_ETAD, NC };
const int VCUT[20] = {C_MVTX, C_INTT, C_TPC, C_DCAPV, C_PTD, C_DCA12, C_DCA12XY, C_DIRA, C_VVOL, C_PVZ, C_SVD, C_MPIPI, C_ETA, -1, -1, C_ETAD, -1, C_Y, -1, -1};
std::vector<double> edges(const Var& v) { std::vector<double> e; for (int i = 0; i <= v.nb; i++) e.push_back(v.logx ? v.lo * pow(v.hi / v.lo, double(i) / v.nb) : v.lo + (v.hi - v.lo) * i / v.nb); return e; }
struct Store { std::map<std::string, TH1D*> H; TH1D* hm[3][NB + 1];
  Store() { for (int s = 0; s < 3; s++) for (int b = 0; b <= NB; b++) { const double* w = s ? WL[0] : WK[0]; hm[s][b] = new TH1D(Form("mass_%s_b%d", SPN[s], b), "", 120, s ? 1.08 : 0.38, s ? 1.20 : 0.66); hm[s][b]->Sumw2();
      for (size_t v = 0; v < VARS.size(); v++) for (int r = 0; r < 3; r++) { auto e = edges(VARS[v]); std::string n = Form("cv_%s_b%d_%s_r%d", SPN[s], b, VARS[v].name, r); H[n] = new TH1D(n.c_str(), VARS[v].title, VARS[v].nb, e.data()); H[n]->Sumw2(); } (void) w; } }
  void fill(int s, int b, int v, int r, double x) { H[Form("cv_%s_b%d_%s_r%d", SPN[s], b, VARS[v].name, r)]->Fill(x, gw); } };
// [emb-s7] PID cut for Lambda/Lambdabar (s7; enabled by env CV_PID7 = n sigma, e.g. 3): proton leg (track_2) within n sigma of the DATA proton band
// (dx18ana, p 0.4-2.6 in 0.2 steps; outside: pass) AND pion leg (track_1) within n sigma of the DATA pion band (K0S daughters, pideff7 PIBANDC, p 0.2-2.6 in 0.1 steps;
// below/above: first/last bin). Applied identically to data; its efficiency is taken from data (pideff7), not from the embedding (embedding bands differ).
const double P7MU[11] = {771.5, 515.5, 372.7, 297.6, 258.5, 234.2, 219.0, 208.2, 202.1, 197.6, 194.1}, P7SG[11] = {156.7, 107.1, 73.5, 55.2, 47.8, 41.9, 40.6, 38.0, 38.2, 35.1, 34.9};
const double I7MU[24] = {210.2, 199.0, 193.8, 191.6, 190.8, 191.7, 193.1, 194.8, 195.8, 197.1, 199.3, 203.1, 205.2, 207.8, 209.0, 210.4, 211.5, 212.4, 212.2, 213.1, 212.0, 213.3, 217.5, 216.4};
const double I7SG[24] = {39.9, 40.5, 39.7, 38.4, 36.9, 36.3, 35.9, 35.9, 35.8, 35.2, 35.5, 36.6, 37.6, 37.4, 37.8, 38.7, 38.8, 39.2, 38.5, 38.4, 38.1, 40.3, 41.0, 39.7};
inline double pid7_nsig() { const char* e = getenv("CV_PID7"); return e && *e ? atof(e) : 0; }
// [pid7k] K0S dE/dx cut (user 01-01, p+p and O+O): BOTH daughters within n sigma of the DATA pion band (the I7MU/I7SG table of the
// Lambda pion leg), enabled by env CV_PID7K = n sigma. Unset or 0 = no cut, so every result before 2027-01-01 is reproduced.
// Its efficiency comes from data (macros/pidk.C: sideband-subtracted retention per pT bin at 2.5 / 3 / 3.5 sigma), not from the embedding.
inline double pid7k_nsig() { const char* e = getenv("CV_PID7K"); return e && *e ? atof(e) : 0; }
inline bool pid7k_leg(double p, double d, double n) { const int j = p < 0.2 ? 0 : std::min(23, (int) ((p - 0.2) / 0.1)); return fabs(d - I7MU[j]) < n * I7SG[j]; }
inline bool pid7k_ok(double p1, double d1, double p2, double d2, double n) { return pid7k_leg(p1, d1, n) && pid7k_leg(p2, d2, n); }
// [lfv0-etad] daughter pseudorapidity cut: both daughters |eta| <= CV_ETADAU (env, e.g. 1.0; unset or 0 = no cut, as in ana581_2026p005).
// Set per result set (ETADAU in config/sets/<set>.cfg, exported by scripts/env.sh). This header selects the data candidates and, through
// macros/embeff.C, the embedding candidates of the V0 efficiency: one code for both.
inline double etadau_max() { const char* e = getenv("CV_ETADAU"); return e && *e ? atof(e) : 0; }
// [lfv0-ptd] daughter pT cut: both daughters pT > CV_PTDAU GeV/c (env; unset = 0.2, the value of all results so far).
inline double ptdau_min() { const char* e = getenv("CV_PTDAU"); return e && *e ? atof(e) : 0.2; }
// [lfv0-ptmin] lowest pT edge of the spectra: K0S CV_PTKMIN (unset = 0.3), Lambda / Lambda-bar CV_PTLMIN (unset = 0.6); multiples of 0.1 GeV/c.
// Read by effcls4.C (fill and output bins, EFFCLS4_BINS=star) and by Eval::fill below (lowest pT of a species in the bins PB above).
inline double ptk_min() { const char* e = getenv("CV_PTKMIN"); return e && *e ? atof(e) : 0.3; }
inline double ptl_min() { const char* e = getenv("CV_PTLMIN"); return e && *e ? atof(e) : 0.6; }
inline bool pid7_ok(double pp, double dp, double pi, double di, double n) {
  bool okp = true; if (pp >= 0.4 && pp < 2.6) { int i = std::min(10, (int) ((pp - 0.4) / 0.2)); okp = fabs(dp - P7MU[i]) < n * P7SG[i]; }
  int j = pi < 0.2 ? 0 : std::min(23, (int) ((pi - 0.2) / 0.1)); return okp && fabs(di - I7MU[j]) < n * I7SG[j]; }
struct Eval {
  int mode; bool lam; double pid7 = 0, pid7k = 0, etad = 0, ptd = 0.2; std::vector<TTreeFormula*> f; TTree* K;
  enum { MASS, PT, ETA, Y, Q1, Q2, CR1, CR2, MV1, MV2, IN1, IN2, TP1, TP2, D1, D2, P1, P2, DCA12, DCA12XY, DIRA, VVOL, PVZ, SX, SY, MPP, LXY, Y1, Y2, E1, E2, F1, F2, PHI, TAU, NF, DE1 = NF, PM1, DE2, PM2, NF7 };  // [emb-s7] DE/PM: track dE/dx and p, only booked when CV_PID7 or CV_PID7K is set
  Eval(TTree* t, const char* mn, int md) : mode(md), K(t) { std::string m = mn; lam = m == "Lambda0";
    std::vector<std::string> ex = {m + "_mass", m + "_pT", m + "_pseudorapidity", m + "_rapidity", "track_1_charge", "track_2_charge", "track_1_bunch_crossing", "track_2_bunch_crossing",
      "track_1_MVTX_nHits", "track_2_MVTX_nHits", "track_1_INTT_nHits", "track_2_INTT_nHits", "track_1_TPC_nHits", "track_2_TPC_nHits", "abs(track_1_PV_DCA_xy)", "abs(track_2_PV_DCA_xy)",
      "track_1_pT", "track_2_pT", "track_1_track_2_DCA", "track_1_track_2_DCA_xy", m + "_DIRA", m + "_vertex_volume", "primary_vertex_z", m + "_x", m + "_y", lam ? pipi_mass_expression : std::string("0"), m + "_decayLength_xy", "track_1_rapidity", "track_2_rapidity", "track_1_pseudorapidity", "track_2_pseudorapidity", "track_1_phi", "track_2_phi", m + "_phi", m + "_decayTime"};
    etad = etadau_max(); ptd = ptdau_min(); { static bool once = false; if (!once) { once = true; if (etad > 0) printf("CV daughter |eta| cut %.2f\n", etad); if (ptd != 0.2) printf("CV daughter pT cut %.3f (not the default 0.2)\n", ptd); } } pid7 = pid7_nsig(); pid7k = pid7k_nsig(); if (pid7 > 0 || pid7k > 0) for (const char* q : {"track_1_calculated_dEdx", "track_1_p", "track_2_calculated_dEdx", "track_2_p"}) ex.push_back(q);
    for (auto& e : ex) f.push_back(new TTreeFormula(e.c_str(), e.c_str(), t)); }
  void update() { for (auto* x : f) x->UpdateFormulaLeaves(); }
  // species: 0 K0S; Lambda (track_1 negative, track_2 positive) = 1; Lambdabar = 2 (as data_Lambda0_pos/neg cuts)
  // returns false if outside fiducial pT/|y|; fills the store with weight 1 for region r (r < 0: decide by mass)
  // [emb-ptext] all selection cuts without the pT window: returns species (-1 = fails), fills pt, y, mass
  int allpass(double& pt, double& y, double& mass) {
    double x[NF7]; for (size_t i = 0; i < f.size(); i++) x[i] = f[i]->EvalInstance();
    int s = !lam ? 0 : (x[Q1] < 0 && x[Q2] > 0 ? 1 : (x[Q1] > 0 && x[Q2] < 0 ? 2 : -1)); if (s < 0) return -1;
    if (pid7 > 0 && s > 0 && !pid7_ok(x[PM2], x[DE2], x[PM1], x[DE1], pid7)) return -1;  // [emb-s7]
    if (pid7k > 0 && s == 0 && !pid7k_ok(x[PM1], x[DE1], x[PM2], x[DE2], pid7k)) return -1;  // [pid7k]
    double svd = std::hypot(x[SX] - SV_L0_CX, x[SY] - SV_L0_CY) - SV_L0_R0; double vmax = mode == 1 ? 1e-7 / (lam ? MC_VVOL_K_LAMBDA : MC_VVOL_K_K0S) : 1e-7;
    bool pass[NC];
    pass[C_MVTX] = x[MV1] > 2 && x[MV2] > 2; pass[C_INTT] = x[IN1] >= 1 && x[IN2] >= 1; pass[C_TPC] = x[TP1] >= 20 && x[TP2] >= 20; pass[C_DCAPV] = x[D1] >= 0.02 && x[D2] >= 0.02;
    pass[C_PTD] = x[P1] > ptd && x[P2] > ptd; pass[C_DCA12] = x[DCA12] <= 0.025; pass[C_DCA12XY] = x[DCA12XY] <= 1.25; pass[C_DIRA] = x[DIRA] >= 0.99; pass[C_VVOL] = x[VVOL] <= vmax;
    pass[C_PVZ] = fabs(x[PVZ]) <= 10; pass[C_SVD] = svd < -0.15; pass[C_MPIPI] = !lam || x[MPP] < 0.480 || x[MPP] > 0.515; pass[C_ETA] = fabs(x[ETA]) <= 1.0; pass[C_ETAD] = etad <= 0 || (fabs(x[E1]) <= etad && fabs(x[E2]) <= etad);
    pass[C_Y] = fabs(x[Y]) <= 0.5; pass[C_XING] = mode == 0 ? (x[CR1] > 0 && x[CR1] < 360 && x[CR2] > 0 && x[CR2] < 360) : mode == 1 ? (x[CR1] == 0 && x[CR2] == 0) : true;
    pass[C_Y] = fabs(x[Y]) <= 0.5; for (int c = 0; c < NC; c++) if (!pass[c]) return -1;
    pt = x[PT]; y = x[Y]; mass = x[MASS]; return s; }
  bool fill(Store& S, int rforce = -1, int spforce = -1) {
    double x[NF7]; for (size_t i = 0; i < f.size(); i++) x[i] = f[i]->EvalInstance();
    int s = !lam ? 0 : (x[Q1] < 0 && x[Q2] > 0 ? 1 : (x[Q1] > 0 && x[Q2] < 0 ? 2 : -1)); if (spforce >= 0) s = spforce; if (s < 0) return false;
    if (pid7 > 0 && s > 0 && !pid7_ok(x[PM2], x[DE2], x[PM1], x[DE1], pid7)) return false;  // [emb-s7]
    if (pid7k > 0 && s == 0 && !pid7k_ok(x[PM1], x[DE1], x[PM2], x[DE2], pid7k)) return false;  // [pid7k]
    if (x[PT] < PB[0] || x[PT] >= PB[NB] || x[PT] < (lam ? ptl_min() : ptk_min()) || fabs(x[Y]) > 0.6) return false; int b = -1; for (int k = 0; k < NB; k++) if (x[PT] >= PB[k] && x[PT] < PB[k + 1]) b = k;
    int r = rforce; const double (*W)[2] = lam ? WL : WK; if (r < 0) { r = -1; for (int k = 0; k < 3; k++) if (x[MASS] >= W[k][0] && x[MASS] < W[k][1]) r = k; }
    double svd = std::hypot(x[SX] - SV_L0_CX, x[SY] - SV_L0_CY) - SV_L0_R0; double vmax = mode == 1 ? 1e-7 / (lam ? MC_VVOL_K_LAMBDA : MC_VVOL_K_K0S) : 1e-7;
    bool pass[NC];
    pass[C_MVTX] = x[MV1] > 2 && x[MV2] > 2; pass[C_INTT] = x[IN1] >= 1 && x[IN2] >= 1; pass[C_TPC] = x[TP1] >= 20 && x[TP2] >= 20; pass[C_DCAPV] = x[D1] >= 0.02 && x[D2] >= 0.02;
    pass[C_PTD] = x[P1] > ptd && x[P2] > ptd; pass[C_DCA12] = x[DCA12] <= 0.025; pass[C_DCA12XY] = x[DCA12XY] <= 1.25; pass[C_DIRA] = x[DIRA] >= 0.99; pass[C_VVOL] = x[VVOL] <= vmax;
    pass[C_PVZ] = fabs(x[PVZ]) <= 10; pass[C_SVD] = svd < -0.15; pass[C_MPIPI] = !lam || x[MPP] < 0.480 || x[MPP] > 0.515; pass[C_ETA] = fabs(x[ETA]) <= 1.0; pass[C_ETAD] = etad <= 0 || (fabs(x[E1]) <= etad && fabs(x[E2]) <= etad);
    pass[C_Y] = fabs(x[Y]) <= 0.5; pass[C_XING] = mode == 0 ? (x[CR1] > 0 && x[CR1] < 360 && x[CR2] > 0 && x[CR2] < 360) : mode == 1 ? (x[CR1] == 0 && x[CR2] == 0) : true;
    { bool all = true; for (int c = 0; c < NC; c++) all = all && pass[c]; if (all) { S.hm[s][b]->Fill(x[MASS], gw); S.hm[s][NB]->Fill(x[MASS], gw); } }
    if (r < 0) return false;
    double val[20][2] = {{x[MV1], x[MV2]}, {x[IN1], x[IN2]}, {x[TP1], x[TP2]}, {x[D1], x[D2]}, {x[P1], x[P2]}, {x[DCA12], 0}, {x[DCA12XY], 0}, {1 - x[DIRA], 0}, {x[VVOL], 0}, {x[PVZ], 0}, {svd, 0}, {x[MPP], 0}, {x[ETA], 0}, {x[LXY], 0}, {x[Y1], x[Y2]}, {x[E1], x[E2]}, {x[F1], x[F2]}, {x[Y], 0}, {x[PHI], 0}, {x[TAU], 0}};
    for (size_t v = 0; v < VARS.size(); v++) { if (v == 11 && !lam) continue; bool ok = true; for (int c = 0; c < NC; c++) if (c != VCUT[v] && !pass[c]) { ok = false; break; } if (!ok) continue;
      for (int k = 0; k < (VARS[v].daughter ? 2 : 1); k++) { double xv = val[v][k]; if (VARS[v].logx) xv = std::max(xv, VARS[v].lo * 1.0001); S.fill(s, b, v, r, xv); S.fill(s, NB, v, r, xv); } }
    return true; } };
}  // namespace CV
