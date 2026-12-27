// [hf-emb6-ana] c6.h: common configuration for the Lambda_c -> p K pi and D* -> D0 pi analysis on the p006 data with the emb6 embeddings.
// Channel "lc" | "dstar". All masses are RECOMPUTED from the daughter (pT, eta, phi) with PDG masses: data with H. Jheng's NN momentum-scale
// map of the run period (kappa multiplies pT), embedding with kappa = 1. D*: Delta m = m(K pi pi_s) - m(K pi); the D0 daughters have no PDG_ID
// in the slimmed D* tree, so the K/pi assignment is the one whose raw recomputed m(K pi) is closer to the KFP D0_mass.
// Cut variables v0..v4 (monotone cuts, grid from loose = production to tight):
//   lc   : v0 min |track PV-DCA| (>), v1 Lc DIRA (>), v2 Lc L/sigma_L (>), v3 Lc vertex chi2/ndf (<), v4 max pair DCA (<)
//   dstar: v0 |m(K pi) - m(D0)| (<), v1 D0 DIRA (>), v2 D0 L/sigma_L (>), v3 D0 pair DCA (<), v4 min D0-daughter pT (>)
// (the slimmed D* data tree has no D0-daughter PV-DCA, MVTX/TPC hits or PDG_ID).
// Class (as the data): nPV in crossing == 1, |PV z| < 10 cm, all daughters in one crossing 1..359.
#pragma once
#include <TTree.h>
#include <TTreeFormula.h>
#include <string>
#include <vector>
#include <cmath>
#include <fstream>
#include <sstream>
#include <map>
#include <array>
#include <algorithm>
namespace c6 {
struct Kappa {  // = kf::Kappa05 of p006kchg2.C (H. Jheng / X. Dong csv format)
  std::vector<double> lpt, eta, phi, v;
  bool load(const char* fn) { std::ifstream in(fn); if (!in) return false; std::string line; std::vector<std::array<double, 5>> rows; std::map<double, int> mpt, meta, mphi; bool hd = false;
    while (std::getline(in, line)) { if (line.empty() || line[0] == '#') continue; if (!hd) { hd = true; continue; } std::stringstream ss(line); std::string tok; std::vector<double> x; while (std::getline(ss, tok, ',')) x.push_back(std::stod(tok));
      if (x.size() < 6) continue; double ph = std::round(x[4] * 1e5) / 1e5, et = std::round(x[3] * 1e5) / 1e5; rows.push_back({x[0], x[1], et, ph, x[5]}); mpt[x[1]] = 0; meta[et] = 0; mphi[ph] = 0; }
    auto id = [](std::map<double, int>& m, std::vector<double>& o, bool lg) { int i = 0; for (auto& p : m) { p.second = i++; o.push_back(lg ? std::log(p.first) : p.first); } };
    id(mpt, lpt, true); id(meta, eta, false); id(mphi, phi, false); v.assign(2 * lpt.size() * eta.size() * phi.size(), NAN);
    for (auto& r : rows) v[(((r[0] > 0 ? 1 : 0) * lpt.size() + mpt[r[1]]) * eta.size() + meta[r[2]]) * phi.size() + mphi[r[3]]] = r[4];
    return !rows.empty(); }
  static void loc(const std::vector<double>& g, double x, int& i, double& f) { if (x <= g.front()) { i = 0; f = 0; return; } if (x >= g.back()) { i = g.size() - 2; f = 1; return; } i = int(std::upper_bound(g.begin(), g.end(), x) - g.begin()) - 1; f = (x - g[i]) / (g[i + 1] - g[i]); }
  double operator()(int q, double pt, double et, double ph) const { if (v.empty()) return 1; while (ph < -M_PI) ph += 2 * M_PI; while (ph > M_PI) ph -= 2 * M_PI; int i, j, k; double fi, fj, fk; loc(lpt, std::log(pt), i, fi); loc(eta, et, j, fj); loc(phi, ph, k, fk);
    size_t ne = eta.size(), np = phi.size(), nt = lpt.size(); int iq = q > 0 ? 1 : 0; double s = 0;
    for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) for (int c = 0; c < 2; ++c) { double w = (a ? fi : 1 - fi) * (b ? fj : 1 - fj) * (c ? fk : 1 - fk); if (w > 0) s += w * v[((iq * nt + i + a) * ne + j + b) * np + k + c]; }
    return std::isfinite(s) ? s : 1; } };
inline std::string nnmap(int r) { const std::string M = "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana585_2026p006_v001_"; std::string p = r <= 79516 ? "run79509to79516" : (r <= 79530 ? "run79527to79530" : (r <= 79572 ? "run79563to79572" : "run81556to81566")); return M + p + "_20261206/kappa_lookup.csv"; }
struct Ch {
  std::string tag, kfp, title; std::vector<std::string> dau; std::string q, mk, ptk, d0k; std::vector<std::string> vf; std::vector<std::string> vn; std::vector<std::vector<double>> grid; std::vector<bool> upper;
  double mPDG, mLo, mHi, sbLL, sbLH, sbRL, sbRH, frag, br; bool dst; int nbins; };
inline std::string mn(const std::vector<std::string>& a, bool isMin) { std::string s = "(" + a[0] + ")"; for (size_t i = 1; i < a.size(); i++) s = std::string(isMin ? "TMath::Min(" : "TMath::Max(") + s + ",(" + a[i] + "))"; return s; }
inline Ch chan(const std::string& c) {
  Ch x; x.tag = c;
  if (c == "lc") {
    x.kfp = "Lc"; x.title = "#Lambda_{c}^{#pm}#rightarrowpK#pi"; x.dau = {"track_1_", "track_2_", "track_3_"}; x.q = "track_1_charge+track_2_charge+track_3_charge";
    x.mk = "Lambda_cplus_mass"; x.ptk = "Lambda_cplus_pT"; x.d0k = "0";
    x.vf = {mn({"fabs(track_1_PV_DCA)", "fabs(track_2_PV_DCA)", "fabs(track_3_PV_DCA)"}, true), "Lambda_cplus_DIRA", "Lambda_cplus_decayLength/Lambda_cplus_decayLengthErr",
            "Lambda_cplus_chi2/Lambda_cplus_nDoF", mn({"track_1_track_2_DCA", "track_1_track_3_DCA", "track_2_track_3_DCA"}, false)};
    x.vn = {"min trk PV-DCA >", "DIRA >", "L/sL >", "vtx chi2/ndf <", "max pair DCA <"};
    x.grid = {{0.005, 0.008, 0.01, 0.015, 0.02}, {0.95, 0.98, 0.99, 0.995, 0.998}, {-1e9, 2, 4, 6}, {10, 5, 3, 2}, {0.03, 0.02, 0.01, 0.005}}; x.upper = {false, false, false, true, true};
    x.mPDG = 2.28646; x.mLo = 2.15; x.mHi = 2.42; x.sbLL = 2.166; x.sbLH = 2.226; x.sbRL = 2.346; x.sbRH = 2.406; x.frag = 0.20; x.br = 0.0624; x.dst = false; x.nbins = 54;
  } else {
    x.kfp = "Dstar"; x.title = "D^{*#pm}#rightarrowD^{0}#pi"; x.dau = {"D0_track_1_", "D0_track_2_", "track_3_"}; x.q = "track_3_charge";
    x.mk = "Dstarplus_mass-D0_mass"; x.ptk = "Dstarplus_pT"; x.d0k = "D0_mass";
    x.vf = {"0" /* filled from the recomputed D0 mass */, "D0_DIRA", "D0_decayLength/D0_decayLengthErr", "track_1_track_2_DCA", "TMath::Min(D0_track_1_pT,D0_track_2_pT)"};
    x.vn = {"|m(Kpi)-mD0| <", "D0 DIRA >", "D0 L/sL >", "D0 pair DCA <", "min D0-dau pT >"};
    x.grid = {{0.07, 0.05, 0.035, 0.025, 0.02, 0.015}, {-1e9, 0.9, 0.95, 0.98, 0.99, 0.995}, {-1e9, 1, 2, 3, 5}, {0.05, 0.02, 0.01, 0.005}, {0.15, 0.3, 0.5, 0.8}}; x.upper = {true, false, false, true, false};
    x.mPDG = 0.145426; x.mLo = 0.1396; x.mHi = 0.165; x.sbLL = 0; x.sbLH = 0; x.sbRL = 0.150; x.sbRH = 0.162; x.frag = 0.24; x.br = 0.677 * 0.03947; x.dst = true; x.nbins = 102;
  }
  return x; }
// index of the tightest grid value passed (-1 = fails the loosest)
inline int gidx(const Ch& C, int k, double x) { int j = -1; for (size_t i = 0; i < C.grid[k].size(); i++) { bool ok = C.upper[k] ? x < C.grid[k][i] : x > C.grid[k][i]; if (ok) j = i; else break; } return j; }
// per-candidate quantities
struct Cand { float m, pt, mk, ptk, d0m, v[5], npv, pvz, xing, xingmin, q, eta; };
inline const char* cand_leaves() { return "m/F:pt/F:mk/F:ptk/F:d0m/F:v0/F:v1/F:v2/F:v3/F:v4/F:npv/F:pvz/F:xing/F:xingmin/F:q/F:eta/F"; }
// extra per-candidate information (v7): daughter momenta (raw), dE/dx, species (0 pi, 1 K, 2 p) of the assignment used; D*: wrong-sign
// version (K/pi mass assignment of the D0 daughters swapped -> K charge = soft-pion charge): Delta m and |m(K pi) - m(D0)|.
struct Ext { float p[3], dx[3], sp[3], wsdm, wsd0; };
inline const char* ext_leaves() { return "p1/F:p2/F:p3/F:dx1/F:dx2/F:dx3/F:sp1/F:sp2/F:sp3/F:wsdm/F:wsd0/F"; }
inline bool inclass(const Cand& c) { return c.npv == 1 && fabs(c.pvz) < 10 && c.xing == c.xingmin && c.xing >= 1 && c.xing <= 359; }
struct Reader {
  const Ch& C; bool dst; std::vector<TTreeFormula*> pt, eta, phi, chg, pid, v, xg, dedx; TTreeFormula *fq, *fmk, *fptk, *fd0k, *fnpv, *fpvz;
  Reader(const Ch& c, TTree* t) : C(c), dst(c.dst) {
    for (auto& d : C.dau) { pt.push_back(new TTreeFormula("a", (d + "pT").c_str(), t)); eta.push_back(new TTreeFormula("b", (d + "pseudorapidity").c_str(), t)); phi.push_back(new TTreeFormula("c", (d + "phi").c_str(), t));
      chg.push_back(new TTreeFormula("e", (d + "charge").c_str(), t)); pid.push_back(dst ? nullptr : new TTreeFormula("g", (d + "PDG_ID").c_str(), t)); xg.push_back(new TTreeFormula("x", (d + "bunch_crossing").c_str(), t)); dedx.push_back(new TTreeFormula("dx", (d + "calculated_dEdx").c_str(), t)); }
    for (auto& f : C.vf) v.push_back(new TTreeFormula("v", f.c_str(), t));
    fq = new TTreeFormula("q", C.q.c_str(), t); fmk = new TTreeFormula("mk", C.mk.c_str(), t); fptk = new TTreeFormula("ptk", C.ptk.c_str(), t); fd0k = new TTreeFormula("d0k", C.d0k.c_str(), t);
    fnpv = new TTreeFormula("npv", "nPrimaryVerticesOfBC", t); fpvz = new TTreeFormula("pvz", "primary_vertex_z", t); }
  static double mpdg(int p) { p = abs(p); return p == 321 ? 0.493677 : (p == 2212 ? 0.93827209 : 0.13957039); }
  // fill c from the current entry; K = kappa map (nullptr: kappa 1)
  void fill(Cand& c, const Kappa* K, Ext* e = nullptr) {
    const int nd = C.dau.size(); double P[3][4]; double m[3]; float xmin = 1e9, xmax = -1e9;
    double ptr[3], etr[3], phr[3]; int q[3];
    for (int k = 0; k < nd; k++) { ptr[k] = pt[k]->EvalInstance(); etr[k] = eta[k]->EvalInstance(); phr[k] = phi[k]->EvalInstance(); q[k] = chg[k]->EvalInstance() > 0 ? 1 : -1; m[k] = dst ? 0.13957039 : mpdg((int) pid[k]->EvalInstance());
      const float xx = xg[k]->EvalInstance(); xmin = std::min(xmin, xx); xmax = std::max(xmax, xx); }
    auto four = [&](int k, double kk, double mass, double* o) { const double p = kk * ptr[k]; o[0] = p * cos(phr[k]); o[1] = p * sin(phr[k]); o[2] = p * sinh(etr[k]); o[3] = sqrt(o[0] * o[0] + o[1] * o[1] + o[2] * o[2] + mass * mass); };
    auto minv = [](const double* a, const double* b, const double* d) { double s[4]; for (int i = 0; i < 4; i++) s[i] = a[i] + b[i] + (d ? d[i] : 0); return sqrt(std::max(s[3] * s[3] - s[0] * s[0] - s[1] * s[1] - s[2] * s[2], 0.)); };
    c.mk = fmk->EvalInstance(); c.ptk = fptk->EvalInstance();
    if (dst) {  // K/pi assignment of the D0 daughters from the KFP D0 mass (raw momenta)
      const double d0k = fd0k->EvalInstance(); double a[4], b[4];
      four(0, 1, 0.493677, a); four(1, 1, 0.13957039, b); const double h1 = minv(a, b, nullptr); four(0, 1, 0.13957039, a); four(1, 1, 0.493677, b); const double h2 = minv(a, b, nullptr);
      if (fabs(h1 - d0k) <= fabs(h2 - d0k)) m[0] = 0.493677; else m[1] = 0.493677; }
    for (int k = 0; k < nd; k++) four(k, K ? (*K)(q[k], ptr[k], etr[k], phr[k]) : 1, m[k], P[k]);
    const double M3 = minv(P[0], P[1], nd > 2 ? P[2] : nullptr); double S[4]; for (int i = 0; i < 4; i++) S[i] = P[0][i] + P[1][i] + (nd > 2 ? P[2][i] : 0);
    c.pt = hypot(S[0], S[1]); c.eta = asinh(S[2] / std::max(c.pt, 1e-6f));
    if (dst) { c.d0m = minv(P[0], P[1], nullptr); c.m = M3 - c.d0m; } else { c.d0m = 0; c.m = M3; }
    for (int k = 0; k < 5; k++) c.v[k] = (dst && k == 0) ? fabs(c.d0m - 1.86484) : v[k]->EvalInstance();
    if (e) { for (int k = 0; k < 3; k++) { e->p[k] = k < nd ? ptr[k] * cosh(etr[k]) : 0; e->dx[k] = k < nd ? dedx[k]->EvalInstance() : 0; e->sp[k] = k < nd ? (m[k] > 0.9 ? 2 : (m[k] > 0.4 ? 1 : 0)) : -1; }
      e->wsdm = -1; e->wsd0 = 9;
      if (dst) { double Q[3][4]; const double ms[3] = {m[1], m[0], m[2]}; for (int k = 0; k < 3; k++) four(k, K ? (*K)(q[k], ptr[k], etr[k], phr[k]) : 1, ms[k], Q[k]);
        const double d0w = minv(Q[0], Q[1], nullptr); e->wsdm = minv(Q[0], Q[1], Q[2]) - d0w; e->wsd0 = fabs(d0w - 1.86484); } }
    c.npv = fnpv->EvalInstance(); c.pvz = fpvz->EvalInstance(); c.xing = xmax; c.xingmin = xmin; c.q = fq->EvalInstance(); }
};
}  // namespace c6
