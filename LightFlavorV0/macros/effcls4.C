#include "padfit.h"
// [emb-cls4m] run-79516 spectra and ratios in four silicon-seed (nSiClass) classes, star16b binning and corrections:
// classes 0-10% (nSiClass 5,6), 10-30% (3,4), 30-70% (1,2), 70-100% (0), and all.  Rows: crossing 0 + bit 12 / crossings 1-359.
// Columns: K0S, Lambda (FD corr.), Lambdabar (FD corr.) d2N/dydpT per collision, (L+Lb)/2K0S, Lb/L; lower pads = class / all.
// Per original class c (7) and pT bin: S (signal window minus linearly-weighted sidebands, as b12spec.C yld) / BR /
//   [eps_V0(c, pT) (masked no-NN two-V0 embedding, mU_79516, num2/den2 vs nSiClass; empty class bins -> all-class eps) x P(Lxy<=4.5)]
//   / eps_vtx(species, c) ; Lambda, Lambdabar x (1-f_Xi)(pT) of the embedding chain (fits_emb.root, class independent).
// N_coll(c) = vertices (x: crossings 1-359, >=2 tracks) or events (x0: crossing-0 vertex + bit 12) / eps(c) (vtxcls.txt; x: MB
//   embedding vertex eff, x0: pure-sim bit 12 + vertex).  Merged class = sum over its original classes of yields and of N_coll.
#include "cutvars.h"
#include "pid7eff.h"  /* [emb-s7] */
#if __has_include("pid7keff.h")  /* [pid7k] K0S dE/dx-cut efficiency table; only stage k7 of job_fill.sh provides it */
#include "pid7keff.h"
#else
inline double pid7k_eff(int, double, double) { printf("EFFCLS4 ERROR: pid7k_eff called without a K0S PID table\n"); exit(7); return 1; }
#endif
#include <TFriendElement.h>
#include <TParameter.h>
#include "nss_friend.h"
#include <TChain.h>
#include <TH3D.h>
#include <TH2D.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TPad.h>
#include <TLine.h>
#include <fstream>
#include <map>
#include <vector>
#include <string>
#include <algorithm>
#include <array>
#include <sstream>
#include <TRandom3.h>
#include <TMatrixDSym.h>
#include <TDecompChol.h>
namespace C4 {
std::vector<double> EK = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.4, 2.6, 2.8, 3.0, 3.25, 3.5, 3.75, 4.0, 4.5};
std::vector<double> EL = {0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.4, 2.6, 2.8, 3.0, 3.25, 3.5, 3.75, 4.0, 4.5};
std::vector<double> EKC = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.6, 3.25, 4.5};
std::vector<double> ELC = {0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.8, 2.1, 2.6, 3.25, 4.5};
// [emb-bins] env EFFCLS4_BINS=star: fill in 0.1 GeV/c bins up to 3.0 (then 0.25, 4.0-4.5); output 0.1 GeV/c up to 1.2, then the STAR bins
//   (1.2-1.4 ... 2.8-3.0 in 0.2, 3.0-3.5, 3.5-4.0, 4.0-4.5). Fill and plot must use the same setting.
inline void setbins() { static bool done = false; if (done) return; done = true; const double pk = CV::ptk_min(), pl = CV::ptl_min(); const bool lowdef = fabs(pk - 0.3) < 1e-6 && fabs(pl - 0.6) < 1e-6;
  if (!getenv("EFFCLS4_BINS") || std::string(getenv("EFFCLS4_BINS")) != "star") { if (!lowdef) { printf("EFFCLS4 ERROR: CV_PTKMIN / CV_PTLMIN need EFFCLS4_BINS=star\n"); exit(3); } return; }
  if (!lowdef) printf("EFFCLS4 bins low edges: K0S %.2f, Lambda %.2f GeV/c (CV_PTKMIN, CV_PTLMIN)\n", pk, pl);  // [lfv0-ptmin]
  auto mk = [](double a, double b, double st) { std::vector<double> v; for (double x = a; x < b - 1e-6; x += st) v.push_back(std::round(x * 100) / 100); return v; };
  EK = mk(pk, 3.0, 0.1); EL = mk(pl, 3.0, 0.1); for (double x : {3.0, 3.25, 3.5, 3.75, 4.0, 4.5}) { EK.push_back(x); EL.push_back(x); }
  const std::vector<double> hi = {1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.5, 4.0, 4.5};
  EKC = mk(pk, 1.2 + 1e-3, 0.1); ELC = mk(pl, 1.2 + 1e-3, 0.1); EKC.push_back(1.2); ELC.push_back(1.2);
  // mk excludes the end point: ensure 1.2 once
  std::sort(EKC.begin(), EKC.end()); EKC.erase(std::unique(EKC.begin(), EKC.end(), [](double a, double b) { return fabs(a - b) < 1e-6; }), EKC.end());
  std::sort(ELC.begin(), ELC.end()); ELC.erase(std::unique(ELC.begin(), ELC.end(), [](double a, double b) { return fabs(a - b) < 1e-6; }), ELC.end());
  for (double x : hi) { EKC.push_back(x); ELC.push_back(x); }
  printf("EFFCLS4 bins star: fill K %zu L %zu, output K %zu L %zu\n", EK.size() - 1, EL.size() - 1, EKC.size() - 1, ELC.size() - 1); }
// [lfv0-ptmin] index of the K0S output bin that starts at the first Lambda edge (3 for K0S from 0.3 and Lambda from 0.6)
inline int koff() { return (int) (std::lower_bound(EKC.begin(), EKC.end(), ELC[0] - 1e-6) - EKC.begin()); }
const int NCL = 7, NG = 4; const int G4[NCL] = {3, 2, 2, 1, 1, 0, 0}; const char* GN[NG + 1] = {"0-10%", "10-30%", "30-70%", "70-100%", "all"};
double ptr(int s, double lo, double hi) { const double L = 4.5; double m = s ? 1.115683 : 0.497611, ct = s ? 7.89 : 2.6844, a = 0; const int n = 50;
  for (int i = 0; i < n; i++) { double pt = lo + (i + 0.5) * (hi - lo) / n; a += 1 - exp(-L * m / (pt * ct)); } return a / n; }
}
// ---- fill: TH3 (pT, nSiClass, region 0 signal / 1 left / 2 right sideband) per species and k (0 x0 bit 12, 1 x0 no bit 12, 2 x1-359)
void effcls4_fill(const char* list, int t, const char* gl1f, const char* out) { C4::setbins();
  TH1::AddDirectory(false); using namespace C4;
  std::vector<std::pair<Long64_t, char>> b12; { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Long64_t bco; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("bco", 1); g->SetBranchStatus("scaled", 1);
    g->SetBranchAddress("bco", &bco); g->SetBranchAddress("scaled", &sc); b12.reserve(g->GetEntries()); for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); b12.push_back({bco, (char) ((sc >> 12) & 1)}); } std::sort(b12.begin(), b12.end()); }
  const int NS = t ? 2 : 1; const auto& P = t ? EL : EK; TH3D* H[2][3]; std::vector<double> ce, re = {-0.5, 0.5, 1.5, 2.5}; for (int c = 0; c <= NCL; c++) ce.push_back(c - 0.5);
  for (int s = 0; s < NS; s++) for (int k = 0; k < 3; k++) H[s][k] = new TH3D(Form("h_%s_%d", CV::SPN[t ? s + 1 : 0], k), "pT, class, region", P.size() - 1, P.data(), NCL, ce.data(), 3, re.data());
  std::ifstream in(list); std::string f; TChain ch("DecayTree"); while (in >> f) ch.Add(f.c_str()); nss_attach(&ch);
  CV::Eval e(&ch, t ? "Lambda0" : "K_S0", 2); TTreeFormula fns("ns", "nss.nSiClass", &ch), fb("b", "GL1_BCO", &ch); int cur = -1; long nc = 0, nog = 0;
  // [emb-sel1] env EFFCLS4_SEL=1: V0 primary vertex |z|<10 cm and exactly one vertex in its crossing (nss.nVtxInXing == 1)
  const bool SEL = getenv("EFFCLS4_SEL"); TTreeFormula fpz("pz", "primary_vertex_z", &ch), fnv("nv", "nss.nVtxInXing", &ch); long nsel = 0;
  const double (*W)[2] = t ? CV::WL : CV::WK; const double PID7N = CV::pid7_nsig(); printf("EFFCLS4 s7 PID cut n sigma %.2f (0 = off), Lambda weight 1/eps_PID\n", PID7N);
  const double PID7K = CV::pid7k_nsig(); if (PID7K > 0) printf("EFFCLS4 K0S PID cut n sigma %.2f, K0S weight 1/eps_PIDK\n", PID7K);  // [pid7k]
  for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.LoadTree(i); if (ch.GetTreeNumber() != cur) { cur = ch.GetTreeNumber(); e.update(); fns.UpdateFormulaLeaves(); fb.UpdateFormulaLeaves(); fpz.UpdateFormulaLeaves(); fnv.UpdateFormulaLeaves(); }
    if (e.f[0]->GetNdata() <= 0) continue; double pt, y, m; int sp = e.allpass(pt, y, m); if (sp < 0) continue;
    int c1 = (int) e.f[CV::Eval::CR1]->EvalInstance(), c2 = (int) e.f[CV::Eval::CR2]->EvalInstance(); if (c1 != c2 || c1 < 0 || c1 > 359) continue;
    if (pt < P.front() || pt >= P.back()) continue; int cl = (int) fns.EvalInstance(); if (cl < 0 || cl >= NCL) continue;
    int r = -1; for (int q = 0; q < 3; q++) if (m >= W[q][0] && m < W[q][1]) r = q; if (r < 0) continue;
    if (SEL) { if (fabs(fpz.EvalInstance()) >= 10. || (int) fnv.EvalInstance() != 1) { nsel++; continue; } }
    int k = 2; if (c1 == 0) { Long64_t q = (Long64_t) fb.EvalInstance(); auto it = std::lower_bound(b12.begin(), b12.end(), std::make_pair(q, (char) -1)); if (it == b12.end() || it->first != q) { nog++; continue; } k = it->second == 1 ? 0 : 1; }
    { double w = 1; if (PID7N > 0 && t) w = 1. / pid7_eff(sp, k == 2 ? 1 : 0, pt, PID7N); if (PID7K > 0 && !t) w = 1. / pid7k_eff(k == 2 ? 1 : 0, pt, PID7K); H[t ? sp - 1 : 0][k]->Fill(pt, cl, r, w); } nc++; }  // [emb-s7] weight 1/eps_PID
  printf("EFFCLS4 fill t %d entries %lld filled %ld crossing-0 without GL1 %ld sel %d rejected %ld\n", t, ch.GetEntries(), nc, nog, (int) SEL, nsel);
  TFile O(out, "RECREATE"); for (int s = 0; s < NS; s++) for (int k = 0; k < 3; k++) H[s][k]->Write(); O.Close(); }
// ---- <nSiSeeds> (nominal DD count of the vertex, as the class variable) and counts per original class from the nss tables
void effcls4_nss(const char* tlist, const char* gl1f, const char* out) {
  // [emb-sel1] env EFFCLS4_SEL=1: crossing 0 = bit-12 events whose crossing 0 has exactly one vertex with |z|<10; crossings 1-359 = vertices
  //   with >=2 tracks and |z|<10 in crossings with exactly one vertex. Vertex count per crossing = nvtxx of the table (= nVtxInXing of the
  //   KFP friend); a counted-entries cross-check is printed. Extra histograms nz_k = |z|<10 only (any vertex count), for the crossing-0
  //   pile-up factor nz/nn.
  TH1::AddDirectory(false); using namespace C4; const int T[6] = {5, 7, 9, 11, 14, 17}; auto cl = [&](int n) { int c = 0; for (int k = 0; k < 6; k++) if (n >= T[k]) c = k + 1; return c; };
  const bool SEL = getenv("EFFCLS4_SEL");
  std::vector<char> B; { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Int_t seq; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("seq", 1); g->SetBranchStatus("scaled", 1); g->SetBranchAddress("seq", &seq); g->SetBranchAddress("scaled", &sc);
    for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); if (seq < 0) continue; if ((size_t) seq >= B.size()) B.resize(seq + 1000000, -1); B[seq] = (sc >> 12) & 1; } }
  TH1D* hn[2]; TH1D* hs[2]; TH1D* hz[2]; for (int k = 0; k < 2; k++) { hn[k] = new TH1D(Form("nn_%d", k), "", NCL, -0.5, NCL - 0.5); hs[k] = new TH1D(Form("ns_%d", k), "", NCL, -0.5, NCL - 0.5); hz[k] = new TH1D(Form("nz_%d", k), "", NCL, -0.5, NCL - 0.5); }
  std::ifstream in(tlist); std::string f; long nvmis = 0, nvtot = 0;
  while (in >> f) { TFile F(f.c_str()); TTree* v = (TTree*) F.Get("vtx"); if (!v) continue; Int_t evt, cross, ntrk, nadd, nvx; Float_t z; v->SetBranchStatus("*", 0); for (const char* b : {"evt", "cross", "ntrk", "na_dd", "z", "nvtxx"}) v->SetBranchStatus(b, 1);
    v->SetBranchAddress("evt", &evt); v->SetBranchAddress("cross", &cross); v->SetBranchAddress("ntrk", &ntrk); v->SetBranchAddress("na_dd", &nadd); v->SetBranchAddress("z", &z); v->SetBranchAddress("nvtxx", &nvx);
    struct Bv { int ntrk = -1, nadd = 0, nvx = 0, cnt = 0; float z = 0; }; std::map<int, Bv> best; std::map<std::pair<int, int>, int> cnt1;
    struct Xv { int evt, cross, nadd, nvx; float z; }; std::vector<Xv> xs;
    for (Long64_t i = 0; i < v->GetEntries(); i++) { v->GetEntry(i);
      if (cross == 0) { auto& b = best[evt]; b.cnt++; if (ntrk > b.ntrk) { b.ntrk = ntrk; b.nadd = nadd; b.z = z; b.nvx = nvx; } }
      else if (cross >= 1 && cross <= 359) { cnt1[{evt, cross}]++; if (ntrk >= 2) xs.push_back({evt, cross, nadd, nvx, z}); } }
    for (auto& [e, b] : best) if (e >= 0 && (size_t) e < B.size() && B[e] == 1) { int c = cl(b.nadd); nvtot++; if (b.nvx != b.cnt) nvmis++;
      if (!SEL) { hn[0]->Fill(c); hs[0]->Fill(c, b.nadd); continue; }
      if (fabs(b.z) < 10) { hz[0]->Fill(c); if (b.nvx == 1) { hn[0]->Fill(c); hs[0]->Fill(c, b.nadd); } } }
    for (auto& a : xs) { int c = cl(a.nadd); int n = cnt1[{a.evt, a.cross}]; nvtot++; if (a.nvx != n) nvmis++;
      if (!SEL) { hn[1]->Fill(c); hs[1]->Fill(c, a.nadd); continue; }
      if (fabs(a.z) < 10) { hz[1]->Fill(c); if (a.nvx == 1) { hn[1]->Fill(c); hs[1]->Fill(c, a.nadd); } } } }
  printf("EFFCLS4 nss sel %d nvtxx != counted vertices in crossing: %ld of %ld\n", (int) SEL, nvmis, nvtot);
  for (int k = 0; k < 2; k++) { printf("EFFCLS4 nss x%d", k); for (int c = 0; c < NCL; c++) printf(" %.0f:%.2f(z %.0f)", hn[k]->GetBinContent(c + 1), hs[k]->GetBinContent(c + 1) / std::max(1., hn[k]->GetBinContent(c + 1)), hz[k]->GetBinContent(c + 1)); printf("\n"); }
  TFile O(out, "RECREATE"); for (int k = 0; k < 2; k++) { hn[k]->Write(); hs[k]->Write(); hz[k]->Write(); } O.Close(); }
// ---- plot
void effcls4_plot(const char* fk, const char* fl, const char* fev, const char* effdir, const char* effpre, const char* fvtx, const char* ffd, const char* tag, const char* od, const char* fnss = "") { C4::setbins();
  TH1::AddDirectory(false); using namespace C4; gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
  const char* SP[3] = {"K_S0", "Lambda0", "Lambda0bar"}; const double BR[3] = {0.692, 0.641, 0.641}; const char* xg[2] = {"0", "x"};
  // vertex / trigger efficiencies per class (mean of tunes)
  double VE[2][4][8]; for (auto& a : VE) for (auto& b : a) for (auto& c : b) c = 1;
  { std::ifstream vin(fvtx); std::string t1, tu, sa; int c, xk; double e, n; std::map<std::string, int> si = {{"MB", 0}, {"K0S", 1}, {"Lambda", 2}, {"Lambdabar", 3}};
    double acc[2][4][8] = {{{0}}}; int na[2][4][8] = {{{0}}}; while (vin >> t1 >> tu >> sa >> c >> e >> n >> xk) if (e > 0) { acc[xk][si[sa]][c] += e; na[xk][si[sa]][c]++; }
    for (int x = 0; x < 2; x++) for (int a = 0; a < 4; a++) for (int c2 = 0; c2 < 8; c2++) if (na[x][a][c2]) VE[x][a][c2] = acc[x][a][c2] / na[x][a][c2]; }
  // [emb-vtxall] env EFFCLS4_VTXALL=1: use the all-class vertex efficiency (class index 7) for every class, for N_coll and the species factors
  // [emb-pool] env EFFCLS4_POOLL=1: Lambda and Lambdabar share the class-wise vertex efficiencies and class efficiency ratios RC
  //   (charge-symmetric; pooling halves their MC fluctuations); the pT-dependent eps_all stays species-specific (absorption).
  const bool POOLL = getenv("EFFCLS4_POOLL");
  if (POOLL) for (int x = 0; x < 2; x++) for (int c2 = 0; c2 < 8; c2++) { double m = 0.5 * (VE[x][2][c2] + VE[x][3][c2]); VE[x][2][c2] = VE[x][3][c2] = m; }
  if (getenv("EFFCLS4_VTXALL")) { for (int x = 0; x < 2; x++) for (int a = 0; a < 4; a++) { for (int c2 = 0; c2 < 7; c2++) VE[x][a][c2] = VE[x][a][7]; printf("EFFCLS4 vtxall x%d sample %d eps_all %.4f\n", x, a, VE[x][a][7]); } }
  // collision counts per class: ev file (nev_0/1) or, if fev is empty, the nn_0/1 histograms of the nss file (same selection)
  TFile FE((fev && *fev) ? fev : fnss); TH1D* nev[2] = {(TH1D*) FE.Get((fev && *fev) ? "nev_0" : "nn_0"), (TH1D*) FE.Get((fev && *fev) ? "nev_1" : "nn_1")};
  // [emb-sel1] crossing 0 with EFFCLS4_SEL: pile-up factor PU0(c) = n(|z|<10) / n(|z|<10, one vertex) from the nss file, applied to N_coll
  //   AND to the V0 yields of crossing 0 (per-collision yield of single-vertex events, restored to all |z|<10 events for the cross section).
  double PU0[NCL]; for (auto& q : PU0) q = 1; if (getenv("EFFCLS4_SEL") && fnss && *fnss) { TFile FN(fnss); TH1* a0 = (TH1*) FN.Get("nz_0"); TH1* b0 = (TH1*) FN.Get("nn_0");
    if (a0 && b0) for (int c = 0; c < NCL; c++) if (b0->GetBinContent(c + 1) > 0) PU0[c] = a0->GetBinContent(c + 1) / b0->GetBinContent(c + 1);
    printf("EFFCLS4 sel crossing-0 pile-up factor n(z)/n(z,1vtx):"); for (int c = 0; c < NCL; c++) printf(" %.4f", PU0[c]); printf("\n"); }
  // feed-down (1-f_Xi)(pT) of the embedding chain
  TH1* fd = nullptr; { TFile* F = TFile::Open(ffd); fd = (TH1*) F->Get("lambdaKsratio_vspT_lambdafeeddowncorrected")->Clone("fd"); fd->SetDirectory(nullptr); fd->Divide((TH1*) F->Get("lambdaKsratio_vspT")); F->Close(); }
  double MN[2][NG + 1] = {{0}}; { double sn[2][NG + 1] = {{0}}, ss[2][NG + 1] = {{0}};
    if (fnss && *fnss) { TFile FN(fnss); for (int k = 0; k < 2; k++) { TH1* hn = (TH1*) FN.Get(Form("nn_%d", k)); TH1* hs = (TH1*) FN.Get(Form("ns_%d", k));
        for (int c = 0; c < NCL; c++) for (int g : {G4[c], NG}) { sn[k][g] += hn->GetBinContent(c + 1); ss[k][g] += hs->GetBinContent(c + 1); } } }
    for (int k = 0; k < 2; k++) for (int g = 0; g <= NG; g++) MN[k][g] = sn[k][g] > 0 ? ss[k][g] / sn[k][g] : 0; }
  // [emb-fwin] optional signal-window correction: env EFFCLS4_FWIN = file of "MCHK4 s lo hi fwin_emb x fwin_data y +- e" lines (masschk2v.C);
  //   the window count S (minus sidebands) is divided by the data fraction of the full signal inside the window (last bin extended to 4.5)
  std::vector<std::vector<std::array<double, 3>>> FW(3); std::vector<std::vector<double>> FWE(3), FWR(3); if (getenv("EFFCLS4_FWIN")) { std::ifstream fin(getenv("EFFCLS4_FWIN")); std::string ln;
    while (std::getline(fin, ln)) { std::istringstream is(ln); std::string tg, a1, a2, a3; int s = -1; double lo, hi, fe, fdv = 0, efd; is >> tg >> s >> lo >> hi >> a1 >> fe >> a2 >> fdv >> a3 >> efd;
      if (tg == "MCHK4" && s >= 0 && s < 3 && fdv > 0) { FW[s].push_back({lo, hi, std::min(1., fdv)}); FWE[s].push_back(std::max(efd > 0 ? efd : 0.05, getenv("EFFCLS4_FWFLOOR") ? atof(getenv("EFFCLS4_FWFLOOR")) : 0.)); /* [fwfloor] env EFFCLS4_FWFLOOR: floor of the per-bin errors (degenerate 1e-4 fit errors dominated the pol2, p007 K0S 2.4-4.0 0.647 vs measured 0.876) */ FWR[s].push_back(fdv); } }
    // [emb-fwsm] env EFFCLS4_FWINSM=1: per-bin fit fractions are noisy (up to +-7%); Lambda and Lambdabar are pooled (error-weighted,
    //   same bins) and each group (K0S; Lambda+Lambdabar) is replaced by an error-weighted pol2 fit in pT, capped at 1
    if (getenv("EFFCLS4_FWINSM") && FW[1].size() == FW[2].size()) {
      std::vector<double> pv(FW[1].size()), pe(FW[1].size()); for (size_t i = 0; i < FW[1].size(); i++) { double w1 = 1 / pow(FWE[1][i], 2), w2 = 1 / pow(FWE[2][i], 2); pv[i] = (FWR[1][i] * w1 + FWR[2][i] * w2) / (w1 + w2); pe[i] = 1 / sqrt(w1 + w2); }
      for (int grp = 0; grp < 2; grp++) { TGraphErrors gw; const auto& B = FW[grp ? 1 : 0]; for (size_t i = 0; i < B.size(); i++) gw.SetPoint(i, 0.5 * (B[i][0] + std::min(B[i][1], 4.5)), grp ? pv[i] : FWR[0][i]), gw.SetPointError(i, 0, grp ? pe[i] : FWE[0][i]);
        TF1 f2("fw2", "pol2", 0.3, 4.5); gw.Fit(&f2, "QN0"); printf("EFFCLS4 fwinsm %s pol2 chi2/ndf %.1f/%d:", grp ? "L+Lb" : "K0S", f2.GetChisquare(), f2.GetNDF());
        for (int s2 : (grp ? std::vector<int>{1, 2} : std::vector<int>{0})) for (auto& w : FW[s2]) { w[2] = std::min(1., f2.Eval(0.5 * (w[0] + std::min(w[1], 4.5)))); if (s2 != 2) printf(" %.2f:%.3f", w[0], w[2]); } printf("\n"); printf("EFFCLS4 fwinmeas %s floor %s:", grp ? "L" : "K0S", getenv("EFFCLS4_FWFLOOR") ? getenv("EFFCLS4_FWFLOOR") : "0"); for (size_t i = 0; i < FW[grp].size(); i++) printf(" %.2f:%.3f+-%.3f", FW[grp][i][0], FWR[grp][i], FWE[grp][i]); printf("\n"); } }
    printf("EFFCLS4 fwin file %s bins %zu %zu %zu\n", getenv("EFFCLS4_FWIN"), FW[0].size(), FW[1].size(), FW[2].size()); }
  auto fwin = [&](int s, double x) { if (FW[s].empty()) return 1.; for (auto& w : FW[s]) if (x >= w[0] && x < w[1]) return w[2]; return x < FW[s].front()[0] ? FW[s].front()[2] : FW[s].back()[2]; };
  TFile FK(fk), FL(fl);
  TH1D* Y[2][3][NG + 1]; double NCG[2][NG + 1];
  // [emb-smooth] env EFFCLS4_SMOOTH=1: class-summed efficiency eps_all(pT) replaced by a fit (pol4 in ln pT of ln eps, weighted by the
  //   effective-MC-entry binomial errors) per species and crossing set; its 68% CL band is added to the yield errors (bin-correlated).
  //   env EFFCLS4_EFFERR=1 (implied by SMOOTH): unsmoothed per-bin efficiency MC errors added to the yield errors instead.
  const bool SM = getenv("EFFCLS4_SMOOTH"), EER = SM || getenv("EFFCLS4_EFFERR");
  TCanvas* cq = new TCanvas("cq", "", 1500, 900); cq->Divide(3, 2);
  // [emb-poolr] env EFFCLS4_POOLR=1 (with SMOOTH): eps(Lambda)/eps(Lambdabar) is one common pT shape for both crossing sets (pol2 in ln pT of ln R,
  //   fitted to the class-summed ratios of both embedding samples pooled); per crossing set only the geometric mean G = sqrt(eps_L eps_Lb) is
  //   fitted (pol4 in ln pT); eps_L = G sqrt(R), eps_Lb = G / sqrt(R). Motivation: raw Lb/L agrees within 3% between crossing sets.
  const bool POOLR = SM && getenv("EFFCLS4_POOLR"); TF1* fR = nullptr; TFitResultPtr frR;
  // [lfv0-rflat] env EFFCLS4_RFLAT=x: below pT = x the pooled ratio (and its band) is taken at pT = x
  const double RFLAT = getenv("EFFCLS4_RFLAT") ? atof(getenv("EFFCLS4_RFLAT")) : 0; auto RFL = [RFLAT](double lx) { return RFLAT > 0 ? std::max(lx, log(RFLAT)) : lx; };
  auto effsum = [&](TH2* n2, TH2* d2, int ix, double& e, double& r) { double na = 0, da = 0, en = 0; for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); na += n2->GetBinContent(ix, iy); da += d2->GetBinContent(ix, iy); en += pow(n2->GetBinError(ix, iy), 2); }
    if (!(na > 0 && da > 0 && en > 0)) return false; e = na / da; r = sqrt(std::max(1e-6, 1 - e) / (na * na / en)); return true; };
  if (POOLR) { TGraphErrors gR; int nR = 0; const auto& PP = EL;
    for (int k = 0; k < 2; k++) { TFile* F = TFile::Open(Form("%s/%s%s.root", effdir, effpre, xg[k])); TH2* nL = (TH2*) F->Get("num2_Lambda0_pTvsnSiClass_vtx"); TH2* dL = (TH2*) F->Get("den2_Lambda0_pTvsnSiClass_vtx");
      TH2* nA = (TH2*) F->Get("num2_Lambda0bar_pTvsnSiClass_vtx"); TH2* dA = (TH2*) F->Get("den2_Lambda0bar_pTvsnSiClass_vtx");
      for (int ix = 1; ix <= nL->GetNbinsX(); ix++) { double lo = nL->GetXaxis()->GetBinLowEdge(ix), up = nL->GetXaxis()->GetBinUpEdge(ix); if (lo < PP.front() - 1e-6 || up > PP.back() + 1e-6) continue; double eL, rL, eA, rA;
        if (!effsum(nL, dL, ix, eL, rL) || !effsum(nA, dA, ix, eA, rA)) continue; gR.SetPoint(nR, log(0.5 * (lo + up)), log(eL / eA)); gR.SetPointError(nR, 0, hypot(rL, rA)); nR++;
        printf("EFFCLS4 poolr point x%s pT %.2f-%.2f R %.4f +- %.4f\n", xg[k], lo, up, eL / eA, eL / eA * hypot(rL, rA)); }
      F->Close(); }
    fR = new TF1("fRpool", "pol2", log(PP.front()), log(PP.back())); frR = gR.Fit(fR, "QSN0");
    printf("EFFCLS4 poolr eps_L/eps_Lb common shape pol2(ln pT) chi2/ndf %.1f/%d:", fR->GetChisquare(), fR->GetNDF()); for (double x : {0.65, 0.75, 0.85, 0.95, 1.1, 1.3, 1.5, 2.0, 2.5, 3.0, 4.0}) printf(" %.2f:%.4f", x, exp(fR->Eval(RFL(log(x))))); printf("\n"); }
  // [emb-toys] env EFFCLS4_TOYS=N (with SMOOTH): efficiency-fit parameters drawn N times from their covariance (pooled R shared by both crossing
  //   sets and both Lambda species in each toy); class-summed corrected yields recomputed per toy -> EFFTOY lines (rms per bin, integrals, ratios).
  //   env EFFCLS4_EFFSYS=1: the fit band is NOT added to the yield errors (errors = data statistics; embedding statistics from the toys).
  //   env EFFCLS4_SMPOL=n: polynomial order of the smoothing fit (default 4).
  const int NT = SM && getenv("EFFCLS4_TOYS") ? atoi(getenv("EFFCLS4_TOYS")) : 0; const bool EFFSYS = getenv("EFFCLS4_EFFSYS"); const int NPOL = getenv("EFFCLS4_SMPOL") ? atoi(getenv("EFFCLS4_SMPOL")) : 4;
  TRandom3 rng(4711);
  auto draw = [&](TFitResultPtr& r, int np) { std::vector<double> v(np, 0.); if (!r.Get()) return v; for (int i = 0; i < np; i++) v[i] = r->Parameter(i);
    TMatrixDSym C(np); for (int i = 0; i < np; i++) for (int j = 0; j < np; j++) C(i, j) = r->CovMatrix(i, j); TDecompChol ch(C); if (!ch.Decompose()) return v;
    TMatrixD U = ch.GetU(); std::vector<double> z(np); for (auto& x : z) x = rng.Gaus(); for (int j = 0; j < np; j++) for (int i = 0; i <= j; i++) v[j] += U(i, j) * z[i]; return v; };
  auto peval = [](const std::vector<double>& c, double x) { double y = 0; for (int i = (int) c.size() - 1; i >= 0; i--) y = y * x + c[i]; return y; };
  std::vector<std::vector<double>> RT(NT); if (NT && POOLR) for (int t = 0; t < NT; t++) RT[t] = draw(frR, 3);
  std::vector<double> TWn[2][3]; std::vector<std::vector<double>> TWt[2][3];
  for (int k = 0; k < 2; k++) {
    for (int g = 0; g <= NG; g++) NCG[k][g] = 0; for (int c = 0; c < NCL; c++) { double n = nev[k]->GetBinContent(c + 1) / VE[k][0][c] * (k == 0 ? PU0[c] : 1.); NCG[k][G4[c]] += n; NCG[k][NG] += n; }
    for (int s = 0; s < 3; s++) {
      const auto& P = s ? EL : EK; const int NB = P.size() - 1; TH3D* H = (TH3D*) (s ? FL : FK).Get(Form("h_%s_%d", SP[s], k ? 2 : 0));
      TFile* F = TFile::Open(Form("%s/%s%s.root", effdir, effpre, xg[k])); TH2D *n2 = (TH2D*) F->Get(Form("num2_%s_pTvsnSiClass_vtx", SP[s])), *d2 = (TH2D*) F->Get(Form("den2_%s_pTvsnSiClass_vtx", SP[s]));
      const double (*W)[2] = s ? CV::WL : CV::WK; double WS = W[0][1] - W[0][0], WLw = W[1][1] - W[1][0], WR = W[2][1] - W[2][0], mS = (W[0][0] + W[0][1]) / 2, mL = (W[1][0] + W[1][1]) / 2, mR = (W[2][0] + W[2][1]) / 2;
      double wR = WS * (mS - mL) / (WR * (mR - mL)), wL = (WS - wR * WR) / WLw;
      // class-summed efficiency per fine output bin: raw value, MC relative error, smoothed value and its fit relative error
      std::vector<double> E0(NB, 0), ER0(NB, 0), ES(NB, 0), ESR(NB, 0); std::vector<std::vector<double>> TF;
      { TGraphErrors* gl = new TGraphErrors(); TGraphErrors* gq = new TGraphErrors(); int ng = 0;
        auto effat = [&](int ix, double& e, double& r) { double na = 0, da = 0, en = 0; for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); na += n2->GetBinContent(ix, iy); da += d2->GetBinContent(ix, iy); en += pow(n2->GetBinError(ix, iy), 2); }
          if (!(na > 0 && da > 0 && en > 0)) return false; e = na / da; r = sqrt(std::max(1e-6, 1 - e) / (na * na / en)); return true; };
        for (int b = 0; b < NB; b++) { double e, r; if (effat(n2->GetXaxis()->FindBin(0.5 * (P[b] + P[b + 1])), e, r)) { E0[b] = e; ER0[b] = r; } }
        // fit points: the efficiency histogram's own pT bins inside the output range (independent of the fill binning)
        for (int ix = 1; ix <= n2->GetNbinsX(); ix++) { double lo = n2->GetXaxis()->GetBinLowEdge(ix), up = n2->GetXaxis()->GetBinUpEdge(ix); if (lo < P.front() - 1e-6 || up > P.back() + 1e-6) continue; double e, r; if (!effat(ix, e, r)) continue;
          if (POOLR && s > 0) { TH2* no = (TH2*) F->Get(Form("num2_%s_pTvsnSiClass_vtx", SP[3 - s])); TH2* dO = (TH2*) F->Get(Form("den2_%s_pTvsnSiClass_vtx", SP[3 - s])); double eo, ro; if (!effsum(no, dO, ix, eo, ro)) continue; e = sqrt(e * eo); r = 0.5 * hypot(r, ro); }
          double x = 0.5 * (lo + up); gl->SetPoint(ng, log(x), log(e)); gl->SetPointError(ng, 0, r); gq->SetPoint(ng, x, e); gq->SetPointError(ng, 0.5 * (up - lo), e * r); ng++; }
        TF1* fp = new TF1(Form("fsm%d%d", k, s), Form("pol%d", NPOL), log(P.front()), log(P.back())); TFitResultPtr fr = gl->Fit(fp, "QSN0");
        for (int b = 0; b < NB; b++) { double lx = log(0.5 * (P[b] + P[b + 1])), ci = 0; ES[b] = exp(fp->Eval(lx)); if (fr.Get()) fr->GetConfidenceIntervals(1, 1, 1, &lx, &ci, 0.683, false); ESR[b] = ci;
          if (POOLR && s > 0) { double cr = 0, lr = RFL(lx); if (frR.Get()) frR->GetConfidenceIntervals(1, 1, 1, &lr, &cr, 0.683, false); double hr = exp(0.5 * fR->Eval(lr)); ES[b] *= (s == 1 ? hr : 1 / hr); ESR[b] = hypot(ci, 0.5 * cr); } }
        TF.assign(NT, std::vector<double>(NB, 1.)); for (int t = 0; t < NT; t++) { std::vector<double> pt = draw(fr, NPOL + 1);
          for (int b = 0; b < NB; b++) { double lx = log(0.5 * (P[b] + P[b + 1])); double e = exp(peval(pt, lx)); if (POOLR && s > 0) { double hr = exp(0.5 * peval(RT[t], RFL(lx))); e *= (s == 1 ? hr : 1 / hr); } TF[t][b] = e / ES[b]; } }
        printf("EFFCLS4 smooth %s x%s pol4(ln pT) chi2/ndf %.1f/%d; eff/fit:", SP[s], xg[k], fp->GetChisquare(), fp->GetNDF()); for (int b = 0; b < NB; b++) printf(" %.3f", E0[b] > 0 ? E0[b] / ES[b] : 0); printf("\n");
        cq->cd(k * 3 + s + 1); gPad->SetLeftMargin(0.13); gq->SetTitle(Form("%s %s;p_{T} [GeV/c];#varepsilon (class-summed)", SP[s], k ? "crossings 1-359" : "crossing 0")); gq->SetMarkerStyle(20); gq->Draw("AP");
        TF1* fd2 = new TF1(Form("fdr%d%d", k, s), [fp](double* x, double*) { return exp(fp->Eval(log(x[0]))); }, P.front(), P.back(), 0); fd2->SetLineColor(kRed); fd2->SetNpx(300); fd2->Draw("same");
        TLatex tq; tq.SetNDC(); tq.SetTextSize(0.05); tq.DrawLatex(0.45, 0.2, Form("#chi^{2}/ndf = %.1f/%d", fp->GetChisquare(), fp->GetNDF())); }
      // output binning: fine at low pT, coarse at high pT (sum of corrected counts of the fine bins)
      const auto& PO = s ? ELC : EKC; const int NBO = PO.size() - 1; auto ob = [&](int b) { double x = 0.5 * (P[b] + P[b + 1]); return (int) (std::upper_bound(PO.begin(), PO.end(), x) - PO.begin()) - 1; };
      for (int g = 0; g <= NG; g++) { Y[k][s][g] = new TH1D(Form("Y%d%d%d", k, s, g), "", NBO, PO.data()); }
      std::vector<std::vector<double>> V(NG + 1, std::vector<double>(NBO, 0)); TWn[k][s].assign(NBO, 0.); TWt[k][s].assign(NT, std::vector<double>(NBO, 0.));
      // class efficiency = eps_all(pT bin) x [eps_c / eps_all] in coarse pT ranges (reduces the per-bin statistical noise of small classes)
      std::vector<double> CR = {0.3, 0.6, 1.0, 1.5, 2.5, 4.5}; if (P.front() < 0.6 - 1e-6) CR[0] = P.front();  /* [lfv0-ptmin] */ std::vector<std::vector<double>> RC(CR.size() - 1, std::vector<double>(NCL, 1));
      for (size_t q = 0; q + 1 < CR.size(); q++) { int i1 = n2->GetXaxis()->FindBin(CR[q] + 1e-6), i2 = n2->GetXaxis()->FindBin(CR[q + 1] - 1e-6); double na = 0, da = 0; std::vector<double> nc(NCL, 0), dc(NCL, 0);
        TH2D *n2o = 0, *d2o = 0; if (POOLL && s > 0) { n2o = (TH2D*) F->Get(Form("num2_%s_pTvsnSiClass_vtx", SP[3 - s])); d2o = (TH2D*) F->Get(Form("den2_%s_pTvsnSiClass_vtx", SP[3 - s])); }
        for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); nc[c] = n2->Integral(i1, i2, iy, iy) + (n2o ? n2o->Integral(i1, i2, iy, iy) : 0.); dc[c] = d2->Integral(i1, i2, iy, iy) + (d2o ? d2o->Integral(i1, i2, iy, iy) : 0.); na += nc[c]; da += dc[c]; }
        for (int c = 0; c < NCL; c++) if (nc[c] > 0 && dc[c] > 0 && na > 0) RC[q][c] = (nc[c] / dc[c]) / (na / da);
        if (s == 0 || CR[q + 1] > P.front() + 1e-6) { printf("EFFCLS4 effratio %s x%s pT %.1f-%.1f", SP[s], xg[k], CR[q], CR[q + 1]); for (int c = 0; c < NCL; c++) printf(" %.3f", RC[q][c]); printf("\n"); } }
      for (int b = 0; b < NB; b++) {
        int ix = n2->GetXaxis()->FindBin(0.5 * (P[b] + P[b + 1])); int qq = 0; while (qq + 2 < (int) CR.size() && 0.5 * (P[b] + P[b + 1]) >= CR[qq + 1]) qq++; double Pl = ptr(s, P[b], P[b + 1]); double fdc = s ? fd->GetBinContent(fd->FindFixBin(0.5 * (P[b] + P[b + 1]))) : 1.;
        double nall = 0, dall = 0; for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); nall += n2->GetBinContent(ix, iy); dall += d2->GetBinContent(ix, iy); }
        if (getenv("EFFCLS4_DUMP")) { double Sr = 0, vr = 0, en2 = 0, ed2 = 0; for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); double sw = H->GetBinContent(b + 1, c + 1, 1), l = H->GetBinContent(b + 1, c + 1, 2), r = H->GetBinContent(b + 1, c + 1, 3); Sr += sw - wL * l - wR * r; vr += sw + wL * wL * l + wR * wR * r; en2 += pow(n2->GetBinError(ix, iy), 2); ed2 += pow(d2->GetBinError(ix, iy), 2); }
          double eps = dall > 0 ? nall / dall : 0; double neff = en2 > 0 ? nall * nall / en2 : 0;  // effective MC entries of the numerator
          printf("EFFDUMP x%d %s %.2f-%.2f raw %.0f +- %.0f (%.2f%%) | eff %.5f num %.4g den %.4g Neff_num %.0f binom %.2f%% | Pl %.4f fd %.4f fwin %.4f\n", k, SP[s], P[b], P[b + 1], Sr, sqrt(vr), Sr > 0 ? 100 * sqrt(vr) / Sr : 0, eps, nall, dall, neff, neff > 0 ? 100 * sqrt((1 - eps) / neff) : 0, Pl, fdc, fwin(s, 0.5 * (P[b] + P[b + 1]))); }
        for (int c = 0; c < NCL; c++) { int iy = n2->GetYaxis()->FindBin(c); double nu = n2->GetBinContent(ix, iy), de = d2->GetBinContent(ix, iy); double ep = (SM ? ES[b] : (dall > 0 ? nall / dall : 0)) * RC[qq][c]; (void) nu; (void) de;
          double sw = H->GetBinContent(b + 1, c + 1, 1), l = H->GetBinContent(b + 1, c + 1, 2), r = H->GetBinContent(b + 1, c + 1, 3); double S = sw - wL * l - wR * r, v = sw + wL * wL * l + wR * wR * r;
          double den = ep * Pl * BR[s] * VE[k][s + 1][c] / fdc * fwin(s, 0.5 * (P[b] + P[b + 1])) / (k == 0 ? PU0[c] : 1.); if (!(den > 0)) continue;
          for (int g : {G4[c], NG}) { Y[k][s][g]->AddBinContent(ob(b) + 1, S / den); V[g][ob(b)] += v / (den * den) + (EER && !EFFSYS ? pow(S / den * (SM ? ESR[b] : ER0[b]), 2) : 0.); }
          TWn[k][s][ob(b)] += S / den; for (int t = 0; t < NT; t++) TWt[k][s][t][ob(b)] += S / den / TF[t][b]; } }
      F->Close();
      for (int g = 0; g <= NG; g++) for (int b = 0; b < NBO; b++) { double w = (PO[b + 1] - PO[b]) * NCG[k][g]; Y[k][s][g]->SetBinContent(b + 1, Y[k][s][g]->GetBinContent(b + 1) / w); Y[k][s][g]->SetBinError(b + 1, sqrt(V[g][b]) / w); } } }
  // ratios (on the Lambda binning; KO = index of the K0S bin at the first Lambda edge)
  const int KO = C4::koff();
  TH1D* Q[2][2][NG + 1];
  for (int k = 0; k < 2; k++) for (int g = 0; g <= NG; g++) for (int r = 0; r < 2; r++) { TH1D* h = (TH1D*) Y[k][1][g]->Clone(Form("Q%d%d%d", k, r, g)); h->Reset();
      for (int b = 1; b <= h->GetNbinsX(); b++) { double K = Y[k][0][g]->GetBinContent(b + KO), eK = Y[k][0][g]->GetBinError(b + KO), L = Y[k][1][g]->GetBinContent(b), eL = Y[k][1][g]->GetBinError(b), A = Y[k][2][g]->GetBinContent(b), eA = Y[k][2][g]->GetBinError(b);
        if (r == 0) { if (K <= 0 || L + A <= 0) continue; double v = (L + A) / (2 * K); h->SetBinContent(b, v); h->SetBinError(b, v * hypot(hypot(eL, eA) / (L + A), eK / K)); }
        else { if (L <= 0 || A <= 0) continue; double v = A / L; h->SetBinContent(b, v); h->SetBinError(b, v * hypot(eA / A, eL / L)); } }
      Q[k][r][g] = h; }
  // printout: integrated over 0.6-4.5 per class
  for (int k = 0; k < 2; k++) for (int g = 0; g <= NG; g++) { double I[3], E2[3]; for (int s = 0; s < 3; s++) { I[s] = 0; E2[s] = 0; for (int b = 1; b <= Y[k][s][g]->GetNbinsX(); b++) { if (Y[k][s][g]->GetXaxis()->GetBinLowEdge(b) < 0.6 - 1e-6) continue; double w = Y[k][s][g]->GetBinWidth(b); I[s] += Y[k][s][g]->GetBinContent(b) * w; E2[s] += pow(Y[k][s][g]->GetBinError(b) * w, 2); } }
    double K3 = 0; for (int b = 1; b <= Y[k][0][g]->GetNbinsX(); b++) K3 += Y[k][0][g]->GetBinContent(b) * Y[k][0][g]->GetBinWidth(b);
    double rS = (I[1] + I[2]) / (2 * I[0]), eS = rS * hypot(sqrt(E2[1] + E2[2]) / (I[1] + I[2]), sqrt(E2[0]) / I[0]);
    printf("EFFCLS4 %s x%s %-8s <nSiSeeds> %.2f Ncoll %.4g | dN/dy(0.6-4.5) K0S %.5f L %.5f Lb %.5f | K0S(%.1f-4.5) %.5f | (L+Lb)/2K %.4f+-%.4f Lb/L %.4f\n", tag, xg[k], GN[g], MN[k][g], NCG[k][g], I[0], I[1], I[2], EKC.front(), K3, rS, eS, I[2] / I[1]); }
  if (NT) for (int k = 0; k < 2; k++) {
    auto rms = [&](const std::vector<double>& v) { double m = 0, q = 0; for (double x : v) { m += x; q += x * x; } m /= v.size(); return sqrt(std::max(0., q / v.size() - m * m)); };
    for (int s = 0; s < 3; s++) { const auto& PO = s ? ELC : EKC; printf("EFFTOY x%s %s rel.rms%%:", xg[k], SP[s]); for (size_t b = 0; b < TWn[k][s].size(); b++) { std::vector<double> v; for (int t = 0; t < NT; t++) v.push_back(TWn[k][s][b] > 0 ? TWt[k][s][t][b] / TWn[k][s][b] : 1); printf(" %.2f:%.2f", PO[b], 100 * rms(v)); } printf("\n"); }
    const auto& PO = ELC; for (int r = 0; r < 2; r++) { printf("EFFTOY x%s %s rel.rms%%:", xg[k], r ? "Lb/L" : "(L+Lb)/2K"); for (size_t b = 0; b < TWn[k][1].size(); b++) { std::vector<double> v; for (int t = 0; t < NT; t++) {
          double L = TWt[k][1][t][b] / TWn[k][1][b], A = TWt[k][2][t][b] / TWn[k][2][b], K = TWt[k][0][t][b + KO] / TWn[k][0][b + KO], LA = (TWt[k][1][t][b] + TWt[k][2][t][b]) / (TWn[k][1][b] + TWn[k][2][b]); v.push_back(r ? A / L : LA / K); }
        printf(" %.2f:%.2f", PO[b], 100 * rms(v)); } printf("\n"); }
    std::vector<double> vi[5]; for (int t = 0; t < NT; t++) { double I[3], In[3]; for (int s = 0; s < 3; s++) { I[s] = In[s] = 0; const auto& PO = s ? ELC : EKC; for (size_t b = 0; b < TWn[k][s].size(); b++) if (PO[b] > 0.6 - 1e-6) { I[s] += TWt[k][s][t][b]; In[s] += TWn[k][s][b]; } vi[s].push_back(I[s] / In[s]); }
      vi[3].push_back(((I[1] / In[1]) * In[1] + (I[2] / In[2]) * In[2]) / (In[1] + In[2]) / (I[0] / In[0])); vi[4].push_back((I[2] / In[2]) / (I[1] / In[1])); }
    printf("EFFTOY x%s integral(0.6-4.5) rel.rms%%: K0S %.2f L %.2f Lb %.2f (L+Lb)/2K %.2f Lb/L %.2f (N=%d)\n", xg[k], 100 * rms(vi[0]), 100 * rms(vi[1]), 100 * rms(vi[2]), 100 * rms(vi[3]), 100 * rms(vi[4]), NT); }
  // figure: 2 rows x 5 columns, each column upper pad + lower pad (class/all)
  const int col[NG + 1] = {kRed + 1, kOrange + 1, kGreen + 2, kBlue + 1, kBlack}, mk[NG + 1] = {20, 21, 22, 23, 24};
  const char* ct[2] = {"crossing 0, bit 12", "crossings 1-359"}; const char* nm[5] = {"K^{0}_{S}", "#Lambda (FD corr.)", "#bar{#Lambda} (FD corr.)", "(#Lambda+#bar{#Lambda})/2K^{0}_{S}, FD", "#bar{#Lambda}/#Lambda (FD corr.)"};
  const char* yt[5] = {"(1/N) d^{2}N/dydp_{T}", "(1/N) d^{2}N/dydp_{T}", "(1/N) d^{2}N/dydp_{T}", "(#Lambda+#bar{#Lambda})/2K^{0}_{S}", "#bar{#Lambda}/#Lambda"};
  TCanvas* cv = new TCanvas("cv", "", 2400, 1050);
  for (int k = 0; k < 2; k++) for (int j = 0; j < 5; j++) {
    double x0 = j * 0.2, x1 = x0 + 0.2, yb = k ? 0 : 0.5; cv->cd();
    TPad* pu = new TPad(Form("pu%d%d", k, j), "", x0, yb + 0.15, x1, yb + 0.5); pu->SetBottomMargin(0.01); pu->SetLeftMargin(0.17); pu->SetRightMargin(0.03); pu->Draw();
    TPad* pl = new TPad(Form("pl%d%d", k, j), "", x0, yb, x1, yb + 0.15); pl->SetTopMargin(0.02); pl->SetBottomMargin(0.3); pl->SetLeftMargin(0.17); pl->SetRightMargin(0.03); pl->Draw();
    TH1D* hh[NG + 1]; for (int g = 0; g <= NG; g++) hh[g] = j < 3 ? Y[k][j][g] : Q[k][j - 3][g];
    pu->cd(); if (j < 3) pu->SetLogy(); double mx = 0, mn = 1e30; for (int g = 0; g <= NG; g++) for (int b = 1; b <= hh[g]->GetNbinsX(); b++) if (hh[g]->GetBinContent(b) > 0) { mx = std::max(mx, hh[g]->GetBinContent(b)); mn = std::min(mn, hh[g]->GetBinContent(b)); }
    TLegend* lg = j < 3 ? new TLegend(0.5, 0.5, 0.97, 0.88) : new TLegend(0.18, 0.62, 0.97, 0.88); if (j >= 3) lg->SetNColumns(2); lg->SetTextSize(j < 3 ? 0.05 : 0.042); lg->SetBorderSize(0); lg->SetFillStyle(0);
    for (int g = NG; g >= 0; g--) { TH1D* h = hh[g]; h->SetLineColor(col[g]); h->SetMarkerColor(col[g]); h->SetMarkerStyle(mk[g]); h->SetMarkerSize(0.8);
      if (j < 3) { h->SetMaximum(mx * 3); h->SetMinimum(mn / 3); } else { h->SetMinimum(0); h->SetMaximum(j == 3 ? 1.2 : 2.4); }
      h->GetXaxis()->SetRangeUser(0.2, 4.5); h->SetTitle(Form(";;%s", yt[j])); h->GetYaxis()->SetTitleSize(0.06); h->GetYaxis()->SetLabelSize(0.05); h->GetXaxis()->SetLabelSize(0);
      h->Draw(g == NG ? "E1" : "E1 same"); lg->AddEntry(h, MN[k][g] > 0 ? Form("%s, #LTN_{Si}#GT = %.1f", GN[g], MN[k][g]) : GN[g], "lp"); }
    lg->Draw(); TLatex t; t.SetNDC(); t.SetTextSize(0.06); t.DrawLatex(0.2, 0.92, Form("%s, %s", nm[j], ct[k]));
    if (j == 0) { t.SetTextSize(0.045); t.DrawLatex(0.2, 0.06, Form("%s, N_{Si} classes, per collision", getenv("LFV0_LABEL") ? getenv("LFV0_LABEL") : (TString(tag).BeginsWith("18runs") ? "18 runs" : "run 79516"))); }
    pl->cd(); for (int g = 0; g < NG; g++) { TH1D* r = (TH1D*) hh[g]->Clone(Form("r%d%d%d", k, j, g)); for (int b = 1; b <= r->GetNbinsX(); b++) { double a = hh[NG]->GetBinContent(b), v = hh[g]->GetBinContent(b);
        if (a > 0 && v > 0) { r->SetBinContent(b, v / a); r->SetBinError(b, hh[g]->GetBinError(b) / a); } else { r->SetBinContent(b, -9); r->SetBinError(b, 0); } }
      r->SetMinimum(j < 3 ? 0 : 0.5); r->SetMaximum(j < 3 ? 8.5 : 1.5); r->SetTitle(";p_{T} [GeV/c];class / all"); r->GetXaxis()->SetTitleSize(0.13); r->GetXaxis()->SetLabelSize(0.11); r->GetYaxis()->SetTitleSize(0.11); r->GetYaxis()->SetTitleOffset(0.6); r->GetYaxis()->SetLabelSize(0.1); r->GetYaxis()->SetNdivisions(504);
      r->GetXaxis()->SetRangeUser(0.2, 4.5); r->Draw(g ? "E1 same" : "E1"); }
    TLine* ln = new TLine(0.2, 1, 4.5, 1); ln->SetLineStyle(2); ln->Draw(); }
  cq->SaveAs(Form("%s/effsmooth_%s.png", od, tag)); cq->SaveAs(Form("%s/effsmooth_%s.pdf", od, tag));
  fitcanvas(cv); cv->SaveAs(Form("%s/cls4m_%s.png", od, tag)); cv->SaveAs(Form("%s/cls4m_%s.pdf", od, tag));
  { TFile YO(Form("%s/cls4m_%s_yields.root", od, tag), "RECREATE"); for (int k = 0; k < 2; k++) for (int g = 0; g <= NG; g++) { for (int s = 0; s < 3; s++) Y[k][s][g]->Write(Form("y%d_%d_%d", k, s, g)); TParameter<double>(Form("ncg%d_%d", k, g), NCG[k][g]).Write(); } YO.Close(); }  // [emb-xs0] per-collision spectra and N_coll for xsec0.C
  { TFile RO(Form("%s/cls4m_%s_ratios.root", od, tag), "RECREATE"); for (int k = 0; k < 2; k++) for (int g = 0; g <= NG; g++) { for (int r = 0; r < 2; r++) Q[k][r][g]->Write(Form("q%d_%d_%d", k, r, g));
      TNamed(Form("lab%d_%d", k, g), MN[k][g] > 0 ? Form("%s, #LTN_{Si}#GT = %.1f", GN[g], MN[k][g]) : GN[g]).Write(); } RO.Close(); }  // [emb-starcls] ratio histograms for starcls.C
}
void effcls4() {}
