// [hf-p007 ks] kscf2.C (2026-12-26) = kscf.C with figure layout changes only (left margin, y-title offset, horizontal pair-DCA labels, lower edge 0.25 of the ratio panels); fits and printed lines unchanged (checked by kscfig.sh)
// [hf-p007 ks] kscf.C (2026-12-26; user "compare K0S data and embedding from the two runs"): fits and plots of the K0S data / embedding comparison.
// Input <dir>/d_<run>.root (kscd.C), <dir>/e_<mode>_<run>.root (ksce.C), <dir>/norm.txt (lines "nvx<run> N" = vertices of the data sample, crossings 1-359,
// >= 2 tracks, |z| < 10 cm; "v<run> v err" = reconstructed vertices per embedded PYTHIA K0S collision).
// Each variable is cut into the coarse bins CE below. In every bin the mass histogram (1 MeV bins, fit range 0.42-0.58 GeV) is fitted with
//   data      : Gaussian + quadratic, chi2 fit, errors sqrt(max(n, 1))
//   embedding : Gaussian + constant >= 0, binned likelihood fit of the truth-matched candidates (no fit below 40 candidates)
// Lines:
//   KSC <sample> <var> <lo> <hi> | cnt (entries 0.42-0.58) | N +- (Gaussian yield) | mu +- | sig +- (MeV) | chi2 ndf | g (embedding: candidates of generated K0S in the
//       efficiency denominator, 0.40-0.60) | used (fit converged, width off its limits, N / error >= 3.5)
//   KSCSH <sample> <var> <lo> <hi> frac err : share of the bin in the sum over the bins of the variable (Gaussian yields; an embedding bin without a fit uses
//       cnt x the Gaussian share of the all-candidates fit of that sample)
//   KSCR <kind> <var> <lo> <hi> ratio err : run 81556 / run 80908. data = Gaussian yield per vertex; pyks = candidates per generated K0S, divided by v81556 / v80908;
//       pyksgen = the same without that division; ks = single K0S, candidates per K0S placed on a data vertex.
#include "kscb.h"
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TParameter.h>
#include <fstream>
#include <map>
#include <string>
#include <vector>
using namespace kc;
static const int NC[NV] = {5, 5, 5, 5, 6, 5, 4, 5, 3};
static const double CE[NV][8] = {{0.5, 0.75, 1, 1.5, 2, 3}, {0.5, 1, 2, 3, 4.5, 10.5}, {0, 0.005, 0.015, 0.03, 0.06, 0.2}, {0, 0.5, 1, 2, 5, 20}, {-7, -5, -4.5, -4, -3.5, -3, -2.3},
                                 {0.02, 0.05, 0.1, 0.2, 0.4, 1.02}, {0, 0.3, 0.6, 0.9, 1.5}, {0, 0.2, 0.3, 0.5, 0.75, 1.5}, {0.5, 1.5, 2.5, 6.5}};
static const bool OV[NV] = {false, true, false, false, false, true, false, false, true};  // last coarse bin holds the overflow
static const char* VT[NV] = {"K^{0}_{S} p_{T} (GeV/c)", "L_{xy} (cm)", "pair DCA (cm)", "vertex #chi^{2}/ndf", "log_{10}(1 - DIRA)", "min |DCA_{xy}| (cm)", "K^{0}_{S} |#eta|", "min track p_{T} (GeV/c)", "vertices in the crossing"};
struct Fit { double cnt = 0, N = 0, eN = 0, mu = 0, emu = 0, s = 0, es = 0, chi2 = 0, g = 0; int ndf = 0; bool ran = false, used = false; };
static Fit fit1(TH1D* h, bool data) {
  Fit r; auto I = [&](double a, double b) { return h->Integral(h->FindBin(a + 1e-6), h->FindBin(b - 1e-6)); }; r.cnt = I(0.42, 0.58); if (r.cnt < 40) return r;
  if (data) for (int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, sqrt(std::max(h->GetBinContent(b), 1.0)));
  TF1 f("kscfun", "[0]*0.001/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-0.5)+[5]*(x-0.5)^2", 0.42, 0.58);
  const double side = (I(0.42, 0.45) + I(0.55, 0.58)) / 60., pk = I(0.48, 0.515) - 35 * side;
  f.SetParameters(std::max(pk, 10.), 0.4955, 0.005, side, 0, 0); f.SetParLimits(1, 0.48, 0.51); f.SetParLimits(2, 0.002, 0.02);
  if (!data) { f.FixParameter(4, 0); f.FixParameter(5, 0); f.SetParLimits(3, 0, std::max(1., r.cnt)); }
  h->Fit(&f, data ? "QRN0" : "QRLN0"); TFitResultPtr fr = h->Fit(&f, data ? "QRN0S" : "QRLN0S"); r.ran = true;
  r.N = f.GetParameter(0); r.eN = f.GetParError(0); r.mu = f.GetParameter(1); r.emu = f.GetParError(1); r.s = f.GetParameter(2); r.es = f.GetParError(2); r.chi2 = f.GetChisquare(); r.ndf = f.GetNDF();
  r.used = (int) fr == 0 && r.s > 0.00201 && r.s < 0.0199 && r.eN > 0 && r.N / r.eN >= 3.5; return r; }
static std::string lab(int v, int c) { if (OV[v] && c == NC[v] - 1) return v == 8 ? Form("#geq %g", CE[v][c] + 0.5) : Form("#geq %g", CE[v][c]); if (v == 8) return Form("%g", CE[v][c] + 0.5); return Form("%g-%g", CE[v][c], CE[v][c + 1]); }
static TH1F* frame(int v, const char* yt, double y0, double y1) { static int n = 0; TH1F* h = new TH1F(Form("fr%d", n++), "", NC[v], 0, NC[v]); for (int c = 0; c < NC[v]; c++) h->GetXaxis()->SetBinLabel(c + 1, lab(v, c).c_str());
  h->GetXaxis()->SetTitle(VT[v]); h->GetYaxis()->SetTitle(yt); h->GetXaxis()->SetLabelSize(0.06); h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetYaxis()->SetLabelSize(0.045); h->GetXaxis()->SetTitleOffset(1.25); h->GetYaxis()->SetTitleOffset(1.45); if (v == 2) { h->GetXaxis()->SetLabelSize(0.043); h->GetXaxis()->LabelsOption("h"); }
  h->SetMinimum(y0); h->SetMaximum(y1); h->Draw("axis"); return h; }
void kscf2(const char* dir) {
  gStyle->SetOptStat(0); gStyle->SetPadLeftMargin(0.15); gStyle->SetPadBottomMargin(0.16); gStyle->SetPadRightMargin(0.03); gStyle->SetPadTopMargin(0.05); gStyle->SetEndErrorSize(0);
  const int NS = 6; const char* SN[NS] = {"d80908", "d81556", "pyks80908", "pyks81556", "ks80908", "ks81556"}; const char* FN[NS] = {"d_80908", "d_81556", "e_pyks_80908", "e_pyks_81556", "e_ks_80908", "e_ks_81556"};
  const char* ST[NS] = {"data 80908 (low rate)", "data 81556 (high rate)", "PYTHIA K^{0}_{S} emb. 80908", "PYTHIA K^{0}_{S} emb. 81556", "single K^{0}_{S} emb. 80908", "single K^{0}_{S} emb. 81556"};
  const int COL[NS] = {kBlue + 1, kRed + 1, kBlue + 1, kRed + 1, kBlue + 1, kRed + 1}, MK[NS] = {20, 21, 24, 25, 26, 32};
  std::map<std::string, std::pair<double, double>> nrm; { std::ifstream in(std::string(dir) + "/norm.txt"); std::string l; while (std::getline(in, l)) { char k[64]; double a = 0, b = 0; if (sscanf(l.c_str(), "%63s %lf %lf", k, &a, &b) >= 2) nrm[k] = {a, b}; } }
  for (const char* k : {"nvx81556", "nvx80908", "v81556", "v80908"}) if (!nrm.count(k) || nrm[k].first <= 0) { printf("KSCF STOP norm.txt has no %s\n", k); return; }
  static Fit R[NS][NV][8]; Fit A[NS]; double den[NS] = {0};
  auto pr = [&](int s, const char* var, double lo, double hi, const Fit& r) { printf("KSC %-9s %-6s %8.4f %8.4f | cnt %.0f | N %.1f %.1f | mu %.3f %.3f | sig %.3f %.3f | chi2 %.1f %d | g %.0f | used %d\n", SN[s], var, lo, hi, r.cnt, r.N, r.eN, r.mu * 1e3, r.emu * 1e3, r.s * 1e3, r.es * 1e3, r.chi2, r.ndf, r.g, (int) r.used); };
  for (int s = 0; s < NS; s++) { const bool data = s < 2; TFile* F = TFile::Open(Form("%s/%s.root", dir, FN[s])); if (!F || F->IsZombie() || !F->Get("h_m")) { printf("KSCF STOP cannot read %s\n", FN[s]); return; }
    A[s] = fit1((TH1D*) F->Get("h_m"), data); if (!data) { A[s].g = ((TH1D*) F->Get("g_m"))->Integral(); den[s] = ((TParameter<Long64_t>*) F->Get("den"))->GetVal(); printf("KSCDEN %s %.0f\n", SN[s], den[s]); } pr(s, "all", 0, 0, A[s]);
    for (int v = 0; v < NV; v++) { TH2D* h2 = (TH2D*) F->Get(Form("h_%s", VN[v])); TH2D* g2 = data ? nullptr : (TH2D*) F->Get(Form("g_%s", VN[v]));
      for (int c = 0; c < NC[v]; c++) { const int b1 = h2->GetXaxis()->FindBin(CE[v][c] + 1e-6), b2 = h2->GetXaxis()->FindBin(CE[v][c + 1] - 1e-6); TH1D* p = h2->ProjectionY(Form("p%d_%d_%d", s, v, c), b1, b2);
        R[s][v][c] = fit1(p, data); if (g2) R[s][v][c].g = g2->Integral(b1, b2, 1, 200); pr(s, VN[v], CE[v][c], CE[v][c + 1], R[s][v][c]); } } }
  // shares
  static double SH[NS][NV][8], ESH[NS][NV][8];
  for (int s = 0; s < NS; s++) { const double fg = A[s].cnt > 0 ? A[s].N / A[s].cnt : 0; for (int v = 0; v < NV; v++) { double y[8], e[8], tot = 0;
      for (int c = 0; c < NC[v]; c++) { const Fit& r = R[s][v][c]; if (r.ran && r.N > 0) { y[c] = r.N; e[c] = r.eN; } else if (s >= 2) { y[c] = r.cnt * fg; e[c] = sqrt(std::max(r.cnt, 1.)) * fg; } else { y[c] = 0; e[c] = 0; } tot += y[c]; }
      for (int c = 0; c < NC[v]; c++) { SH[s][v][c] = tot > 0 ? y[c] / tot : 0; ESH[s][v][c] = tot > 0 ? e[c] / tot : 0; printf("KSCSH %-9s %-6s %8.4f %8.4f %.4f %.4f\n", SN[s], VN[v], CE[v][c], CE[v][c + 1], SH[s][v][c], ESH[s][v][c]); } } }
  // high / low
  const double nvh = nrm["nvx81556"].first, nvl = nrm["nvx80908"].first, vh = nrm["v81556"].first, evh = nrm["v81556"].second, vl = nrm["v80908"].first, evl = nrm["v80908"].second, vr = vh / vl;
  printf("KSCNORM nvx 81556 %.0f 80908 %.0f | v 81556 %.4f +- %.4f 80908 %.4f +- %.4f ratio %.4f\n", nvh, nvl, vh, evh, vl, evl, vr);
  static double RT[3][NV + 1][8], ERT[3][NV + 1][8];  // kind 0 data, 1 pyks per vertex, 2 single ks; index NV = all
  auto ratio = [&](const Fit& dh, const Fit& dl, const Fit& ph, const Fit& pl, const Fit& sh, const Fit& sl, const char* var, double lo, double hi, int v, int c) { for (int k = 0; k < 3; k++) { RT[k][v][c] = 0; ERT[k][v][c] = 0; }
    if (dh.ran && dl.ran && dh.N > 0 && dl.N > 0) { const double q = (dh.N / nvh) / (dl.N / nvl), e = q * hypot(dh.eN / dh.N, dl.eN / dl.N); RT[0][v][c] = q; ERT[0][v][c] = e; printf("KSCR data    %-6s %8.4f %8.4f %.4f %.4f\n", var, lo, hi, q, e); }
    if (ph.g >= 10 && pl.g >= 10) { const double q0 = (ph.g / den[3]) / (pl.g / den[2]), e0 = q0 * sqrt(1 / ph.g + 1 / pl.g), q = q0 / vr, e = q * sqrt(1 / ph.g + 1 / pl.g + evh * evh / vh / vh + evl * evl / vl / vl); RT[1][v][c] = q; ERT[1][v][c] = e;
      printf("KSCR pyksgen %-6s %8.4f %8.4f %.4f %.4f\n", var, lo, hi, q0, e0); printf("KSCR pyks    %-6s %8.4f %8.4f %.4f %.4f\n", var, lo, hi, q, e); }
    if (sh.g >= 10 && sl.g >= 10) { const double q = (sh.g / den[5]) / (sl.g / den[4]), e = q * sqrt(1 / sh.g + 1 / sl.g); RT[2][v][c] = q; ERT[2][v][c] = e; printf("KSCR ks      %-6s %8.4f %8.4f %.4f %.4f\n", var, lo, hi, q, e); } };
  ratio(A[1], A[0], A[3], A[2], A[5], A[4], "all", 0, 0, NV, 0);
  for (int v = 0; v < NV; v++) for (int c = 0; c < NC[v]; c++) ratio(R[1][v][c], R[0][v][c], R[3][v][c], R[2][v][c], R[5][v][c], R[4][v][c], VN[v], CE[v][c], CE[v][c + 1], v, c);
  // figure 1: peak position, width and high/low against pT and L_xy
  const double OFF[NS] = {-0.30, -0.18, -0.06, 0.06, 0.18, 0.30};
  TCanvas c1("c1", "", 1500, 1650); c1.Divide(2, 3, 0.002, 0.002); std::vector<TObject*> keep;
  for (int col = 0; col < 2; col++) { const int v = col; for (int row = 0; row < 2; row++) { c1.cd(1 + col + 2 * row); gPad->SetGridy(); double y0 = 1e9, y1 = -1e9; std::vector<TGraphErrors*> gs;
      for (int s = 0; s < NS; s++) { TGraphErrors* g = new TGraphErrors(); g->SetMarkerStyle(MK[s]); g->SetMarkerColor(COL[s]); g->SetLineColor(COL[s]); g->SetMarkerSize(1.5);
        for (int c = 0; c < NC[v]; c++) { const Fit& r = R[s][v][c]; if (!r.used) continue; const double y = (row ? r.s : r.mu) * 1e3, e = (row ? r.es : r.emu) * 1e3; const int n = g->GetN(); g->SetPoint(n, c + 0.5 + OFF[s], y); g->SetPointError(n, 0, e); y0 = std::min(y0, y - e); y1 = std::max(y1, y + e); }
        gs.push_back(g); }
      frame(v, row ? "K^{0}_{S} peak width (MeV)" : "K^{0}_{S} peak position (MeV)", y0 - 0.08 * (y1 - y0), y1 + (row == 0 && col == 0 ? 0.75 : 0.10) * (y1 - y0)); for (auto g : gs) if (g->GetN()) g->Draw("P same");
      if (row == 0 && col == 0) { TLegend* L = new TLegend(0.18, 0.66, 0.74, 0.94); L->SetBorderSize(0); L->SetFillStyle(0); L->SetTextSize(0.04); for (int s = 0; s < NS; s++) L->AddEntry(gs[s], ST[s], "p"); L->Draw(); } }
    c1.cd(5 + col); gPad->SetGridy(); frame(v, "K^{0}_{S} yield, run 81556 / run 80908", 0.25, 1.35); TLine* ln = new TLine(0, 1, NC[v], 1); ln->SetLineStyle(2); ln->Draw();
    const int KC[3] = {kBlack, kMagenta + 2, kGreen + 3}, KM[3] = {20, 24, 26}; const double KO[3] = {-0.2, 0, 0.2}; const char* KT[3] = {"data, per reconstructed vertex", "PYTHIA K^{0}_{S} emb., per reconstructed vertex", "single K^{0}_{S} emb., per data vertex"}; TLegend* L = new TLegend(0.18, 0.19, 0.82, 0.37); L->SetBorderSize(0); L->SetFillStyle(0); L->SetTextSize(0.04);
    for (int k = 0; k < 3; k++) { TGraphErrors* g = new TGraphErrors(); g->SetMarkerStyle(KM[k]); g->SetMarkerColor(KC[k]); g->SetLineColor(KC[k]); g->SetMarkerSize(1.5);
      for (int c = 0; c < NC[v]; c++) if (RT[k][v][c] > 0 && ERT[k][v][c] < 0.25) { const int n = g->GetN(); g->SetPoint(n, c + 0.5 + KO[k], RT[k][v][c]); g->SetPointError(n, 0, ERT[k][v][c]); }
      if (g->GetN()) g->Draw("P same"); L->AddEntry(g, KT[k], "p"); }
    if (col == 0) L->Draw(); }
  c1.SaveAs(Form("%s/kscmp_mass.png", dir));
  // figure 2: share of the signal per bin, data against the PYTHIA K0S embedding
  TCanvas c2("c2", "", 1800, 1650); c2.Divide(3, 3, 0.002, 0.002);
  for (int v = 0; v < NV; v++) { c2.cd(v + 1); double y1 = 0; std::vector<TGraphErrors*> gs;
    for (int s = 0; s < 4; s++) { TGraphErrors* g = new TGraphErrors(); g->SetMarkerStyle(MK[s]); g->SetMarkerColor(COL[s]); g->SetLineColor(COL[s]); g->SetMarkerSize(1.4);
      for (int c = 0; c < NC[v]; c++) { g->SetPoint(c, c + 0.5 + 0.12 * (s - 1.5), SH[s][v][c]); g->SetPointError(c, 0, ESH[s][v][c]); y1 = std::max(y1, SH[s][v][c] + ESH[s][v][c]); } gs.push_back(g); }
    frame(v, "share of the K^{0}_{S} signal", 0, (v == 0 ? 1.6 : 1.15) * y1); for (auto g : gs) g->Draw("P same");
    if (v == 0) { TLegend* L = new TLegend(0.40, 0.66, 0.96, 0.94); L->SetBorderSize(0); L->SetFillStyle(0); L->SetTextSize(0.042); for (int s = 0; s < 4; s++) L->AddEntry(gs[s], ST[s], "p"); L->Draw(); } }
  c2.SaveAs(Form("%s/kscmp_shape.png", dir));
  printf("KSCF done\n"); }
