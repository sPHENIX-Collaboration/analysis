// [emb-xs0] crossing 0 (bit 12) and crossings 1-359 separately: K0S, Lambda, Lambdabar spectra and Lbar/L, (L+Lb)/2K0S vs STAR.
// Crossing 0 is normalised absolutely with the MBD cross section: d2sigma/dydpT = sigma_MBD x [sum of corrected V0 counts] / N_bit12,
//   sum of corrected counts = (1/N) d2N/dydpT x N_coll of effcls4_plot (V0 eff x P(Lxy) x BR, / P(bit12 & vertex | V0 event, |z|<10) of the
//   pure crossing-0 PYTHIA simulation, FD corrected), N_bit12 = crossing-0 events with scaled bit 12 in the same nss tables (nb12.C).
//   STAR (PRC 75 064901, per NSD event) x sigma_NSD = 30.0 mb.  Crossings 1-359: per collision (vertex-efficiency-corrected vertices) vs STAR per NSD event.
// usage: root -l -b -q 'xsec0.C("cls4m_<tag>_yields.root", N_bit12, sigma_MBD_mb, "outbase")'
#include "stardata.h"
#include <TFile.h>
#include <TH1D.h>
#include <TParameter.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <cstdlib>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <cmath>
#include <vector>
namespace XS { const double SNSD = 30.0, FS[3] = {1, 0.0385 / 0.0436, 0.0351 / 0.0398}; }
// STAR value of a "d/dpT-type" quantity averaged over [lo,hi] (width-weighted over the STAR bins inside); fallback log-linear interpolation at the centre
// STAR value of a "d/dpT-type" quantity averaged over [lo,hi]: mean of the interpolation (log-linear for spectra, linear for ratios)
//   between the STAR bin centres at 100 points; outside the first/last centre the nearest segment is extrapolated. Returns -1 beyond the STAR range.
double starAvg(int n, const double* x, const double* ex, const std::vector<double>& v, double lo, double hi, bool loglin) {
  if (lo < x[0] - ex[0] - 1e-6 || hi > x[n - 1] + ex[n - 1] + 1e-6) return -1; double sum = 0; const int M = 100;
  for (int m = 0; m < M; m++) { double c = lo + (m + 0.5) * (hi - lo) / M; int i = 0; while (i + 2 < n && c > x[i + 1]) i++;
    if (!(v[i] > 0 && v[i + 1] > 0)) return -1; double t = (c - x[i]) / (x[i + 1] - x[i]); sum += loglin ? exp(log(v[i]) + t * (log(v[i + 1]) - log(v[i]))) : v[i] + t * (v[i + 1] - v[i]); }
  return sum / M; }
void xsec0(const char* yf, double nb12, double smbd, const char* outb) {
  using namespace XS; TH1::AddDirectory(false);
  TFile F(yf); const int NG = 4; TH1D* Y[2][3]; double NC[2];
  for (int k = 0; k < 2; k++) { for (int s = 0; s < 3; s++) Y[k][s] = (TH1D*) F.Get(Form("y%d_%d_%d", k, s, NG))->Clone(Form("Y%d%d", k, s)); NC[k] = ((TParameter<double>*) F.Get(Form("ncg%d_%d", k, NG)))->GetVal(); }
  const double f0 = smbd * NC[0] / nb12;  // per-collision -> cross section (mb)
  // [emb-sinel] env XSEC0_SINEL=<mb>: crossings 1-359 per-collision yields x sigma_inel shown as cross sections (bottom row in mb, and overlaid on the crossing-0 row)
  const double SINEL = getenv("XSEC0_SINEL") ? atof(getenv("XSEC0_SINEL")) : 0.;
  printf("XS0 N_bit12 %.6g N_coll(x0, vertex & bit12 / eps) %.6g sigma_MBD %.1f mb -> scale %.4f mb ; implied sigma of the PYTHIA collision definition (|z|<10, inelastic) = sigma_MBD x N_coll/N_bit12 = %.2f mb\n", nb12, NC[0], smbd, f0, f0);
  // STAR arrays
  const int NS[3] = {nK, nL, nLB}; const double* SX[3] = {xK, xL, xLB}; const double* SEX[3] = {exK, exL, exLB}; const double* SY[3] = {yK, yL, yLB}; const double* SEY[3] = {eyK, eyL, eyLB};
  const char* nm[3] = {"K^{0}_{S}", "#Lambda", "#bar{#Lambda}"}; const char* pn[3] = {"K0S", "Lambda", "Lambdabar"};
  // ---- figure 1: spectra
  TCanvas* c = new TCanvas("c", "", 1800, 1500);
  double I[2][3] = {{0}}, IE[2][3] = {{0}}, IS[3] = {0};
  // [emb-comb] objects kept for the combined figure (crossing-0 spectra row + both ratio panels)
  TGraphErrors* KG[3] = {0}; TH1D *KH[3] = {0}, *KX[3] = {0}, *KR[3] = {0}, *KRX[3] = {0}; double KMN[3], KMX[3]; TH1D *QH[2][2] = {{0}}, *QR[2][2] = {{0}};
  for (int k = 0; k < 2; k++) for (int s = 0; s < 3; s++) {
    double sc = k == 0 ? f0 : (SINEL > 0 ? SINEL : 1.0), ss = (k == 0 || SINEL > 0) ? SNSD : 1.0;  // sPHENIX and STAR scale (cross section in mb for crossing 0)
    double x0 = s / 3.0, yb = k ? 0 : 0.5; c->cd();
    TPad* pu = new TPad(Form("u%d%d", k, s), "", x0, yb + 0.17, x0 + 1 / 3.0, yb + 0.5); pu->SetBottomMargin(0.01); pu->SetLeftMargin(0.17); pu->SetRightMargin(0.03); pu->SetTopMargin(0.09); pu->SetLogy(); pu->Draw();
    TPad* pl = new TPad(Form("l%d%d", k, s), "", x0, yb, x0 + 1 / 3.0, yb + 0.17); pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32); pl->SetLeftMargin(0.17); pl->SetRightMargin(0.03); pl->Draw();
    TH1D* h = Y[k][s]; TH1D* hi = (TH1D*) h->Clone(Form("inv%d%d", k, s)); hi->Reset();
    for (int b = 1; b <= h->GetNbinsX(); b++) { double pt = h->GetBinCenter(b), v = h->GetBinContent(b) * sc, e = h->GetBinError(b) * sc; if (v <= 0) continue; hi->SetBinContent(b, v / (2 * TMath::Pi() * pt)); hi->SetBinError(b, e / (2 * TMath::Pi() * pt));
      if (h->GetXaxis()->GetBinLowEdge(b) >= 0.6 - 1e-6) { I[k][s] += v * h->GetBinWidth(b); IE[k][s] += pow(e * h->GetBinWidth(b), 2); } }
    auto* g = new TGraphErrors(); std::vector<double> sv(NS[s]); for (int i = 0; i < NS[s]; i++) { double y = SY[s][i] * FS[s] * ss; g->SetPoint(i, SX[s][i], y); g->SetPointError(i, SEX[s][i], SEY[s][i] * FS[s] * ss); sv[i] = 2 * TMath::Pi() * SX[s][i] * y;
      if (k == 0 && SX[s][i] - SEX[s][i] >= 0.6 - 1e-6 && SX[s][i] + SEX[s][i] <= 4.5 + 1e-6) IS[s] += sv[i] * 2 * SEX[s][i]; }
    pu->cd(); double mx = 0, mn = 1e30; for (int b = 1; b <= hi->GetNbinsX(); b++) if (hi->GetBinContent(b) > 0) { mx = std::max(mx, hi->GetBinContent(b)); mn = std::min(mn, hi->GetBinContent(b)); }
    for (int i = 0; i < NS[s]; i++) { mx = std::max(mx, g->GetY()[i]); if (g->GetY()[i] > 0) mn = std::min(mn, g->GetY()[i]); }
    if (k == 0) { KG[s] = g; KH[s] = hi; KMN[s] = mn; KMX[s] = mx; }
    TH1* fr = pu->DrawFrame(0, mn / 4, 5, mx * 4); fr->GetYaxis()->SetTitle(k == 0 || SINEL > 0 ? "E d^{3}#sigma/dp^{3} [mb GeV^{-2}c^{3}]" : "1/(2#pi p_{T}) d^{2}N/dp_{T}dy [GeV^{-2}c^{2}]"); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.4); fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
    g->SetMarkerStyle(21); g->SetMarkerColor(kBlue + 2); g->SetLineColor(kBlue + 2); g->Draw("P same"); hi->SetMarkerStyle(20); hi->SetMarkerColor(kRed + 1); hi->SetLineColor(kRed + 1); hi->Draw("E1 same");
    TH1D* hx = nullptr; if (k == 0 && SINEL > 0) { hx = (TH1D*) Y[1][s]->Clone(Form("invx%d", s)); hx->Reset();
      for (int b = 1; b <= hx->GetNbinsX(); b++) { double pt = Y[1][s]->GetBinCenter(b), v = Y[1][s]->GetBinContent(b) * SINEL; if (v <= 0) continue; hx->SetBinContent(b, v / (2 * TMath::Pi() * pt)); hx->SetBinError(b, Y[1][s]->GetBinError(b) * SINEL / (2 * TMath::Pi() * pt)); }
      hx->SetMarkerStyle(24); hx->SetMarkerColor(kGreen + 3); hx->SetLineColor(kGreen + 3); hx->Draw("E1 same"); KX[s] = hx; }
    TLegend* lg = new TLegend(0.30, hx ? 0.64 : 0.70, 0.97, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    lg->AddEntry(hi, k == 0 ? Form("sPHENIX x0 (#sigma_{MBD} = %.0f mb)", smbd) : (SINEL > 0 ? Form("sPHENIX x1-359 #times %.0f mb (#sigma_{inel})", SINEL) : "sPHENIX, per collision"), "lp"); if (hx) lg->AddEntry(hx, Form("sPHENIX x1-359 #times %.0f mb (#sigma_{inel})", SINEL), "lp"); lg->AddEntry(g, k == 0 || SINEL > 0 ? Form("STAR NSD #times %.0f mb%s", SNSD, s ? ", FD corr." : "") : Form("STAR per NSD event%s", s ? ", FD corr." : ""), "lp"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.06); t.DrawLatex(0.2, 0.93, Form("%s, %s", nm[s], k == 0 ? "crossing 0, bit 12" : "crossings 1-359"));
    pl->cd(); TH1* fl = pl->DrawFrame(0, 0, 5, 2.4); fl->GetXaxis()->SetTitle("p_{T} [GeV/c]"); fl->GetYaxis()->SetTitle("sPHENIX / STAR"); fl->GetXaxis()->SetTitleSize(0.13); fl->GetXaxis()->SetLabelSize(0.11); fl->GetYaxis()->SetTitleSize(0.1); fl->GetYaxis()->SetTitleOffset(0.7); fl->GetYaxis()->SetLabelSize(0.09); fl->GetYaxis()->SetNdivisions(505);
    TH1D* r = (TH1D*) h->Clone(Form("r%d%d", k, s)); r->Reset(); printf("XS%s %-9s", k == 0 ? "0" : "X", pn[s]);
    for (int b = 1; b <= h->GetNbinsX(); b++) { double lo = h->GetXaxis()->GetBinLowEdge(b), up = h->GetXaxis()->GetBinUpEdge(b), v = h->GetBinContent(b) * sc; if (v <= 0) continue; double st = starAvg(NS[s], SX[s], SEX[s], sv, lo, up, true); if (st <= 0) continue;
      r->SetBinContent(b, v / st); r->SetBinError(b, h->GetBinError(b) * sc / st); printf(" %.2f-%.2f:%.3f+-%.3f", lo, up, v / st, h->GetBinError(b) * sc / st); }
    printf("\n"); r->SetMarkerStyle(20); r->SetMarkerColor(kRed + 1); r->SetLineColor(kRed + 1); r->Draw("E1 same"); if (k == 0) KR[s] = r;
    if (hx) { TH1D* rx = (TH1D*) Y[1][s]->Clone(Form("rx%d", s)); rx->Reset();
      for (int b = 1; b <= rx->GetNbinsX(); b++) { double lo = rx->GetXaxis()->GetBinLowEdge(b), up = rx->GetXaxis()->GetBinUpEdge(b), v = Y[1][s]->GetBinContent(b) * SINEL; if (v <= 0) continue; double st = starAvg(NS[s], SX[s], SEX[s], sv, lo, up, true); if (st <= 0) continue; rx->SetBinContent(b, v / st); rx->SetBinError(b, Y[1][s]->GetBinError(b) * SINEL / st); }
      rx->SetMarkerStyle(24); rx->SetMarkerColor(kGreen + 3); rx->SetLineColor(kGreen + 3); rx->Draw("E1 same"); KRX[s] = rx; }
    TLine* ln = new TLine(0, 1, 5, 1); ln->SetLineStyle(2); ln->Draw(); }
  c->cd(); TLatex tt; tt.SetNDC(); tt.SetTextSize(0.012); tt.DrawLatex(0.01, 0.505, Form("Crossing 0: #sigma_{MBD} = %.0f mb, N_{bit12} = %.4g; STAR: #sigma_{NSD} = %.1f mb. %s Statistical errors only (normalisation uncertainties not drawn). |y|<0.5.", smbd, nb12, SNSD, SINEL > 0 ? Form("Crossings 1-359: per-collision yield #times #sigma_{inel} = %.0f mb (PYTHIA).", SINEL) : ""));
  c->SaveAs(Form("%s_spectra.png", outb)); c->SaveAs(Form("%s_spectra.pdf", outb));
  for (int s = 0; s < 3; s++) printf("XSINT %-9s dsigma/dy(0.6-4.5) crossing 0: %.4f +- %.4f mb | STAR x %.1f mb: %.4f mb | ratio %.3f || crossings 1-359 dN/dy per collision %.5f +- %.5f, STAR per NSD %.5f, ratio %.3f\n", pn[s], I[0][s], sqrt(IE[0][s]), SNSD, IS[s], I[0][s] / IS[s], I[1][s], sqrt(IE[1][s]), IS[s] / SNSD, I[1][s] / (IS[s] / SNSD));
  if (SINEL > 0) for (int s = 0; s < 3; s++) printf("XSINT1 %-9s crossings 1-359 x sigma_inel %.1f mb: dsigma/dy(0.6-4.5) %.4f +- %.4f mb | STAR x %.1f mb %.4f | ratio %.3f | crossing-0 ratio %.3f\n", pn[s], SINEL, I[1][s], sqrt(IE[1][s]), SNSD, IS[s], I[1][s] / IS[s], I[0][s] / IS[s]);
  // ---- figure 2: ratios
  // STAR ratios on the common pT points
  TGraphErrors *GR[2] = {new TGraphErrors(), new TGraphErrors()}; int nr = 0;
  for (int i = 0; i < nL; i++) { int q = -1; for (int j = 0; j < nK; j++) if (fabs(xK[j] - xL[i]) < 1e-6) q = j; if (q < 0) continue;
    double L = yL[i] * FS[1], A = yLB[i] * FS[2], K = yK[q], eL = eyL[i] * FS[1], eA = eyLB[i] * FS[2], eK = eyK[q];
    GR[0]->SetPoint(nr, xL[i], A / L); GR[0]->SetPointError(nr, exL[i], A / L * hypot(eA / A, eL / L));
    GR[1]->SetPoint(nr, xL[i], (L + A) / (2 * K)); GR[1]->SetPointError(nr, exL[i], (L + A) / (2 * K) * hypot(hypot(eL, eA) / (L + A), eK / K)); nr++; }
  TCanvas* c2 = new TCanvas("c2", "", 1500, 1400); const char* rn[2] = {"#bar{#Lambda}/#Lambda", "(#Lambda+#bar{#Lambda})/2K^{0}_{S}"}; const double rmax[2] = {1.6, 1.0};
  for (int k = 0; k < 2; k++) for (int j = 0; j < 2; j++) {
    double x0 = j * 0.5, yb = k ? 0 : 0.5; c2->cd();
    TPad* pu = new TPad(Form("u2%d%d", k, j), "", x0, yb + 0.16, x0 + 0.5, yb + 0.5); pu->SetBottomMargin(0.01); pu->SetLeftMargin(0.13); pu->SetRightMargin(0.03); pu->SetTopMargin(0.09); pu->Draw();
    TPad* pl = new TPad(Form("l2%d%d", k, j), "", x0, yb, x0 + 0.5, yb + 0.16); pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32); pl->SetLeftMargin(0.13); pl->SetRightMargin(0.03); pl->Draw();
    TH1D* h = (TH1D*) Y[k][1]->Clone(Form("q%d%d", k, j)); h->Reset();
    const int KO = Y[k][0]->GetXaxis()->FindBin(Y[k][1]->GetXaxis()->GetBinLowEdge(1) + 1e-6) - 1;  // [lfv0-ptmin] K0S bin at the first Lambda edge
    for (int b = 1; b <= h->GetNbinsX(); b++) { double K = Y[k][0]->GetBinContent(b + KO), eK = Y[k][0]->GetBinError(b + KO), L = Y[k][1]->GetBinContent(b), eL = Y[k][1]->GetBinError(b), A = Y[k][2]->GetBinContent(b), eA = Y[k][2]->GetBinError(b);
      if (j == 0) { if (L <= 0 || A <= 0) continue; h->SetBinContent(b, A / L); h->SetBinError(b, A / L * hypot(eA / A, eL / L)); }
      else { if (K <= 0 || L + A <= 0) continue; double v = (L + A) / (2 * K); h->SetBinContent(b, v); h->SetBinError(b, v * hypot(hypot(eL, eA) / (L + A), eK / K)); } }
    pu->cd(); TH1* fr = pu->DrawFrame(0.2, 0, 4.6, rmax[j]); fr->GetYaxis()->SetTitle(rn[j]); fr->GetYaxis()->SetTitleSize(0.06); fr->GetYaxis()->SetTitleOffset(0.95); fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
    GR[j]->SetMarkerStyle(21); GR[j]->SetMarkerColor(kBlack); GR[j]->SetLineColor(kBlack); GR[j]->Draw("P same"); h->SetMarkerStyle(20); h->SetMarkerColor(kRed + 1); h->SetLineColor(kRed + 1); h->Draw("E1 same");
    TLegend* lg = new TLegend(0.45, 0.74, 0.97, 0.9); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045); lg->AddEntry(h, Form("sPHENIX, %s", k == 0 ? "crossing 0, bit 12" : "crossings 1-359"), "lp"); lg->AddEntry(GR[j], "STAR p+p 200 GeV, NSD", "lp"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.15, 0.94, Form("%s, %s; FD corrected, |y|<0.5, stat. errors", rn[j], k == 0 ? "crossing 0, bit 12" : "crossings 1-359"));
    pl->cd(); TH1* fl = pl->DrawFrame(0.2, 0.3, 4.6, 1.7); fl->GetXaxis()->SetTitle("p_{T} [GeV/c]"); fl->GetYaxis()->SetTitle("sPHENIX / STAR"); fl->GetXaxis()->SetTitleSize(0.13); fl->GetXaxis()->SetLabelSize(0.11); fl->GetYaxis()->SetTitleSize(0.1); fl->GetYaxis()->SetTitleOffset(0.5); fl->GetYaxis()->SetLabelSize(0.09); fl->GetYaxis()->SetNdivisions(505);
    std::vector<double> gv(nr); for (int i = 0; i < nr; i++) gv[i] = GR[j]->GetY()[i];
    TH1D* r = (TH1D*) h->Clone(Form("rq%d%d", k, j)); r->Reset(); printf("XSRAT x%d %-12s", k, j ? "(L+Lb)/2K" : "Lb/L");
    for (int b = 1; b <= h->GetNbinsX(); b++) { double v = h->GetBinContent(b); if (v <= 0) continue; double lo = h->GetXaxis()->GetBinLowEdge(b), up = h->GetXaxis()->GetBinUpEdge(b); double st = starAvg(nr, GR[j]->GetX(), GR[j]->GetEX(), gv, lo, up, false); if (st <= 0) continue;
      r->SetBinContent(b, v / st); r->SetBinError(b, h->GetBinError(b) / st); printf(" %.2f-%.2f:%.3f(%.3f/%.3f)", lo, up, v / st, v, st); }
    printf("\n"); r->SetMarkerStyle(20); r->SetMarkerColor(kRed + 1); r->SetLineColor(kRed + 1); r->Draw("E1 same"); QH[k][j] = h; QR[k][j] = r; TLine* ln = new TLine(0.2, 1, 4.6, 1); ln->SetLineStyle(2); ln->Draw(); }
  c2->SaveAs(Form("%s_ratios.png", outb)); c2->SaveAs(Form("%s_ratios.pdf", outb));
  // ---- figure 3 [emb-comb]: combined; top: spectra (crossing 0, crossings 1-359 x sigma_inel if set, STAR); bottom: Lb/L and (L+Lb)/2K (both crossings, STAR)
  TCanvas* c3 = new TCanvas("c3", "", 1800, 1500); const int col1 = kGreen + 3;
  auto lowfr = [](TPad* pl, double y0, double y1, double xa, double xb) { pl->cd(); TH1* fl = pl->DrawFrame(xa, y0, xb, y1); fl->GetXaxis()->SetTitle("p_{T} [GeV/c]"); fl->GetYaxis()->SetTitle("sPHENIX / STAR");
    fl->GetXaxis()->SetTitleSize(0.13); fl->GetXaxis()->SetLabelSize(0.11); fl->GetYaxis()->SetTitleSize(0.1); fl->GetYaxis()->SetTitleOffset(0.7); fl->GetYaxis()->SetLabelSize(0.09); fl->GetYaxis()->SetNdivisions(505); TLine* ln = new TLine(xa, 1, xb, 1); ln->SetLineStyle(2); ln->Draw(); };
  for (int s = 0; s < 3; s++) { double x0 = s / 3.0; c3->cd();
    TPad* pu = new TPad(Form("u3%d", s), "", x0, 0.67, x0 + 1 / 3.0, 1.0); pu->SetBottomMargin(0.01); pu->SetLeftMargin(0.17); pu->SetRightMargin(0.03); pu->SetTopMargin(0.09); pu->SetLogy(); pu->Draw();
    TPad* pl = new TPad(Form("l3%d", s), "", x0, 0.50, x0 + 1 / 3.0, 0.67); pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32); pl->SetLeftMargin(0.17); pl->SetRightMargin(0.03); pl->Draw();
    pu->cd(); TH1* fr = pu->DrawFrame(0, KMN[s] / 4, 5, KMX[s] * 4); fr->GetYaxis()->SetTitle("E d^{3}#sigma/dp^{3} [mb GeV^{-2}c^{3}]"); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.4); fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
    KG[s]->Draw("P same"); KH[s]->Draw("E1 same"); if (KX[s]) KX[s]->Draw("E1 same");
    TLegend* lg = new TLegend(0.30, KX[s] ? 0.64 : 0.70, 0.97, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    lg->AddEntry(KH[s], Form("sPHENIX x0 (#sigma_{MBD} = %.0f mb)", smbd), "lp"); if (KX[s]) lg->AddEntry(KX[s], Form("sPHENIX x1-359 #times %.0f mb (#sigma_{inel})", SINEL), "lp");
    lg->AddEntry(KG[s], Form("STAR NSD #times %.0f mb%s", SNSD, s ? ", FD corr." : ""), "lp"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.06); t.DrawLatex(0.2, 0.93, Form("%s, |y|<0.5", nm[s]));
    lowfr(pl, 0, 2.4, 0, 5); KR[s]->Draw("E1 same"); if (KRX[s]) KRX[s]->Draw("E1 same"); }
  for (int j = 0; j < 2; j++) { double x0 = j * 0.5; c3->cd();
    TPad* pu = new TPad(Form("u3r%d", j), "", x0, 0.17, x0 + 0.5, 0.49); pu->SetBottomMargin(0.01); pu->SetLeftMargin(0.12); pu->SetRightMargin(0.03); pu->SetTopMargin(0.09); pu->Draw();
    TPad* pl = new TPad(Form("l3r%d", j), "", x0, 0.0, x0 + 0.5, 0.17); pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32); pl->SetLeftMargin(0.12); pl->SetRightMargin(0.03); pl->Draw();
    pu->cd(); TH1* fr = pu->DrawFrame(0.2, 0, 4.6, rmax[j]); fr->GetYaxis()->SetTitle(rn[j]); fr->GetYaxis()->SetTitleSize(0.06); fr->GetYaxis()->SetTitleOffset(0.9); fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
    TH1D* h1 = (TH1D*) QH[1][j]->Clone(Form("c3q%d", j)); h1->SetMarkerStyle(24); h1->SetMarkerColor(col1); h1->SetLineColor(col1);
    TH1D* r1 = (TH1D*) QR[1][j]->Clone(Form("c3r%d", j)); r1->SetMarkerStyle(24); r1->SetMarkerColor(col1); r1->SetLineColor(col1);
    GR[j]->Draw("P same"); QH[0][j]->Draw("E1 same"); h1->Draw("E1 same");
    TLegend* lg = new TLegend(0.50, 0.70, 0.97, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
    lg->AddEntry(QH[0][j], "sPHENIX, crossing 0", "lp"); lg->AddEntry(h1, "sPHENIX, crossings 1-359", "lp"); lg->AddEntry(GR[j], "STAR p+p 200 GeV, NSD", "lp"); lg->Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.055); t.DrawLatex(0.14, 0.93, Form("%s, FD corrected, |y|<0.5", rn[j]));
    lowfr(pl, 0.3, 1.7, 0.2, 4.6); QR[0][j]->Draw("E1 same"); r1->Draw("E1 same"); }
  c3->cd(); TLatex t3; t3.SetNDC(); t3.SetTextSize(0.011); t3.DrawLatex(0.01, 0.493, Form("sPHENIX p+p 200 GeV, %s. Crossing 0: #sigma_{MBD} = %.0f mb, N_{bit12} = %.4g. %sSTAR: #sigma_{NSD} = %.0f mb. Statistical errors only.", getenv("LFV0_LABEL") ? getenv("LFV0_LABEL") : "18 runs", smbd, nb12, SINEL > 0 ? Form("Crossings 1-359: per-collision yield #times %.0f mb. ", SINEL) : "", SNSD));
  c3->SaveAs(Form("%s_combined.png", outb)); c3->SaveAs(Form("%s_combined.pdf", outb)); }
