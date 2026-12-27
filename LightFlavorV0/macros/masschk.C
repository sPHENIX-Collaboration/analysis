// [emb-masschk] mass-shape checks.
// (1) Lambda vs Lambda-bar mass shapes per pT bin (18 runs, all crossings): raw distributions, Lbar scaled to the Lambda integral of the
//     high-mass sideband 1.13-1.18 (background shape) and sideband-subtracted signal shapes (unit area); fitted mean / width.
// (2) refit of the Lambda / Lambda-bar bins with a threshold background B(m) = (m-mth)^a exp(b(m-mth)+c(m-mth)^2), mth = m_p + m_pi,
//     compared with the linear-sideband and pol2 results (systematic = |S_thr - S_sb| / S_sb).
// (3) widths and signal-window fraction in data (cutv m_data.root, run 79516) vs embedding (m_emb_w.root, truth-matched, same cuts)
//     per reco pT bin of cutvars.h. Prints MCHK1/MCHK2/MCHK3 lines.
#include "cutvars.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TLine.h>
#include <TGraphErrors.h>
const double MTH = 0.938272 + 0.139570;
struct FS { double N, Ssb, eSsb, Sfb, Sg, eSg, mu, emu, sig, esig, chi2, fwin; TF1 *f, *b; };
void sbw2(TH1D* h, int s, double& N, double& S, double& eS) { const double(*W)[2] = s ? CV::WL : CV::WK; double WS = W[0][1] - W[0][0], WL = W[1][1] - W[1][0], WR = W[2][1] - W[2][0], mS = (W[0][0] + W[0][1]) / 2, mL = (W[1][0] + W[1][1]) / 2, mR = (W[2][0] + W[2][1]) / 2;
  double wR = WS * (mS - mL) / (WR * (mR - mL)), wL = (WS - wR * WR) / WL; auto c = [&](int r) { return h->Integral(h->FindBin(W[r][0] + 1e-6), h->FindBin(W[r][1] - 1e-6)); }; N = c(0); double l = c(1), r = c(2); S = N - wL * l - wR * r; eS = sqrt(N + wL * wL * l + wR * wR * r); }
// bk: 0 pol2, 1 threshold, -1 no background (truth-matched embedding)
FS fit2(TH1D* h, int s, int bk, const char* n) { FS r{}; sbw2(h, s, r.N, r.Ssb, r.eSsb); const double(*W)[2] = s ? CV::WL : CV::WK; const double m0 = s ? 1.1157 : 0.4976, bw = h->GetBinWidth(1);
  const double lo = s ? (bk == 1 ? 1.0795 : 1.086) : 0.40, hi = s ? 1.20 : 0.64;
  const char* sig = "[0]*([4]*exp(-0.5*((x-[1])/[2])^2)+(1-[4])*exp(-0.5*((x-[1])/[3])^2))/sqrt(2*pi)/([4]*[2]+(1-[4])*[3])";
  std::string bs = bk == 1 ? Form("(x>%.6f)*[5]*pow(max(x-%.6f,1e-9),[6])*exp([7]*(x-%.6f)+[8]*(x-%.6f)^2)", MTH, MTH, MTH, MTH) : (bk == 0 ? "[5]+[6]*(x-1.1157)+[7]*0+[8]*(x-1.1157)^2" : "0*[5]+0*[6]+0*[7]+0*[8]");
  if (bk == 0 && !s) bs = "[5]+[6]*(x-0.4976)+[7]*0+[8]*(x-0.4976)^2";
  TF1* f = new TF1(n, (std::string(sig) + "+" + bs).c_str(), lo, hi); double S0 = bk < 0 ? h->Integral() : std::max(1., r.Ssb);
  double bg = 0.5 * (h->GetBinContent(h->FindBin(W[1][0])) + h->GetBinContent(h->FindBin(W[2][1] - 1e-6)));
  f->SetParameters(S0 * bw, m0, s ? 0.0015 : 0.004, s ? 0.004 : 0.012, 0.7, bg, 0, 0, 0); f->SetParLimits(2, s ? 0.0005 : 0.0015, s ? 0.005 : 0.015); f->SetParLimits(3, s ? 0.0015 : 0.004, s ? 0.015 : 0.05); f->SetParLimits(4, 0.1, 1.0); f->SetParLimits(1, m0 - 0.005, m0 + 0.005);
  if (bk < 0) for (int p = 5; p <= 8; p++) f->FixParameter(p, 0);
  if (bk == 1) { f->SetParameter(5, bg / pow(0.04, 0.5)); f->SetParameter(6, 0.5); f->SetParLimits(6, 0.05, 3); f->SetParameter(7, -10); f->SetParameter(8, 0); }
  if (bk == 0) f->FixParameter(7, 0);
  h->Fit(f, bk < 0 ? "QR0" : "QRL0"); TF1* b = new TF1(Form("%s_b", n), bs.c_str(), lo, hi); for (int p = 5; p <= 8; p++) b->SetParameter(p, f->GetParameter(p)); b->SetLineColor(kBlue); b->SetLineStyle(2); f->SetLineColor(bk == 1 ? kMagenta + 1 : kRed); f->SetLineWidth(2);
  double x1 = h->GetBinLowEdge(h->FindBin(W[0][0] + 1e-6)), x2 = h->GetBinLowEdge(h->FindBin(W[0][1] - 1e-6) + 1); double Bf = bk < 0 ? 0 : b->Integral(x1, x2) / bw; r.Sfb = r.N - Bf;
  r.Sg = f->GetParameter(0) / bw; r.eSg = f->GetParError(0) / bw; r.mu = f->GetParameter(1); r.emu = f->GetParError(1); double fr = f->GetParameter(4);
  r.sig = sqrt(fr * pow(f->GetParameter(2), 2) + (1 - fr) * pow(f->GetParameter(3), 2)); r.esig = hypot(f->GetParError(2), f->GetParError(3)) * 0.5; r.chi2 = f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0;
  r.fwin = bk < 0 ? r.N / h->Integral() : r.Sfb / r.Sg; r.f = f; r.b = b; return r; }
TH1D* pj(TH2* h, double p1, double p2, const char* n) { TH1D* m = h->ProjectionY(n, h->GetXaxis()->FindBin(p1 + 1e-6), h->GetXaxis()->FindBin(p2 - 1e-6)); m->SetDirectory(nullptr); return m; }
void sty2(TH1* h, int c, int m) { h->SetLineColor(c); h->SetMarkerColor(c); h->SetMarkerStyle(m); h->SetMarkerSize(0.5); h->SetStats(0); }
void masschk(const char* f18, const char* fdata, const char* femb, const char* od) {
  gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); TFile* G = TFile::Open(f18); const char* call[5] = {"x0mbd", "x0other", "x0nomatch", "x1to5", "x6to359"};
  TH2* H[3]; for (int s = 0; s < 3; s++) { H[s] = nullptr; for (int c = 0; c < 5; c++) { TH2* x = (TH2*) G->Get(Form("mpt_%s_%s", CV::SPN[s], call[c])); if (!H[s]) { H[s] = (TH2*) x->Clone(Form("H%d", s)); H[s]->SetDirectory(nullptr); } else H[s]->Add(x); } }
  // (1) Lambda vs Lambda-bar
  const std::vector<double> PL = {0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 2.8, 3.2, 4.5}; const int nb = PL.size() - 1;
  TCanvas* c1 = new TCanvas("c1", "", 2500, 1600); c1->Divide(5, 3, 0.003, 0.003); TGraphErrors* gm[2] = {new TGraphErrors(), new TGraphErrors()}; TGraphErrors* gs[2] = {new TGraphErrors(), new TGraphErrors()};
  for (int b = 0; b < nb; b++) { TH1D* m[2]; FS r[2]; for (int k = 0; k < 2; k++) { m[k] = pj(H[k + 1], PL[b], PL[b + 1], Form("ll%d_%d", k, b)); r[k] = fit2((TH1D*) m[k]->Clone(Form("llc%d_%d", k, b)), 1, b < 2 ? 1 : 0, Form("llf%d_%d", k, b));
      double pc = 0.5 * (PL[b] + PL[b + 1]) * (k ? 1.02 : 0.98); gm[k]->SetPoint(b, pc, (r[k].mu - 1.115683) * 1000); gm[k]->SetPointError(b, 0, r[k].emu * 1000); gs[k]->SetPoint(b, pc, r[k].sig * 1000); gs[k]->SetPointError(b, 0, r[k].esig * 1000); }
    double sb[2]; for (int k = 0; k < 2; k++) sb[k] = m[k]->Integral(m[k]->FindBin(1.13 + 1e-6), m[k]->FindBin(1.18 - 1e-6));
    printf("MCHK1 pT [%.1f,%.1f) Lambda mu %.5f sigma %.5f S/B(win) %.2f | Lbar mu %.5f sigma %.5f S/B(win) %.2f | Lbar/L: signal %.3f, high sideband %.3f\n", PL[b], PL[b + 1], r[0].mu, r[0].sig, r[0].Ssb / (r[0].N - r[0].Ssb), r[1].mu, r[1].sig, r[1].Ssb / (r[1].N - r[1].Ssb), r[1].Ssb / r[0].Ssb, sb[1] / sb[0]);
    c1->cd(b + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); TH1D* a = m[0]; TH1D* l = (TH1D*) m[1]->Clone(Form("lls%d", b)); l->Scale(sb[0] / sb[1]); sty2(a, kBlack, 20); sty2(l, kRed + 1, 24);
    a->SetTitle(";m(p#pi) [GeV/c^{2}];counts"); a->SetMaximum(std::max(a->GetMaximum(), l->GetMaximum()) * 1.3); a->SetMinimum(0); a->Draw("e"); l->Draw("e same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.18, 0.85, Form("%.1f #leq p_{T} < %.1f GeV/c", PL[b], PL[b + 1])); t.SetTextSize(0.04); t.DrawLatex(0.18, 0.79, Form("#bar{#Lambda}/#Lambda: signal %.2f, sideband %.2f", r[1].Ssb / r[0].Ssb, sb[1] / sb[0]));
    if (b == 0) { TLegend* lg = new TLegend(0.5, 0.55, 0.97, 0.72); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04); lg->AddEntry(a, "#Lambda", "p"); lg->AddEntry(l, "#bar{#Lambda} #times (#Lambda/#bar{#Lambda} in 1.13-1.18)", "p"); lg->Draw(); } }
  c1->cd(nb + 1); gPad->SetLeftMargin(0.15); gPad->SetLogx(); TH1F* fr = gPad->DrawFrame(0.55, -1, 4.6, 3.5); fr->SetTitle(";p_{T} [GeV/c];fitted mean - m_{PDG} [MeV/c^{2}]"); fr->GetXaxis()->SetMoreLogLabels();
  for (int k = 0; k < 2; k++) { gm[k]->SetMarkerStyle(k ? 24 : 20); gm[k]->SetMarkerColor(k ? kRed + 1 : kBlack); gm[k]->SetLineColor(k ? kRed + 1 : kBlack); gm[k]->Draw("p same"); }
  c1->cd(nb + 2); gPad->SetLeftMargin(0.15); gPad->SetLogx(); fr = gPad->DrawFrame(0.55, 0, 4.6, 5); fr->SetTitle(";p_{T} [GeV/c];fitted width #sigma_{eff} [MeV/c^{2}]"); fr->GetXaxis()->SetMoreLogLabels();
  for (int k = 0; k < 2; k++) { gs[k]->SetMarkerStyle(k ? 24 : 20); gs[k]->SetMarkerColor(k ? kRed + 1 : kBlack); gs[k]->SetLineColor(k ? kRed + 1 : kBlack); gs[k]->Draw("p same"); }
  c1->SaveAs(Form("%s/masschk_llbar.png", od)); c1->SaveAs(Form("%s/masschk_llbar.pdf", od));
  // (2) threshold refit, all Lambda / Lambda-bar bins up to 2 GeV/c, plots for 0.6-0.8
  TCanvas* c2 = new TCanvas("c2", "", 2000, 1000); c2->Divide(4, 2, 0.003, 0.003); int ip = 0;
  for (int k = 1; k <= 2; k++) for (int b = 0; b < 9; b++) { TH1D* m = pj(H[k], PL[b], PL[b + 1], Form("th%d_%d", k, b)); TH1D* m2 = (TH1D*) m->Clone(Form("th2%d_%d", k, b));
      FS rt = fit2(m, 1, 1, Form("tf%d_%d", k, b)); FS rp = fit2(m2, 1, 0, Form("pf%d_%d", k, b));
      printf("MCHK2 %-10s pT [%.1f,%.1f) S_sb %.0f+-%.0f | S_pol2 %.0f (%.4f) chi2/ndf %.1f | S_thr %.0f (%.4f) chi2/ndf %.1f | syst |thr-sb|/sb %.4f\n", CV::SPN[k], PL[b], PL[b + 1], rt.Ssb, rt.eSsb, rp.Sfb, rp.Sfb / rp.Ssb, rp.chi2, rt.Sfb, rt.Sfb / rt.Ssb, rt.chi2, fabs(rt.Sfb / rt.Ssb - 1));
      if (b < 2) for (int z = 0; z < 2; z++) { c2->cd(++ip); gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); TH1D* h = z ? m2 : m; sty2(h, kBlack, 20); h->SetTitle(Form(";m(%sp#pi) [GeV/c^{2}];counts", k == 2 ? "#bar{}" : "")); h->SetMinimum(0); h->SetMaximum(h->GetMaximum() * 1.3); h->GetXaxis()->SetRangeUser(1.078, 1.2); h->Draw("e");
          FS& rr = z ? rp : rt; rr.f->Draw("same"); rr.b->Draw("same"); TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.19, 0.85, Form("%s, %.1f #leq p_{T} < %.1f", k == 1 ? "#Lambda" : "#bar{#Lambda}", PL[b], PL[b + 1]));
          t.SetTextSize(0.042); t.DrawLatex(0.19, 0.79, z ? "pol2 background" : "threshold background"); t.DrawLatex(0.19, 0.74, Form("S / S_{sideband} = %.3f, #chi^{2}/ndf = %.1f", rr.Sfb / rr.Ssb, rr.chi2)); } }
  c2->SaveAs(Form("%s/masschk_thr.png", od)); c2->SaveAs(Form("%s/masschk_thr.pdf", od));
  // (3) data vs embedding: widths (fit) and model-independent window fraction S(signal window)/S(wide window), linear sideband background per bin
  TFile* FD = TFile::Open(fdata); TFile* FE = TFile::Open(femb); TCanvas* c3 = new TCanvas("c3", "", 1800, 1000); c3->Divide(3, 2, 0.003, 0.003); const char* sn[3] = {"K^{0}_{S}", "#Lambda", "#bar{#Lambda}"};
  TCanvas* c4 = new TCanvas("c4", "", 2000, 1300); c4->Divide(4, 3, 0.003, 0.003); int i4 = 0; const int show[4] = {0, 4, 10, 12};
  for (int s = 0; s < 3; s++) { const double(*W)[2] = s ? CV::WL : CV::WK; const double wl = s ? 1.105 : 0.43, wh = s ? 1.13 : 0.57;  // wide window between the sidebands
    TGraphErrors *gd = new TGraphErrors(), *ge = new TGraphErrors(), *gr = new TGraphErrors();
    for (int b = 0; b < CV::NB; b++) { TH1D* hd = (TH1D*) FD->Get(Form("mass_%s_b%d", CV::SPN[s], b)); TH1D* he = (TH1D*) FE->Get(Form("mass_%s_b%d", CV::SPN[s], b)); if (!hd || !he || he->Integral() < 30) continue;
      hd = (TH1D*) hd->Clone(Form("d%d%d", s, b)); he = (TH1D*) he->Clone(Form("e%d%d", s, b));
      // per-bin linear background from the sideband means
      auto cnt = [&](TH1D* h, double a, double c) { return h->Integral(h->FindBin(a + 1e-6), h->FindBin(c - 1e-6)); }; auto nbn = [&](TH1D* h, double a, double c) { return double(h->FindBin(c - 1e-6) - h->FindBin(a + 1e-6) + 1); };
      double lb = cnt(hd, W[1][0], W[1][1]) / nbn(hd, W[1][0], W[1][1]), rb = cnt(hd, W[2][0], W[2][1]) / nbn(hd, W[2][0], W[2][1]), mL = 0.5 * (W[1][0] + W[1][1]), mR = 0.5 * (W[2][0] + W[2][1]);
      TH1D* hs = (TH1D*) hd->Clone(Form("ds%d%d", s, b)); for (int k = 1; k <= hs->GetNbinsX(); k++) { double m = hs->GetBinCenter(k), B = lb + (rb - lb) * (m - mL) / (mR - mL); hs->SetBinContent(k, hd->GetBinContent(k) - B); hs->SetBinError(k, sqrt(hd->GetBinContent(k) + B * B / std::max(1., nbn(hd, W[1][0], W[1][1])))); }
      double Dn = cnt(hs, W[0][0], W[0][1]), Dw = cnt(hs, wl, wh), En = cnt(he, W[0][0], W[0][1]), Ew = cnt(he, wl, wh); double fd = Dn / Dw, fe = En / Ew, R = fd / fe;
      double efd = sqrt(std::max(0., fd * (1 - fd)) / Dw + 1. / Dw * 0), efe = sqrt(std::max(0., fe * (1 - fe)) / Ew); double eR = R * hypot(efd / fd, efe / fe);
      FS rd = fit2((TH1D*) hd->Clone(Form("dc%d%d", s, b)), s, s && b < 2 ? 1 : 0, Form("df%d%d", s, b)); FS re = fit2((TH1D*) he->Clone(Form("ec%d%d", s, b)), s, -1, Form("ef%d%d", s, b));
      double pc = 0.5 * (CV::PB[b] + CV::PB[b + 1]); int k = gd->GetN(); gd->SetPoint(k, pc * 0.99, rd.sig * 1000); gd->SetPointError(k, 0, rd.esig * 1000); ge->SetPoint(k, pc * 1.01, re.sig * 1000); ge->SetPointError(k, 0, re.esig * 1000);
      gr->SetPoint(k, pc, R); gr->SetPointError(k, 0.5 * (CV::PB[b + 1] - CV::PB[b]), eR);
      printf("MCHK3 %-10s pT [%.1f,%.1f) data sigma %.2f MeV mu %.5f | emb sigma %.2f MeV mu %.5f | window/wide fraction data %.4f emb %.4f ratio %.4f+-%.4f\n", CV::SPN[s], CV::PB[b], CV::PB[b + 1], rd.sig * 1000, rd.mu, re.sig * 1000, re.mu, fd, fe, R, eR);
      for (int q = 0; q < 4; q++) if (b == show[q]) { c4->cd(++i4); gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); TH1D* e2 = (TH1D*) he->Clone(Form("e2%d%d", s, b)); e2->Scale(Dw / Ew); sty2(hs, kBlack, 20); sty2(e2, kRed + 1, 24);
          hs->SetTitle(Form(";m [GeV/c^{2}];counts (sideband-subtracted)")); hs->GetXaxis()->SetRangeUser(s ? 1.095 : 0.44, s ? 1.14 : 0.56); hs->SetMaximum(std::max(hs->GetMaximum(), e2->GetMaximum()) * 1.3); hs->Draw("e"); e2->Draw("hist same");
          TLatex t; t.SetNDC(); t.SetTextSize(0.05); t.DrawLatex(0.19, 0.85, Form("%s, %.1f #leq p_{T} < %.1f", sn[s], CV::PB[b], CV::PB[b + 1])); t.SetTextSize(0.04); t.DrawLatex(0.19, 0.79, Form("#mu: data %.1f, emb. %.1f MeV", rd.mu * 1000, re.mu * 1000));
          if (i4 == 1) { TLegend* l = new TLegend(0.6, 0.6, 0.97, 0.75); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.04); l->AddEntry(hs, "data 79516", "p"); l->AddEntry(e2, "embedding", "l"); l->Draw(); } } }
    c3->cd(s + 1); gPad->SetLeftMargin(0.14); TH1F* f3 = gPad->DrawFrame(0.5, 0, 4.1, s ? 5 : 12); f3->SetTitle(Form("%s;p_{T} [GeV/c];#sigma_{eff} (double-Gaussian fit) [MeV/c^{2}]", sn[s]));
    gd->SetMarkerStyle(20); gd->Draw("p same"); ge->SetMarkerStyle(24); ge->SetMarkerColor(kRed + 1); ge->SetLineColor(kRed + 1); ge->Draw("p same");
    TLegend* l = new TLegend(0.18, 0.75, 0.7, 0.9); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.04); l->AddEntry(gd, "data (run 79516)", "p"); l->AddEntry(ge, "embedding (truth-matched)", "p"); l->Draw();
    c3->cd(s + 4); gPad->SetLeftMargin(0.14); f3 = gPad->DrawFrame(0.5, 0.9, 4.1, 1.08); f3->SetTitle(Form("%s;p_{T} [GeV/c];window fraction data / embedding", sn[s])); TLine* o = new TLine(0.5, 1, 4.1, 1); o->SetLineStyle(2); o->Draw(); gr->SetMarkerStyle(20); gr->Draw("p same"); }
  c3->SaveAs(Form("%s/masschk_width.png", od)); c3->SaveAs(Form("%s/masschk_width.pdf", od)); c4->SaveAs(Form("%s/masschk_shape.png", od)); c4->SaveAs(Form("%s/masschk_shape.pdf", od)); }
