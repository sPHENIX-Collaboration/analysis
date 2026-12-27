// [emb-s7] data-driven efficiency of the s7 PID cut (proton leg in the proton band AND pion leg in the pion band, +-n sigma) for Lambda/Lambdabar.
// (1) pion band refit (Gaussian core, +-2 sigma iterated) on sideband-subtracted K0S daughters (dx19 hk_x1), p 0.2-2.6 in 0.1 steps -> printed PIBAND lines
// (2) per-track efficiencies in data: pion eps_pi(p) from K0S daughters (hk_x<k>), proton eps_p(p) from sideband-subtracted Lambda/Lambdabar
//     protons (dx18 h3_<sp>_x<k>_b<NB>, all pT; variant: only Lambda pT >= 1.2 GeV/c where fit = count)
// (3) fold with the daughter momentum spectra of the embedded signal (dx18 emb proton p per pT bin; dx19 emb pion p per pT group) ->
//     eps_PID(species, pT bin, crossing set) = <eps_p> x <eps_pi>, for n = 2.5, 3, 3.5. Printed PIDEFF lines.
#include "cutvars.h"
#include <TH3F.h>
#include <TF1.h>
const double PMU[11] = {771.5, 515.5, 372.7, 297.6, 258.5, 234.2, 219.0, 208.2, 202.1, 197.6, 194.1}, PSG[11] = {156.7, 107.1, 73.5, 55.2, 47.8, 41.9, 40.6, 38.0, 38.2, 35.1, 34.9};
double IMU[24], ISG[24];  // pion band p 0.2-2.6 in 0.1 steps (filled by step 1)
int pib(double p) { return p < 0.2 ? 0 : (p >= 2.5 ? 23 : (int) ((p - 0.2) / 0.1)); }
int prb(double p) { return (int) ((p - 0.4) / 0.2); }
// sideband-subtracted projection of a (p, dEdx, mass) TH3 onto dEdx for p-bin range [i1, i2]
TH1D* sig(TH3F* h, int i1, int i2, const double (*W)[2], const char* nm) {
  auto mb = [&](double m) { return h->GetZaxis()->FindBin(m); };
  TH1D* s = h->ProjectionY(Form("%s_s", nm), i1, i2, mb(W[0][0] + 1e-6), mb(W[0][1] - 1e-6), "e");
  TH1D* l = h->ProjectionY(Form("%s_l", nm), i1, i2, mb(W[1][0] + 1e-6), mb(W[1][1] - 1e-6), "e");
  TH1D* r = h->ProjectionY(Form("%s_r", nm), i1, i2, mb(W[2][0] + 1e-6), mb(W[2][1] - 1e-6), "e");
  double bw = h->GetZaxis()->GetBinWidth(1), ns = mb(W[0][1] - 1e-6) - mb(W[0][0] + 1e-6) + 1, nl = mb(W[1][1] - 1e-6) - mb(W[1][0] + 1e-6) + 1, nr = mb(W[2][1] - 1e-6) - mb(W[2][0] + 1e-6) + 1; (void) bw;
  s->Add(l, -0.5 * ns / nl); s->Add(r, -0.5 * ns / nr); return s; }
double frac(TH1D* d, double mu, double sg, double n) { double a = 0, t = 0; for (int i = 1; i <= d->GetNbinsX(); i++) { double c = d->GetBinContent(i); t += c; if (fabs(d->GetBinCenter(i) - mu) < n * sg) a += c; } return t > 0 ? a / t : 1; }
void pideff7(const char* d18, const char* e18, const char* d19, const char* e19) {
  TH1::AddDirectory(false); TFile *A = TFile::Open(d18), *B = TFile::Open(e18), *C = TFile::Open(d19), *E = TFile::Open(e19);
  const double NS[3] = {2.5, 3.0, 3.5};
  // (1) pion band
  TH3F* hk1 = (TH3F*) C->Get("hk_x1");
  for (int j = 0; j < 24; j++) { double p = 0.2 + 0.1 * j; int i = hk1->GetXaxis()->FindBin(p + 0.05); TH1D* d = sig(hk1, i, i, CV::WK, Form("pb%d", j));
    double mu = d->GetBinCenter(d->GetMaximumBin()), sg = 0.19 * mu; TF1 g("g", "gaus");
    for (int it = 0; it < 4; it++) { g.SetParameters(d->GetMaximum(), mu, sg); d->Fit(&g, "QN0", "", mu - 2 * sg, mu + 2 * sg); mu = g.GetParameter(1); sg = fabs(g.GetParameter(2)); }
    IMU[j] = mu; ISG[j] = sg; printf("PIBAND p %.1f-%.1f mu %.1f sigma %.1f (%.1f%%) N %.0f\n", p, p + 0.1, mu, sg, 100 * sg / mu, d->Integral()); }
  printf("PIBANDC IMU = {"); for (int j = 0; j < 24; j++) printf("%.1f%s", IMU[j], j < 23 ? ", " : "}\n"); printf("PIBANDC ISG = {"); for (int j = 0; j < 24; j++) printf("%.1f%s", ISG[j], j < 23 ? ", " : "}\n");
  for (int k = 0; k < 2; k++) {
    // (2) per-track efficiencies
    TH3F* hk = (TH3F*) C->Get(Form("hk_x%d", k)); double epi[3][24];
    for (int j = 0; j < 24; j++) { int i = hk->GetXaxis()->FindBin(0.2 + 0.1 * j + 0.05); TH1D* d = sig(hk, i, i, CV::WK, Form("pe%d%d", k, j)); for (int q = 0; q < 3; q++) epi[q][j] = frac(d, IMU[j], ISG[j], NS[q]); }
    for (int j = 0; j < 24; j += 2) printf("EPI x%d p %.1f-%.1f eps(2.5,3,3.5 sigma) %.4f %.4f %.4f\n", k, 0.2 + 0.1 * j, 0.3 + 0.1 * j, epi[0][j], epi[1][j], epi[2][j]);
    for (int s = 1; s <= 2; s++) {
      double ep[2][3][11];  // variant 0: all pT, 1: Lambda pT >= 1.2
      for (int v = 0; v < 2; v++) { TH3F* hs = nullptr; for (int b = (v ? 6 : CV::NB); b <= CV::NB - (v ? 1 : 0); b++) { TH3F* h = (TH3F*) A->Get(Form("h3_%s_x%d_b%d", CV::SPN[s], k, b)); if (!h) continue; if (!hs) hs = (TH3F*) h->Clone(); else hs->Add(h); if (!v) break; }
        for (int j = 0; j < 11; j++) { int i = hs->GetXaxis()->FindBin(0.4 + 0.2 * j + 0.1); TH1D* d = sig(hs, i, i, CV::WL, Form("pp%d%d%d%d", k, s, v, j)); for (int q = 0; q < 3; q++) ep[v][q][j] = d->Integral() > 50 ? frac(d, PMU[j], PSG[j], NS[q]) : ep[0][q][j]; } }
      for (int j = 0; j < 11; j++) printf("EPR x%d %-10s p %.1f-%.1f eps(2.5,3,3.5) all-pT %.4f %.4f %.4f | pT>=1.2 %.4f %.4f %.4f\n", k, CV::SPN[s], 0.4 + 0.2 * j, 0.6 + 0.2 * j, ep[0][0][j], ep[0][1][j], ep[0][2][j], ep[1][0][j], ep[1][1][j], ep[1][2][j]);
      // (3) fold with embedded-signal daughter momenta
      TH3F* hpi = (TH3F*) E->Get(Form("hpi_%s_x1", CV::SPN[s]));
      for (int b = 0; b < CV::NB; b++) { TH3F* hp = (TH3F*) B->Get(Form("h3_%s_x1_b%d", CV::SPN[s], b)); if (!hp) continue;
        TH1D* pp = (TH1D*) hp->Project3D("x")->Clone(Form("ppw%d%d%d", k, s, b)); pp->Reset(); { auto mb = [&](double m) { return hp->GetZaxis()->FindBin(m); };
          for (int i = 1; i <= hp->GetNbinsX(); i++) { TH1D* d = sig(hp, i, i, CV::WL, Form("w%d%d%d%d", k, s, b, i)); pp->SetBinContent(i, std::max(0., d->Integral(0, d->GetNbinsX() + 1))); } (void) mb; }
        double pt = 0.5 * (CV::PB[b] + CV::PB[b + 1]); int g = pt < 0.8 ? 0 : (pt < 1.2 ? 1 : 2);
        // pion momentum weights: hpi has no pT axis; it was filled for the three pT groups combined -> use embedded proton/pion momentum ratio instead:
        // pion p ~ p_V0 * f with f the pion momentum fraction; approximate with the hpi spectrum of all groups (small effect: eps_pi is flat to <2%)
        TH1D* pw = (TH1D*) hpi->ProjectionX(Form("pw%d%d%d", k, s, b)); pw->Reset();
        for (int i = 1; i <= hpi->GetNbinsX(); i++) { TH1D* d = sig(hpi, i, i, CV::WL, Form("v%d%d%d%d", k, s, b, i)); (void) d; }
        { TH3F* hh = hpi; for (int i = 1; i <= hh->GetNbinsX(); i++) { TH1D* d = sig(hh, i, i, CV::WL, Form("u%d%d%d%d", k, s, b, i)); pw->SetBinContent(i, std::max(0., d->Integral(0, d->GetNbinsX() + 1))); } }
        (void) g; double out[3];
        for (int q = 0; q < 3; q++) { double a = 0, t = 0; for (int i = 1; i <= pp->GetNbinsX(); i++) { double p = pp->GetBinCenter(i), w = pp->GetBinContent(i); double e = (p < 0.4 || p >= 2.6) ? 1 : ep[0][q][prb(p)]; a += w * e; t += w; } double eP = t > 0 ? a / t : 1;
          a = 0; t = 0; for (int i = 1; i <= pw->GetNbinsX() + 1; i++) { double p = i <= pw->GetNbinsX() ? pw->GetBinCenter(i) : 1.35, w = pw->GetBinContent(i); a += w * epi[q][pib(p)]; t += w; } double eI = t > 0 ? a / t : 1;
          out[q] = eP * eI; if (q == 1) printf("PIDEFF x%d %-10s b%-2d pT %.1f-%.1f eps_p %.4f eps_pi %.4f eps_PID(3 sigma) %.4f", k, CV::SPN[s], b, CV::PB[b], CV::PB[b + 1], eP, eI, out[1]); }
        printf(" | 2.5 sigma %.4f 3.5 sigma %.4f\n", out[0], out[2]); } } } }
