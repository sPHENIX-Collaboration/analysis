// fig_trk_mb.C: all-cut tracks (pT > 0.5 GeV) per selected calo jet vs calibrated jet pT, data vs PYTHIA8 sim with the
// jet samples only and with the jet samples + minimum bias (trackCaloQA v18).
//   root -l -b -q 'fig_trk_mb.C+'
// Input: jet17 trees (one entry per selected jet: calPt = calibrated pT with the data JES on data and sim, nTrk = all-cut
// tracks pT > 0.5 in the cone, siDef bit 0 = d1, w = sigma) of trackCaloQA_v18/merged. Sim weight w / N_s with
// N_s = h_sampleNorm bin 1 (jet10..50 and the full Detroit MB sample with the raw-jet pre-filter: 20 selected MB jets),
// as macros/v18_calo.C. Uncertainties: data stat (RMS / sqrt n), jet-sample stat (weighted), and for jets + MB a Poisson
// bootstrap of the 20 MB jets (2000 replicas, RMS of the replica ratios), added in quadrature.
// Upper pad: <N_trk> per jet; lower pad: data / sim for all jets (jets only, jets + MB) and for d1 jets (jets + MB).
#include "noteStyle.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TRandom3.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <vector>

namespace ftm
{
const char *kDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
const std::vector<double> kB = {14, 16, 18, 20, 23, 30, 40};
const int kNB = 6;
struct J
{
  float calPt, w, nTrk;
  bool d1, mb;
};
void read(const char *fn, double norm, bool isMB, std::vector<J> &out)
{
  auto *f = TFile::Open(fn);
  auto *t = (TTree *) f->Get("jet17");
  t->SetBranchStatus("*", 0);
  for (auto *b : {"calPt", "w", "nTrk", "siDef"}) t->SetBranchStatus(b, 1);
  float calPt, w;
  int nTrk, siDef;
  t->SetBranchAddress("calPt", &calPt);
  t->SetBranchAddress("w", &w);
  t->SetBranchAddress("nTrk", &nTrk);
  t->SetBranchAddress("siDef", &siDef);
  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; i++)
  {
    t->GetEntry(i);
    if (calPt < kB.front() || calPt >= kB.back()) continue;
    out.push_back({calPt, (float) (norm > 0 ? w * norm : 1.0), (float) nTrk, (siDef & 1) != 0, isMB});
  }
  printf("read %lld jets (%zu in range so far) from %s\n", n, out.size(), fn);
  f->Close();
}
int bin(float x)
{
  for (int b = 0; b < kNB; b++)
    if (x >= kB[b] && x < kB[b + 1]) return b;
  return -1;
}
struct Res
{
  double d[kNB], ed[kNB], sj[kNB], esj[kNB], sm[kNB], esm[kNB];  // means
  double rj[kNB], erj[kNB], rm[kNB], erm[kNB], ermStat[kNB], ermBoot[kNB];
  int nmb[kNB];
};
Res compute(const std::vector<J> &D, const std::vector<J> &S, bool d1only, const char *tag)
{
  Res R{};
  double sd[kNB] = {0}, s2d[kNB] = {0}, nd[kNB] = {0};
  for (auto &j : D)
  {
    if (d1only && !j.d1) continue;
    const int b = bin(j.calPt);
    sd[b] += j.nTrk, s2d[b] += j.nTrk * j.nTrk, nd[b]++;
  }
  // jet samples: sums of w, w x, w^2, w^2 x, w^2 x^2 for the weighted-mean variance
  double W[kNB] = {0}, WX[kNB] = {0}, W2[kNB] = {0}, W2X[kNB] = {0}, W2XX[kNB] = {0};
  std::vector<const J *> mb;
  for (auto &j : S)
  {
    if (d1only && !j.d1) continue;
    if (j.mb)
    {
      mb.push_back(&j);
      continue;
    }
    const int b = bin(j.calPt);
    const double w = j.w, x = j.nTrk;
    W[b] += w, WX[b] += w * x, W2[b] += w * w, W2X[b] += w * w * x, W2XX[b] += w * w * x * x;
  }
  auto var = [&](int b, double W_, double WX_, double W2_, double W2X_, double W2XX_)
  {
    const double m = WX_ / W_;
    return (W2XX_ - 2 * m * W2X_ + m * m * W2_) / (W_ * W_);
  };
  // MB sums, nominal
  double MW[kNB] = {0}, MWX[kNB] = {0};
  for (auto *j : mb)
  {
    const int b = bin(j->calPt);
    MW[b] += j->w, MWX[b] += j->w * j->nTrk;
    R.nmb[b]++;
  }
  // bootstrap
  const int NR = 2000;
  TRandom3 rnd(12345);
  double bs[kNB] = {0}, bs2[kNB] = {0};
  int bn[kNB] = {0};
  for (int r = 0; r < NR; r++)
  {
    double bw[kNB] = {0}, bwx[kNB] = {0};
    for (auto *j : mb)
    {
      const int k = rnd.Poisson(1.0), b = bin(j->calPt);
      bw[b] += k * j->w, bwx[b] += k * j->w * j->nTrk;
    }
    for (int b = 0; b < kNB; b++)
    {
      if (nd[b] == 0 || W[b] + bw[b] <= 0) continue;
      const double q = (sd[b] / nd[b]) / ((WX[b] + bwx[b]) / (W[b] + bw[b]));
      bs[b] += q, bs2[b] += q * q, bn[b]++;
    }
  }
  printf("\n== %s ==\n  cal pT  | data (n)          | sim jets          | jets/MB weight | sim jets+MB       | data/sim jets   | data/sim jets+MB (stat, MB boot)\n", tag);
  for (int b = 0; b < kNB; b++)
  {
    R.d[b] = sd[b] / nd[b];
    R.ed[b] = std::sqrt(std::max(0.0, s2d[b] / nd[b] - R.d[b] * R.d[b]) / nd[b]);
    R.sj[b] = WX[b] / W[b];
    R.esj[b] = std::sqrt(var(b, W[b], WX[b], W2[b], W2X[b], W2XX[b]));
    R.sm[b] = (WX[b] + MWX[b]) / (W[b] + MW[b]);
    // jet-sample stat on the jets+MB mean, scaled by the jet-sample share of the weight
    const double fj = W[b] / (W[b] + MW[b]);
    const double esmStat = R.esj[b] * fj;
    R.rj[b] = R.d[b] / R.sj[b];
    R.erj[b] = R.rj[b] * std::hypot(R.ed[b] / R.d[b], R.esj[b] / R.sj[b]);
    R.rm[b] = R.d[b] / R.sm[b];
    R.ermStat[b] = R.rm[b] * std::hypot(R.ed[b] / R.d[b], esmStat / R.sm[b]);
    double boot = 0;
    if (bn[b] > 1 && R.nmb[b] > 0)
    {
      const double m = bs[b] / bn[b];
      boot = std::sqrt(std::max(0.0, bs2[b] / bn[b] - m * m));
    }
    R.ermBoot[b] = boot;
    R.erm[b] = std::hypot(R.ermStat[b], boot);
    // MB share of the sim mean uncertainty, translated back to <N_trk>
    R.esm[b] = std::hypot(esmStat, boot / R.rm[b] * R.sm[b]);
    printf("  %2.0f-%2.0f   | %.3f+-%.3f (%5.0f) | %.3f+-%.3f | MB %2d jets %3.0f%% | %.3f+-%.3f | %.3f+-%.3f | %.3f+-%.3f (%.3f, %.3f)\n", kB[b], kB[b + 1], R.d[b], R.ed[b], nd[b],
           R.sj[b], R.esj[b], R.nmb[b], 100 * (1 - fj), R.sm[b], R.esm[b], R.rj[b], R.erj[b], R.rm[b], R.erm[b], R.ermStat[b], R.ermBoot[b]);
  }
  return R;
}
TGraphErrors *gr(const double *y, const double *e, double dx, int role)
{
  auto *g = new TGraphErrors();
  for (int b = 0; b < kNB; b++)
  {
    if (!std::isfinite(y[b])) continue;
    const int n = g->GetN();
    g->SetPoint(n, 0.5 * (kB[b] + kB[b + 1]) + dx, y[b]);
    g->SetPointError(n, 0, e[b]);
  }
  return note::style(g, role);
}
}  // namespace ftm

void fig_trk_mb()
{
  using namespace ftm;
  note::setStyle();
  std::vector<J> D, S;
  read(Form("%s/data_Jet10MBD_ana581.root", kDir), -1, false, D);
  const char *sn[7] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"};
  for (int s = 0; s < 7; s++)
  {
    const char *fn = Form("%s/simPoly_%s_nopileup.root", kDir, sn[s]);
    auto *f = TFile::Open(fn);
    const double nEv = ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    f->Close();
    read(fn, 1.0 / nEv, s == 6, S);
  }
  Res A = compute(D, S, false, "all selected jets");
  Res B = compute(D, S, true, "d1 jets");

  const double split = 0.36;
  auto *c = new TCanvas("c_trkmb", "", 685, 800);
  TPad *up, *lo;
  note::ratioPads(c, up, lo, split);
  up->SetBottomMargin(0.025);
  up->SetTopMargin(0.05);
  lo->SetTopMargin(0.025);
  lo->SetBottomMargin(0.30);

  const double x1 = 13, x2 = 41;
  up->cd();
  auto *fu = gPad->DrawFrame(x1, 0.65, x2, 2.6);
  fu->GetYaxis()->SetTitle("#LT#it{N}_{trk}#GT per jet");
  fu->GetXaxis()->SetLabelSize(0);
  fu->GetXaxis()->SetTitleSize(0);
  const double fu_ = 1.0 / (1 - split);
  fu->GetYaxis()->SetLabelSize(0.05 * fu_ * 0.75);
  fu->GetYaxis()->SetTitleSize(0.05 * fu_ * 0.75);
  fu->GetYaxis()->SetTitleOffset(1.25);
  auto *gd = gr(A.d, A.ed, 0, note::kData);
  auto *gsj = gr(A.sj, A.esj, -0.35, note::kSim);
  // jets + MB only where MB jets exist (elsewhere identical to jets only)
  double smy[kNB], sme[kNB];
  for (int b = 0; b < kNB; b++)
  {
    smy[b] = A.nmb[b] > 0 ? A.sm[b] : NAN;
    sme[b] = A.esm[b];
  }
  auto *gsm = gr(smy, sme, 0.35, note::kSimMB);
  gsj->Draw("P SAME");
  gsm->Draw("P SAME");
  gd->Draw("P SAME");
  note::label(0.19, 0.86, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Calo jets anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}| < 0.7",
              "Tracks #it{p}_{T} > 0.5 GeV, all cuts", 0.055);
  auto *lu = note::legend(0.43, 0.06, 0.93, 0.06 + 3 * 0.08);
  lu->SetTextSize(0.055);
  lu->AddEntry(gd, "Data", "pe");
  lu->AddEntry(gsj, "PYTHIA8 jet samples", "pe");
  lu->AddEntry(gsm, "PYTHIA8 jet samples + MB", "pe");
  lu->Draw();

  lo->cd();
  auto *fl = gPad->DrawFrame(x1, 0.45, x2, 1.35);
  fl->GetXaxis()->SetTitle("#it{p}_{T}^{jet, calib} [GeV]");
  fl->GetYaxis()->SetTitle("Data / sim");
  note::ratioAxis(fl, split);
  fl->GetXaxis()->SetTitleOffset(1.05);
  fl->GetYaxis()->SetNdivisions(504);
  note::hline(x1, x2, 1.0);
  auto *rj = gr(A.rj, A.erj, -0.45, note::kSim);
  double rmy[kNB], rmyd1[kNB];
  for (int b = 0; b < kNB; b++)
  {
    rmy[b] = A.nmb[b] > 0 ? A.rm[b] : NAN;
    rmyd1[b] = B.rm[b];
  }
  auto *rm = gr(rmy, A.erm, 0.0, note::kSimMB);
  auto *rd = gr(rmyd1, B.erm, 0.45, note::kAlt1);
  rj->Draw("P SAME");
  rm->Draw("P SAME");
  rd->Draw("P SAME");
  auto *ll = note::legend(0.56, 0.33, 0.93, 0.33 + 3 * 0.10);
  ll->SetTextSize(0.085);
  ll->AddEntry(rj, "Jets only", "pe");
  ll->AddEntry(rm, "Jets + MB", "pe");
  ll->AddEntry(rd, "Si jets, jets + MB", "pe");
  ll->Draw();
  note::save(c, "fig_trk_mb");
}
