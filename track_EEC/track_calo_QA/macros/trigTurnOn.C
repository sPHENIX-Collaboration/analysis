/*
 * trigTurnOn.C: is the 15-20 GeV data/sim track deficit a Jet10 trigger bias? Uses the h_trg_* histograms of
 * trackCaloQA (v7_trig): 0.8 x 0.8 calibrated-tower E_T patches (own = containing the jet axis, other = not
 * overlapping the jet cone, event = event max).
 *
 *   root -b -q 'trigTurnOn.C+("data.root", "sim1.root,sim2.root,...", "trigTurnOn.pdf", plLo, plHi, tagE)'
 *
 * 1. turn-on: data / sim of the event max patch E_T, normalised to 1 on the plateau [plLo, plHi]; eff(E) = that
 *    ratio clipped to [0, 1], and 1 above plLo
 * 2. <tracks> vs jet pT: data, sim, and sim weighted by eff(event max patch) (trigger emulated in sim)
 * 3. tag and probe: jets whose event has a patch E_T > tagE that does not overlap the jet (trigger fired elsewhere,
 *    no bias on the probe jet), data vs sim
 * 4. <tracks> vs own patch E_T at fixed jet pT, EMCal fraction
 * Sim samples are stitched as sum_s h_s / N_s. Tracks pT > 0.5 passing all cuts in the jet cone.
 */
#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace trgto
{
int uid = 0;
std::string U() { return "tt_" + std::to_string(uid++); }
TFile *fd = nullptr;
std::vector<std::pair<TFile *, double>> fs;

TH1 *D(const char *n)
{
  auto *h = fd ? (TH1 *) fd->Get(n) : nullptr;
  if (!h) return nullptr;
  h = (TH1 *) h->Clone(U().c_str());
  h->SetDirectory(nullptr);
  return h;
}
TH1 *S(const char *n)
{
  TH1 *sum = nullptr;
  for (auto &[f, np] : fs)
  {
    auto *h0 = (TH1 *) f->Get(n);
    if (!h0) continue;
    auto *h = (TH1 *) h0->Clone(U().c_str());
    h->SetDirectory(nullptr);
    if (np > 0) h->Scale(1. / np);
    if (!sum)
      sum = h;
    else
    {
      sum->Add(h);
      delete h;
    }
  }
  return sum;
}

// mean of y over x in [xlo, xhi) and z in [zlo, zhi), each (x, y, z) bin weighted by w(z center); err from
// sum of w^2 (bin errors)
struct MeanErr
{
  double m{NAN}, e{NAN}, n{0};
};
MeanErr mean3(TH3 *h, double xlo, double xhi, double zlo, double zhi, const std::function<double(double)> &w = nullptr)
{
  double s0 = 0, s1 = 0, s2 = 0, v0 = 0, v1 = 0, v2 = 0;
  for (int ix = 1; ix <= h->GetNbinsX(); ix++)
  {
    const double x = h->GetXaxis()->GetBinCenter(ix);
    if (x < xlo || x >= xhi) continue;
    for (int iz = 0; iz <= h->GetNbinsZ() + 1; iz++)
    {
      const double z = h->GetZaxis()->GetBinCenter(iz);
      if (iz >= 1 && iz <= h->GetNbinsZ() && (z < zlo || z >= zhi)) continue;
      if ((iz == 0 && zlo > h->GetZaxis()->GetXmin()) || (iz == h->GetNbinsZ() + 1 && zhi <= h->GetZaxis()->GetXmax())) continue;
      const double ww = w ? w(z) : 1.0;
      if (ww <= 0) continue;
      for (int iy = 1; iy <= h->GetNbinsY(); iy++)
      {
        const double y = h->GetYaxis()->GetBinCenter(iy), c = h->GetBinContent(ix, iy, iz) * ww, e2 = std::pow(h->GetBinError(ix, iy, iz) * ww, 2);
        s0 += c, s1 += c * y, s2 += c * y * y;
        v0 += e2, v1 += e2 * y, v2 += e2 * y * y;
      }
    }
  }
  MeanErr r;
  if (s0 <= 0) return r;
  r.m = s1 / s0;
  const double neff = s0 * s0 / std::max(v0, 1e-300);
  const double var = s2 / s0 - r.m * r.m;
  r.e = std::sqrt(std::max(var, 0.0) / std::max(neff, 1.0));
  r.n = neff;
  return r;
}

TCanvas *can = nullptr;
std::string pdf;
void label(const std::string &t)
{
  TLatex l;
  l.SetNDC();
  l.SetTextSize(0.035);
  l.DrawLatex(0.12, 0.95, t.c_str());
}
TGraphErrors *gr(const std::vector<double> &x, const std::vector<MeanErr> &v, int col, int mk)
{
  auto *g = new TGraphErrors();
  for (size_t i = 0; i < x.size(); i++)
  {
    if (!std::isfinite(v[i].m)) continue;
    const int n = g->GetN();
    g->SetPoint(n, x[i], v[i].m);
    g->SetPointError(n, 0, v[i].e);
  }
  g->SetLineColor(col);
  g->SetMarkerColor(col);
  g->SetMarkerStyle(mk);
  return g;
}
TGraphErrors *rat(const std::vector<double> &x, const std::vector<MeanErr> &a, const std::vector<MeanErr> &b, int col, int mk)
{
  std::vector<MeanErr> r(x.size());
  for (size_t i = 0; i < x.size(); i++)
  {
    if (!(a[i].m > 0 && b[i].m > 0)) continue;
    r[i].m = a[i].m / b[i].m;
    r[i].e = r[i].m * std::hypot(a[i].e / a[i].m, b[i].e / b[i].m);
  }
  return gr(x, r, col, mk);
}
TH1 *frame(double xlo, double xhi, double ylo, double yhi, const char *xt, const char *yt)
{
  auto *f = gPad->DrawFrame(xlo, ylo, xhi, yhi);
  f->GetXaxis()->SetTitle(xt);
  f->GetYaxis()->SetTitle(yt);
  return f;
}
void hline(double xlo, double xhi, double y)
{
  auto *l = new TLine(xlo, y, xhi, y);
  l->SetLineStyle(2);
  l->Draw();
}
}  // namespace trgto

void trigTurnOn(const std::string &data = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/data_Jet10MBD_ana581.root",
                const std::string &sims =
                    "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/simPoly_jet12_nopileup.root,"
                    "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/simPoly_jet20_nopileup.root,"
                    "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/simPoly_jet30_nopileup.root,"
                    "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/simPoly_jet40_nopileup.root,"
                    "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v7_trig/merged/simPoly_jet50_nopileup.root",
                const std::string &outPdf = "trigTurnOn.pdf", const double plLo = 14, const double plHi = 25, const double tagE = 15,
                const double kLo = 15, const double kHi = 60)
{
  using namespace trgto;
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetPadRightMargin(0.04);
  gStyle->SetPadTopMargin(0.08);
  gStyle->SetPadBottomMargin(0.13);

  fd = TFile::Open(data.c_str());
  std::stringstream ss(sims);
  std::string f;
  while (std::getline(ss, f, ','))
  {
    auto *tf = TFile::Open(f.c_str());
    if (!tf || tf->IsZombie()) continue;
    auto *sn = (TH1 *) tf->Get("h_sampleNorm");
    fs.push_back({tf, sn ? sn->GetBinContent(1) : 0});
  }
  std::cout << "trigTurnOn: data " << (fd ? "yes" : "no") << ", " << fs.size() << " sim files" << std::endl;
  pdf = outPdf;
  can = new TCanvas("tt_can", "", 1500, 900);
  can->Print((pdf + "[").c_str());

  // ---- 0. patch-scale matching. At fixed calibrated jet pT the data patch E_T is ~30% below the sim one (v7:
  // <own patch> 12.8 vs 17.7 GeV for 15-20 GeV jets), so sim never reaches the data turn-on region (~10-13 GeV) and
  // a data/sim ratio of the raw patch spectra is not a turn-on. The L1 jet sum is a calibrated 8x8 tower E_T sum
  // (2025 pp LUTs: 0.5 GeV per count from the data tower calibration), i.e. the same quantity as the offline patch,
  // so the sim patch is scaled to the data scale: E_T^sim -> kScale * E_T^sim, kScale = <own>_data / <own>_sim
  // for jets in [kLo, kHi). The turn-on is then data / scaled sim, and sim jets are weighted by eff(kScale * E_T).
  double kScale = 1;
  {
    auto *od3 = (TH3 *) D("h_trg_ownOther");
    auto *os3 = (TH3 *) S("h_trg_ownOther");
    // mean of y (own patch) over x in [lo, hi): use the projection
    auto own = [&](TH3 *h, double lo, double hi) {
      auto *p = h->ProjectionY(U().c_str(), h->GetXaxis()->FindFixBin(lo + 1e-6), h->GetXaxis()->FindFixBin(hi - 1e-6), 0, -1);
      const double m = p->GetMean();
      delete p;
      return m;
    };
    kScale = own(od3, kLo, kHi) / own(os3, kLo, kHi);
    std::cout << "patch scale data/sim (own patch, jets " << kLo << "-" << kHi << " GeV): " << kScale << "; per jet pT bin:";
    for (auto [l, h] : std::vector<std::pair<double, double>>{{15, 20}, {20, 25}, {25, 30}, {30, 40}, {40, 60}}) printf("  %g-%g %.3f", l, h, own(od3, l, h) / own(os3, l, h));
    std::cout << std::endl;
  }
  // scale the x axis of a 1D patch histogram by k: each bin [lo, hi) becomes [k lo, k hi), its content shared
  // among the output bins by overlap (no aliasing from k not matching the bin width); overflow stays overflow
  auto scaleX = [&](TH1 *h, double k) {
    auto *o = (TH1 *) h->Clone(U().c_str());
    o->Reset();
    std::vector<double> e2(o->GetNbinsX() + 2, 0);
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      const double a = k * h->GetBinLowEdge(i), b = k * h->GetXaxis()->GetBinUpEdge(i), c = h->GetBinContent(i), e = h->GetBinError(i);
      for (int j = std::max(o->FindFixBin(a), 1); j <= std::min(o->FindFixBin(b), o->GetNbinsX()); j++)
      {
        const double f = std::max(0.0, std::min(b, o->GetXaxis()->GetBinUpEdge(j)) - std::max(a, o->GetBinLowEdge(j))) / (b - a);
        o->AddBinContent(j, f * c);
        e2[j] += std::pow(f * e, 2);
      }
    }
    o->SetBinContent(o->GetNbinsX() + 1, h->GetBinContent(h->GetNbinsX() + 1));
    for (int j = 1; j <= o->GetNbinsX(); j++) o->SetBinError(j, std::sqrt(e2[j]));
    return o;
  };

  // ---- 1. turn-on from the event max patch, events with a leading jet >= 15 GeV
  auto *ed2 = (TH2 *) D("h_trg_evtPatch");
  auto *es2 = (TH2 *) S("h_trg_evtPatch");
  const int jb = ed2->GetXaxis()->FindFixBin(15.01);
  auto *ed = ed2->ProjectionY(U().c_str(), jb, ed2->GetNbinsX() + 1);
  auto *es0 = es2->ProjectionY(U().c_str(), jb, es2->GetNbinsX() + 1);
  auto *es = scaleX(es0, kScale);
  const int p1 = ed->FindFixBin(plLo + 1e-6), p2 = ed->FindFixBin(plHi - 1e-6);
  es0->Scale(ed->Integral(p1, p2) / es->Integral(p1, p2));
  es->Scale(ed->Integral(p1, p2) / es->Integral(p1, p2));
  auto *eff = (TH1D *) ed->Clone(U().c_str());
  eff->Divide(es);
  std::vector<double> effV(eff->GetNbinsX() + 2, 1.0);
  std::cout << "turn-on (data / sim of event max patch, plateau [" << plLo << ", " << plHi << ") = 1):" << std::endl;
  for (int i = 1; i <= eff->GetNbinsX(); i++)
  {
    const double c = eff->GetBinCenter(i);
    effV[i] = c >= plLo ? 1.0 : std::clamp(eff->GetBinContent(i), 0.0, 1.0);
    if (c < plHi + 5) printf("  E_T %5.2f  data %8.0f  ratio %.3f  eff %.3f\n", c, ed->GetBinContent(i), eff->GetBinContent(i), effV[i]);
  }
  // argument: the sim patch E_T (unscaled); the turn-on is in data units
  auto effOf = [&](double e) { return effV[std::clamp(eff->FindFixBin(kScale * e), 0, eff->GetNbinsX() + 1)]; };

  can->Clear();
  can->Divide(2, 1);
  can->cd(1);
  gPad->SetLogy();
  ed->SetMarkerStyle(20);
  ed->SetLineColor(kBlack);
  es->SetLineColor(kRed + 1);
  es->SetLineWidth(2);
  ed->GetXaxis()->SetTitle("event max 0.8#times0.8 patch E_{T} [GeV]");
  ed->GetYaxis()->SetTitle("events (sim normalised on the plateau)");
  es0->SetLineColor(kRed + 1);
  es0->SetLineStyle(2);
  ed->Draw("pe");
  es0->Draw("hist same");
  es->Draw("hist same");
  auto *lg = new TLegend(0.45, 0.72, 0.93, 0.9);
  lg->AddEntry(ed, "data Jet10 (ana581)", "pe");
  lg->AddEntry(es0, "sim (poly), no trigger, unscaled", "l");
  lg->AddEntry(es, Form("sim, patch E_{T} #times %.3f", kScale), "l");
  lg->Draw();
  label("events with a selected jet p_{T} #geq 15 GeV");
  can->cd(2);
  frame(0, 40, 0, 2, "event max patch E_{T} (data scale) [GeV]", "data / scaled sim (plateau = 1)");
  eff->SetMarkerStyle(20);
  eff->Draw("pe same");
  hline(0, 40, 1);
  label(Form("turn-on, sim scaled #times%.3f, plateau [%g, %g] GeV", kScale, plLo, plHi));
  can->Print(pdf.c_str());

  // ---- 2. <tracks> vs jet pT with the trigger emulated in sim
  auto *nd = (TH3 *) D("h_trg_nTrk_event");
  auto *ns = (TH3 *) S("h_trg_nTrk_event");
  const std::vector<double> lo = {15, 20, 25, 30, 40}, hi = {20, 25, 30, 40, 60};
  std::vector<double> x;
  std::vector<MeanErr> vD, vS, vST;
  for (size_t i = 0; i < lo.size(); i++)
  {
    x.push_back(0.5 * (lo[i] + hi[i]));
    vD.push_back(mean3(nd, lo[i], hi[i], -1e9, 1e9));
    vS.push_back(mean3(ns, lo[i], hi[i], -1e9, 1e9));
    vST.push_back(mean3(ns, lo[i], hi[i], -1e9, 1e9, effOf));
  }
  std::cout << "<tracks> vs jet pT: data, sim, sim with trigger emulated; data/sim, data/sim_trig" << std::endl;
  for (size_t i = 0; i < lo.size(); i++)
    printf("  %2.0f-%2.0f  %.3f  %.3f  %.3f   %.3f  %.3f\n", lo[i], hi[i], vD[i].m, vS[i].m, vST[i].m, vD[i].m / vS[i].m, vD[i].m / vST[i].m);
  // sharp thresholds on the scaled sim event max patch (data-scale E_T >= T), and the sim efficiency
  std::cout << "sharp threshold on kScale * sim event max patch: data/sim per jet pT bin, (sim fraction kept)" << std::endl;
  for (double T : {10., 11., 12., 13., 14.})
  {
    printf("  T=%4.1f", T);
    for (size_t i = 0; i < lo.size(); i++)
    {
      auto a = mean3(ns, lo[i], hi[i], T / kScale, 1e9), all = mean3(ns, lo[i], hi[i], -1e9, 1e9);
      printf("  %.3f (%.2f)", vD[i].m / a.m, a.n / all.n);
    }
    printf("\n");
  }
  can->Clear();
  can->Divide(2, 1);
  can->cd(1);
  frame(15, 60, 0, 4, "p_{T}^{jet} [GeV]", "<tracks in cone>");
  auto *g1 = gr(x, vD, kBlack, 20), *g2 = gr(x, vS, kRed + 1, 26), *g3 = gr(x, vST, kAzure + 2, 22);
  g1->Draw("p");
  g2->Draw("p");
  g3->Draw("p");
  lg = new TLegend(0.45, 0.17, 0.93, 0.35);
  lg->AddEntry(g1, "data", "p");
  lg->AddEntry(g2, "sim, no trigger", "p");
  lg->AddEntry(g3, "sim #times turn-on(scaled event max patch)", "p");
  lg->Draw();
  label("tracks p_{T} > 0.5, all cuts");
  can->cd(2);
  frame(15, 60, 0.4, 1.4, "p_{T}^{jet} [GeV]", "data / sim");
  rat(x, vD, vS, kRed + 1, 26)->Draw("p");
  rat(x, vD, vST, kAzure + 2, 22)->Draw("p");
  hline(15, 60, 1);
  can->Print(pdf.c_str());

  // ---- 3. tag and probe: another, non-overlapping patch above tagE
  auto *od = (TH3 *) D("h_trg_nTrk_other");
  auto *os = (TH3 *) S("h_trg_nTrk_other");
  std::vector<MeanErr> tD, tS, aD, aS;
  for (size_t i = 0; i < lo.size(); i++)
  {
    tD.push_back(mean3(od, lo[i], hi[i], tagE, 1e9));
    tS.push_back(mean3(os, lo[i], hi[i], tagE, 1e9));
  }
  std::cout << "tag and probe (other patch > " << tagE << " GeV): data, sim, data/sim, data probe jets" << std::endl;
  for (size_t i = 0; i < lo.size(); i++) printf("  %2.0f-%2.0f  %.3f  %.3f  %.3f  n=%.0f\n", lo[i], hi[i], tD[i].m, tS[i].m, tD[i].m / tS[i].m, tD[i].n);
  can->Clear();
  can->Divide(2, 1);
  can->cd(1);
  frame(15, 60, 0, 4, "p_{T}^{jet} [GeV]", "<tracks in cone>");
  g1 = gr(x, tD, kBlack, 20);
  g2 = gr(x, tS, kRed + 1, 26);
  g1->Draw("p");
  g2->Draw("p");
  lg = new TLegend(0.45, 0.17, 0.93, 0.3);
  lg->AddEntry(g1, "data probe jets", "p");
  lg->AddEntry(g2, "sim probe jets", "p");
  lg->Draw();
  label(Form("tag and probe: non-overlapping patch E_{T} > %g GeV", tagE));
  can->cd(2);
  frame(15, 60, 0.4, 1.4, "p_{T}^{jet} [GeV]", "data / sim");
  rat(x, tD, tS, kBlack, 20)->Draw("p");
  rat(x, vD, vS, kRed + 1, 26)->Draw("p");
  lg = new TLegend(0.45, 0.17, 0.93, 0.3);
  lg->AddEntry(rat(x, tD, tS, kBlack, 20), "probe jets", "p");
  lg->AddEntry(rat(x, vD, vS, kRed + 1, 26), "all jets", "p");
  lg->Draw();
  hline(15, 60, 1);
  can->Print(pdf.c_str());

  // ---- 4. <tracks> vs own patch E_T, and the EMCal fraction
  auto *wd = (TH3 *) D("h_trg_nTrk_own");
  auto *ws = (TH3 *) S("h_trg_nTrk_own");
  can->Clear();
  can->Divide(2, 2);
  const double jl[2] = {15, 20}, jh[2] = {20, 25};
  for (int k = 0; k < 2; k++)
  {
    can->cd(k + 1);
    std::vector<double> xe;
    std::vector<MeanErr> a, b;
    for (double e = 4; e < 30; e += 2)
    {
      xe.push_back(e + 1);
      a.push_back(mean3(wd, jl[k], jh[k], e, e + 2));
      b.push_back(mean3(ws, jl[k], jh[k], e, e + 2));
    }
    frame(4, 30, 0, 4, "own patch E_{T} [GeV]", "<tracks in cone>");
    gr(xe, a, kBlack, 20)->Draw("p");
    gr(xe, b, kRed + 1, 26)->Draw("p");
    label(Form("%g < p_{T}^{jet} < %g GeV (data black, sim red)", jl[k], jh[k]));
  }
  auto *emd = (TH3 *) D("h_trg_nTrkEm");
  auto *ems = (TH3 *) S("h_trg_nTrkEm");
  can->cd(3);
  {
    std::vector<double> xe;
    std::vector<MeanErr> a, b;
    for (int i = 1; i <= emd->GetNbinsZ(); i++)
    {
      const double zl = emd->GetZaxis()->GetBinLowEdge(i), zh = emd->GetZaxis()->GetBinUpEdge(i);
      xe.push_back(0.5 * (zl + zh));
      a.push_back(mean3(emd, 15, 20, zl, zh));
      b.push_back(mean3(ems, 15, 20, zl, zh));
    }
    frame(0, 1, 0, 4, "jet EMCal energy fraction", "<tracks in cone>");
    gr(xe, a, kBlack, 20)->Draw("p");
    gr(xe, b, kRed + 1, 26)->Draw("p");
    label("15 < p_{T}^{jet} < 20 GeV (data black, sim red)");
  }
  can->cd(4);
  {
    std::vector<double> xj;
    std::vector<MeanErr> a, b;
    for (size_t i = 0; i < lo.size(); i++)
    {
      xj.push_back(x[i]);
      // mean EMCal fraction: swap roles, mean of z over x range -> use projection
      auto mz = [&](TH3 *h) {
        MeanErr r;
        const int b1 = h->GetXaxis()->FindFixBin(lo[i] + 1e-6), b2 = h->GetXaxis()->FindFixBin(hi[i] - 1e-6);
        auto *p = h->ProjectionZ(U().c_str(), b1, b2, 1, h->GetNbinsY());
        r.m = p->GetMean();
        r.e = p->GetMeanError();
        delete p;
        return r;
      };
      a.push_back(mz(emd));
      b.push_back(mz(ems));
    }
    frame(15, 60, 0.3, 0.8, "p_{T}^{jet} [GeV]", "<jet EMCal fraction>");
    gr(xj, a, kBlack, 20)->Draw("p");
    gr(xj, b, kRed + 1, 26)->Draw("p");
    label("data black, sim red");
    std::cout << "<EMCal fraction> vs jet pT: data, sim" << std::endl;
    for (size_t i = 0; i < lo.size(); i++) printf("  %2.0f-%2.0f  %.3f  %.3f\n", lo[i], hi[i], a[i].m, b[i].m);
  }
  can->Print(pdf.c_str());
  can->Print((pdf + "]").c_str());
  std::cout << "trigTurnOn: wrote " << pdf << std::endl;
}
