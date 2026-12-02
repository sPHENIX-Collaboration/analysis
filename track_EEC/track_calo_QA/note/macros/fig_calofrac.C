// fig_calofrac.C: calo-jet OHCal and EMCal energy fractions (tower-based, v8_fracTime: constituent tower energy in
// TOWERINFO_CALIB_HCALOUT / _CEMC_RETOWER over raw jet E, as TimingCut), data vs PYTHIA8 (poly re-tracked), unit
// normalised.
//   root -l -b -q 'fig_calofrac.C+'
// fig_calofrac:        15 < pT^jet < 20 GeV, jets AFTER all jet cuts (fraction cuts 0.1<OH<0.9, IH<0.5, 0.1<EM<0.9,
//                      and the TimingCut in data): OHCal from h_oh_cls (x jet pT, y OH frac, z class: summed),
//                      EMCal from h_trg_emFrac (x jet pT, y EM frac, z own patch: summed)
// fig_calofrac_precut: jets passing pT > 15 GeV and |eta|, BEFORE the fraction cuts (h_jetFrac: x OH, y EM, z pass);
//                      no jet-pT axis, so all jets pT > 15 GeV (data: 87% in 15-20 GeV)
// Sim stitched as sum_s h_s / N_s, N_s = h_sampleNorm bin 1.
#include "noteStyle.h"

#include <TBox.h>
#include <TFile.h>
#include <TH2.h>
#include <TH3.h>

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

namespace fcf
{
const std::string dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v8_fracTime/merged/";
const char *simS[5] = {"jet12", "jet20", "jet30", "jet40", "jet50"};
int uid = 0;

TH1 *getD(const char *n)
{
  std::unique_ptr<TFile> f(TFile::Open((dir + "data_Jet10MBD_ana581.root").c_str()));
  auto *h = (TH1 *) f->Get(n)->Clone(Form("fcf_%d", uid++));
  h->SetDirectory(nullptr);
  return h;
}
TH1 *getS(const char *n)
{
  TH1 *sum = nullptr;
  for (auto *s : simS)
  {
    std::unique_ptr<TFile> f(TFile::Open((dir + "simPoly_" + s + "_nopileup.root").c_str()));
    auto *h = (TH1 *) f->Get(n)->Clone(Form("fcf_%d", uid++));
    h->SetDirectory(nullptr);
    h->Scale(1. / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1));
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
// y projection of a TH3 for x in [lo, hi), all z
TH1D *projY(TH1 *in, double lo, double hi)
{
  auto *h = (TH3 *) in;
  const int b1 = h->GetXaxis()->FindFixBin(lo + 1e-6), b2 = h->GetXaxis()->FindFixBin(hi - 1e-6);
  auto *p = h->ProjectionY(Form("fcf_%d", uid++), b1, b2, 0, -1, "e");
  p->SetDirectory(nullptr);
  return p;
}
// unit area, divided by bin width
void norm(TH1 *h)
{
  h->Scale(1. / h->Integral(), "width");
}
double fracIn(TH1 *h, double a, double b)
{
  return h->Integral(h->FindFixBin(a + 1e-6), h->FindFixBin(b - 1e-6)) / h->Integral(0, h->GetNbinsX() + 1);
}

void panel(TH1 *d, TH1 *s, const char *xt, const char *l2, const char *l3, bool cuts)
{
  gPad->SetLeftMargin(0.17);
  gPad->SetRightMargin(0.05);
  double mx = std::max(d->GetMaximum(), s->GetMaximum());
  auto *fr = gPad->DrawFrame(-0.05, 0, 1.05, (cuts ? 1.65 : 1.5) * mx);
  fr->GetXaxis()->SetTitle(xt);
  fr->GetYaxis()->SetTitle("(1/#it{N}_{jet}) d#it{N}_{jet}/d#it{f}");
  fr->GetXaxis()->SetNdivisions(505);
  if (cuts)
  {
    // excluded regions of the fraction cut
    for (auto [a, b] : {std::pair<double, double>{-0.05, 0.1}, {0.9, 1.05}})
    {
      auto *bx = new TBox(a, 0, b, 1.12 * mx);
      bx->SetFillColorAlpha(kGray, 0.45);
      bx->SetLineWidth(0);
      bx->Draw();
    }
  }
  note::style(s, note::kSim);
  note::style(d, note::kData);
  s->SetMarkerSize(1.0);
  d->SetMarkerSize(1.0);
  s->Draw("PE X0 SAME");
  d->Draw("PE X0 SAME");
  gPad->RedrawAxis();
  note::label(0.21, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", l2, l3, 0.042);
  auto *leg = note::legend(0.66, 0.80, 0.93, 0.92);
  leg->AddEntry(d, "Data", "pe");
  leg->AddEntry(s, "PYTHIA8", "pe");
  if (cuts)
  {
    auto *bx = new TBox();
    bx->SetFillColorAlpha(kGray, 0.45);
    bx->SetLineWidth(0);
    leg->SetY1NDC(0.74);
    leg->AddEntry(bx, "Cut", "f");
  }
  leg->Draw();
}
}  // namespace fcf

void fig_calofrac()
{
  using namespace fcf;
  note::setStyle();

  // ---- after all jet cuts, 15-20 GeV
  {
    TH1 *dOH = projY(getD("h_oh_cls"), 15, 20), *sOH = projY(getS("h_oh_cls"), 15, 20);
    TH1 *dEM = projY(getD("h_trg_emFrac"), 15, 20), *sEM = projY(getS("h_trg_emFrac"), 15, 20);
    printf("after cuts, 15-20 GeV: <OH> data %.3f sim %.3f; <EM> data %.3f sim %.3f; data jets %.0f\n", dOH->GetMean(), sOH->GetMean(), dEM->GetMean(), sEM->GetMean(),
           dOH->GetEntries());
    printf("  data EM < 0.3: %.3f, sim %.3f; data OH > 0.5: %.3f, sim %.3f\n", fracIn(dEM, -0.05, 0.3), fracIn(sEM, -0.05, 0.3), fracIn(dOH, 0.5, 1.05), fracIn(sOH, 0.5, 1.05));
    for (TH1 *h : {dOH, sOH, dEM, sEM}) norm(h);
    // OHCal bins straddling the cut edges 0.1 / 0.9 are only partly populated: not drawn
    for (TH1 *h : {dOH, sOH})
      for (double e : {0.1, 0.9})
      {
        const int b = h->FindFixBin(e);
        h->SetBinContent(b, 0);
        h->SetBinError(b, 0);
      }
    auto *c = note::canvas("c_cf", 2, 1);
    c->cd(1);
    panel(dOH, sOH, "Jet OHCal energy fraction #it{f}_{OHCal}", "15 < #it{p}_{T}^{jet} < 20 GeV, #it{R} = 0.4",
          "After jet-cleaning cuts", false);
    c->cd(2);
    panel(dEM, sEM, "Jet EMCal energy fraction #it{f}_{EMCal}", "15 < #it{p}_{T}^{jet} < 20 GeV, #it{R} = 0.4",
          "After jet-cleaning cuts", false);
    note::save(c, "fig_calofrac");
  }
  // ---- before the fraction cuts, all jets pT > 15 GeV
  {
    auto *d3 = (TH3 *) getD("h_jetFrac"), *s3 = (TH3 *) getS("h_jetFrac");
    TH1 *dOH = d3->ProjectionX("fcf_dOH", 0, -1, 0, -1, "e"), *sOH = s3->ProjectionX("fcf_sOH", 0, -1, 0, -1, "e");
    TH1 *dEM = d3->ProjectionY("fcf_dEM", 0, -1, 0, -1, "e"), *sEM = s3->ProjectionY("fcf_sEM", 0, -1, 0, -1, "e");
    const double dPass = d3->Integral(0, -1, 0, -1, 2, 2) / d3->Integral(0, -1, 0, -1, 0, -1), sPass = s3->Integral(0, -1, 0, -1, 2, 2) / s3->Integral(0, -1, 0, -1, 0, -1);
    printf("before cuts, pT>15: pass fraction cuts data %.3f sim %.3f; <OH> data %.3f sim %.3f; <EM> data %.3f sim %.3f\n", dPass, sPass, dOH->GetMean(), sOH->GetMean(),
           dEM->GetMean(), sEM->GetMean());
    printf("  OH outside (0.1,0.9): data %.3f sim %.3f; EM outside (0.1,0.9): data %.3f sim %.3f\n", 1 - fracIn(dOH, 0.1, 0.9), 1 - fracIn(sOH, 0.1, 0.9),
           1 - fracIn(dEM, 0.1, 0.9), 1 - fracIn(sEM, 0.1, 0.9));
    // IHCal-fraction pass in 15-20 (h_jetIhFrac has a jet pT axis): overall pass fraction per pT bin
    auto *di = (TH3 *) getD("h_jetIhFrac"), *si = (TH3 *) getS("h_jetIhFrac");
    auto pf = [](TH3 *h, double lo, double hi) {
      const int b1 = h->GetYaxis()->FindFixBin(lo + 1e-6), b2 = h->GetYaxis()->FindFixBin(hi - 1e-6);
      return h->Integral(0, -1, b1, b2, 2, 2) / h->Integral(0, -1, b1, b2, 0, -1);
    };
    printf("  pass all fraction cuts 15-20: data %.3f sim %.3f; 20-25: data %.3f sim %.3f\n", pf(di, 15, 20), pf(si, 15, 20), pf(di, 20, 25), pf(si, 20, 25));
    for (TH1 *h : {dOH, sOH, dEM, sEM}) norm(h);
    auto *c = note::canvas("c_cfp", 2, 1);
    c->cd(1);
    panel(dOH, sOH, "Jet OHCal energy fraction #it{f}_{OHCal}", "#it{p}_{T}^{jet} > 15 GeV, #it{R} = 0.4", "Before calo-fraction cuts", true);
    c->cd(2);
    panel(dEM, sEM, "Jet EMCal energy fraction #it{f}_{EMCal}", "#it{p}_{T}^{jet} > 15 GeV, #it{R} = 0.4", "Before calo-fraction cuts", true);
    note::save(c, "fig_calofrac_precut");
  }
}
