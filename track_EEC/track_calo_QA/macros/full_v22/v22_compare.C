// v22 data vs sim per-jet EEC (r = 1, T1, weighted pT_i pT_j), normalised per jet and per d ln R_L.
//   root -b -q v22_compare.C       -> plots_v22/*.png and printed data/sim ratios
#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <cmath>
#include <cstdio>
#include <string>
namespace
{
  const std::string M = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v22_eec/merged/";
  const double dln = std::log(80.) / 30;
  // per-jet EEC per d ln R_L from h (TH3) for variant y (0-based) and jet bins z in [zlo, zhi], jets from nj column r
  TH1D *eec(TFile *f, const char *hn, const char *nn, int y, int r, int zlo, int zhi, const char *name)
  {
    auto *h = (TH3D *) f->Get(hn);
    auto *nj = (TH2D *) f->Get(nn);
    auto *p = h->ProjectionX(name, y + 1, y + 1, zlo, zhi, "e");
    p->SetDirectory(nullptr);
    double n = 0;
    for (int z = zlo; z <= zhi; z++) n += nj->GetBinContent(z, r + 1);
    if (n > 0) p->Scale(1.0 / n / dln);
    return p;
  }
  void style(TH1 *h, int c, int m)
  {
    h->SetLineColor(c);
    h->SetMarkerColor(c);
    h->SetMarkerStyle(m);
    h->SetMarkerSize(0.8);
  }
  void draw(const char *tag, const char *title, TH1D *d1, TH1D *d5, TH1D *s, TH1D *t, const char *tl)
  {
    TCanvas c("c", "c", 700, 700);
    TPad top("t", "", 0, 0.32, 1, 1), bot("b", "", 0, 0, 1, 0.32);
    top.SetBottomMargin(0.02);
    bot.SetTopMargin(0.02);
    bot.SetBottomMargin(0.3);
    top.SetLogx();
    bot.SetLogx();
    top.Draw();
    bot.Draw();
    top.cd();
    style(d1, kBlack, 20);
    style(d5, kBlue + 1, 24);
    style(s, kRed + 1, 21);
    double mx = std::max(d1->GetMaximum(), s->GetMaximum());
    if (t) mx = std::max(mx, t->GetMaximum());
    d1->SetMaximum(1.35 * mx);
    d1->SetMinimum(0);
    d1->SetTitle(title);
    d1->GetYaxis()->SetTitle("(1/N_{jet}) d#Sigma p_{T,i}p_{T,j} / d ln R_{L} [GeV^{2}]");
    d1->GetXaxis()->SetLabelSize(0);
    d1->Draw("e");
    d5->Draw("e same");
    s->Draw("e same");
    if (t)
    {
      style(t, kGreen + 2, 0);
      t->SetLineWidth(2);
      t->Draw("hist same");
    }
    TLegend l(0.15, 0.68, 0.55, 0.88);
    l.SetBorderSize(0);
    l.AddEntry(d1, "data ana581", "p");
    l.AddEntry(d5, "data ana585", "p");
    l.AddEntry(s, "sim reco (PYTHIA8 + MB)", "p");
    if (t) l.AddEntry(t, tl, "l");
    l.Draw();
    bot.cd();
    auto *r1 = (TH1D *) d1->Clone("r1"), *r5 = (TH1D *) d5->Clone("r5");
    r1->Divide(s);
    r5->Divide(s);
    r1->SetMinimum(0.3);
    r1->SetMaximum(1.7);
    r1->SetTitle("");
    r1->GetYaxis()->SetTitle("data / sim");
    r1->GetYaxis()->SetTitleSize(0.1);
    r1->GetYaxis()->SetTitleOffset(0.45);
    r1->GetYaxis()->SetLabelSize(0.08);
    r1->GetXaxis()->SetLabelSize(0.09);
    r1->GetXaxis()->SetTitleSize(0.1);
    r1->GetXaxis()->SetTitle("R_{L}");
    r1->Draw("e");
    r5->Draw("e same");
    TLine one(0.01, 1, 0.8, 1);
    one.SetLineStyle(2);
    one.Draw();
    c.SaveAs((std::string("plots_v22/") + tag + ".png").c_str());
    // integrated ratios in R_L ranges
    auto rs = [&](TH1D *a, int lo, int hi) { double x = 0, y = 0; for (int b = lo; b <= hi; b++) { x += a->GetBinContent(b); y += s->GetBinContent(b); } return y > 0 ? x / y : 0.; };
    std::printf("%-14s data581/sim: <0.02 %.3f  0.02-0.1 %.3f  0.1-0.4 %.3f  all %.3f | ana585/sim %.3f %.3f %.3f %.3f\n", tag, rs(d1, 1, 5), rs(d1, 6, 16), rs(d1, 17, 27), rs(d1, 1, 30), rs(d5, 1, 5), rs(d5, 6, 16), rs(d5, 17, 27), rs(d5, 1, 30));
  }
}  // namespace
void v22_compare()
{
  gStyle->SetOptStat(0);
  auto *f1 = TFile::Open((M + "data_Jet10MBD_ana581_nom.root").c_str());
  auto *f5 = TFile::Open((M + "data_Jet10MBD_ana585_nom.root").c_str());
  auto *fs = TFile::Open((M + "sim_stitched_nom.root").c_str());
  const int r = 1, v = 1, y = (v * 3 + r) * 2 + 1, yu = (0 * 3 + r) * 2 + 1;
  // calibrated bins (z: 1 5-10, 2 10-15, 3 15-20, 4 20-30, 5 30-40, 6 40-60, 7 >60); truth EEC in the same truth bins
  const char *cl[7] = {"5-10", "10-15", "15-20", "20-30", "30-40", "40-60", "60-200"};
  for (int z = 2; z <= 6; z++)
  {
    std::string tag = std::string("cal_") + cl[z - 1];
    auto *t = eec(fs, "h22_eecTruth", "h22_nJetTruth", 1, 0, z, z, ("t" + tag).c_str());
    // h22_nJetTruth is TH1: handled below
    draw(tag.c_str(), (std::string("calibrated p_{T} ") + cl[z - 1] + " GeV, r=1, T1").c_str(), eec(f1, "h22_eecCal", "h22_nJetCal", y, r, z, z, ("a" + tag).c_str()), eec(f5, "h22_eecCal", "h22_nJetCal", y, r, z, z, ("b" + tag).c_str()), eec(fs, "h22_eecCal", "h22_nJetCal", y, r, z, z, ("s" + tag).c_str()), t, "sim truth (truth p_{T} bin)");
    draw((tag + "_T0").c_str(), (std::string("calibrated p_{T} ") + cl[z - 1] + " GeV, r=1, T0").c_str(), eec(f1, "h22_eecCal", "h22_nJetCal", yu, r, z, z, ("c" + tag).c_str()), eec(f5, "h22_eecCal", "h22_nJetCal", yu, r, z, z, ("d" + tag).c_str()), eec(fs, "h22_eecCal", "h22_nJetCal", yu, r, z, z, ("e" + tag).c_str()), nullptr, "");
  }
  const char *rl[8] = {"5-10", "10-15", "15-20", "20-25", "25-30", "30-40", "40-60", "60-200"};
  for (int z = 2; z <= 7; z++)
  {
    std::string tag = std::string("raw_") + rl[z - 1];
    draw(tag.c_str(), (std::string("raw p_{T} ") + rl[z - 1] + " GeV, r=1, T1").c_str(), eec(f1, "h22_eecRaw", "h22_nJetRaw", y, r, z, z, ("a" + tag).c_str()), eec(f5, "h22_eecRaw", "h22_nJetRaw", y, r, z, z, ("b" + tag).c_str()), eec(fs, "h22_eecRaw", "h22_nJetRaw", y, r, z, z, ("s" + tag).c_str()), nullptr, "");
  }
}
