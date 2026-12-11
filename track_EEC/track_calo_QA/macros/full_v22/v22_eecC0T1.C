// v22_eecC0T1.C: per-jet track EEC in each calibrated jet pT bin, C0 cuts only (T0) and C0 + T1 cleanup, with every
// pair of the 30 log R_L bins combined (15 bins over 0.01-0.8). Jets with >= 1 T1-kept C0 track (r = 1), weight pT,i pT,j.
//   root -l -b -q 'v22_eecC0T1.C+("<merged data file>", "<out dir>", "<label>")'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cstdio>
#include <string>
#include <vector>

#include "/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/release/release_new/new.6/rootmacros/sPhenixStyle.C"

namespace
{
  int uid = 0;
  const char *kCal[7] = {"5-10", "10-15", "15-20", "20-30", "30-40", "40-60", ">60"};
  const int kCol[4] = {kGreen + 3, kBlack, kOrange + 7, kAzure + 2};
  const int kMk[4] = {34, 20, 33, 21};
  const int kMkOpen[4] = {28, 24, 27, 25};
  const double kXlo = 0.01, kXhi = 0.45;

  // weighted EEC of variant t (0 = C0, 1 = C0 + T1), r = 1, calibrated bin cb, R_L bins combined in pairs, per jet per dR_L
  TH1D *eec(TFile *f, int t, int cb, double &nJet)
  {
    auto *h = (TH3 *) f->Get("h22_eecCal");
    auto *nj = (TH2 *) f->Get("h22_nJetCal");
    const int r = 1, y = (t * 3 + r) * 2 + 1 + 1;
    auto *p = h->ProjectionX(Form("p%d", uid++), y, y, cb + 1, cb + 1, "e");
    p->SetDirectory(nullptr);
    p->Rebin(2);
    nJet = nj->GetBinContent(cb + 1, r + 1);
    if (nJet > 0) p->Scale(1.0 / nJet);
    p->Scale(1, "width");
    for (int i = 1; i <= p->GetNbinsX(); i++)
      if (p->GetBinCenter(i) > kXhi) { p->SetBinContent(i, 0); p->SetBinError(i, 0); }
    return p;
  }
  void sty(TH1 *h, int i, bool open)
  {
    h->SetMarkerStyle(open ? kMkOpen[i] : kMk[i]);
    h->SetMarkerColor(kCol[i]);
    h->SetLineColor(kCol[i]);
    h->SetMarkerSize(kMk[i] == 33 ? 2.0 : 1.4);
    h->SetLineWidth(2);
  }
  TH1D *frame(const char *ytit, double ylo, double yhi, bool lower, double split)
  {
    auto *f = new TH1D(Form("f%d", uid++), "", 100, kXlo, kXhi);
    f->SetDirectory(nullptr);
    f->SetMinimum(ylo);
    f->SetMaximum(yhi);
    f->GetYaxis()->SetTitle(ytit);
    f->GetXaxis()->SetTitle("R_{L}");
    f->GetXaxis()->SetMoreLogLabels();
    const double s = lower ? (1 - split) / split : 1;
    f->GetYaxis()->SetTitleSize(0.055 * (lower ? s * 0.85 : 1));
    f->GetYaxis()->SetLabelSize(0.05 * (lower ? s * 0.85 : 1));
    f->GetXaxis()->SetTitleSize(lower ? 0.055 * s * 0.85 : 0);
    f->GetXaxis()->SetLabelSize(lower ? 0.05 * s * 0.85 : 0);
    f->GetYaxis()->SetTitleOffset(lower ? 1.6 / (s * 0.85) : 1.6);
    f->GetXaxis()->SetTitleOffset(1.1);
    f->GetYaxis()->SetNdivisions(lower ? 505 : 510);
    f->Draw("axis");
    return f;
  }
}  // namespace

void v22_eecC0T1(const char *fn = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v22_eec/merged/data_Jet10MBD_ana581_nom.root",
                 const char *out = "/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/macros/full_v22/talk",
                 const char *prod = "ana581")
{
  gROOT->SetBatch(true);
  SetsPhenixStyle();
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);
  TH1::AddDirectory(false);
  gSystem->mkdir(out, true);
  auto *f = TFile::Open(fn);
  if (!f || f->IsZombie()) return;

  const std::vector<int> cbs = {1, 2, 3, 4};  // calibrated 10-15 (turn-on), 15-20, 20-30, 30-40; 40-60 has 18 jets
  const double split = 0.32;
  auto *c = new TCanvas("c", "", 900, 1000);
  auto *up = new TPad("up", "", 0, split, 1, 1), *dn = new TPad("dn", "", 0, 0, 1, split);
  up->SetBottomMargin(0.015);
  dn->SetTopMargin(0.02);
  dn->SetBottomMargin(0.42);
  for (auto *p : {up, dn})
  {
    p->SetLeftMargin(0.19);
    p->SetRightMargin(0.05);
    p->SetLogx();
  }
  up->SetTopMargin(0.05);
  c->cd();
  up->Draw();
  dn->Draw();

  up->cd();
  up->SetLogy();
  frame("EEC / jet / dR_{L} [GeV^{2}]", 0.2, 3e6, false, split);
  auto *lg = new TLegend(0.22, 0.52, 0.92, 0.70);
  lg->SetNColumns(2);
  lg->SetBorderSize(0);
  lg->SetFillStyle(0);
  lg->SetTextSize(0.036);
  std::vector<TH1D *> rr;
  for (size_t i = 0; i < cbs.size(); i++)
  {
    double n0, n1;
    auto *a = eec(f, 0, cbs[i], n0);
    auto *b = eec(f, 1, cbs[i], n1);
    sty(a, i, true);
    sty(b, i, false);
    a->Draw("same e1 x0");
    b->Draw("same e1 x0");
    lg->AddEntry(a, Form("%s, C0", kCal[cbs[i]]), "p");
    lg->AddEntry(b, Form("%s, C0+T1", kCal[cbs[i]]), "p");
    auto *r = (TH1D *) b->Clone(Form("r%d", uid++));
    r->Divide(a);
    rr.push_back(r);
    printf("%s: %.0f jets\n", kCal[cbs[i]], n1);
    for (int x = 1; x <= r->GetNbinsX(); x++)
      if (a->GetBinContent(x) > 0)
        printf("   RL %.4f-%.4f  C0 %8.3f +- %6.3f  T1 %8.3f +- %6.3f  T1/C0 %.3f\n", r->GetXaxis()->GetBinLowEdge(x), r->GetXaxis()->GetBinUpEdge(x),
               a->GetBinContent(x), a->GetBinError(x), b->GetBinContent(x), b->GetBinError(x), r->GetBinContent(x));
  }
  lg->Draw();
  TLatex l;
  l.SetNDC();
  l.SetTextFont(42);
  l.SetTextSize(0.042);
  const double x0 = 0.23, y0 = 0.88, dy = 0.0525;
  l.DrawLatex(x0, y0, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(x0, y0 - dy, Form("p+p #sqrt{s} = 200 GeV, data %s", prod));
  l.DrawLatex(x0, y0 - 2 * dy, "calibrated p_{T}^{jet} [GeV], #geq 1 track");
  l.DrawLatex(x0, y0 - 3 * dy, "C0: track cuts, T1: Si-sharing cleanup");

  dn->cd();
  frame("T1 / C0", 0, 1.3, true, split);
  TLine ln;
  ln.SetLineStyle(2);
  ln.SetLineColor(kGray + 2);
  ln.DrawLine(kXlo, 1, kXhi, 1);
  for (size_t i = 0; i < rr.size(); i++)
  {
    sty(rr[i], i, false);
    rr[i]->Draw("same e1 x0");
  }
  const std::string base = std::string(out) + "/eec_C0T1_bins_" + prod;
  c->SaveAs((base + ".pdf").c_str());
  c->SaveAs((base + ".png").c_str());
}
