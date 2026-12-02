// slidesT1.C: talk figure for the v21 T1 cleanup (tracks sharing >= 2 Si clusters grouped, lowest chi2/ndf kept).
// Top: data / sim close-pair shape (pairs per good jet, each normalized at R_L 0.1-0.2), all pairs (T0) vs T1.
// Bottom: fraction of pairs kept by T1 (T1 / T0 per jet) in data and sim.
// Sim = PYTHIA8 jet10-50, no pile-up, reweighted to the data good-jet raw-pT spectrum (as in plotV21.C).
//   root -l -b -q 'slidesT1.C+("<v21 merged dir>", "<out pdf>")'
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cstdio>
#include <vector>

#include "/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/release/release_new/new.6/rootmacros/sPhenixStyle.C"

namespace
{
  TFile *gD = nullptr;
  std::vector<std::pair<TFile *, double>> gS;
  double gJW[4];
  int uid = 0;
  double nJets(TFile *f, int jb) { return ((TH1 *) f->Get("h20_nJet"))->GetBinContent(jb + 1); }
  // pairs per good jet vs R_L, variant v (0 = T0, 1 = T1), unweighted; sim reweighted to the data jet raw-pT fractions
  TH1D *rl(bool sim, int v)
  {
    TH1D *o = nullptr;
    std::vector<std::pair<TFile *, double>> src = sim ? gS : std::vector<std::pair<TFile *, double>>{{gD, 1.0}};
    for (int jb = 0; jb < 4; jb++)
    {
      double nj = 0;
      for (auto &[f, sc] : src) nj += sc * nJets(f, jb);
      if (nj <= 0) continue;
      for (auto &[f, sc] : src)
      {
        auto *h = (TH3 *) f->Get("h21_eecRL");
        auto *p = h->ProjectionX(Form("p%d", uid++), v * 2 + 1, v * 2 + 1, jb + 1, jb + 1, "e");
        p->SetDirectory(nullptr);
        p->Scale(sc * gJW[jb] / nj);
        if (!o) o = p;
        else { o->Add(p); delete p; }
      }
    }
    o->Scale(1, "width");
    return o;
  }
  double I(TH1D *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6), "width"); }
  TH1D *shape(TH1D *h)
  {
    auto *s = (TH1D *) h->Clone(Form("s%d", uid++));
    s->Scale(1 / I(h, 0.1, 0.2));
    return s;
  }
  TH1D *hratio(TH1D *a, TH1D *b)
  {
    auto *r = (TH1D *) a->Clone(Form("r%d", uid++));
    r->Divide(b);
    // drop the first bin (it also holds pairs with R_L < 0.01) and the tail beyond 0.4
    for (int i = 1; i <= r->GetNbinsX(); i++)
      if (r->GetXaxis()->GetBinCenter(i) < 0.0116 || r->GetXaxis()->GetBinCenter(i) > 0.4) { r->SetBinContent(i, 0); r->SetBinError(i, 0); }
    return r;
  }
  void sty(TH1 *h, int col, int mk, double ms = 1.5)
  {
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(ms);
    h->SetLineWidth(2);
  }
}  // namespace

void slidesT1(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v21/merged", const char *out = "slidesT1.pdf")
{
  gROOT->SetBatch(true);
  SetsPhenixStyle();
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);
  TH1::AddDirectory(false);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  for (const char *s : {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"})
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, s));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  double t = 0;
  for (int b = 0; b < 4; b++) t += nJets(gD, b);
  for (int b = 0; b < 4; b++) gJW[b] = nJets(gD, b) / t;

  auto *d0 = rl(false, 0), *d1 = rl(false, 1), *s0 = rl(true, 0), *s1 = rl(true, 1);
  auto *r0 = hratio(shape(d0), shape(s0));  // all pairs
  auto *r1 = hratio(shape(d1), shape(s1));  // T1
  auto *kd = hratio(d1, d0), *ks = hratio(s1, s0);
  for (int i = 1; i <= r0->GetNbinsX(); i++)
    if (r0->GetBinContent(i) > 0)
      printf("R_L %.4f  data/sim all %.2f T1 %.2f   kept data %.3f sim %.3f\n", r0->GetBinCenter(i), r0->GetBinContent(i), r1->GetBinContent(i), kd->GetBinContent(i), ks->GetBinContent(i));

  const int cAll = kRed + 1, cT1 = kOrange + 7;
  auto *c = new TCanvas("c", "", 1000, 1000);
  auto *up = new TPad("up", "", 0, 0.36, 1, 1);
  auto *dn = new TPad("dn", "", 0, 0, 1, 0.36);
  for (auto *p : {up, dn})
  {
    p->SetLeftMargin(0.15);
    p->SetRightMargin(0.04);
    p->SetLogx();
  }
  up->SetTopMargin(0.04);
  up->SetBottomMargin(0.02);
  dn->SetTopMargin(0.03);
  dn->SetBottomMargin(0.40);
  c->cd();
  up->Draw();
  dn->Draw();

  up->cd();
  auto *f = up->DrawFrame(0.0116, 0.4, 0.4, 7.5);
  f->GetYaxis()->SetTitle("data / sim pair shape");
  f->GetYaxis()->SetTitleSize(0.05);
  f->GetYaxis()->SetLabelSize(0.05);
  f->GetYaxis()->SetTitleOffset(1.3);
  f->GetXaxis()->SetLabelSize(0);
  TLine l1(0.0116, 1, 0.4, 1);
  l1.SetLineStyle(2);
  l1.SetLineColor(kGray + 2);
  l1.Draw();
  sty(r0, cAll, 21);
  sty(r1, cT1, 33, 2.0);
  r0->Draw("same e1 x0");
  r1->Draw("same e1 x0");
  auto *lg = new TLegend(0.48, 0.5, 0.93, 0.66);
  lg->SetBorderSize(0);
  lg->SetFillStyle(0);
  lg->SetTextSize(0.045);
  lg->AddEntry(r0, "all pairs (no cleanup)", "p");
  lg->AddEntry(r1, "after T1 cleanup", "p");
  lg->Draw();
  TLatex tx;
  tx.SetNDC();
  tx.SetTextFont(42);
  tx.SetTextSize(0.045);
  tx.DrawLatex(0.48, 0.88, "#bf{#it{sPHENIX}} Internal");
  tx.DrawLatex(0.48, 0.82, "p+p #sqrt{s} = 200 GeV, raw p_{T}^{jet} > 10 GeV");
  tx.DrawLatex(0.48, 0.76, "tracks p_{T} > 0.5 GeV, all cuts");
  tx.DrawLatex(0.48, 0.70, "shapes normalized at R_{L} 0.1-0.2");

  dn->cd();
  auto *g = dn->DrawFrame(0.0116, 0, 0.4, 1.15);
  g->GetYaxis()->SetTitle("pairs kept by T1");
  g->GetXaxis()->SetTitle("R_{L}");
  g->GetXaxis()->SetMoreLogLabels();
  g->GetYaxis()->SetNdivisions(505);
  const double s = 0.64 / 0.36;
  g->GetYaxis()->SetTitleSize(0.05 * s);
  g->GetYaxis()->SetLabelSize(0.05 * s);
  g->GetXaxis()->SetTitleSize(0.05 * s);
  g->GetXaxis()->SetLabelSize(0.05 * s);
  g->GetYaxis()->SetTitleOffset(1.3 / s);
  g->GetXaxis()->SetTitleOffset(1.05);
  TLine l2(0.0116, 1, 0.4, 1);
  l2.SetLineStyle(2);
  l2.SetLineColor(kGray + 2);
  l2.Draw();
  sty(kd, kBlack, 20);
  sty(ks, kBlack, 24);
  kd->Draw("same e1 x0");
  ks->Draw("same e1 x0");
  auto *lg2 = new TLegend(0.6, 0.42, 0.93, 0.72);
  lg2->SetBorderSize(0);
  lg2->SetFillStyle(0);
  lg2->SetTextSize(0.045 * s);
  lg2->AddEntry(kd, "data", "p");
  lg2->AddEntry(ks, "sim", "p");
  lg2->Draw();
  c->SaveAs(out);
}
