// pT resolution (PDF definition: |dphi|,|deta|<0.03, mean/RMS of pTreco/pTtrue-1 within |.|<0.3) for pi+ and pi-,
//   crossing 0 and 1-359
void resplot2(const char* fp, const char* fm, const char* lab, const char* png)
{
  gStyle->SetOptStat(0);
  gStyle->SetPadLeftMargin(0.14);
  gStyle->SetPadRightMargin(0.03);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  TTree* T[2] = {(TTree*) TFile::Open(fp)->Get("d"), (TTree*) TFile::Open(fm)->Get("d")};
  const int NB = 14;
  double eb[NB + 1];
  for (int i = 0; i <= NB; i++) eb[i] = 0.3 * pow(6.0 / 0.3, double(i) / NB);
  struct S
  {
    int t;
    const char* cut;
    const char* lab;
    int col, mk;
    double dx;
  };
  S ss[4] = {{0, "xc==0", "#pi^{+} x-ing 0", kRed + 1, 20, 0.97},
             {1, "xc==0", "#pi^{-} x-ing 0", kAzure + 1, 21, 0.99},
             {0, "xc>=1&&xc<=359", "#pi^{+} x-ing 1-359", kOrange + 7, 24, 1.01},
             {1, "xc>=1&&xc<=359", "#pi^{-} x-ing 1-359", kGreen + 2, 25, 1.03}};
  auto c = new TCanvas("c", "", 1500, 650);
  c->Divide(2, 1);
  c->cd(1);
  gPad->SetLogx();
  gPad->SetGridy();
  gPad->DrawFrame(0.25, -0.08, 7, 0.08, "mean p_{T}^{reco}/p_{T}^{true} - 1 (|#Delta| < 0.3);p_{T}^{true} (GeV/c);");
  c->cd(2);
  gPad->SetLogx();
  gPad->SetGridy();
  gPad->DrawFrame(0.25, 0, 7, 0.15, "RMS of p_{T}^{reco}/p_{T}^{true} - 1 (|#Delta| < 0.3);p_{T}^{true} (GeV/c);RMS");
  auto lg = new TLegend(0.17, 0.70, 0.55, 0.89);
  lg->SetBorderSize(0);
  lg->SetFillStyle(0);
  lg->SetTextSize(0.037);
  for (auto& s : ss)
  {
    if (!T[s.t]) continue;
    auto *gm = new TGraphErrors(), *gr = new TGraphErrors();
    double m46 = 0, n46 = 0;
    for (int b = 0; b < NB; b++)
    {
      TH1D h("h", "", 600, -0.3, 0.3);
      T[s.t]->Draw("rat-1>>h",
                   Form("abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3&&%s&&pt>=%g&&pt<%g", s.cut, eb[b], eb[b + 1]),
                   "goff");
      if (h.GetEntries() < 10) continue;
      double x = sqrt(eb[b] * eb[b + 1]) * s.dx;
      int n = gm->GetN();
      gm->SetPoint(n, x, h.GetMean());
      gm->SetPointError(n, 0, h.GetMeanError());
      gr->SetPoint(n, x, h.GetRMS());
      gr->SetPointError(n, 0, h.GetRMSError());
    }
    TH1D h("h", "", 600, -0.3, 0.3);
    T[s.t]->Draw("rat-1>>h", Form("abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3&&%s&&pt>=4&&pt<6", s.cut), "goff");
    printf("RES2 %-12s %-22s pT 4-6: N %5.0f mean %+.4f +- %.4f rms %.4f\n", lab, s.lab, h.GetEntries(), h.GetMean(),
           h.GetMeanError(), h.GetRMS());
    for (auto* g : {gm, gr})
    {
      g->SetMarkerStyle(s.mk);
      g->SetMarkerColor(s.col);
      g->SetLineColor(s.col);
      g->SetMarkerSize(1.1);
    }
    c->cd(1);
    gm->Draw("p same");
    c->cd(2);
    gr->Draw("p same");
    lg->AddEntry(gm, s.lab, "p");
  }
  c->cd(1);
  TLine l(0.25, 0, 7, 0);
  l.SetLineWidth(2);
  l.DrawClone();
  lg->Draw();
  TLatex t;
  t.SetNDC();
  t.SetTextSize(0.033);
  t.DrawLatex(0.17, 0.15, lab);
  c->SaveAs(png);
}
