// plotNoSiMap.C: where do the calo jets without a crossing-0 Si seed sit in eta-phi?
// Uses h_jetEtaPhi_si (v9_noSiMap data) and compares with the crossing-0 Si-seed density h_etaPhi_si
// (data v9 vs stitched poly sim v8) to test for dead / inefficient silicon regions.
// root -l -b -q 'plotNoSiMap.C+("<v9 data merged>", "<sim merged dir>", "noSiMap_v9.pdf")'
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TGraph.h>
#include <TMath.h>
#include <TSystem.h>
#include <vector>
#include <algorithm>
#include <TVector2.h>
#include <string>
#include <cstdio>

namespace
{
  const int kSeedLvl = 2;  // h_etaPhi_si z bin 2 = crossing 0

  TH2D *seedMap(TFile *f, const char *name)
  {
    auto *h3 = (TH3D *) f->Get("h_etaPhi_si");
    h3->GetZaxis()->SetRange(kSeedLvl, kSeedLvl);
    auto *h = (TH2D *) h3->Project3D("yx");
    h->SetName(name);
    h->SetDirectory(nullptr);
    return h;
  }

  void normInEta(TH2D *h, double etaMax)
  {
    const int b1 = h->GetXaxis()->FindBin(-etaMax + 1e-6), b2 = h->GetXaxis()->FindBin(etaMax - 1e-6);
    h->Scale(1.0 / h->Integral(b1, b2, 1, h->GetNbinsY()));
  }

  // mean of map over cells within dR < R of (eta, phi), with phi wrap
  double coneMean(TH2D *m, double eta, double phi, double R = 0.4)
  {
    double s = 0;
    int n = 0;
    for (int i = 1; i <= m->GetNbinsX(); i++)
    {
      const double de = m->GetXaxis()->GetBinCenter(i) - eta;
      if (std::abs(de) > R) continue;
      for (int j = 1; j <= m->GetNbinsY(); j++)
      {
        const double dp = TVector2::Phi_mpi_pi(m->GetYaxis()->GetBinCenter(j) - phi);
        if (de * de + dp * dp > R * R) continue;
        s += m->GetBinContent(i, j);
        n++;
      }
    }
    return n ? s / n : 0;
  }

  void label(const char *t, double x = 0.12, double y = 0.93)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(0.04);
    l.DrawLatex(x, y, t);
  }
}  // namespace


void plotNoSiMap(const char *dataFile = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v9_noSiMap/merged/data_Jet10MBD_ana581.root",
                 const char *simDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v8_fracTime/merged",
                 const char *outPdf = "noSiMap_v9.pdf")
{
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadRightMargin(0.14);

  auto *fd = TFile::Open(dataFile);
  auto *hJ = (TH3D *) fd->Get("h_jetEtaPhi_si");
  if (!hJ) { printf("no h_jetEtaPhi_si in %s\n", dataFile); return; }

  // jet maps per class, rebinned to 0.1 x 2pi/32
  TH2D *jm[4];
  const char *cls[4] = {"no Si seed, 15-20 GeV", "with Si seed, 15-20 GeV", "no Si seed, #geq 20 GeV", "with Si seed, #geq 20 GeV"};
  for (int c = 0; c < 4; c++)
  {
    hJ->GetZaxis()->SetRange(c + 1, c + 1);
    jm[c] = (TH2D *) hJ->Project3D("yx");
    jm[c]->SetName(Form("jm%d", c));
    jm[c]->SetDirectory(nullptr);
    jm[c]->Rebin2D(2, 2);
    jm[c]->SetTitle(Form("data jets: %s;#eta;#phi", cls[c]));
  }
  TH2D *fr[2];
  for (int k = 0; k < 2; k++)
  {
    auto *tot = (TH2D *) jm[2 * k]->Clone(Form("tot%d", k));
    tot->Add(jm[2 * k + 1]);
    fr[k] = (TH2D *) jm[2 * k]->Clone(Form("fr%d", k));
    fr[k]->Divide(jm[2 * k], tot, 1, 1, "B");
    fr[k]->SetTitle(Form("fraction of jets with no xing-0 Si seed, %s;#eta;#phi", k ? "p_{T} #geq 20 GeV" : "15-20 GeV"));
    fr[k]->SetMinimum(0);
    fr[k]->SetMaximum(k ? 0.6 : 0.8);
  }

  // Si-seed density: data vs stitched sim (shape only, |eta| < 1.1)
  TH2D *sd = seedMap(fd, "seedData");
  TH2D *ss = nullptr;
  for (int pt : {12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", simDir, pt));
    auto *h = seedMap(f, Form("seedSim%d", pt));
    const double N = ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    h->Scale(1.0 / N);
    if (!ss) { ss = (TH2D *) h->Clone("seedSim"); ss->SetDirectory(nullptr); }
    else ss->Add(h);
    f->Close();
  }
  for (auto *h : {sd, ss}) { h->RebinY(2); normInEta(h, 1.1); }
  auto *sr = (TH2D *) sd->Clone("seedRatio");
  sr->Divide(ss);
  sr->SetTitle("xing-0 Si-seed density, data / sim (shape, |#eta|<1.1);#eta;#phi");
  sr->GetXaxis()->SetRangeUser(-1.1, 1.1);
  sr->SetMinimum(0);
  sr->SetMaximum(2);
  sd->SetTitle("data xing-0 Si-seed density (normalized);#eta;#phi");
  sd->GetXaxis()->SetRangeUser(-1.1, 1.1);
  ss->SetTitle("sim xing-0 Si-seed density (normalized);#eta;#phi");
  ss->GetXaxis()->SetRangeUser(-1.1, 1.1);

  // per-jet-cell: cone-averaged seed ratio vs no-Si fraction
  TH2D *sc = new TH2D("sc", "15-20 GeV jets, per (#eta,#phi) cell;cone-averaged Si-seed density data/sim;fraction with no Si seed", 40, 0, 2, 40, 0, 1);
  TH1D *fVsR[2], *nVsR[2][2];
  for (int k = 0; k < 2; k++)
  {
    for (int s = 0; s < 2; s++)
      nVsR[k][s] = new TH1D(Form("nVsR%d%d", k, s), "", 8, 0, 1.6);
    fVsR[k] = new TH1D(Form("fVsR%d", k), ";cone-averaged xing-0 Si-seed density, data/sim;fraction of jets with no Si seed", 8, 0, 1.6);
  }
  struct Cell { double eta, phi, f, n, r; };
  std::vector<Cell> cells;
  for (int i = 1; i <= jm[0]->GetNbinsX(); i++)
    for (int j = 1; j <= jm[0]->GetNbinsY(); j++)
    {
      const double eta = jm[0]->GetXaxis()->GetBinCenter(i), phi = jm[0]->GetYaxis()->GetBinCenter(j);
      const double r = coneMean(sr, eta, phi);
      for (int k = 0; k < 2; k++)
        for (int s = 0; s < 2; s++)
          nVsR[k][s]->Fill(std::min(r, 1.59), jm[2 * k + s]->GetBinContent(i, j));
      const double n0 = jm[0]->GetBinContent(i, j), n1 = jm[1]->GetBinContent(i, j);
      if (n0 + n1 < 5) continue;
      sc->Fill(r, n0 / (n0 + n1), n0 + n1);
      cells.push_back({eta, phi, n0 / (n0 + n1), n0 + n1, r});
    }
  for (int k = 0; k < 2; k++)
  {
    auto *tot = (TH1D *) nVsR[k][0]->Clone();
    tot->Add(nVsR[k][1]);
    fVsR[k]->Divide(nVsR[k][0], tot, 1, 1, "B");
  }

  // phi projections for |eta| < 0.7 (jets) and seeds in |eta| < 1.1
  TH1D *fPhi[2];
  for (int k = 0; k < 2; k++)
  {
    auto *a = jm[2 * k]->ProjectionY(Form("a%d", k));
    auto *b = jm[2 * k + 1]->ProjectionY(Form("b%d", k));
    b->Add(a);
    fPhi[k] = (TH1D *) a->Clone(Form("fPhi%d", k));
    fPhi[k]->Divide(a, b, 1, 1, "B");
  }
  TH1D *fEta[2];
  for (int k = 0; k < 2; k++)
  {
    auto *a = jm[2 * k]->ProjectionX(Form("ae%d", k));
    auto *b = jm[2 * k + 1]->ProjectionX(Form("be%d", k));
    b->Add(a);
    fEta[k] = (TH1D *) a->Clone(Form("fEta%d", k));
    fEta[k]->Divide(a, b, 1, 1, "B");
  }
  const int e1 = sd->GetXaxis()->FindBin(-1.099), e2 = sd->GetXaxis()->FindBin(1.099);
  auto *sdPhi = sd->ProjectionY("sdPhi", e1, e2);
  auto *ssPhi = ss->ProjectionY("ssPhi", e1, e2);
  auto *srPhi = (TH1D *) sdPhi->Clone("srPhi");
  srPhi->Divide(ssPhi);

  // ---------------- draw
  TCanvas c("c", "", 1200, 900);
  c.Print(Form("%s[", outPdf));

  c.Clear(); c.Divide(2, 2);
  for (int k = 0; k < 4; k++) { c.cd(k + 1); jm[k]->Draw("colz"); }
  c.Print(outPdf);

  c.Clear(); c.Divide(2, 2);
  c.cd(1); fr[0]->Draw("colz");
  c.cd(2); fr[1]->Draw("colz");
  c.cd(3); sr->Draw("colz");
  c.cd(4);
  for (int k = 0; k < 2; k++)
  {
    fPhi[k]->SetLineColor(k ? kBlue : kRed); fPhi[k]->SetMarkerColor(k ? kBlue : kRed); fPhi[k]->SetMarkerStyle(20);
  }
  fPhi[0]->SetTitle(";#phi;fraction with no Si seed  /  seed density data/sim");
  fPhi[0]->SetMinimum(0); fPhi[0]->SetMaximum(1.6);
  fPhi[0]->Draw("e");
  fPhi[1]->Draw("e same");
  srPhi->SetLineColor(kBlack); srPhi->SetLineWidth(2);
  srPhi->Draw("hist same");
  {
    TLegend l(0.15, 0.72, 0.6, 0.89);
    l.AddEntry(fPhi[0], "no-Si fraction, jets 15-20 GeV", "pe");
    l.AddEntry(fPhi[1], "no-Si fraction, jets #geq 20 GeV", "pe");
    l.AddEntry(srPhi, "Si-seed density data/sim, |#eta|<1.1", "l");
    l.DrawClone();
  }
  c.Print(outPdf);

  c.Clear(); c.Divide(2, 2);
  c.cd(1); sd->Draw("colz");
  c.cd(2); ss->Draw("colz");
  c.cd(3);
  for (int k = 0; k < 2; k++)
  {
    fEta[k]->SetLineColor(k ? kBlue : kRed); fEta[k]->SetMarkerColor(k ? kBlue : kRed); fEta[k]->SetMarkerStyle(20);
  }
  fEta[0]->SetTitle(";jet #eta;fraction with no Si seed");
  fEta[0]->SetMinimum(0); fEta[0]->SetMaximum(0.6);
  fEta[0]->Draw("e"); fEta[1]->Draw("e same");
  c.cd(4);
  for (int k = 0; k < 2; k++)
  {
    fVsR[k]->SetLineColor(k ? kBlue : kRed); fVsR[k]->SetMarkerColor(k ? kBlue : kRed); fVsR[k]->SetMarkerStyle(20);
  }
  fVsR[0]->SetMinimum(0); fVsR[0]->SetMaximum(1);
  fVsR[0]->Draw("e"); fVsR[1]->Draw("e same");
  c.Print(outPdf);

  c.Clear(); c.Divide(1, 1); c.cd(1);
  sc->Draw("colz");
  c.Print(outPdf);
  c.Print(Form("%s]", outPdf));

  // ---------------- numbers
  for (int k = 0; k < 2; k++)
  {
    const double n0 = jm[2 * k]->Integral(), n1 = jm[2 * k + 1]->Integral();
    printf("%s: jets %.0f, no-Si fraction %.3f\n", k ? ">=20 GeV" : "15-20 GeV", n0 + n1, n0 / (n0 + n1));
    for (int b = 1; b <= fVsR[k]->GetNbinsX(); b++)
      printf("   seed ratio %.1f-%.1f: jets %6.0f  no-Si frac %.3f +- %.3f\n", fVsR[k]->GetXaxis()->GetBinLowEdge(b), fVsR[k]->GetXaxis()->GetBinUpEdge(b),
             nVsR[k][0]->GetBinContent(b) + nVsR[k][1]->GetBinContent(b), fVsR[k]->GetBinContent(b), fVsR[k]->GetBinError(b));
  }
  std::sort(cells.begin(), cells.end(), [](const Cell &a, const Cell &b) { return a.f > b.f; });
  printf("highest no-Si cells (15-20 GeV, >=5 jets):\n");
  for (size_t i = 0; i < std::min<size_t>(15, cells.size()); i++)
    printf("  eta %+.2f phi %+.2f  frac %.2f  n %.0f  coneSeedRatio %.2f\n", cells[i].eta, cells[i].phi, cells[i].f, cells[i].n, cells[i].r);
  // phi profile of seed ratio, lowest bins
  printf("Si-seed data/sim vs phi (|eta|<1.1), bins below 0.7:\n");
  for (int b = 1; b <= srPhi->GetNbinsX(); b++)
    if (srPhi->GetBinContent(b) < 0.7)
      printf("  phi %+.2f  ratio %.2f\n", srPhi->GetBinCenter(b), srPhi->GetBinContent(b));
}
