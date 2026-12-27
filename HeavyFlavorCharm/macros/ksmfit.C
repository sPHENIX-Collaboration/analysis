// [hf-p007] ksmfit.C (user 2026-12-23 "plot K0S mean and sigma from data and embedding"): K0S mass mean and width versus K0S pT, eta and phi from the
// ksmslim histograms, summed over the low-rate and the high-rate runs. Fit per bin: Gaussian + quadratic, likelihood, 0.45-0.55 GeV, 1 MeV bins.
// Curves: data raw (stored track pT) and data corrected (NN momentum-scale map), low and high rate. An optional second list adds embedding
// histograms of the same format (tag "emb"; names h_raw_*), drawn as a fifth curve. Output ksmfit.txt, ksmfit.png.
// Usage: ksmfit.C+("list of ksmslim files", "outdir", "optional list of embedding files")
#include <TFile.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <fstream>
#include <set>
#include <string>
#include <cmath>
struct FR { double mu = 0, emu = 0, sg = 0, esg = 0, n = 0; bool ok = false; };
static FR fit1(TH1D* h) { FR r; r.n = h->Integral(h->FindBin(0.4801), h->FindBin(0.5149)); if (r.n < 300) return r; TF1 f("f", "gaus(0)+pol2(3)", 0.45, 0.55);
  const double b = std::max(1., 0.5 * (h->GetBinContent(h->FindBin(0.455)) + h->GetBinContent(h->FindBin(0.545)))); f.SetParameters(std::max(1., h->GetMaximum() - b), 0.4975, 0.006, b, 0, 0); f.SetParLimits(1, 0.485, 0.510); f.SetParLimits(2, 0.002, 0.020);
  h->Fit(&f, "LQRN0"); h->Fit(&f, "LQRN0"); r.mu = 1000 * f.GetParameter(1); r.emu = 1000 * f.GetParError(1); r.sg = 1000 * f.GetParameter(2); r.esg = 1000 * f.GetParError(2);
  r.ok = r.esg > 0 && r.sg > 2.05 && r.sg < 19.9 && f.GetParameter(0) > 3 * f.GetParError(0); return r; }
void ksmfit(const char* lst, const char* od, const char* emb = "") {
  const std::set<int> HI = {80878, 80879, 81556, 81558, 81575, 81576, 81577, 81600, 81601}; const char* VN[4] = {"pt", "eta", "phis", "phin"}; const char* KN[2] = {"raw", "corr"};
  const int NC = 5; TH2D* S[NC][4] = {}; const char* CN[NC] = {"data raw, low rate", "data raw, high rate", "data NN-corrected, low rate", "data NN-corrected, high rate", "embedding"}; int nf[3] = {0, 0, 0};
  auto add = [&](const char* fn, int isemb) { TFile F(fn); if (F.IsZombie()) return; auto* pr = (TParameter<Long64_t>*) F.Get("run"); const int g = isemb ? 2 : (pr && HI.count(pr->GetVal()) ? 1 : 0); nf[g]++;
    for (int k = 0; k < (isemb ? 1 : 2); k++) for (int v = 0; v < 4; v++) { TH2D* h = (TH2D*) F.Get(Form("h_%s_%s", KN[k], VN[v])); if (!h) continue; const int c = isemb ? 4 : 2 * k + g; if (!S[c][v]) { S[c][v] = (TH2D*) h->Clone(Form("s%d_%d", c, v)); S[c][v]->SetDirectory(nullptr); } else S[c][v]->Add(h); } };
  { std::ifstream in(lst); std::string f; while (in >> f) add(f.c_str(), 0); } if (emb[0]) { std::ifstream in(emb); std::string f; while (in >> f) add(f.c_str(), 1); }
  FILE* ft = fopen(Form("%s/ksmfit.txt", od), "w"); fprintf(ft, "KSF files: low %d high %d embedding %d\n", nf[0], nf[1], nf[2]);
  const double EPT[11] = {0.3, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 6}; const char* XT[4] = {"K^{0}_{S} p_{T} (GeV/c)", "K^{0}_{S} #eta", "K^{0}_{S} #phi, #eta < 0", "K^{0}_{S} #phi, #eta > 0"};
  const int col[NC] = {kBlue + 1, kRed + 1, kBlue + 1, kRed + 1, kGreen + 2}, mst[NC] = {24, 25, 20, 21, 33};
  TCanvas cv("cv", "", 2000, 950); cv.Divide(4, 2, 0.002, 0.002); TLegend* lg = new TLegend(0.30, 0.60, 0.97, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0);
  for (int v = 0; v < 4; v++) { TGraphErrors* gm[NC]; TGraphErrors* gs[NC];
    for (int c = 0; c < NC; c++) { gm[c] = new TGraphErrors; gs[c] = new TGraphErrors; if (!S[c][v]) continue;
      for (int b = 1; b <= S[c][v]->GetNbinsX(); b++) { TH1D* h = S[c][v]->ProjectionY("p", b, b); h->SetDirectory(nullptr); const FR r = fit1(h); delete h;
        const double x = v == 0 ? 0.5 * (EPT[b - 1] + EPT[b]) : S[c][v]->GetXaxis()->GetBinCenter(b), dx = (c - 2) * (v == 0 ? 0.012 : (v == 1 ? 0.012 : 0.03));
        fprintf(ft, "KSF %-5s %-30s bin %2d x %+.3f | N(+-17 MeV) %.0f | mu %.3f +- %.3f sigma %.3f +- %.3f MeV | %s\n", VN[v], CN[c], b, x, r.n, r.mu, r.emu, r.sg, r.esg, r.ok ? "ok" : "not used");
        if (!r.ok) continue; int i = gm[c]->GetN(); gm[c]->SetPoint(i, x + dx, r.mu); gm[c]->SetPointError(i, 0, r.emu); gs[c]->SetPoint(i, x + dx, r.sg); gs[c]->SetPointError(i, 0, r.esg); } }
    for (int row = 0; row < 2; row++) { cv.cd(4 * row + v + 1); gPad->SetLeftMargin(0.15); gPad->SetGridy(); const double x0 = v == 0 ? 0.2 : (v == 1 ? -1.2 : -3.3), x1 = v == 0 ? 6.1 : (v == 1 ? 1.2 : 3.3);
      TH1* fr = gPad->DrawFrame(x0, row ? 2 : 488, x1, row ? 16 : 506); fr->SetTitle(Form(";%s;%s", XT[v], row ? "K^{0}_{S} width (MeV)" : "K^{0}_{S} mass peak (MeV)")); fr->GetYaxis()->SetTitleOffset(1.5);
      if (!row) { TLine* l = new TLine(x0, 497.611, x1, 497.611); l->SetLineStyle(2); l->Draw(); }
      for (int c = 0; c < NC; c++) { TGraphErrors* g = row ? gs[c] : gm[c]; if (!g->GetN()) continue; g->SetMarkerStyle(mst[c]); g->SetMarkerColor(col[c]); g->SetLineColor(col[c]); g->SetMarkerSize(1.1); g->Draw("P same"); if (v == 0 && row == 1) lg->AddEntry(g, CN[c], "p"); }
      if (v == 0 && row == 1) lg->Draw(); } }
  cv.SaveAs(Form("%s/ksmfit.png", od)); fclose(ft); printf("KSMFIT DONE\n"); }
