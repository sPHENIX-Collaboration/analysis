// trendplot3.C (2026-12-29): trendplot2.C with each embedding set fitted by a straight line (solid line in the set's colour) and the fit
// results written on the figure: slope +- error, chi2/ndf and y(20)/y(5) for the data and each embedding set. Embedding input lines "set x y ey";
// set 1 is drawn shifted by +dx1 in x for visibility (the input x of set 1 includes that shift; the fit uses x - dx1).
// Usage: trendplot3.C+("data", "y title", ymin, ymax, "l0;l1;l2;l3", "emb", "e0;e1", dx1, "outbase")
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <vector>
static std::vector<std::string> split3(const char* c) { std::vector<std::string> v; std::string s(c), t; std::istringstream ss(s); while (std::getline(ss, t, ';')) v.push_back(t); return v; }
void trendplot3(const char* in, const char* yt, double y0, double y1, const char* labels, const char* emb, const char* elab, double dx1, const char* ob) {
  auto lab = split3(labels), el = split3(elab);
  std::vector<double> X[4], Y[4], E[4], xa, ya, ea; { std::ifstream f(in); int r, g; double x, y, e; while (f >> r >> g >> x >> y >> e) { X[g].push_back(x); Y[g].push_back(y); E[g].push_back(e); xa.push_back(x); ya.push_back(y); ea.push_back(e); } }
  std::vector<double> EX[2], EY[2], EE[2]; { std::ifstream f(emb); int s; double x, y, e; while (f >> s >> x >> y >> e) { EX[s].push_back(x); EY[s].push_back(y); EE[s].push_back(e); } }
  TGraphErrors ga(xa.size(), xa.data(), ya.data(), nullptr, ea.data()); TF1 p("p", "pol1", 0, 24); ga.Fit(&p, "Q0");
  TCanvas cv("cv", "", 800, 640); cv.SetLeftMargin(0.13); cv.SetBottomMargin(0.12); const int col[4] = {kGreen + 2, kBlue, kRed, kGray + 2}, mk[4] = {21, 20, 20, 24};
  TLegend lg(0.47, 0.64, 0.89, 0.89); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.027); bool first = true;
  for (int k = 0; k < 4; k++) { if (X[k].empty()) continue; auto* gg = new TGraphErrors(X[k].size(), X[k].data(), Y[k].data(), nullptr, E[k].data()); gg->SetMarkerStyle(mk[k]); gg->SetMarkerColor(col[k]); gg->SetLineColor(col[k]);
    if (first) { gg->SetTitle(Form(";vertices per event;%s", yt)); gg->GetXaxis()->SetLimits(0, 24); gg->SetMinimum(y0); gg->SetMaximum(y1); gg->Draw("AP"); first = false; } else gg->Draw("P same");
    lg.AddEntry(gg, k < (int) lab.size() ? lab[k].c_str() : Form("group %d", k), "p"); }
  p.SetLineStyle(2); p.SetLineColor(kBlack); p.Draw("same"); lg.AddEntry(&p, "linear fit to data", "l");
  const int ec[2] = {kMagenta + 1, kOrange + 7}, em[2] = {25, 26}; TF1* fe[2] = {nullptr, nullptr};
  for (int s = 0; s < 2; s++) { if (EX[s].empty()) continue; const double dx = s == 1 ? dx1 : 0;
    std::vector<double> xf; for (double x : EX[s]) xf.push_back(x - dx); TGraphErrors gf(xf.size(), xf.data(), EY[s].data(), nullptr, EE[s].data());
    fe[s] = new TF1(Form("fe%d", s), "pol1", 0, 24); gf.Fit(fe[s], "Q0");
    auto* ge = new TGraphErrors(EX[s].size(), EX[s].data(), EY[s].data(), nullptr, EE[s].data()); ge->SetMarkerStyle(em[s]); ge->SetMarkerSize(1.8); ge->SetMarkerColor(ec[s]); ge->SetLineColor(ec[s]); ge->SetLineWidth(2); ge->Draw("P same");
    TF1* fd = new TF1(Form("fd%d", s), "pol1", 0 + dx, 24); fd->SetParameters(fe[s]->GetParameter(0) - fe[s]->GetParameter(1) * dx, fe[s]->GetParameter(1)); fd->SetLineColor(ec[s]); fd->SetLineWidth(2); fd->Draw("same");
    lg.AddEntry(ge, s < (int) el.size() ? el[s].c_str() : Form("embedding %d", s), "lp"); }
  lg.Draw(); TLatex t; t.SetNDC(); t.SetTextSize(0.029);
  auto r205 = [](TF1* f) { return (f->GetParameter(0) + 20 * f->GetParameter(1)) / (f->GetParameter(0) + 5 * f->GetParameter(1)); };
  t.SetTextColor(kBlack); t.DrawLatex(0.16, 0.25, Form("data: slope %.3f #pm %.3f, #chi^{2}/ndf = %.0f/%d, y(20)/y(5) = %.3f", p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF(), r205(&p)));
  for (int s = 0; s < 2; s++) if (fe[s]) { t.SetTextColor(ec[s]); t.DrawLatex(0.16, 0.20 - 0.05 * s, Form("%s: slope %.3f #pm %.3f, #chi^{2}/ndf = %.1f/%d, y(20)/y(5) = %.3f", s == 0 ? "PYTHIA + K^{0}_{S}" : "single K^{0}_{S}",
      fe[s]->GetParameter(1), fe[s]->GetParError(1), fe[s]->GetChisquare(), fe[s]->GetNDF(), r205(fe[s])));
    printf("TRENDPLOT3 emb %d a %.4f +- %.4f b %.5f +- %.5f chi2 %.2f ndf %d y20/y5 %.4f\n", s, fe[s]->GetParameter(0), fe[s]->GetParError(0), fe[s]->GetParameter(1), fe[s]->GetParError(1), fe[s]->GetChisquare(), fe[s]->GetNDF(), r205(fe[s])); }
  cv.SaveAs(Form("%s.pdf", ob)); cv.SaveAs(Form("%s.png", ob)); printf("TRENDPLOT3 %s data a %.4f b %.5f +- %.5f chi2 %.2f ndf %d y20/y5 %.4f\n", ob, p.GetParameter(0), p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF(), r205(&p)); }
