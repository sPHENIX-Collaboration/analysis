// trendplot2.C: trendplot.C plus embedding points drawn on top. Data input lines "run group x y ey"; embedding input lines
// "set x y ey" (set 0 / 1, labels in the 7th argument separated by ';'), drawn as open markers joined by a line.
// Usage: trendplot2.C+("data", "y title", ymin, ymax, "l0;l1;l2;l3", "emb", "e0;e1", "outbase")
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <vector>
static std::vector<std::string> split(const char* c) { std::vector<std::string> v; std::string s(c), t; std::istringstream ss(s); while (std::getline(ss, t, ';')) v.push_back(t); return v; }
void trendplot2(const char* in, const char* yt, double y0, double y1, const char* labels, const char* emb, const char* elab, const char* ob) {
  auto lab = split(labels), el = split(elab);
  std::vector<double> X[4], Y[4], E[4], xa, ya, ea; { std::ifstream f(in); int r, g; double x, y, e; while (f >> r >> g >> x >> y >> e) { X[g].push_back(x); Y[g].push_back(y); E[g].push_back(e); xa.push_back(x); ya.push_back(y); ea.push_back(e); } }
  std::vector<double> EX[2], EY[2], EE[2]; { std::ifstream f(emb); int s; double x, y, e; while (f >> s >> x >> y >> e) { EX[s].push_back(x); EY[s].push_back(y); EE[s].push_back(e); } }
  TGraphErrors ga(xa.size(), xa.data(), ya.data(), nullptr, ea.data()); TF1 p("p", "pol1", 0, 24); ga.Fit(&p, "Q0");
  TCanvas cv("cv", "", 800, 600); cv.SetLeftMargin(0.13); cv.SetBottomMargin(0.12); const int col[4] = {kGreen + 2, kBlue, kRed, kGray + 2}, mk[4] = {21, 20, 20, 24};
  TLegend lg(0.50, 0.62, 0.89, 0.89); lg.SetBorderSize(0); lg.SetTextSize(0.03); bool first = true;
  for (int k = 0; k < 4; k++) { if (X[k].empty()) continue; auto* gg = new TGraphErrors(X[k].size(), X[k].data(), Y[k].data(), nullptr, E[k].data()); gg->SetMarkerStyle(mk[k]); gg->SetMarkerColor(col[k]); gg->SetLineColor(col[k]);
    if (first) { gg->SetTitle(Form(";vertices per event;%s", yt)); gg->GetXaxis()->SetLimits(0, 24); gg->SetMinimum(y0); gg->SetMaximum(y1); gg->Draw("AP"); first = false; } else gg->Draw("P same");
    lg.AddEntry(gg, k < (int) lab.size() ? lab[k].c_str() : Form("group %d", k), "p"); }
  p.SetLineStyle(2); p.SetLineColor(kBlack); p.Draw("same"); lg.AddEntry(&p, "linear fit to data", "l");
  const int ec[2] = {kMagenta + 1, kOrange + 7}, em[2] = {25, 26};
  for (int s = 0; s < 2; s++) { if (EX[s].empty()) continue; auto* ge = new TGraphErrors(EX[s].size(), EX[s].data(), EY[s].data(), nullptr, EE[s].data()); ge->SetMarkerStyle(em[s]); ge->SetMarkerSize(1.8); ge->SetMarkerColor(ec[s]); ge->SetLineColor(ec[s]); ge->SetLineWidth(2); ge->Draw("LP same");
    lg.AddEntry(ge, s < (int) el.size() ? el[s].c_str() : Form("embedding %d", s), "lp"); }
  lg.Draw(); TLatex t; t.SetNDC(); t.SetTextSize(0.033); t.DrawLatex(0.16, 0.17, Form("data linear fit: slope %.3f #pm %.3f, #chi^{2}/ndf = %.0f/%d", p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF()));
  cv.SaveAs(Form("%s.pdf", ob)); cv.SaveAs(Form("%s.png", ob)); printf("TRENDPLOT2 %s slope %.5f %.5f chi2 %.2f ndf %d\n", ob, p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF()); }
