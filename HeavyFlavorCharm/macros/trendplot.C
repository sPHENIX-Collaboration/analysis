// trendplot.C: per-run values against vertices per event by group, straight-line fit. Input lines "run group x y ey". Usage:
// trendplot.C+("table", "y-axis title", ymin, ymax, "l0;l1;l2;l3", "outbase")
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <vector>
void trendplot(const char* in, const char* yt, double y0, double y1, const char* labels, const char* ob) {
  std::vector<std::string> lab; { std::string s(labels), t; std::istringstream ss(s); while (std::getline(ss, t, ';')) lab.push_back(t); }
  std::vector<double> X[4], Y[4], E[4], xa, ya, ea; std::ifstream f(in); int r, g; double x, y, e;
  while (f >> r >> g >> x >> y >> e) { X[g].push_back(x); Y[g].push_back(y); E[g].push_back(e); xa.push_back(x); ya.push_back(y); ea.push_back(e); }
  TGraphErrors ga(xa.size(), xa.data(), ya.data(), nullptr, ea.data()); TF1 p("p", "pol1", 0, 24); ga.Fit(&p, "Q0");
  TCanvas cv("cv", "", 800, 600); cv.SetLeftMargin(0.13); cv.SetBottomMargin(0.12); const int col[4] = {kGreen + 2, kBlue, kRed, kGray + 2}, mk[4] = {21, 20, 20, 24};
  TLegend lg(0.55, 0.70, 0.89, 0.89); lg.SetBorderSize(0); bool first = true;
  for (int k = 0; k < 4; k++) { if (X[k].empty()) continue; auto* gg = new TGraphErrors(X[k].size(), X[k].data(), Y[k].data(), nullptr, E[k].data()); gg->SetMarkerStyle(mk[k]); gg->SetMarkerColor(col[k]); gg->SetLineColor(col[k]);
    if (first) { gg->SetTitle(Form(";vertices per event;%s", yt)); gg->GetXaxis()->SetLimits(0, 24); gg->SetMinimum(y0); gg->SetMaximum(y1); gg->Draw("AP"); first = false; } else gg->Draw("P same");
    lg.AddEntry(gg, k < (int) lab.size() ? lab[k].c_str() : Form("group %d", k), "p"); }
  p.SetLineStyle(2); p.SetLineColor(kBlack); p.Draw("same"); lg.Draw();
  TLatex t; t.SetNDC(); t.SetTextSize(0.035); t.DrawLatex(0.16, 0.17, Form("linear fit: slope %.4f #pm %.4f, #chi^{2}/ndf = %.1f/%d", p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF()));
  cv.SaveAs(Form("%s.pdf", ob)); cv.SaveAs(Form("%s.png", ob)); printf("TRENDPLOT %s slope %.5f %.5f chi2 %.2f ndf %d\n", ob, p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF()); }
