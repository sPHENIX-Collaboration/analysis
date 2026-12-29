// [hf-v2x] dp9trend.C (2026-12-29, user: per-run yield against vertices per event as a candidate figure): D+- yield per single-vertex-crossing
// vertex of each run (a dp9.txt: fits with mean and width fixed to the all-run fit of the same file) against the vertices per event of the run,
// with a straight-line fit (TGraphErrors, chi2) and the weighted means in bins of vertices per event. Runs are drawn by group (file "run group"
// with groups 0..3, labels in the 3rd argument separated by ';'). Usage: dp9trend.C+("dp9.txt", "groups.txt", "l0;l1;l2;l3", "outdir")
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TLatex.h>
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <cmath>
void dp9trend(const char* in, const char* grp, const char* labels, const char* od) {
  std::map<int, int> G; { std::ifstream f(grp); int r, g; while (f >> r >> g) G[r] = g; }
  std::vector<std::string> lab; { std::string s(labels), t; std::istringstream ss(s); while (std::getline(ss, t, ';')) lab.push_back(t); }
  std::ifstream f(in); std::string l; std::vector<double> X[4], Yv[4], E[4], xa, ya, ea; FILE* ft = fopen(Form("%s/dp9trend.txt", od), "w");
  while (std::getline(f, l)) { if (l.empty() || l[0] < '0' || l[0] > '9') continue; for (auto& c : l) if (c == '|') c = ' ';
    std::istringstream s(l); int r; double ev, nv, nv1, ent, N, eN, Yy, eY; s >> r >> ev >> nv >> nv1 >> ent >> N >> eN >> Yy >> eY; if (eY <= 0 || !G.count(r)) continue;
    const int g = G[r]; X[g].push_back(nv); Yv[g].push_back(Yy); E[g].push_back(eY); xa.push_back(nv); ya.push_back(Yy); ea.push_back(eY);
    fprintf(ft, "TRR %d group %d | events %.0f | nvx/evt %.3f nvx1/evt %.3f | entries %.0f | N %.1f %.1f | yield %.2f %.2f\n", r, g, ev, nv, nv1, ent, N, eN, Yy, eY); }
  TGraphErrors ga(xa.size(), xa.data(), ya.data(), nullptr, ea.data()); TF1 p("p", "pol1", 0, 30); ga.Fit(&p, "Q0");
  fprintf(ft, "TRF runs %zu | yield = a + b * (vertices per event) | a %.2f +- %.2f b %.3f +- %.3f | chi2/ndf %.1f/%d | prob %.3f | yield(5) %.1f yield(20) %.1f\n", xa.size(), p.GetParameter(0), p.GetParError(0), p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF(), p.GetProb(), p.Eval(5), p.Eval(20));
  TF1 c0("c0", "pol0", 0, 30); ga.Fit(&c0, "Q0"); fprintf(ft, "TRC constant %.2f +- %.2f | chi2/ndf %.1f/%d | prob %.2g\n", c0.GetParameter(0), c0.GetParError(0), c0.GetChisquare(), c0.GetNDF(), c0.GetProb());
  const double B[6] = {4, 7, 10, 13, 17, 23};
  for (int b = 0; b < 5; b++) { double sw = 0, sx = 0, sv = 0; int n = 0; for (size_t i = 0; i < xa.size(); i++) if (xa[i] >= B[b] && xa[i] < B[b + 1]) { const double w = 1 / (ea[i] * ea[i]); sw += w; sx += w * ya[i]; sv += w * xa[i]; n++; }
    if (sw > 0) fprintf(ft, "TRB vertices per event %.0f-%.0f | runs %d | mean vertices per event %.2f | yield %.2f +- %.2f\n", B[b], B[b + 1], n, sv / sw, sx / sw, 1 / sqrt(sw)); }
  TCanvas cv("cv", "", 800, 600); cv.SetLeftMargin(0.12); cv.SetBottomMargin(0.12);
  TGraphErrors* gg[4]; const int col[4] = {kGreen + 2, kBlue, kRed, kGray + 2}, mk[4] = {21, 20, 20, 24}; TLegend lg(0.55, 0.68, 0.89, 0.89); lg.SetBorderSize(0);
  bool first = true;
  for (int g = 0; g < 4; g++) { if (X[g].empty()) continue; gg[g] = new TGraphErrors(X[g].size(), X[g].data(), Yv[g].data(), nullptr, E[g].data()); gg[g]->SetMarkerStyle(mk[g]); gg[g]->SetMarkerColor(col[g]); gg[g]->SetLineColor(col[g]);
    if (first) { gg[g]->SetTitle(";vertices per event;D^{#pm} yield per single-vertex-crossing vertex (10^{-8})"); gg[g]->GetXaxis()->SetLimits(0, 24); gg[g]->SetMinimum(0); gg[g]->SetMaximum(180); gg[g]->Draw("AP"); first = false; }
    else gg[g]->Draw("P same");
    lg.AddEntry(gg[g], g < (int) lab.size() ? lab[g].c_str() : Form("group %d", g), "p"); }
  p.SetLineColor(kBlack); p.SetLineStyle(2); p.SetRange(0, 24); p.Draw("same"); lg.Draw();
  TLatex t; t.SetNDC(); t.SetTextSize(0.035); t.DrawLatex(0.15, 0.20, Form("linear fit: slope %.2f #pm %.2f, #chi^{2}/ndf = %.1f/%d", p.GetParameter(1), p.GetParError(1), p.GetChisquare(), p.GetNDF()));
  cv.SaveAs(Form("%s/dp9trend.pdf", od)); cv.SaveAs(Form("%s/dp9trend.png", od)); fclose(ft); printf("DP9TREND DONE\n"); }
