// [hf-p007] dp9plot.C: D+- yield per single-vertex-crossing vertex (dp9.txt, mu/sigma-fixed fits) vs rate (vertices per event) and vs run
void dp9plot(const char* in, const char* out) {
  std::ifstream f(in); std::string l; std::vector<int> run; std::vector<double> v, v1, y, e;
  while (std::getline(f, l)) { if (l.empty() || l[0] < '0' || l[0] > '9') continue; for (auto& c : l) if (c == '|') c = ' ';
    std::istringstream s(l); int r; double ev, nv, nv1, ent, N, eN, Y, eY; s >> r >> ev >> nv >> nv1 >> ent >> N >> eN >> Y >> eY; if (Y <= 0) continue;
    run.push_back(r); v.push_back(nv); v1.push_back(nv1); y.push_back(Y); e.push_back(eY); }
  const int n = run.size(); gStyle->SetOptStat(0); gStyle->SetOptFit(0);
  TCanvas c("c", "", 2400, 650); c.Divide(3, 1);
  // (a) vs rate
  c.cd(1); gPad->SetLeftMargin(0.12); gPad->SetGridy();
  TGraphErrors* g1 = new TGraphErrors(), *g2 = new TGraphErrors();
  for (int i = 0; i < n; i++) { TGraphErrors* g = run[i] < 81000 ? g1 : g2; int k = g->GetN(); g->SetPoint(k, v[i], y[i]); g->SetPointError(k, 0, e[i]); }
  TH1F* fr = gPad->DrawFrame(5, 0, 24, 280); fr->SetTitle("D^{#pm} yield per vertex vs rate (p007, X. Dong KFP, #mu/#sigma fixed);vertices per event (bc 1-359, #geq2 trk, |z|<10);D^{#pm} / single-vertex-crossing vertex (#times10^{-8})");
  g1->SetMarkerStyle(20); g1->SetMarkerColor(kBlue + 1); g1->SetLineColor(kBlue + 1); g2->SetMarkerStyle(21); g2->SetMarkerColor(kRed + 1); g2->SetLineColor(kRed + 1);
  TGraphErrors all; for (int i = 0; i < n; i++) { all.SetPoint(i, v[i], y[i]); all.SetPointError(i, 0, e[i]); }
  TF1 p1("p1", "pol1", 5, 24); all.Fit(&p1, "Q0"); p1.SetLineColor(kGray + 2); p1.SetLineStyle(2); p1.Draw("same");
  TF1 p0("p0", "pol0", 5, 24); all.Fit(&p0, "Q0"); p0.SetLineColor(kGreen + 2); p0.SetLineStyle(3); p0.Draw("same");
  g1->Draw("P same"); g2->Draw("P same");
  TLegend L(0.14, 0.70, 0.66, 0.89); L.SetBorderSize(0); L.AddEntry(g1, "runs 80866-80915", "p"); L.AddEntry(g2, "runs 81556-81609", "p");
  L.AddEntry(&p0, Form("const %.1f #pm %.1f, #chi^{2}/ndf %.1f/%d", p0.GetParameter(0), p0.GetParError(0), p0.GetChisquare(), p0.GetNDF()), "l");
  L.AddEntry(&p1, Form("linear: slope %.2f #pm %.2f, #chi^{2}/ndf %.1f/%d", p1.GetParameter(1), p1.GetParError(1), p1.GetChisquare(), p1.GetNDF()), "l"); L.Draw();
  // (b) vs run: per single-vertex-crossing vertex and per all vertices (Y * nvx1/nvx)
  c.cd(2); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.16); gPad->SetGridy();
  TH1F* h = new TH1F("h", "D^{#pm} yield per vertex vs run;;D^{#pm} / vertex (#times10^{-8})", n, 0, n);
  TGraphErrors* gb = new TGraphErrors(), *gr = new TGraphErrors();
  TGraphErrors ga1, ga2;
  for (int i = 0; i < n; i++) { h->GetXaxis()->SetBinLabel(i + 1, Form("%d", run[i])); gb->SetPoint(i, i + 0.4, y[i]); gb->SetPointError(i, 0, e[i]);
    const double f1 = v1[i] / v[i]; gr->SetPoint(i, i + 0.6, y[i] * f1); gr->SetPointError(i, 0, e[i] * f1); ga1.SetPoint(i, v[i], y[i]); ga1.SetPointError(i, 0, e[i]); ga2.SetPoint(i, v[i], y[i] * f1); ga2.SetPointError(i, 0, e[i] * f1); }
  TF1 c1("c1", "pol0", 0, 30), c2("c2", "pol0", 0, 30); ga1.Fit(&c1, "Q0"); ga2.Fit(&c2, "Q0");
  h->GetXaxis()->LabelsOption("v"); h->GetXaxis()->SetLabelSize(0.035); h->SetMinimum(0); h->SetMaximum(280); h->Draw("AXIS");
  gb->SetMarkerStyle(20); gb->SetMarkerColor(kBlack); gr->SetMarkerStyle(25); gr->SetMarkerColor(kAzure + 2); gr->SetLineColor(kAzure + 2);
  TLine ln(0, c1.GetParameter(0), n, c1.GetParameter(0)); ln.SetLineStyle(3); ln.Draw(); TLine ln2(0, c2.GetParameter(0), n, c2.GetParameter(0)); ln2.SetLineStyle(3); ln2.SetLineColor(kAzure + 2); ln2.Draw();
  gb->Draw("P same"); gr->Draw("P same");
  for (int i = 0; i < n; i++) if (v[i] >= 17) { TBox* bx = new TBox(i, 0, i + 1, 280); bx->SetFillColorAlpha(kRed, 0.08); bx->Draw(); }
  TLegend L2(0.14, 0.76, 0.88, 0.89); L2.SetBorderSize(0);
  L2.AddEntry(gb, Form("per single-vertex-crossing vertex (const %.1f #pm %.1f, #chi^{2}/ndf %.0f/%d)", c1.GetParameter(0), c1.GetParError(0), c1.GetChisquare(), c1.GetNDF()), "p");
  L2.AddEntry(gr, Form("per vertex, all vertices (const %.1f #pm %.1f, #chi^{2}/ndf %.0f/%d)", c2.GetParameter(0), c2.GetParError(0), c2.GetChisquare(), c2.GetNDF()), "p");
  TBox lb(0, 0, 1, 1); lb.SetFillColorAlpha(kRed, 0.15); L2.AddEntry(&lb, "shaded: #geq 17 vertices / event", "f"); L2.Draw();
  // (c) vertices per event vs run
  c.cd(3); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.16); gPad->SetGridy();
  TH1F* hv = new TH1F("hv", "vertices per event vs run;;vertices per event", n, 0, n);
  TGraph* ga = new TGraph(), *g1v = new TGraph();
  for (int i = 0; i < n; i++) { hv->GetXaxis()->SetBinLabel(i + 1, Form("%d", run[i])); ga->SetPoint(i, i + 0.5, v[i]); g1v->SetPoint(i, i + 0.5, v1[i]); }
  hv->GetXaxis()->LabelsOption("v"); hv->GetXaxis()->SetLabelSize(0.035); hv->SetMinimum(0); hv->SetMaximum(32); hv->Draw("AXIS");
  TLine l17(0, 17, n, 17); l17.SetLineColor(kRed + 1); l17.SetLineStyle(2); l17.Draw();
  ga->SetMarkerStyle(20); g1v->SetMarkerStyle(25); g1v->SetMarkerColor(kAzure + 2); ga->Draw("P same"); g1v->Draw("P same");
  TLegend L3(0.14, 0.78, 0.88, 0.89); L3.SetBorderSize(0); L3.AddEntry(ga, "all vertices (bc 1-359, #geq2 trk, |z|<10) / event", "p");
  L3.AddEntry(g1v, "vertices in single-vertex crossings / event (denominator)", "p"); L3.AddEntry(&l17, "17 / event", "l"); L3.Draw();
  c.SaveAs(out); TString p = out; p.ReplaceAll(".png", ".pdf"); c.SaveAs(p); }
