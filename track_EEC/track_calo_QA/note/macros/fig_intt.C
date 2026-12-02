// fig_intt.C: INTT behaviour of crossing-0 tracks (pT > 0.5 GeV) from the lead vertex, all selected events (trackCaloQA
// v18, event-level section C histograms, as macros/plotV18.C s18Trk).
//   root -l -b -q 'fig_intt.C+'
// h18_trkCat (x = track pT, y = category): 0 crossing-0 lead-vertex tracks, 2 Si seed own crossing != 0, 4 DCA ok,
// 5 DCA ok and n_INTT >= 1. h18_trkRun: the same categories per run (data). h18_trkMap: (eta, phi, category).
// Sim = PYTHIA8 jet10-50 + MB (full Detroit MB with the raw-jet pre-filter), sum_s h_s / N_s, N_s = h_sampleNorm bin 1.
// (a) fraction with Si seed own crossing != 0 vs track pT, data and sim.
// (b) the same fraction per run (data; runs with >= 2000 tracks).
// (c) P(n_INTT >= 1 | crossing 0, lead vertex, DCA) per run (data), sim value as a line.
// fig_intt_map: data / sim of P(n_INTT >= 1 | ...) in eta-phi.
#include "fig_mbnosi_common.h"

#include <TH2.h>
#include <TH3.h>

using namespace mbns;

namespace fin
{
const std::string kV18 = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
TH1D *cat(TH1 *h2, int y)
{
  auto *p = ((TH2 *) h2)->ProjectionX(Form("cat_%d", uid++), y + 1, y + 1, "e");
  p->SetDirectory(nullptr);
  return p;
}
}  // namespace fin

void fig_intt()
{
  using namespace fin;
  note::setStyle();
  Set S = open(kV18);
  TH1 *hc[2] = {get(S, 0, "h18_trkCat"), get(S, 2, "h18_trkCat")};
  TH1D *fx[2], *fe[2];
  double totX[2], totE[2];
  for (int s = 0; s < 2; s++)
  {
    auto *c0 = cat(hc[s], 0), *c2 = cat(hc[s], 2), *c4 = cat(hc[s], 4), *c5 = cat(hc[s], 5);
    fx[s] = frac(c2, c0);
    fe[s] = frac(c5, c4);
    totX[s] = c2->Integral(0, -1) / c0->Integral(0, -1);
    totE[s] = c5->Integral(0, -1) / c4->Integral(0, -1);
    printf("[%s] pT bins:", s ? "sim jets+MB" : "data");
    for (int b = 1; b <= c0->GetNbinsX(); b++)
      printf(" %.2g-%.2g: xing!=0 %.3f INTTeff %.3f |", c0->GetBinLowEdge(b), c0->GetBinLowEdge(b + 1), fx[s]->GetBinContent(b), fe[s]->GetBinContent(b));
    printf("\n[%s] integrated: Si own xing!=0 %.4f, P(nINTT>=1|DCA) %.4f\n", s ? "sim jets+MB" : "data", totX[s], totE[s]);
  }
  {
    // cross-check: sim jet samples only
    auto *hj = get(S, 1, "h18_trkCat");
    printf("[sim jets only] integrated: Si own xing!=0 %.4f, P(nINTT>=1|DCA) %.4f\n", cat(hj, 2)->Integral(0, -1) / cat(hj, 0)->Integral(0, -1),
           cat(hj, 5)->Integral(0, -1) / cat(hj, 4)->Integral(0, -1));
  }
  // per run
  auto *hr = (TH2 *) get(S, 0, "h18_trkRun");
  std::vector<int> runs;
  std::vector<double> yx, ex, ye, ee;
  for (int b = 1; b <= hr->GetNbinsX(); b++)
  {
    const double n0 = hr->GetBinContent(b, 1), n4 = hr->GetBinContent(b, 5);
    if (n0 < 2000) continue;
    runs.push_back((int) std::lround(hr->GetXaxis()->GetBinCenter(b)));
    const double a = hr->GetBinContent(b, 3) / n0, e = n4 > 0 ? hr->GetBinContent(b, 6) / n4 : 0;
    yx.push_back(a);
    ex.push_back(std::sqrt(a * (1 - a) / n0));
    ye.push_back(e);
    ee.push_back(n4 > 0 ? std::sqrt(e * (1 - e) / n4) : 0);
    printf("[run] %d  n %.0f  Si xing!=0 %.3f +- %.3f  INTT eff %.3f +- %.4f\n", runs.back(), n0, a, ex.back(), e, ee.back());
  }
  const int nr = runs.size();
  printf("[run] %d runs\n", nr);

  auto *c = note::canvas("c_intt", 3, 1);
  // (a)
  c->cd(1);
  gPad->SetLogx();
  const double pmin = fx[0]->GetXaxis()->GetXmin() > 0 ? fx[0]->GetXaxis()->GetXmin() : 0.5;
  const double pmax = fx[0]->GetXaxis()->GetXmax();
  auto *fa = frame(";Track #it{p}_{T} [GeV];Fraction with Si seed crossing #neq 0", pmin, pmax, -0.01, 0.35);
  fa->GetXaxis()->SetMoreLogLabels();
  fa->GetXaxis()->SetNoExponent();
  fa->Draw("axis");
  auto *ga = note::style(graph(fx[0]), note::kData);
  auto *gs = note::style(graph(fx[1], 0, false, -1e30), note::kSim);
  // sim: bins with content 0 and error 0 are skipped by graph(); add them explicitly
  gs->Set(0);
  for (int b = 1; b <= fx[1]->GetNbinsX(); b++)
  {
    if (((TH2 *) hc[1])->Integral(b, b, 1, 1) <= 0) continue;
    const int k = gs->GetN();
    gs->SetPoint(k, fx[1]->GetBinCenter(b), fx[1]->GetBinContent(b));
    gs->SetPointError(k, 0, fx[1]->GetBinError(b));
  }
  gs->Draw("p same");
  ga->Draw("p same");
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Crossing-0 tracks, lead vertex", "#it{p}_{T} > 0.5 GeV", 0.045);
  auto *la = note::legend(0.20, 0.55, 0.70, 0.55 + 2 * 0.06);
  la->AddEntry(ga, "Data", "pe");
  la->AddEntry(gs, "PYTHIA8 jet samples + MB", "pe");
  la->Draw();
  text(0.92, 0.88, "(a)", 0.05, 31);

  // (b) and (c): per run, index axis with run labels
  auto runFrame = [&](const char *yt, double y1, double y2)
  {
    auto *f = frame(Form(";;%s", yt), -0.5, nr - 0.5, y1, y2);
    f->GetXaxis()->Set(nr, -0.5, nr - 0.5);
    for (int i = 0; i < nr; i++) f->GetXaxis()->SetBinLabel(i + 1, Form("%d", runs[i]));
    f->GetXaxis()->LabelsOption("v");
    f->GetXaxis()->SetLabelSize(0.040);
    f->GetXaxis()->SetLabelOffset(0.008);
    f->GetXaxis()->SetTickLength(0.015);
    return f;
  };
  auto runGraph = [&](std::vector<double> &y, std::vector<double> &e)
  {
    auto *g = new TGraphErrors();
    for (int i = 0; i < nr; i++)
    {
      g->SetPoint(i, i, y[i]);
      g->SetPointError(i, 0, e[i]);
    }
    return g;
  };
  auto runTitle = [&]()
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.SetTextAlign(31);
    t.DrawLatex(0.94, 0.015, "Run");
  };
  for (int p = 2; p <= 3; p++)
  {
    c->cd(p);
    gPad->SetBottomMargin(0.20);
  }
  c->cd(2);
  auto *fb = runFrame("Fraction with Si seed crossing #neq 0", -0.01, 0.35);
  fb->Draw("axis");
  auto *gb = note::style(runGraph(yx, ex), note::kData);
  {
    TLine l;
    l.SetLineColor(note::colour(note::kSim));
    l.SetLineWidth(3);
    l.SetLineStyle(2);
    l.DrawLine(-0.5, totX[1], nr - 0.5, totX[1]);
  }
  gb->Draw("p same");
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Crossing-0 tracks, lead vertex", "#it{p}_{T} > 0.5 GeV", 0.045);
  auto *lb = note::legend(0.20, 0.30, 0.80, 0.30 + 2 * 0.06);
  lb->AddEntry(gb, "Data", "pe");
  auto *simLine = new TLine();
  simLine->SetLineColor(note::colour(note::kSim));
  simLine->SetLineWidth(3);
  simLine->SetLineStyle(2);
  lb->AddEntry(simLine, Form("PYTHIA8 jet samples + MB (%.3f)", totX[1]), "l");
  lb->Draw();
  runTitle();
  text(0.92, 0.88, "(b)", 0.05, 31);

  c->cd(3);
  auto *fc = runFrame("#it{P}(#it{n}_{INTT} #geq 1 | crossing 0, lead vtx, DCA)", 0.78, 1.13);
  fc->Draw("axis");
  auto *gc = note::style(runGraph(ye, ee), note::kData);
  {
    TLine l;
    l.SetLineColor(note::colour(note::kSim));
    l.SetLineWidth(3);
    l.SetLineStyle(2);
    l.DrawLine(-0.5, totE[1], nr - 0.5, totE[1]);
    l.SetLineColor(note::colour(note::kAlt3));
    l.SetLineStyle(3);
    l.DrawLine(-0.5, totE[0], nr - 0.5, totE[0]);
  }
  gc->Draw("p same");
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "Crossing-0 tracks, lead vertex", "#it{p}_{T} > 0.5 GeV", 0.045);
  auto *lc = note::legend(0.22, 0.25, 0.90, 0.25 + 3 * 0.06);
  lc->AddEntry(gc, "Data", "pe");
  auto *dataLine = new TLine();
  dataLine->SetLineColor(note::colour(note::kAlt3));
  dataLine->SetLineWidth(3);
  dataLine->SetLineStyle(3);
  lc->AddEntry(dataLine, Form("Data, all runs (%.3f)", totE[0]), "l");
  lc->AddEntry(simLine, Form("PYTHIA8 jet samples + MB (%.3f)", totE[1]), "l");
  lc->Draw();
  runTitle();
  text(0.92, 0.88, "(c)", 0.05, 31);
  note::save(c, "fig_intt");

  // ---- eta-phi map of the data / sim INTT efficiency
  {
    TH2D *eff[2];
    for (int s = 0; s < 2; s++)
    {
      auto *h3 = (TH3 *) get(S, s == 0 ? 0 : 2, "h18_trkMap");
      h3->GetZaxis()->SetRange(6, 6);
      auto *a = (TH2D *) h3->Project3D("yx");
      a = (TH2D *) a->Clone(Form("ma_%d", uid++));
      h3->GetZaxis()->SetRange(5, 5);
      auto *b = (TH2D *) h3->Project3D("yx");
      a->Divide(b);
      a->SetDirectory(nullptr);
      eff[s] = a;
      printf("[map] %s: eta %d bins [%g,%g], phi %d bins [%g,%g]\n", s ? "sim" : "data", a->GetNbinsX(), a->GetXaxis()->GetXmin(), a->GetXaxis()->GetXmax(),
             a->GetNbinsY(), a->GetYaxis()->GetXmin(), a->GetYaxis()->GetXmax());
    }
    auto *r = (TH2D *) eff[0]->Clone("intt_ratio");
    r->Divide(eff[1]);
    // hole: phi 0.1-0.35, eta < -0.4
    double sw = 0, sn = 0;
    for (int ix = 1; ix <= r->GetNbinsX(); ix++)
      for (int iy = 1; iy <= r->GetNbinsY(); iy++)
      {
        const double x = r->GetXaxis()->GetBinCenter(ix), y = r->GetYaxis()->GetBinCenter(iy);
        if (x < -0.4 && y > 0.1 && y < 0.35 && r->GetBinContent(ix, iy) > 0) sw += r->GetBinContent(ix, iy), sn++;
      }
    {
      // pooled efficiency in the hole region and outside, data and sim
      double num[2][2] = {{0}}, den[2][2] = {{0}};
      for (int sm = 0; sm < 2; sm++)
      {
        auto *h3 = (TH3 *) get(S, sm == 0 ? 0 : 2, "h18_trkMap");
        for (int ix = 1; ix <= h3->GetNbinsX(); ix++)
          for (int iy = 1; iy <= h3->GetNbinsY(); iy++)
          {
            const double x = h3->GetXaxis()->GetBinCenter(ix), y = h3->GetYaxis()->GetBinCenter(iy);
            const int in = (x < -0.4 && y > 0.1 && y < 0.35) ? 1 : 0;
            num[sm][in] += h3->GetBinContent(ix, iy, 6);
            den[sm][in] += h3->GetBinContent(ix, iy, 5);
          }
      }
      printf("[map] pooled P(nINTT>=1|DCA): hole data %.3f sim %.3f ratio %.3f | outside data %.3f sim %.3f ratio %.3f | hole share of data tracks %.4f\n",
             num[0][1] / den[0][1], num[1][1] / den[1][1], (num[0][1] / den[0][1]) / (num[1][1] / den[1][1]), num[0][0] / den[0][0], num[1][0] / den[1][0],
             (num[0][0] / den[0][0]) / (num[1][0] / den[1][0]), den[0][1] / (den[0][0] + den[0][1]));
    }
    printf("[map] mean data/sim in hole (phi 0.1-0.35, eta < -0.4): %.3f over %.0f bins\n", sn ? sw / sn : NAN, sn);
    auto *cm = note::canvas("c_intt_map");
    cm->SetRightMargin(0.19);
    cm->SetTopMargin(0.13);
    gStyle->SetPalette(kBird);
    r->SetTitle(";#it{#eta};#it{#phi} [rad]");
    r->GetZaxis()->SetTitle("#it{P}(#it{n}_{INTT} #geq 1) data / sim");
    r->GetZaxis()->SetTitleOffset(1.25);
    r->GetZaxis()->SetTitleSize(0.045);
    r->GetZaxis()->SetLabelSize(0.045);
    r->SetMinimum(0.0);
    r->SetMaximum(1.2);
    r->SetStats(false);
    r->Draw("colz");
    note::label(0.16, 0.95, nullptr, nullptr, nullptr, 0.04);
    text(0.16, 0.895, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, crossing-0 lead-vertex tracks, #it{p}_{T} > 0.5 GeV", 0.034);
    note::save(cm, "fig_intt_map");
  }
}
