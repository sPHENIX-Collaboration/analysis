// fig_cutflow.C: tracks (left) and TPC seeds (right) with pT > 0.5 GeV per jet in the R = 0.4 jet cone vs cut level,
// poly-seeded data (ana581) vs poly re-tracked PYTHIA8 sim, 15 < pT^jet < 30 GeV, with data/sim ratio pads.
//   root -l -b -q 'fig_cutflow.C+'
#include "fig_seedingCommon.h"

namespace
{
const double kSplit = 0.36;

struct Panel
{
  const char *obj;
  int nL;
  std::vector<const char *> lab;
  const char *what;
  double ymax;
};

// pixel-size (font 43) text so the two panels and their ratio pads share one look
void pxAxis(TH1 *h, double tPx, double lPx)
{
  for (TAxis *a : {h->GetXaxis(), h->GetYaxis()})
  {
    a->SetTitleFont(43);
    a->SetLabelFont(43);
    a->SetTitleSize(tPx);
    a->SetLabelSize(lPx);
  }
}
void pxText(double x, double y, const char *t, double px = 25)
{
  TLatex l;
  l.SetNDC();
  l.SetTextFont(43);
  l.SetTextSize(px);
  l.DrawLatex(x, y, t);
}

void drawPanel(TPad *host, const Panel &p, std::vector<double> &rOut)
{
  host->cd();
  auto *up = new TPad(seed::U().c_str(), "", 0, kSplit, 1, 1);
  auto *lo = new TPad(seed::U().c_str(), "", 0, 0, 1, kSplit);
  for (TPad *q : {up, lo})
  {
    q->SetLeftMargin(0.17);
    q->SetRightMargin(0.04);
  }
  up->SetBottomMargin(0.02);
  up->SetTopMargin(0.04);
  lo->SetTopMargin(0.03);
  lo->SetBottomMargin(0.52);
  up->Draw();
  lo->Draw();

  const std::string n = std::string("h_n_") + p.obj + "_pt05_jet";
  std::unique_ptr<TH1> hd(seed::D(seed::kPoly, n)), hs(seed::S(seed::kPoly, n));
  std::vector<double> x, yd, ed, ys, es, r, er;
  for (int L = 0; L < p.nL; L++)
  {
    double e1 = 0, e2 = 0;
    const double a = seed::meanN(hd.get(), L, 15, 30, &e1), b = seed::meanN(hs.get(), L, 15, 30, &e2);
    x.push_back(L);
    yd.push_back(a);
    ed.push_back(e1);
    ys.push_back(b);
    es.push_back(e2);
    r.push_back(a / b);
    er.push_back(a / b * std::hypot(e1 / a, e2 / b));
    printf("%-6s level %d: data %.3f +- %.3f  sim %.3f +- %.3f  data/sim %.3f +- %.3f\n", p.obj, L, a, e1, b, e2, a / b, er.back());
  }
  rOut = r;
  double mx = 0;
  for (int i = 0; i < p.nL; i++) mx = std::max({mx, yd[i] + ed[i], ys[i] + es[i]});

  up->cd();
  auto *fr = new TH1D(seed::U().c_str(), "", p.nL, -0.5, p.nL - 0.5);
  fr->SetMinimum(0);
  fr->SetMaximum(p.ymax);
  fr->GetYaxis()->SetTitle(Form("#LT#it{N}_{%s}#GT per jet", p.what));
  pxAxis(fr, 30, 27);
  fr->GetXaxis()->SetLabelSize(0);
  fr->GetYaxis()->SetTitleOffset(1.5);
  fr->Draw("AXIS");
  const double off = 0.08;
  auto *gd = seed::graph(x, yd, ed, -off, note::kData);
  auto *gs = seed::graph(x, ys, es, +off, note::kSim);
  gs->Draw("P SAME");
  gd->Draw("P SAME");
  const double x0 = 0.22, y0 = 0.87, dy = 0.068;
  pxText(x0, y0, "#bf{#it{sPHENIX}} Internal", 28);
  pxText(x0, y0 - dy, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV");
  pxText(x0, y0 - 2 * dy, "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}^{jet}| < 0.7");
  pxText(x0, y0 - 3 * dy, "15 < #it{p}_{T}^{jet} < 30 GeV");
  pxText(x0, y0 - 4 * dy, Form("%s #it{p}_{T} > 0.5 GeV in jet cone", p.obj[1] == 'r' ? "tracks" : "TPC seeds"));
  auto *leg = note::legend(x0 - 0.02, 0.05, x0 + 0.38, 0.21);
  leg->SetTextFont(43);
  leg->SetTextSize(25);
  leg->AddEntry(gd, "data (poly seeding)", "pe");
  leg->AddEntry(gs, "PYTHIA8 (poly seeding)", "pe");
  leg->Draw();

  lo->cd();
  auto *rf = new TH1D(seed::U().c_str(), "", p.nL, -0.5, p.nL - 0.5);
  for (int i = 0; i < p.nL; i++) rf->GetXaxis()->SetBinLabel(i + 1, p.lab[i]);
  rf->SetMinimum(0.4);
  rf->SetMaximum(1.4);
  rf->GetYaxis()->SetTitle("data / sim");
  pxAxis(rf, 30, 27);
  rf->GetXaxis()->SetLabelSize(25);
  rf->GetXaxis()->SetLabelOffset(0.03);
  rf->GetYaxis()->SetTitleOffset(1.5);
  rf->GetYaxis()->SetNdivisions(505);
  rf->GetXaxis()->LabelsOption("v");
  rf->Draw("AXIS");
  note::hline(-0.5, p.nL - 0.5, 1.0);
  auto *gr = seed::graph(x, r, er, 0, note::kData);
  gr->Draw("P SAME");
}
}  // namespace

void fig_cutflow()
{
  note::setStyle();
  auto *c = new TCanvas("c_cutflow", "", 2 * 685, 760);
  auto *pl = new TPad("pl", "", 0, 0, 0.5, 1);
  auto *pr = new TPad("pr", "", 0.5, 0, 1, 1);
  pl->Draw();
  pr->Draw();
  Panel trk{"trk", 8, {"all", "crossing 0", "lead vertex", "DCA", "#it{n}_{INTT} #geq 1", "#it{n}_{MVTX} #geq 2", "#it{n}_{TPC} > 24", "quality < 10"}, "trk", 6.0};
  Panel tpc{"tpc", 3, {"all", "crossing 0", "|#Delta#it{z}| < 2 cm"}, "seed", 8.0};
  std::vector<double> rt, rs;
  drawPanel(pl, trk, rt);
  drawPanel(pr, tpc, rs);
  note::save(c, "fig_cutflow");
}
