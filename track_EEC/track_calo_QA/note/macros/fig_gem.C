// fig_gem.C: <all-cut tracks pT > 0.5 GeV per jet> vs the TPC GEM load current (TpcConditionsReco: median G4 IMon of the
// undamaged GEMs at the event BCO; luminosity proxy, data only), poly-seeded data (ana581, trackCaloQA_v5),
// 15 < pT^jet < 30 GeV. h_gem_nTrkJet: x GEM current, y jet pT, z count (capped at 30).
// Also the crossing-0 tracks (level 1) from h_gem_n_trk_pt05_jet (all selected jets, no jet-pT axis) for reference.
// The poly sim value (no GEM current in sim) is shown as a band.
//   root -l -b -q 'fig_gem.C+'
#include "fig_seedingCommon.h"

void fig_gem()
{
  note::setStyle();
  std::unique_ptr<TH1> h(seed::D(seed::kPoly, "h_gem_nTrkJet"));
  auto *h3 = dynamic_cast<TH3 *>(h.get());
  const int y1 = seed::bLo(h3->GetYaxis(), 15), y2 = seed::bHi(h3->GetYaxis(), 30);
  // GEM groups: the 17 runs populate 1.9-2.6 (795xx) and 3.0-3.2, 3.8-4.8 (815xx); merge sparse bins
  const std::vector<double> e = {1.9, 2.0, 2.1, 2.2, 2.4, 2.6, 3.2, 3.9, 4.0, 4.1, 4.2, 4.3, 4.8};
  std::vector<double> x, y, ey, xc, yc, eyc;
  double sumN = 0, sumW = 0;
  for (size_t i = 0; i + 1 < e.size(); i++)
  {
    const int b1 = seed::bLo(h3->GetXaxis(), e[i]), b2 = seed::bHi(h3->GetXaxis(), e[i + 1]);
    std::unique_ptr<TH1D> p(h3->ProjectionZ(seed::U().c_str(), b1, b2, y1, y2, "e"));
    // <x> of the jets in the group
    std::unique_ptr<TH1D> px(h3->ProjectionX(seed::U().c_str(), y1, y2, 1, h3->GetNbinsZ(), "e"));
    px->GetXaxis()->SetRange(b1, b2);
    if (p->GetEntries() < 200) continue;
    x.push_back(px->GetMean());
    y.push_back(p->GetMean());
    ey.push_back(p->GetMeanError());
    sumN += p->GetMean() * p->GetEntries();
    sumW += p->GetEntries();
    printf("GEM %.2f-%.2f (<I> %.2f): jets %6.0f  <N_trk all cuts> %.3f +- %.3f\n", e[i], e[i + 1], x.back(), p->GetEntries(), y.back(), ey.back());
  }
  // all-GEM data and the poly sim at 15-30 GeV from h_n_trk_pt05_jet (same quantity, compareSeeding meanN)
  std::unique_ptr<TH1> hd(seed::D(seed::kPoly, "h_n_trk_pt05_jet")), hs(seed::S(seed::kPoly, "h_n_trk_pt05_jet"));
  double ed = 0, es = 0;
  const double nd = seed::meanN(hd.get(), 7, 15, 30, &ed), ns = seed::meanN(hs.get(), 7, 15, 30, &es);
  std::unique_ptr<TH1D> all(h3->ProjectionZ(seed::U().c_str(), 1, h3->GetNbinsX(), y1, y2, "e"));
  printf("all GEM (h_gem_nTrkJet) %.3f, h_n_trk_pt05_jet data %.3f +- %.3f, sim %.3f +- %.3f\n", all->GetMean(), nd, ed, ns, es);
  // low (< 3.2) vs high (> 3.2) current halves
  for (int hi = 0; hi < 2; hi++)
  {
    const int b1 = hi ? seed::bLo(h3->GetXaxis(), 3.2) : 1, b2 = hi ? h3->GetNbinsX() : seed::bHi(h3->GetXaxis(), 3.2);
    std::unique_ptr<TH1D> p(h3->ProjectionZ(seed::U().c_str(), b1, b2, y1, y2, "e"));
    printf("GEM %s 3.2: jets %.0f <N> %.3f +- %.3f\n", hi ? ">" : "<", p->GetEntries(), p->GetMean(), p->GetMeanError());
  }

  auto *c = note::canvas("c_gem");
  auto *fr = new TH1D("fr_gem", "", 1, 1.6, 5.0);
  fr->SetMinimum(0);
  fr->SetMaximum(3.0);
  fr->GetXaxis()->SetTitle("GEM load current [arb. units]");
  fr->GetYaxis()->SetTitle("#LT#it{N}_{trk}#GT per jet");
  fr->Draw("AXIS");
  // sim value (statistical error 0.003, smaller than the line width)
  TLine sl;
  sl.SetLineColor(note::colour(note::kSim));
  sl.SetLineWidth(3);
  sl.SetLineStyle(7);
  sl.DrawLine(1.6, ns, 5.0, ns);
  auto *gd = seed::graph(x, y, ey, 0, note::kData);
  gd->Draw("P SAME");
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}^{jet}| < 0.7, 15 < #it{p}_{T}^{jet} < 30 GeV",
              "tracks #it{p}_{T} > 0.5 GeV in cone, all cuts", 0.04);
  auto *leg = note::legend(0.19, 0.20, 0.6, 0.32);
  auto *gl = new TGraph();
  gl->SetLineColor(note::colour(note::kSim));
  gl->SetLineWidth(3);
  gl->SetLineStyle(7);
  leg->AddEntry(gd, "data (poly seeding)", "pe");
  leg->AddEntry(gl, "PYTHIA8 (poly), no GEM dependence", "l");
  leg->Draw();
  note::save(c, "fig_gem");
}
