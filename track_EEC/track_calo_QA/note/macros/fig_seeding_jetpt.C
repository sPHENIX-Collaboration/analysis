// fig_seeding_jetpt.C: data/sim of <all-cut tracks pT > 0.5 GeV per jet> vs calibrated jet pT, CA seeding
// (ana538 data vs MDC2 CA sim) and poly seeding (ana581 data vs poly re-tracked sim).
//   root -l -b -q 'fig_seeding_jetpt.C+'
#include "fig_seedingCommon.h"

void fig_seeding_jetpt()
{
  note::setStyle();
  const std::vector<double> edges = {15, 20, 25, 30, 40};
  const int L = 7;  // all cuts
  std::vector<double> x, r[3], er[3];
  for (size_t i = 0; i + 1 < edges.size(); i++) x.push_back(0.5 * (edges[i] + edges[i + 1]));
  for (int k = 0; k < 3; k++)
  {
    std::unique_ptr<TH1> hd(seed::D(k, "h_n_trk_pt05_jet")), hs(seed::S(k, "h_n_trk_pt05_jet"));
    auto row = [&](double lo, double hi, bool keep)
    {
      double e1 = 0, e2 = 0;
      const double a = seed::meanN(hd.get(), L, lo, hi, &e1), b = seed::meanN(hs.get(), L, lo, hi, &e2);
      const double rr = a / b, ee = rr * std::hypot(e1 / a, e2 / b);
      printf("%s %4.0f-%4.0f: data %.3f +- %.3f  sim %.3f +- %.3f  data/sim %.3f +- %.3f\n", k == 1 ? "CA     " : (k == 2 ? "poly795" : "poly   "), lo, hi, a, e1, b, e2, rr, ee);
      if (keep)
      {
        r[k].push_back(rr);
        er[k].push_back(ee);
      }
    };
    for (size_t i = 0; i + 1 < edges.size(); i++) row(edges[i], edges[i + 1], true);
    row(15, 30, false);
  }

  auto *c = note::canvas("c_seed_jetpt");
  c->cd();
  auto *fr = new TH1D("fr_jetpt", "", 1, 12, 43);
  fr->SetMinimum(0);
  fr->SetMaximum(1.6);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]");
  fr->GetYaxis()->SetTitle("#LT#it{N}_{trk}#GT_{data} / #LT#it{N}_{trk}#GT_{sim}");
  fr->Draw("AXIS");
  note::hline(12, 43, 1.0);
  auto *gp = seed::graph(x, r[0], er[0], -0.6, note::kData);
  auto *g5 = seed::graph(x, r[2], er[2], 0, note::kAlt1);
  auto *gc = seed::graph(x, r[1], er[1], +0.6, note::kDataCA);
  gc->Draw("P SAME");
  g5->Draw("P SAME");
  gp->Draw("P SAME");
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, |#it{#eta}^{jet}| < 0.7",
              "tracks #it{p}_{T} > 0.5 GeV in cone, all cuts");
  auto *leg = note::legend(0.38, 0.17, 0.86, 0.35);
  leg->AddEntry(gp, "poly (ana581), all runs", "pe");
  leg->AddEntry(g5, "poly (ana581), runs 795xx", "pe");
  leg->AddEntry(gc, "CA (ana538), runs 795xx", "pe");
  leg->Draw();
  note::save(c, "fig_seeding_jetpt");
}
