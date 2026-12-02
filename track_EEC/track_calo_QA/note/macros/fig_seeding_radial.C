// fig_seeding_radial.C: data/sim of the background-subtracted track density per jet vs dR to the jet axis
// (all-cut tracks pT > 0.5 GeV; background = mean density at 0.8 < dR < 1), CA vs poly seeding.
// h_dR_pt_* has no jet-pT axis, so this uses all selected jets (pT^jet > 15 GeV, 85% of them at 15-20 GeV),
// exactly as compareSeeding.C pageDR().
//   root -l -b -q 'fig_seeding_radial.C+'
#include "fig_seedingCommon.h"

void fig_seeding_radial()
{
  note::setStyle();
  const int L = 7;
  const double rebinTo = 0.04;  // merge 0.02 bins pairwise for the figure
  TH1D *rat[3];
  for (int k = 0; k < 3; k++)
  {
    std::unique_ptr<TH1> hd(seed::D(k, "h_dR_pt_trk")), hs(seed::S(k, "h_dR_pt_trk"));
    const double njd = seed::nJets(k, false), njs = seed::nJets(k, true);
    TH1D *dd = seed::density(hd.get(), L, njd), *ds = seed::density(hs.get(), L, njs);
    printf("%s: jets data %.0f\n", k == 1 ? "CA" : (k == 2 ? "poly795" : "poly"), njd);
    // densities are per unit area: average adjacent bins (equal-width rings are not equal-area, so weight by area)
    auto merge = [&](TH1D *h)
    {
      const int g = (int) std::lround(rebinTo / h->GetXaxis()->GetBinWidth(1));
      auto *o = new TH1D(seed::U().c_str(), "", h->GetNbinsX() / g, 0, 1);
      for (int j = 1; j <= o->GetNbinsX(); j++)
      {
        double s = 0, e2 = 0, A = 0;
        for (int i = (j - 1) * g + 1; i <= j * g; i++)
        {
          const double r1 = h->GetXaxis()->GetBinLowEdge(i), r2 = h->GetXaxis()->GetBinUpEdge(i), a = r2 * r2 - r1 * r1;
          s += a * h->GetBinContent(i);
          e2 += a * a * h->GetBinError(i) * h->GetBinError(i);
          A += a;
        }
        o->SetBinContent(j, s / A);
        o->SetBinError(j, std::sqrt(e2) / A);
      }
      return o;
    };
    TH1D *md = merge(dd), *ms = merge(ds);
    rat[k] = (TH1D *) md->Clone(seed::U().c_str());
    rat[k]->Divide(ms);
    for (int i = 1; i <= rat[k]->GetNbinsX() && rat[k]->GetBinLowEdge(i) < 0.5; i++)
      printf("  dR %.2f-%.2f: data %.2f sim %.2f data/sim %.3f +- %.3f\n", rat[k]->GetBinLowEdge(i), rat[k]->GetXaxis()->GetBinUpEdge(i), md->GetBinContent(i),
             ms->GetBinContent(i), rat[k]->GetBinContent(i), rat[k]->GetBinError(i));
  }

  auto *c = note::canvas("c_seed_radial");
  auto *fr = new TH1D("fr_rad", "", 1, 0, 0.5);
  fr->SetMinimum(0);
  fr->SetMaximum(1.8);
  fr->GetXaxis()->SetTitle("#Delta#it{R} to jet axis");
  fr->GetYaxis()->SetTitle("#rho_{trk}^{data} / #rho_{trk}^{sim}");
  fr->Draw("AXIS");
  note::hline(0, 0.5, 1.0);
  std::vector<double> x[3], y[3], e[3];
  for (int k = 0; k < 3; k++)
  {
    for (int i = 1; i <= rat[k]->GetNbinsX(); i++)
    {
      const double xc = rat[k]->GetBinCenter(i);
      if (xc > 0.48) break;
      x[k].push_back(xc);
      y[k].push_back(rat[k]->GetBinContent(i));
      e[k].push_back(rat[k]->GetBinError(i));
    }
  }
  auto *gp = seed::graph(x[0], y[0], e[0], -0.005, note::kData);
  auto *g5 = seed::graph(x[2], y[2], e[2], 0, note::kAlt1);
  auto *gc = seed::graph(x[1], y[1], e[1], +0.005, note::kDataCA);
  gc->Draw("P SAME");
  g5->Draw("P SAME");
  gp->Draw("P SAME");
  note::label(0.19, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4, #it{p}_{T}^{jet} > 15 GeV, |#it{#eta}^{jet}| < 0.7",
              "tracks #it{p}_{T} > 0.5 GeV, all cuts");
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.DrawLatex(0.19, 0.88 - 4 * 1.2 * 0.045, "background (0.8 < #Delta#it{R} < 1) subtracted");
  }
  auto *leg = note::legend(0.38, 0.17, 0.86, 0.35);
  leg->AddEntry(gp, "poly (ana581), all runs", "pe");
  leg->AddEntry(g5, "poly (ana581), runs 795xx", "pe");
  leg->AddEntry(gc, "CA (ana538), runs 795xx", "pe");
  leg->Draw();
  note::save(c, "fig_seeding_radial");
}
