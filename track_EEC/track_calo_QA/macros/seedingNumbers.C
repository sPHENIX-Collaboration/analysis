/*
 * seedingNumbers.C: the numbers behind compareSeeding.C's "vs jet pT" page, printed as a table.
 * <N> per jet (pT > 0.5; tracks all cuts = level 7, seeds crossing 0 = level 1) for data and stitched sim of each
 * seeding set, and data/sim, in jet pT bins. Uses compareSeeding.C's own load/get/meanN.
 *   root -b -q 'seedingNumbers.C+("caData","caSims,...","polyData","polySims,...")'
 */
#include "compareSeeding.C"

void seedingNumbers(const std::string &caData, const std::string &caSims, const std::string &polyData, const std::string &polySims)
{
  using namespace cmpseed;
  gErrorIgnoreLevel = kWarning;
  TH1::AddDirectory(false);
  sets[0].lab = "CA";
  sets[1].lab = "poly";
  load(sets[0], caData, caSims);
  load(sets[1], polyData, polySims);
  const std::vector<std::pair<double, double>> bins = {{15, 20}, {20, 25}, {25, 30}, {30, 40}, {15, 30}};
  for (int k = 0; k < 2; k++) printf("%s: data jets (h_nJets) %.0f\n", sets[k].lab.c_str(), nJets(k, false));
  for (int o = 0; o < 4; o++)
  {
    const std::string n = std::string("h_n_") + oName[o] + "_pt05_jet";
    printf("\n== %s (level %d)\n%-9s", oTitle[o], oFinal[o], "jet pT");
    for (int k = 0; k < 2; k++) printf(" | %5s data   sim     data/sim     ", sets[k].lab.c_str());
    printf("\n");
    std::unique_ptr<TH1> h[2][2];
    for (int k = 0; k < 2; k++)
      for (int s = 0; s < 2; s++) h[k][s].reset(get(k, s, n));
    for (auto [lo, hi] : bins)
    {
      printf("%3.0f-%-5.0f", lo, hi);
      for (int k = 0; k < 2; k++)
      {
        double ed = 0, es = 0;
        const double d = meanN(h[k][0].get(), oFinal[o], lo, hi, &ed), s = meanN(h[k][1].get(), oFinal[o], lo, hi, &es);
        const double r = d / s, er = r * std::hypot(ed / d, es / s);
        printf(" | %9.3f %7.3f  %5.3f+-%5.3f", d, s, r, er);
      }
      printf("\n");
    }
  }
}
