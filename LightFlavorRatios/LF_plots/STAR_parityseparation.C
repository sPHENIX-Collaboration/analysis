#include "plot_util.C"
#include "STAR_fromspectra.C"

#include "sPhenixStyle.C"

void STAR_parityseparation()
{
  SetsPhenixStyle();

  std::vector<TGraphAsymmErrors*> star_results = get_STAR_results_fromspectra();

  std::vector<TGraphAsymmErrors*> graphs =
  {
    star_results[0],
    x_shifted_copy(star_results[1],0.03),
    x_shifted_copy(star_results[2],-0.03)
  };

  std::vector<int> colors =
  { 
    kBlack, kRed, kBlue
  };

  std::vector<int> styles =
  {
    kFullCircle, kFullCircle, kFullCircle
  };

  std::vector<std::string> legend =
  {
    "STAR (#Lambda+#bar{#Lambda})/2K_{S}^{0}",
    "STAR #Lambda/K_{S}^{0}",
    "STAR #bar{#Lambda}/K_{S}^{0}"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","baryon-to-meson ratio",1.1,1.2);
  draw_all(graphs);
  build_legend(graphs,legend,0.2,0.7,0.5,0.9,1);
}
