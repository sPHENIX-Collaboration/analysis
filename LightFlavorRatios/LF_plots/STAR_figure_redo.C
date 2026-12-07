#include "plot_util.C"
#include "UA1_fromspectra.C"
#include "self_digitizations.C"

#include "sPhenixStyle.C"

void STAR_figure_redo()
{
  SetsPhenixStyle();

  TGraphAsymmErrors* STAR_ratio = get_STAR_digitized();
  TGraphAsymmErrors* UA1_ratio = get_UA1_ratio_corrected();

  std::vector<TGraphAsymmErrors*> graphs =
  {
    STAR_ratio,
    UA1_ratio
  };

  std::vector<int> colors =
  {
    kBlack,
    kBlue
  };

  std::vector<int> styles =
  {
    kFullStar,
    kFullSquare
  };

  std::vector<std::string> legend =
  {
    "STAR, p+p,#sqrt{s}=200 GeV",
    "UA1, p+#bar{p},#sqrt{s}=630 GeV"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.1,1.1);
  draw_all(graphs);
  build_legend(graphs,legend,0.6,0.7,0.88,0.9,1);
}
