#include "plot_util.C"
#include "STAR_fromspectra.C"
#include "self_digitizations.C"

#include "sPhenixStyle.C"

void STAR_spectravsdigitized()
{
  SetsPhenixStyle();

  std::vector<TGraphAsymmErrors*> STAR_fromspectra = get_STAR_results_fromspectra();
  TGraphAsymmErrors* STAR_digitized = get_STAR_digitized();

  std::vector<TGraphAsymmErrors*> graphs = 
  {
    STAR_fromspectra[0],
    x_shifted_copy(STAR_digitized,0.05)
  };

  std::vector<int> colors =
  {
    kBlack,
    kBlue
  };

  std::vector<int> styles =
  {
    kOpenCircle,
    kFullSquare
  };

  std::vector<std::string> legend =
  {
    "STAR, from HEPData spectra",
    "STAR, digitized from plot"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.1,1.1);
  draw_all(graphs);
  build_legend(graphs,legend,0.2,0.7,0.5,0.9,1);
}
