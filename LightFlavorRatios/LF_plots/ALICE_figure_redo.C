#include "plot_util.C"
#include "UA1_fromspectra.C"
#include "CDF_fromspectra.C"
#include "self_digitizations.C"

#include "sPhenixStyle.C"

void ALICE_figure_redo()
{
  SetsPhenixStyle();

  TFile* f_ALICE_0p9TeV_ratio = TFile::Open("HEPData-ins881474-v1-Table_6.root");
  TGraphAsymmErrors* ALICE_0p9TeV_ratio = (TGraphAsymmErrors*)f_ALICE_0p9TeV_ratio->Get("Table 6/Graph1D_y1");

  TGraphAsymmErrors* STAR_ratio = get_STAR_digitized();
  TGraphAsymmErrors* UA1_ratio = get_UA1_ratio_corrected();
  TGraphAsymmErrors* CDF_630GeV_ratio = get_CDF_630GeV_ratio_CMSbins_corrected();
  TGraphAsymmErrors* CDF_1p8TeV_ratio = get_CDF_1p8TeV_ratio_CMSbins_corrected();

  std::vector<TGraphAsymmErrors*> graphs =
  {
    ALICE_0p9TeV_ratio,
    STAR_ratio,
    CDF_630GeV_ratio,
    CDF_1p8TeV_ratio,
    UA1_ratio
  };

  std::vector<int> colors =
  {
    kRed+1,
    kPink-4,
    kBlue,
    kBlack,
    kGreen+2
  };

  std::vector<int> styles = 
  {
    kFullCircle,
    kOpenStar,
    kOpenSquare,
    kFullSquare,
    kOpenTriangleUp
  };

  std::vector<std::string> legend =
  {
    "ALICE pp 0.9 TeV (|y|<0.75)",
    "STAR pp 0.2 TeV (|y|<0.5)",
    "CDF p#bar{p} 0.63 TeV (|#eta|<1.0)",
    "CDF p#bar{p} 1.8 TeV (|#eta|<1.0)",
    "UA1 p#bar{p} 0.63 TeV (#Lambda +#bar{#Lambda}: |#eta|<2.0, K_{S}^{0}: |#eta|<2.5)"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.1,1.3);
  draw_all(graphs);
  build_legend(graphs,legend,0.18,0.7,0.88,0.88,2);
}
