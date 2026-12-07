#include "plot_util.C"
#include "CDF_fromspectra.C"
#include "self_digitizations.C"

#include "sPhenixStyle.C"

void CMS_figure_redo()
{
  SetsPhenixStyle();

  TFile* f_CMS_0p9TeV_7TeV_ratio_vspT = TFile::Open("HEPData-ins890166-v1-Table_7.root");
  TFile* f_ALICE_0p9TeV_ratio = TFile::Open("HEPData-ins881474-v1-Table_6.root");

  TGraphAsymmErrors* CMS_ratio_0p9TeV_vspT = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vspT->Get("Table 7/Graph1D_y1");
  TGraphAsymmErrors* CMS_ratio_7TeV_vspT = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vspT->Get("Table 7/Graph1D_y2");
  TGraphAsymmErrors* ALICE_0p9TeV_ratio = (TGraphAsymmErrors*)f_ALICE_0p9TeV_ratio->Get("Table 6/Graph1D_y1");

  TGraphAsymmErrors* CDF_630GeV_ratio = get_CDF_630GeV_ratio_CMSbins_corrected();
  TGraphAsymmErrors* CDF_1p8TeV_ratio = get_CDF_1p8TeV_ratio_CMSbins_corrected();
  TGraphAsymmErrors* STAR_ratio = get_STAR_digitized();

  scale_graph_y(CMS_ratio_0p9TeV_vspT,0.5);
  scale_graph_y(CMS_ratio_7TeV_vspT,0.5);

  std::vector<TGraphAsymmErrors*> graphs =
  {
    CDF_630GeV_ratio,
    CDF_1p8TeV_ratio,
    STAR_ratio,
    ALICE_0p9TeV_ratio,
    CMS_ratio_0p9TeV_vspT,
    CMS_ratio_7TeV_vspT
  };

  std::vector<int> colors = 
  {
    kRed,
    kRed,
    kGreen+2,
    kBlue,
    kBlack,
    kBlack
  };

  std::vector<int> styles =
  {
    kOpenDiamond,
    kOpenTriangleUp,
    kOpenDiamond,
    kOpenStar,
    kFullSquare,
    kFullCircle
  };

  std::vector<std::string> legend =
  {
    "CDF: p#bar{p} @ 0.63 TeV",
    "CDF: p#bar{p} @ 1.8 TeV",
    "STAR: pp @ 0.2 TeV",
    "ALICE: pp @ 0.9 TeV",
    "CMS: pp @ 0.9 TeV",
    "CMS: pp @ 7 TeV"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.,1.);
  draw_all(graphs);
  build_legend(graphs,legend,0.2,0.7,0.88,0.9,2);
}
