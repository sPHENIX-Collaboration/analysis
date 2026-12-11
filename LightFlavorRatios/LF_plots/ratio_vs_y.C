#include "plot_util.C"

#include "sPhenixStyle.C"

void ratio_vs_y()
{
  SetsPhenixStyle();

  TFile* f_LHCb_0p9TeV_ratio_vsy = TFile::Open("HEPData-ins917009-v2-Table_4.root");
  TFile* f_LHCb_7TeV_ratio_vsy = TFile::Open("HEPData-ins917009-v2-Table_12.root");
  TFile* f_CMS_0p9TeV_7TeV_ratio_vsy = TFile::Open("HEPData-ins890166-v1-Table_9.root");

  TGraphAsymmErrors* LHCb_0p9TeV_ratio_vsy = (TGraphAsymmErrors*)f_LHCb_0p9TeV_ratio_vsy->Get("Table 4/Graph1D_y1");
  TGraphAsymmErrors* LHCb_7TeV_ratio_vsy = (TGraphAsymmErrors*)f_LHCb_7TeV_ratio_vsy->Get("Table 12/Graph1D_y1");

  TGraphAsymmErrors* CMS_ratio_0p9TeV_vsy = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vsy->Get("Table 9/Graph1D_y1");
  TGraphAsymmErrors* CMS_ratio_7TeV_vsy = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vsy->Get("Table 9/Graph1D_y2");

  scale_graph_y(CMS_ratio_0p9TeV_vsy,0.5);
  scale_graph_y(CMS_ratio_7TeV_vsy,0.5);

  std::vector<TGraphAsymmErrors*> graphs =
  {
    CMS_ratio_0p9TeV_vsy,
    LHCb_0p9TeV_ratio_vsy,
    CMS_ratio_7TeV_vsy,
    LHCb_7TeV_ratio_vsy
  };

  std::vector<int> colors =
  {
    kBlack,
    kBlue,
    kRed,
    kGreen
  };

  std::vector<int> styles =
  {
    kFullCircle,
    kFullCircle,
    kFullSquare,
    kFullSquare
  };

  std::vector<std::string> legend =
  {
    "CMS, 0.9 TeV",
    "LHCb, 0.9 TeV",
    "CMS, 7 TeV",
    "LHCb, 7 TeV"
  };

  format_graphs(graphs,colors,styles,"rapidity","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.1,1.1);
  draw_all(graphs);
  build_legend(graphs,legend,0.48,0.2,0.88,0.3,2);
}
