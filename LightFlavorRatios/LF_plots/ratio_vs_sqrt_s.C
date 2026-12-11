#include "plot_util.C"
#include "self_digitizations.C"

#include "sPhenixStyle.C"

void ratio_vs_sqrt_s()
{
  SetsPhenixStyle();

  TFile* f_CMS_0p9TeV_7TeV_ratio_vspT = TFile::Open("HEPData-ins890166-v1-Table_7.root");
  TFile* f_ALICE_0p9TeV_ratio = TFile::Open("HEPData-ins881474-v1-Table_6.root");
  TFile* f_ALICE_5p02TeV_ratio = TFile::Open("HEPData-ins3082917-v1-Figure_3.root");
  TFile* f_ALICE_13TeV_ratio = TFile::Open("HEPData-ins1797443-v1-Table_43.root");

  TGraphAsymmErrors* CMS_ratio_0p9TeV_vspT = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vspT->Get("Table 7/Graph1D_y1");
  TGraphAsymmErrors* ALICE_0p9TeV_ratio = (TGraphAsymmErrors*)f_ALICE_0p9TeV_ratio->Get("Table 6/Graph1D_y1");
  TGraphAsymmErrors* ALICE_5p02TeV_ratio = (TGraphAsymmErrors*)f_ALICE_5p02TeV_ratio->Get("Figure 3/Graph1D_y10");
  TGraphAsymmErrors* CMS_ratio_7TeV_vspT = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vspT->Get("Table 7/Graph1D_y2");
  TGraphAsymmErrors* ALICE_13TeV_ratio = (TGraphAsymmErrors*)f_ALICE_13TeV_ratio->Get("Table 43/Graph1D_y1");

  TGraphAsymmErrors* STAR_ratio = get_STAR_digitized();

  scale_graph_y(CMS_ratio_0p9TeV_vspT,0.5);
  scale_graph_y(CMS_ratio_7TeV_vspT,0.5);

  std::vector<TGraphAsymmErrors*> graphs =
  {
    STAR_ratio,
    ALICE_0p9TeV_ratio,
    CMS_ratio_0p9TeV_vspT,
    ALICE_5p02TeV_ratio,
    CMS_ratio_7TeV_vspT,
    ALICE_13TeV_ratio
  };

  std::vector<int> colors =
  {
    kBlack,
    kViolet,
    kBlue,
    kGreen,
    kOrange,
    kRed
  };

  std::vector<int> styles =
  {
    kOpenCircle,
    kOpenSquare,
    kOpenDiamond,
    kOpenSquare,
    kOpenCircle,
    kOpenDiamond
  };

  std::vector<std::string> legend =
  {
    "STAR, 200 GeV",
    "ALICE, 900 GeV",
    "CMS, 900 GeV",
    "ALICE, 5.02 TeV",
    "CMS, 7 TeV",
    "ALICE, 13 TeV"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.1,1.1);
  draw_all(graphs);
  build_legend(graphs,legend,0.18,0.7,0.88,0.9,2);
}
