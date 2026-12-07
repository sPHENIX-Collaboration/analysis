#include "plot_util.C"

#include "self_digitizations.C"
#include "UA1_fromspectra.C"
#include "CDF_fromspectra.C"

//#include "sPhenixStyle.C"

void sPHENIX_result_vspT()
{
  //SetsPhenixStyle();

  TFile* f_ALICE_5p02TeV_ratio = TFile::Open("HEPData-ins3082917-v1-Figure_3.root");
  TFile* f_CMS_0p9TeV_7TeV_ratio_vspT = TFile::Open("HEPData-ins890166-v1-Table_7.root");

  TGraphAsymmErrors* CMS_ratio_0p9TeV_vspT = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vspT->Get("Table 7/Graph1D_y1");
  TGraphAsymmErrors* ALICE_5p02TeV_ratio = (TGraphAsymmErrors*)f_ALICE_5p02TeV_ratio->Get("Figure 3/Graph1D_y10");

  TGraphAsymmErrors* STAR_ratio = get_STAR_digitized();
  TGraphAsymmErrors* UA1_ratio = get_UA1_lambdasum_over_2ks_fromspectra(false);
  TGraphAsymmErrors* CDF_ratio = get_CDF_630GeV_ratio_CMSbins_uncorrected();

  TFile* f_sPHENIX_result = TFile::Open("../yield_and_ratios/result.root");
  TGraphMultiErrors* sPHENIX_ratio = (TGraphMultiErrors*)f_sPHENIX_result->Get("ratio_sys_vspT");

  TFile* f_sPHENIX_result_MB = TFile::Open("../yield_and_ratios/result_MB.root");
  TGraphMultiErrors* sPHENIX_ratio_MB = (TGraphMultiErrors*)f_sPHENIX_result_MB->Get("ratio_sys_vspT");

  scale_graph_y(CMS_ratio_0p9TeV_vspT,0.5);

  std::vector<TGraphAsymmErrors*> graphs =
  {
    x_cropped_copy(CMS_ratio_0p9TeV_vspT,0.,5.),
    x_cropped_copy(ALICE_5p02TeV_ratio,0.,5.),
    x_cropped_copy(STAR_ratio,0.,5.),
    x_cropped_copy(UA1_ratio,0.,5.),
    x_cropped_copy(CDF_ratio,0.,5.),
  };

  std::vector<int> colors =
  {
    kBlack,
    kRed,
    kGreen,
    kViolet,
    kOrange,
  };

  std::vector<int> styles =
  {
    kOpenCircle,
    kOpenSquare,
    kOpenDiamond,
    kOpenCircle,
    kOpenDiamond,
  };

  std::vector<std::string> legend =
  {
    "CMS p+p 900 GeV",
    "ALICE p+p 5.02 TeV",
    "STAR p+p 200 GeV",
    "UA1 p+#bar{p} 630 GeV",
    "CDF p+#bar{p} 630 GeV",
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.,1.25);

  sPHENIX_ratio->SetLineColor(kBlue);
  sPHENIX_ratio->GetAttLine(0)->SetLineColor(kBlue);
  sPHENIX_ratio->GetAttLine(1)->SetLineColor(kBlue);
  sPHENIX_ratio->SetMarkerColor(kBlue);
  sPHENIX_ratio->SetMarkerStyle(kFullSquare);
  sPHENIX_ratio->SetMarkerSize(0.7);

  sPHENIX_ratio_MB->SetLineColor(kCyan-6);
  sPHENIX_ratio_MB->GetAttLine(0)->SetLineColor(kCyan-6);
  sPHENIX_ratio_MB->GetAttLine(1)->SetLineColor(kCyan-6);
  sPHENIX_ratio_MB->SetMarkerColor(kCyan-6);
  sPHENIX_ratio_MB->SetMarkerStyle(kFullSquare);
  sPHENIX_ratio_MB->SetMarkerSize(0.7);

  draw_all(graphs);
  sPHENIX_ratio_MB->Draw("PS ; Z ; 5 s=0.5");
  sPHENIX_ratio->Draw("PS ; Z ; 5 s=0.5");

  TLegend* l = build_legend_nodraw(graphs,legend,0.12,0.7,0.88,0.9,2);
  l->AddEntry(sPHENIX_ratio,"sPHENIX p+p 200 GeV streaming");
  l->AddEntry(sPHENIX_ratio_MB,"sPHENIX p+p 200 GeV MB");
  l->Draw("n");
}
