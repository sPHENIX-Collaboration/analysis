#include "plot_util.C"

void sPHENIX_result_vsy()
{
  TFile* f_LHCb_0p9TeV_ratio_vsy = TFile::Open("HEPData-ins917009-v2-Table_4.root");
  TFile* f_LHCb_7TeV_ratio_vsy = TFile::Open("HEPData-ins917009-v2-Table_12.root");
  TFile* f_CMS_0p9TeV_7TeV_ratio_vsy = TFile::Open("HEPData-ins890166-v1-Table_9.root");

  TGraphAsymmErrors* LHCb_0p9TeV_ratio_vsy = (TGraphAsymmErrors*)f_LHCb_0p9TeV_ratio_vsy->Get("Table 4/Graph1D_y1");
  TGraphAsymmErrors* LHCb_7TeV_ratio_vsy = (TGraphAsymmErrors*)f_LHCb_7TeV_ratio_vsy->Get("Table 12/Graph1D_y1");

  TGraphAsymmErrors* CMS_ratio_0p9TeV_vsy = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vsy->Get("Table 9/Graph1D_y1");
  TGraphAsymmErrors* CMS_ratio_7TeV_vsy = (TGraphAsymmErrors*)f_CMS_0p9TeV_7TeV_ratio_vsy->Get("Table 9/Graph1D_y2");

  TFile* f_sPHENIX_result = TFile::Open("../yield_and_ratios/result.root");
  TGraphMultiErrors* sPHENIX_ratio = (TGraphMultiErrors*)f_sPHENIX_result->Get("ratio_sys_vsrapidity");

  TFile* f_sPHENIX_result_MB = TFile::Open("../yield_and_ratios/result_MB.root");
  TGraphMultiErrors* sPHENIX_ratio_MB = (TGraphMultiErrors*)f_sPHENIX_result_MB->Get("ratio_sys_vsrapidity");

  scale_graph_y(CMS_ratio_0p9TeV_vsy,0.5);
  scale_graph_y(CMS_ratio_7TeV_vsy,0.5);

  std::vector<TGraphAsymmErrors*> graphs =
  {
    mirrored_copy(CMS_ratio_0p9TeV_vsy),
    //mirrored_copy(LHCb_0p9TeV_ratio_vsy),
    mirrored_copy(CMS_ratio_7TeV_vsy),
    //mirrored_copy(LHCb_7TeV_ratio_vsy)
  };

  std::vector<int> colors =
  {
    kBlack,
    //kGreen,
    kRed,
    //kViolet
  };

  std::vector<int> styles =
  {
    kOpenCircle,
    //kOpenSquare,
    kOpenCircle,
    //kOpenSquare
  };

  std::vector<std::string> legend =
  {
    "CMS p+p 900 GeV",
    //"LHCb p+p 900 GeV",
    "CMS p+p 7 TeV",
    //"LHCb p+p 7 TeV"
  };

  format_graphs(graphs,colors,styles,"rapidity","(#Lambda+#bar{#Lambda})/2K_{S}^{0}",1.,1.3);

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

  TLegend* l = build_legend_nodraw(graphs,legend,0.12,0.7,0.88,0.9,1);
  l->AddEntry(sPHENIX_ratio,"sPHENIX p+p 200 GeV streaming");
  l->AddEntry(sPHENIX_ratio_MB,"sPHENIX p+p 200 GeV MB");
  l->Draw("n");
}
