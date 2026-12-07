#include "plot_util.C"

#include "STAR_fromspectra.C"

void sPHENIX_STAR_LHCb_parity()
{
  std::vector<TGraphAsymmErrors*> STAR_plots = get_STAR_results_fromspectra();

  TFile* f_LHCb_0p9TeV_ratio = TFile::Open("HEPData-ins917009-v2-Table_6.root");
  TFile* f_LHCb_7TeV_ratio = TFile::Open("HEPData-ins917009-v2-Table_14.root");
  TGraphAsymmErrors* LHCb_0p9TeV_ratio = (TGraphAsymmErrors*)f_LHCb_0p9TeV_ratio->Get("Table 6/Graph1D_y1");
  TGraphAsymmErrors* LHCb_7TeV_ratio = (TGraphAsymmErrors*)f_LHCb_7TeV_ratio->Get("Table 14/Graph1D_y1");

  TFile* f_sPHENIX_result_pos = TFile::Open("../yield_and_ratios/result_pos.root");
  TFile* f_sPHENIX_result_neg = TFile::Open("../yield_and_ratios/result_neg.root");
  TGraphMultiErrors* sPHENIX_ratio_pos = (TGraphMultiErrors*)f_sPHENIX_result_pos->Get("ratio_sys_vspT");
  TGraphMultiErrors* sPHENIX_ratio_neg = (TGraphMultiErrors*)f_sPHENIX_result_neg->Get("ratio_sys_vspT");

  TFile* f_sPHENIX_result_pos_MB = TFile::Open("../yield_and_ratios/result_MB_pos.root");
  TFile* f_sPHENIX_result_neg_MB = TFile::Open("../yield_and_ratios/result_MB_neg.root");
  TGraphMultiErrors* sPHENIX_ratio_pos_MB = (TGraphMultiErrors*)f_sPHENIX_result_pos_MB->Get("ratio_sys_vspT");
  TGraphMultiErrors* sPHENIX_ratio_neg_MB = (TGraphMultiErrors*)f_sPHENIX_result_neg_MB->Get("ratio_sys_vspT");

  std::vector<TGraphAsymmErrors*> graphs =
  {
    x_cropped_copy(STAR_plots[1],0.,5.),
    x_cropped_copy(STAR_plots[2],0.,5.),
    x_cropped_copy(LHCb_0p9TeV_ratio,0.,5.),
    x_cropped_copy(LHCb_7TeV_ratio,0.,5.)
  };

  std::vector<int> colors =
  {
    kRed,
    kGreen,
    kViolet,
    kOrange,
  };

  std::vector<int> styles =
  {
    kOpenDiamond,
    kOpenDiamond,
    kOpenCircle,
    kOpenCircle,
  };

  std::vector<std::string> legend =
  {
    "STAR #Lambda/K_{S}",
    "STAR #bar{#Lambda}/K_{S}",
    "LHCb 0.9TeV #bar{#Lambda}/K_{S}",
    "LHCb 7TeV #bar{#Lambda}/K_{S}"
  };

  format_graphs(graphs,colors,styles,"p_{T} [GeV/c]","ratio",1.,1.2);

  sPHENIX_ratio_pos->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos->GetAttLine(0)->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos->GetAttLine(1)->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos->SetMarkerColor(kTeal-5);
  sPHENIX_ratio_pos->SetMarkerStyle(kFullSquare);
  sPHENIX_ratio_pos->SetMarkerSize(0.7);

  sPHENIX_ratio_neg->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg->GetAttLine(0)->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg->GetAttLine(1)->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg->SetMarkerColor(kCyan+3);
  sPHENIX_ratio_neg->SetMarkerStyle(kFullSquare);
  sPHENIX_ratio_neg->SetMarkerSize(0.7);

  sPHENIX_ratio_pos_MB->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos_MB->GetAttLine(0)->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos_MB->GetAttLine(1)->SetLineColor(kTeal-5);
  sPHENIX_ratio_pos_MB->SetMarkerColor(kTeal-5);
  sPHENIX_ratio_pos_MB->SetMarkerStyle(kOpenSquare);
  sPHENIX_ratio_pos_MB->SetMarkerSize(0.7);

  sPHENIX_ratio_neg_MB->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg_MB->GetAttLine(0)->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg_MB->GetAttLine(1)->SetLineColor(kCyan+3);
  sPHENIX_ratio_neg_MB->SetMarkerColor(kCyan+3);
  sPHENIX_ratio_neg_MB->SetMarkerStyle(kOpenSquare);
  sPHENIX_ratio_neg_MB->SetMarkerSize(0.7);

  draw_all(graphs);
  sPHENIX_ratio_pos_MB->Draw("PS ; Z ; 5 s=0.5");
  sPHENIX_ratio_neg_MB->Draw("PS ; Z ; 5 s=0.5");  
  sPHENIX_ratio_pos->Draw("PS ; Z ; 5 s=0.5");
  sPHENIX_ratio_neg->Draw("PS ; Z ; 5 s=0.5");

  TLegend* l = build_legend_nodraw(graphs,legend,0.18,0.7,0.88,0.9,2);
  l->AddEntry(sPHENIX_ratio_pos,"sPHENIX #Lambda/K_{S} streaming");
  l->AddEntry(sPHENIX_ratio_neg,"sPHENIX #bar{#Lambda}/K_{S} streaming");
  l->AddEntry(sPHENIX_ratio_pos_MB,"sPHENIX #Lambda/K_{S} MB");
  l->AddEntry(sPHENIX_ratio_neg_MB,"sPHENIX #bar{#Lambda}/K_{S} MB");
  l->Draw("n");
}
