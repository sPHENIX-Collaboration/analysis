#include "plot_util.C"

#include "sPhenixStyle.C"

void sPHENIX_MB_parity_comparison()
{
  SetsPhenixStyle();

  TFile* f_sPHENIX_result = TFile::Open("../yield_and_ratios/result_MB.root");
  TFile* f_sPHENIX_result_pos = TFile::Open("../yield_and_ratios/result_MB_pos.root");
  TFile* f_sPHENIX_result_neg = TFile::Open("../yield_and_ratios/result_MB_neg.root");
  TGraphMultiErrors* sPHENIX_ratio = (TGraphMultiErrors*)f_sPHENIX_result->Get("ratio_sys_vspT");
  TGraphMultiErrors* sPHENIX_ratio_pos = x_shifted_copy((TGraphMultiErrors*)f_sPHENIX_result_pos->Get("ratio_sys_vspT"),0.01);
  TGraphMultiErrors* sPHENIX_ratio_neg = x_shifted_copy((TGraphMultiErrors*)f_sPHENIX_result_neg->Get("ratio_sys_vspT"),-0.01);

  double max_y_all = 0.;
  for(TGraphMultiErrors* g : {sPHENIX_ratio,sPHENIX_ratio_pos,sPHENIX_ratio_neg})
  {
    max_y_all = std::max(max_y_all,get_max_y_value(g));
  }

  sPHENIX_ratio->SetMinimum(0.);
  sPHENIX_ratio->SetMaximum(1.2*max_y_all);

  sPHENIX_ratio->SetLineColor(kBlue);
  sPHENIX_ratio->GetAttLine(0)->SetLineColor(kBlue);
  sPHENIX_ratio->GetAttLine(1)->SetLineColor(kBlue);
  sPHENIX_ratio->SetMarkerColor(kBlue);
  sPHENIX_ratio->SetMarkerStyle(kFullSquare);
  sPHENIX_ratio->SetMarkerSize(0.7);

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

  sPHENIX_ratio->Draw("APS ; Z ; 5 s=0.5");
  sPHENIX_ratio_pos->Draw("PS ; Z ; 5 s=0.5");
  sPHENIX_ratio_neg->Draw("PS ; Z ; 5 s=0.5");

  TLegend* l = new TLegend(0.7,0.7,0.88,0.9);
  l->AddEntry(sPHENIX_ratio,"(#Lambda +#bar{#Lambda})/2K_{S}^{0}");
  l->AddEntry(sPHENIX_ratio_pos,"#Lambda/K_{S}^{0}");
  l->AddEntry(sPHENIX_ratio_neg,"#bar{#Lambda}/K_{S}^{0}");
  l->Draw("n");
}
