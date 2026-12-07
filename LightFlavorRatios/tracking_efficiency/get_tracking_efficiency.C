#include "../config/binning.h"

void get_tracking_efficiency(const std::string& infile = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/merged_tracking_efficiency.root", const std::string& outfile = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction.root",const std::string& numerator_name = "Lambda0", const std::string& numerator_title = "(#Lambda+#bar{#Lambda})",const std::string& denominator_name = "K_S0",const std::string& denominator_title = "K_{S}^{0}")
{
  TFile* f = TFile::Open(infile.c_str());
  std::vector<HistogramInfo> variables = 
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_phi_bins,
    BinInfo::final_rapidity_bins
  };

  TFile* f_out = new TFile(outfile.c_str(),"RECREATE");

  std::vector<TH1F*> numerator_unweighted_selfscaled;
  std::vector<TH1F*> numerator_weighted_selfscaled;
  std::vector<TH1F*> denominator_unweighted_selfscaled;
  std::vector<TH1F*> denominator_weighted_selfscaled;

  std::vector<TH1F*> numerator_unweighted_medianscaled;
  std::vector<TH1F*> numerator_weighted_medianscaled;
  std::vector<TH1F*> denominator_unweighted_medianscaled;
  std::vector<TH1F*> denominator_weighted_medianscaled;

  std::vector<TH1F*> numerator_unweighted_MCscaled;
  std::vector<TH1F*> numerator_weighted_MCscaled;
  std::vector<TH1F*> denominator_unweighted_MCscaled;
  std::vector<TH1F*> denominator_weighted_MCscaled;

  for(HistogramInfo& hinfo : variables)
  {
    numerator_unweighted_selfscaled.push_back((TH1F*)f->Get((numerator_name+"_unweighted_selfscaled_vs"+hinfo.name).c_str()));
    numerator_weighted_selfscaled.push_back((TH1F*)f->Get((numerator_name+"_weighted_selfscaled_vs"+hinfo.name).c_str()));
    denominator_unweighted_selfscaled.push_back((TH1F*)f->Get((denominator_name+"_unweighted_selfscaled_vs"+hinfo.name).c_str()));
    denominator_weighted_selfscaled.push_back((TH1F*)f->Get((denominator_name+"_weighted_selfscaled_vs"+hinfo.name).c_str()));

    numerator_unweighted_medianscaled.push_back((TH1F*)f->Get((numerator_name+"_unweighted_medianscaled_vs"+hinfo.name).c_str()));
    numerator_weighted_medianscaled.push_back((TH1F*)f->Get((numerator_name+"_weighted_medianscaled_vs"+hinfo.name).c_str()));
    denominator_unweighted_medianscaled.push_back((TH1F*)f->Get((denominator_name+"_unweighted_medianscaled_vs"+hinfo.name).c_str()));
    denominator_weighted_medianscaled.push_back((TH1F*)f->Get((denominator_name+"_weighted_medianscaled_vs"+hinfo.name).c_str()));

    numerator_unweighted_MCscaled.push_back((TH1F*)f->Get((numerator_name+"_unweighted_MCscaled_vs"+hinfo.name).c_str()));
    numerator_weighted_MCscaled.push_back((TH1F*)f->Get((numerator_name+"_weighted_MCscaled_vs"+hinfo.name).c_str()));
    denominator_unweighted_MCscaled.push_back((TH1F*)f->Get((denominator_name+"_unweighted_MCscaled_vs"+hinfo.name).c_str()));
    denominator_weighted_MCscaled.push_back((TH1F*)f->Get((denominator_name+"_weighted_MCscaled_vs"+hinfo.name).c_str()));
  }

  std::vector<TH1F*> numerator_residual_tracking_correction_selfscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_selfscaled;
  std::vector<TH1F*> tracking_efficiency_correction_selfscaled;

  std::vector<TH1F*> numerator_residual_tracking_correction_medianscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_medianscaled;
  std::vector<TH1F*> tracking_efficiency_correction_medianscaled;

  std::vector<TH1F*> numerator_residual_tracking_correction_MCscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_MCscaled;
  std::vector<TH1F*> tracking_efficiency_correction_MCscaled;

  for(HistogramInfo& hinfo : variables)
  {
    numerator_residual_tracking_correction_selfscaled.push_back(makeHistogram(numerator_name+"_resid_tracking_correction_selfscaled",numerator_title+" residual tracking correction (self-scaled)",hinfo));
    denominator_residual_tracking_correction_selfscaled.push_back(makeHistogram(denominator_name+"_resid_tracking_correction_selfscaled",denominator_title+" residual tracking correction (self-scaled)",hinfo));
    tracking_efficiency_correction_selfscaled.push_back(makeHistogram(numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_selfscaled",numerator_title+"/"+denominator_title+" tracking efficiency correction (self-scaled)",hinfo));

    numerator_residual_tracking_correction_medianscaled.push_back(makeHistogram(numerator_name+"_resid_tracking_correction_medianscaled",numerator_title+" residual tracking correction (median-scaled)",hinfo));
    denominator_residual_tracking_correction_medianscaled.push_back(makeHistogram(denominator_name+"_resid_tracking_correction_medianscaled",denominator_title+" residual tracking correction (median-scaled)",hinfo));
    tracking_efficiency_correction_medianscaled.push_back(makeHistogram(numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_medianscaled",numerator_title+"/"+denominator_title+" tracking efficiency correction (median-scaled)",hinfo));

    numerator_residual_tracking_correction_MCscaled.push_back(makeHistogram(numerator_name+"_resid_tracking_correction_MCscaled",numerator_title+" residual tracking correction (spectrum-scaled)",hinfo));
    denominator_residual_tracking_correction_MCscaled.push_back(makeHistogram(denominator_name+"_resid_tracking_correction_MCscaled",denominator_title+" residual tracking correction (spectrum-scaled)",hinfo));
    tracking_efficiency_correction_MCscaled.push_back(makeHistogram(numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_MCscaled",numerator_title+"/"+denominator_title+" tracking efficiency correction (spectrum-scaled)",hinfo));
  }

  for(int i=0;i<variables.size();i++)
  {
    numerator_residual_tracking_correction_selfscaled[i]->Divide(numerator_weighted_selfscaled[i],numerator_unweighted_selfscaled[i]);
    denominator_residual_tracking_correction_selfscaled[i]->Divide(denominator_weighted_selfscaled[i],denominator_unweighted_selfscaled[i]);
    tracking_efficiency_correction_selfscaled[i]->Divide(numerator_residual_tracking_correction_selfscaled[i],denominator_residual_tracking_correction_selfscaled[i]);

    numerator_residual_tracking_correction_medianscaled[i]->Divide(numerator_weighted_medianscaled[i],numerator_unweighted_medianscaled[i]);
    denominator_residual_tracking_correction_medianscaled[i]->Divide(denominator_weighted_medianscaled[i],denominator_unweighted_medianscaled[i]);
    tracking_efficiency_correction_medianscaled[i]->Divide(numerator_residual_tracking_correction_medianscaled[i],denominator_residual_tracking_correction_medianscaled[i]);

    numerator_residual_tracking_correction_MCscaled[i]->Divide(numerator_weighted_MCscaled[i],numerator_unweighted_MCscaled[i]);
    denominator_residual_tracking_correction_MCscaled[i]->Divide(denominator_weighted_MCscaled[i],denominator_unweighted_MCscaled[i]);
    tracking_efficiency_correction_MCscaled[i]->Divide(numerator_residual_tracking_correction_MCscaled[i],denominator_residual_tracking_correction_MCscaled[i]);
  }

  for(const std::vector<TH1F*>& vh : {numerator_weighted_selfscaled, numerator_unweighted_selfscaled, denominator_weighted_selfscaled, denominator_unweighted_selfscaled, numerator_residual_tracking_correction_selfscaled, denominator_residual_tracking_correction_selfscaled, tracking_efficiency_correction_selfscaled, numerator_weighted_medianscaled, numerator_unweighted_medianscaled, denominator_weighted_medianscaled, denominator_unweighted_medianscaled, numerator_residual_tracking_correction_medianscaled, denominator_residual_tracking_correction_medianscaled, tracking_efficiency_correction_medianscaled, numerator_weighted_MCscaled, numerator_unweighted_MCscaled, denominator_weighted_MCscaled, denominator_unweighted_MCscaled, numerator_residual_tracking_correction_MCscaled, denominator_residual_tracking_correction_MCscaled, tracking_efficiency_correction_MCscaled})
  {
    for(TH1F* h : vh)
    {
      h->Write();
    }
  }
}
