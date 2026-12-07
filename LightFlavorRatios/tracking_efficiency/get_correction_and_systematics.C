#include "../config/binning.h"

void get_correction_and_systematics(const std::string& filename_run1 = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction_79516.root",
                                    const std::string& filename_run2 = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction_79528.root", 
                                    const std::string& outfilename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction_withsystematics.root",
                                    const std::string& numerator_name = "Lambda0", const std::string& denominator_name = "K_S0")
{
  std::vector<HistogramInfo> variables = 
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_phi_bins,
    BinInfo::final_rapidity_bins
  };

  TFile* infile_run1 = TFile::Open(filename_run1.c_str());
  TFile* infile_run2 = TFile::Open(filename_run2.c_str());

  TFile* outfile = new TFile(outfilename.c_str(),"RECREATE");

  for(HistogramInfo& hinfo : variables)
  {
    TH1F* resid_numerator_correction_run1 = (TH1F*)infile_run1->Get((numerator_name+"_resid_tracking_correction_medianscaled_vs"+hinfo.name).c_str());
    TH1F* resid_denominator_correction_run1 = (TH1F*)infile_run1->Get((denominator_name+"_resid_tracking_correction_medianscaled_vs"+hinfo.name).c_str());
    TH1F* tracking_efficiency_correction_run1 = (TH1F*)infile_run1->Get((numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_medianscaled_vs"+hinfo.name).c_str());

    TH1F* resid_numerator_correction_run2 = (TH1F*)infile_run2->Get((numerator_name+"_resid_tracking_correction_medianscaled_vs"+hinfo.name).c_str());
    TH1F* resid_denominator_correction_run2 = (TH1F*)infile_run2->Get((denominator_name+"_resid_tracking_correction_medianscaled_vs"+hinfo.name).c_str());
    TH1F* tracking_efficiency_correction_run2 = (TH1F*)infile_run2->Get((numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_medianscaled_vs"+hinfo.name).c_str());

    TH1F* resid_numerator_correction_mean = (TH1F*)resid_numerator_correction_run1->Clone((numerator_name+"_resid_tracking_correction_mean_vs"+hinfo.name).c_str());
    TH1F* resid_denominator_correction_mean = (TH1F*)resid_denominator_correction_run1->Clone((denominator_name+"_resid_tracking_correction_mean_vs"+hinfo.name).c_str());
    TH1F* tracking_efficiency_correction_mean = (TH1F*)tracking_efficiency_correction_run1->Clone((numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_mean_vs"+hinfo.name).c_str());

    TH1F* resid_numerator_correction_syserr = (TH1F*)resid_numerator_correction_run1->Clone((numerator_name+"_resid_tracking_correction_syserr_vs"+hinfo.name).c_str());
    TH1F* resid_denominator_correction_syserr = (TH1F*)resid_denominator_correction_run1->Clone((denominator_name+"_resid_tracking_correction_syserr_vs"+hinfo.name).c_str());
    TH1F* tracking_efficiency_correction_syserr = (TH1F*)tracking_efficiency_correction_run1->Clone((numerator_name+"_over_"+denominator_name+"_tracking_efficiency_correction_syserr_vs"+hinfo.name).c_str());

    for(int i=1;i<=resid_numerator_correction_mean->GetNbinsX();i++)
    {
      resid_numerator_correction_mean->SetBinContent(i,0.5*(resid_numerator_correction_run1->GetBinContent(i) + resid_numerator_correction_run2->GetBinContent(i)));
      resid_numerator_correction_mean->SetBinError(i,0.5*sqrt(pow(resid_numerator_correction_run1->GetBinError(i),2) + pow(resid_numerator_correction_run2->GetBinError(i),2)));
      resid_numerator_correction_syserr->SetBinContent(i,0.5*fabs(resid_numerator_correction_run1->GetBinContent(i) - resid_numerator_correction_run2->GetBinContent(i)));

      resid_denominator_correction_mean->SetBinContent(i,0.5*(resid_denominator_correction_run1->GetBinContent(i) + resid_denominator_correction_run2->GetBinContent(i)));
      resid_denominator_correction_mean->SetBinError(i,0.5*sqrt(pow(resid_denominator_correction_run1->GetBinError(i),2) + pow(resid_denominator_correction_run2->GetBinError(i),2)));
      resid_denominator_correction_syserr->SetBinContent(i,0.5*fabs(resid_denominator_correction_run1->GetBinContent(i) - resid_denominator_correction_run2->GetBinContent(i)));

      tracking_efficiency_correction_mean->SetBinContent(i,0.5*(tracking_efficiency_correction_run1->GetBinContent(i) + tracking_efficiency_correction_run2->GetBinContent(i)));
      tracking_efficiency_correction_mean->SetBinError(i,0.5*sqrt(pow(tracking_efficiency_correction_run1->GetBinError(i),2) + pow(tracking_efficiency_correction_run2->GetBinError(i),2)));
      tracking_efficiency_correction_syserr->SetBinContent(i,0.5*fabs(tracking_efficiency_correction_run1->GetBinContent(i) - tracking_efficiency_correction_run2->GetBinContent(i)));
    }

    resid_numerator_correction_run1->Write();
    resid_numerator_correction_run2->Write();
    resid_numerator_correction_mean->Write();
    resid_numerator_correction_syserr->Write();

    resid_denominator_correction_run1->Write();
    resid_denominator_correction_run2->Write();
    resid_denominator_correction_mean->Write();
    resid_denominator_correction_syserr->Write();

    tracking_efficiency_correction_run1->Write();
    tracking_efficiency_correction_run2->Write();
    tracking_efficiency_correction_mean->Write();
    tracking_efficiency_correction_syserr->Write();
    
  }
}
