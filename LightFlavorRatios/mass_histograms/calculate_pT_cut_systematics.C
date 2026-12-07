#include "../config/binning.h"
#include "../util/HistogramTools.h"

void calculate_pT_cut_systematics(const std::string& numerator_pTcut_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_polyseed.root",
                                  const std::string& denominator_pTcut_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_MC_polyseed.root",
                                  const std::string& numerator_nocut_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_polyseed_zerodaughterpT.root",
                                  const std::string& denominator_nocut_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_MC_polyseed_zerodaughterpT.root",
                                  const std::string& outfilename = "pTcut_syserr.root",
                                  const std::string& numerator_name = "Lambda0",
                                  const std::string& denominator_name = "K_S0")
{
  TFile* f_numerator_pTcut = TFile::Open(numerator_pTcut_filename.c_str());
  TFile* f_denominator_pTcut = TFile::Open(denominator_pTcut_filename.c_str());
  TFile* f_numerator_nocut = TFile::Open(numerator_nocut_filename.c_str());
  TFile* f_denominator_nocut = TFile::Open(denominator_nocut_filename.c_str());

  TFile* f_out = new TFile(outfilename.c_str(),"RECREATE");

  std::vector<HistogramInfo> variables = 
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_phi_bins,
    BinInfo::final_rapidity_bins
  };

  for(HistogramInfo& hinfo : variables)
  {
    TH1F* pTcut_systematic = makeHistogram(hinfo,"pTcut_syserr_vs"+hinfo.name,"pT cut systematic uncertainty vs. "+hinfo.title);

    for(int bin=1; bin<= hinfo.bins.size()-1; bin++)
    {
      std::string numerator_hname = "truthsignal_"+numerator_name+"_mass_vs"+hinfo.name+"_"+std::to_string(bin);
      std::string denominator_hname = "truthsignal_"+denominator_name+"_mass_vs"+hinfo.name+"_"+std::to_string(bin);

      TH1F* h_numerator_pTcut = (TH1F*)f_numerator_pTcut->Get(numerator_hname.c_str());
      TH1F* h_denominator_pTcut = (TH1F*)f_denominator_pTcut->Get(denominator_hname.c_str());
      TH1F* h_numerator_nocut = (TH1F*)f_numerator_nocut->Get(numerator_hname.c_str());
      TH1F* h_denominator_nocut = (TH1F*)f_denominator_nocut->Get(denominator_hname.c_str());

      double ratio_pTcut = (double)h_numerator_pTcut->Integral()/(double)h_denominator_pTcut->Integral();
      double ratio_nocut = (double)h_numerator_nocut->Integral()/(double)h_denominator_nocut->Integral();
      double ratio_syserr = fabs(ratio_pTcut - ratio_nocut)/(ratio_pTcut + ratio_nocut);
      std::cout << hinfo.title << " bin " << bin << " pTcut " << ratio_pTcut << " nocut " << ratio_nocut << " syserr " << ratio_syserr << std::endl;

      pTcut_systematic->SetBinContent(bin,ratio_syserr);
    }

    pTcut_systematic->Write();
  }
}
