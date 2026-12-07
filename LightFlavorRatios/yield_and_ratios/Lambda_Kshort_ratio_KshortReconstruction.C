#include "../util/DifferentialContainer.h"

#include "../corrections/EfficiencyCorrection.h"
#include "../corrections/LambdaFeedDownCorrection.h"
#include "../corrections/GeoAcceptanceCorrection.h"
#include "../corrections/TrivialEfficiencyCorrection.h"

#include "calculate_ratios.C"
#include "LambdaModel.h"
#include "KshortModel.h"

void Lambda_Kshort_ratio_KshortReconstruction()
{
  TFile* Ks_file = TFile::Open("../mass_histograms/Kshort_hists.root");
  TFile* Lambda_file = TFile::Open("../mass_histograms/Lambda_hists.root");

  TH1F* Ks_mass = (TH1F*)Ks_file->Get("Kshort_mass");
  TH1F* lambda_mass = (TH1F*)lambda_file->Get("lambda_mass");

  std::vector<DifferentialContainer> Ks_distributions =
  {
    DifferentialContainer(Ks_file,"K_S0",BinInfo::final_pt_bins),
    DifferentialContainer(Ks_file,"K_S0",BinInfo::final_rapidity_bins),
    DifferentialContainer(Ks_file,"K_S0",BinInfo::final_phi_bins),
    DifferentialContainer(Ks_file,"K_S0",BinInfo::final_ntrack_bins)
  };

  std::vector<DifferentialContainer> lambda_distributions =
  {
    DifferentialContainer(lambda_file,"Lambda0",BinInfo::final_pt_bins),
    DifferentialContainer(lambda_file,"Lambda0",BinInfo::final_rapidity_bins),
    DifferentialContainer(lambda_file,"Lambda0",BinInfo::final_phi_bins),
    DifferentialContainer(lambda_file,"Lambda0",BinInfo::final_ntrack_bins)
  };

  std::vector<HistogramInfo> variables =
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_rapidity_bins,
    BinInfo::final_phi_bins,
  };

  KshortModel kshort_model;
  LambdaModel lambda_model;

  

  std::string fd_filename = "/sphenix/tg/tg01/hf/hjheng/HF-analysis/simulation/Pythia_ppMinBias/cascade_feeddown/Cascade_feeddown_fraction.root";
  std::vector<std::vector<std::shared_ptr<CorrectionHistogram1D>>> corrections(variables.size());
  // pT
  corrections[0].push_back(std::make_shared<LambdaFeedDownCorrection>(fd_filename,"h_feeddown_frac_xi_all"));
  corrections[0].push_back(std::make_shared<EfficiencyCorrection>());
  corrections[0].push_back(std::make_shared<GeoAcceptanceCorrection>("/sphenix/u/cdean/analysis/LightFlavorRatios/geometric_acceptance/analysis/plots/Lambda0_to_KS0_geometric_acceptance_ratio.root","pT"));

  // eta
  corrections[1].push_back(std::make_shared<LambdaFeedDownCorrection>(fd_filename,"h_feeddown_frac_xi_eta_all"));
  corrections[1].push_back(std::make_shared<TrivialEfficiencyCorrection>());
  corrections[1].push_back(std::make_shared<GeoAcceptanceCorrection>("/sphenix/u/cdean/analysis/LightFlavorRatios/geometric_acceptance/analysis/plots/Lambda0_to_KS0_geometric_acceptance_ratio_eta.root","Lambda0_inGeo_#eta"));

  // rapidity
  corrections[2].push_back(std::make_shared<LambdaFeedDownCorrection>(fd_filename,"h_feeddown_frac_xi_rapidity_all"));
  corrections[2].push_back(std::make_shared<TrivialEfficiencyCorrection>());
  corrections[2].push_back(std::make_shared<GeoAcceptanceCorrection>("/sphenix/u/cdean/analysis/LightFlavorRatios/geometric_acceptance/analysis/plots/Lambda0_to_KS0_geometric_acceptance_ratio_rap.root","Lambda0_inGeo_y"));

  // phi
  corrections[3].push_back(std::make_shared<LambdaFeedDownCorrection>(fd_filename,"h_feeddown_frac_xi_phi_all"));
  corrections[3].push_back(std::make_shared<TrivialEfficiencyCorrection>());
  corrections[3].push_back(std::make_shared<GeoAcceptanceCorrection>("/sphenix/u/cdean/analysis/LightFlavorRatios/geometric_acceptance/analysis/plots/Lambda0_to_KS0_geometric_acceptance_ratio_phi.root","Lambda0_inGeo_#phi"));

  calculate_ratios(lambda_dh,Ks_dh,lambda_model,kshort_model,
                   "lambdaKsratio","#Lambda/2K_{S}^{0} ratio",1./2.,true,
                   variables,corrections);

}
