#include "../config/cuts.h"
#include "../config/binning.h"
#include "../util/HistogramTools.h"

std::vector<HistogramInfo> variables = 
{
  BinInfo::final_pt_bins,
  BinInfo::final_eta_bins,
  BinInfo::final_phi_bins,
  BinInfo::final_rapidity_bins
};

void fill_mother_histograms(TTree* t, TEntryList* elist, TH3F* occupancy_ratio_pos, TH3F* occupancy_ratio_neg, std::vector<TH1F*>& unweighted_mothers, std::vector<TH1F*>& weighted_mothers, std::vector<float>& diffvar_branches)
{
  float track_1_pT;
  float track_1_eta;
  float track_1_phi;
  float track_2_pT;
  float track_2_eta;
  float track_2_phi;
  char track_1_charge;
  char track_2_charge;

  t->SetBranchAddress("track_1_pT",&track_1_pT);
  t->SetBranchAddress("track_1_pseudorapidity",&track_1_eta);
  t->SetBranchAddress("track_1_phi",&track_1_phi);
  t->SetBranchAddress("track_2_pT",&track_2_pT);
  t->SetBranchAddress("track_2_pseudorapidity",&track_2_eta);
  t->SetBranchAddress("track_2_phi",&track_2_phi);
  t->SetBranchAddress("track_1_charge",&track_1_charge);
  t->SetBranchAddress("track_2_charge",&track_2_charge);

  size_t nentries = t->GetEntries();

  for(int ie=0;ie<elist->GetN();ie++)
  {
    if(ie % 10000 == 0) std::cout << elist->GetEntry(ie) << " / " << nentries << std::endl;

    t->GetEntry(elist->GetEntry(ie));

    //std::cout << "track 1 (pT, eta, phi) = (" << track_1_pT << ", " << track_1_eta << ", " << track_1_phi << ")" << std::endl;
    //std::cout << "track 2 (pT, eta, phi) = (" << track_2_pT << ", " << track_2_eta << ", " << track_2_phi << ")" << std::endl;

    TH3F* occupancy_ratio_track1 = (track_1_charge > 0)? occupancy_ratio_pos : occupancy_ratio_neg;
    TH3F* occupancy_ratio_track2 = (track_2_charge > 0)? occupancy_ratio_pos : occupancy_ratio_neg;

    int track_1_pT_bin = occupancy_ratio_track1->GetXaxis()->FindFixBin(track_1_pT);
    int track_2_pT_bin = occupancy_ratio_track2->GetXaxis()->FindFixBin(track_2_pT);
    int track_1_eta_bin = occupancy_ratio_track1->GetYaxis()->FindFixBin(track_1_eta);
    int track_2_eta_bin = occupancy_ratio_track2->GetYaxis()->FindFixBin(track_2_eta);
    int track_1_phi_bin = occupancy_ratio_track1->GetZaxis()->FindFixBin(track_1_phi);
    int track_2_phi_bin = occupancy_ratio_track2->GetZaxis()->FindFixBin(track_2_phi);

    //std::cout << "track 1 (pT, eta, phi) bin = (" << track_1_pT_bin << ", " << track_1_eta_bin << ", " << track_1_phi_bin << ")" << std::endl;
    //std::cout << "track 2 (pT, eta, phi) bin = (" << track_2_pT_bin << ", " << track_2_eta_bin << ", " << track_2_phi_bin << ")" << std::endl;

    bool accepted_candidate = true;

    if(track_1_pT_bin==0 || track_2_pT_bin==0 || track_1_eta_bin==0 || track_1_eta_bin==(occupancy_ratio_track1->GetNbinsY()+1) || track_2_eta_bin==0 || track_2_eta_bin==(occupancy_ratio_track2->GetNbinsY()+1))
    {
      std::cout << "rejecting candidate" << std::endl;
      accepted_candidate = false;
    }

    if(track_1_pT_bin==(occupancy_ratio_track1->GetNbinsX()+1))
    {
      track_1_pT_bin = occupancy_ratio_track1->GetNbinsX();
      std::cout << "track 1 pT bin capped at " << occupancy_ratio_track1->GetNbinsX();
    }

    if(track_2_pT_bin==(occupancy_ratio_track2->GetNbinsX()+1))
    {
      track_2_pT_bin = occupancy_ratio_track2->GetNbinsX();
      std::cout << "track 2 pT bin capped at " << occupancy_ratio_track2->GetNbinsX();
    }

    double track_1_weight = occupancy_ratio_track1->GetBinContent(occupancy_ratio_track1->GetBin(track_1_pT_bin,track_1_eta_bin,track_1_phi_bin));
    double track_2_weight = occupancy_ratio_track2->GetBinContent(occupancy_ratio_track2->GetBin(track_2_pT_bin,track_2_eta_bin,track_2_phi_bin));

    //std::cout << "track 1 weight " << track_1_weight << std::endl;
    //std::cout << "track 2 weight " << track_2_weight << std::endl;

    for(int ivar=0;ivar<diffvar_branches.size();ivar++)
    {
      if(accepted_candidate)
      {
        unweighted_mothers[ivar]->Fill(diffvar_branches[ivar]);
        weighted_mothers[ivar]->Fill(diffvar_branches[ivar],track_1_weight*track_2_weight);
      }
    }
  }
}
										      
void calculate_resonance_tracking_efficiency(const std::string& infile_numerator = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/bcoSkimmedDataSample/Lambda_run3pp_looseCuts_20260608_bco_skimmed.root", 
                                             const std::string& infile_denominator = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/bcoSkimmedDataSample/Kshort_run3pp_looseCuts_20260608_bco_skimmed.root",
                                             const std::string& infile_occupancyratio = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio.root", 
                                             const std::string& outfile = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction.root",
                                             const HistogramInfo& numerator_massbins = BinInfo::Lambda0_data_mass_bins, 
                                             const CutSettings& numerator_cuts = StandardCuts::data_Lambda0_cuts, 
                                             const std::string& numerator_title = "(#Lambda+#bar{#Lambda})", 
                                             const HistogramInfo& denominator_massbins = BinInfo::K_S0_data_mass_bins, 
                                             const CutSettings& denominator_cuts = StandardCuts::data_K_S0_cuts, 
                                             const std::string& denominator_title = "K_{S}^{0}")
{
  TFile* f_occupancyratio = TFile::Open(infile_occupancyratio.c_str());

  TH3F* occupancy_ratio_selfscaled_pos = (TH3F*)f_occupancyratio->Get("self_scaled_data_occupancy_pos");
  TH3F* occupancy_ratio_medianscaled_pos = (TH3F*)f_occupancyratio->Get("median_scaled_data_occupancy_pos");
  TH3F* occupancy_ratio_MCscaled_pos = (TH3F*)f_occupancyratio->Get("occupancy_ratio_pos");
  TH3F* occupancy_ratio_selfscaled_neg = (TH3F*)f_occupancyratio->Get("self_scaled_data_occupancy_neg");
  TH3F* occupancy_ratio_medianscaled_neg = (TH3F*)f_occupancyratio->Get("median_scaled_data_occupancy_neg");
  TH3F* occupancy_ratio_MCscaled_neg = (TH3F*)f_occupancyratio->Get("occupancy_ratio_neg");

  TFile* f_numerator = TFile::Open(infile_numerator.c_str());
  TFile* f_denominator = TFile::Open(infile_denominator.c_str());

  TTree* t_numerator = (TTree*)f_numerator->Get("DecayTree");
  TTree* t_denominator = (TTree*)f_denominator->Get("DecayTree");

  TFile* f_out = new TFile(outfile.c_str(),"RECREATE");

  std::vector<float> numerator_diffvar_branches(variables.size());
  std::vector<float> denominator_diffvar_branches(variables.size());

  std::vector<TH1F*> numerator_unweighted_mothers_selfscaled;
  std::vector<TH1F*> numerator_weighted_mothers_selfscaled;
  std::vector<TH1F*> denominator_unweighted_mothers_selfscaled;
  std::vector<TH1F*> denominator_weighted_mothers_selfscaled;

  std::vector<TH1F*> numerator_unweighted_mothers_medianscaled;
  std::vector<TH1F*> numerator_weighted_mothers_medianscaled;
  std::vector<TH1F*> denominator_unweighted_mothers_medianscaled;
  std::vector<TH1F*> denominator_weighted_mothers_medianscaled;

  std::vector<TH1F*> numerator_unweighted_mothers_MCscaled;
  std::vector<TH1F*> numerator_weighted_mothers_MCscaled;
  std::vector<TH1F*> denominator_unweighted_mothers_MCscaled;
  std::vector<TH1F*> denominator_weighted_mothers_MCscaled;

  std::string numerator_name = numerator_cuts.mother_name;
  std::string denominator_name = denominator_cuts.mother_name;

  for(int i=0;i<variables.size();i++)
  {
    numerator_unweighted_mothers_selfscaled.push_back(makeHistogram(numerator_name+"_unweighted_selfscaled",numerator_title+" (unweighted), self-scaled",variables[i]));
    numerator_weighted_mothers_selfscaled.push_back(makeHistogram(numerator_name+"_weighted_selfscaled",numerator_title+" (weighted), self-scaled",variables[i]));
    denominator_unweighted_mothers_selfscaled.push_back(makeHistogram(denominator_name+"_unweighted_selfscaled",denominator_title+" (unweighted), self-scaled",variables[i]));
    denominator_weighted_mothers_selfscaled.push_back(makeHistogram(denominator_name+"_weighted_selfscaled",denominator_title+" (weighted) self-scaled",variables[i]));

    numerator_unweighted_mothers_medianscaled.push_back(makeHistogram(numerator_name+"_unweighted_medianscaled",numerator_title+" (unweighted), MC median-scaled",variables[i]));
    numerator_weighted_mothers_medianscaled.push_back(makeHistogram(numerator_name+"_weighted_medianscaled",numerator_title+" (weighted), MC median-scaled",variables[i]));
    denominator_unweighted_mothers_medianscaled.push_back(makeHistogram(denominator_name+"_unweighted_medianscaled",denominator_title+" (unweighted), MC median-scaled",variables[i]));
    denominator_weighted_mothers_medianscaled.push_back(makeHistogram(denominator_name+"_weighted_medianscaled",denominator_title+" (weighted), MC median-scaled",variables[i]));

    numerator_unweighted_mothers_MCscaled.push_back(makeHistogram(numerator_name+"_unweighted_MCscaled",numerator_title+" (unweighted), MC spectrum-scaled",variables[i]));
    numerator_weighted_mothers_MCscaled.push_back(makeHistogram(numerator_name+"_weighted_MCscaled",numerator_title+" (weighted), MC spectrum-scaled",variables[i]));
    denominator_unweighted_mothers_MCscaled.push_back(makeHistogram(denominator_name+"_unweighted_MCscaled",denominator_title+" (unweighted), MC spectrum-scaled",variables[i]));
    denominator_weighted_mothers_MCscaled.push_back(makeHistogram(denominator_name+"_weighted_MCscaled",denominator_title+" (weighted), MC spectrum-scaled",variables[i]));

    t_numerator->SetBranchAddress((numerator_name+"_"+variables[i].name).c_str(),&(numerator_diffvar_branches[i]));
    t_denominator->SetBranchAddress((denominator_name+"_"+variables[i].name).c_str(),&(denominator_diffvar_branches[i]));
  }

  std::string numerator_reco_cutstring = generate_selection_cutstring(numerator_cuts,variables) +" && "+numerator_massbins.name+">="+std::to_string(numerator_massbins.bins.front())+" && "+numerator_massbins.name+" <= "+std::to_string(numerator_massbins.bins.back());
  std::string denominator_reco_cutstring = generate_selection_cutstring(denominator_cuts,variables) +" && "+denominator_massbins.name+">="+std::to_string(denominator_massbins.bins.front())+" && "+denominator_massbins.name+" <= "+std::to_string(denominator_massbins.bins.back());

  std::cout << "filtering for entries passing reco cuts..." << std::endl;
  t_numerator->Draw(">>numerator_passing_reco_cuts",numerator_reco_cutstring.c_str(),"entrylist goff");
  std::cout << "numerator done" << std::endl;
  t_denominator->Draw(">>denominator_passing_reco_cuts",denominator_reco_cutstring.c_str(),"entrylist goff");
  std::cout << "denominator done" << std::endl;

  TEntryList* numerator_elist_passing_reco_cuts = (TEntryList*)gDirectory->Get("numerator_passing_reco_cuts");
  TEntryList* denominator_elist_passing_reco_cuts = (TEntryList*)gDirectory->Get("denominator_passing_reco_cuts");

  std::cout << "processing numerator tree..." << std::endl;
  fill_mother_histograms(t_numerator,numerator_elist_passing_reco_cuts,occupancy_ratio_selfscaled_pos,occupancy_ratio_selfscaled_neg,numerator_unweighted_mothers_selfscaled,numerator_weighted_mothers_selfscaled,numerator_diffvar_branches);
  fill_mother_histograms(t_numerator,numerator_elist_passing_reco_cuts,occupancy_ratio_medianscaled_pos,occupancy_ratio_medianscaled_neg,numerator_unweighted_mothers_medianscaled,numerator_weighted_mothers_medianscaled,numerator_diffvar_branches);
  fill_mother_histograms(t_numerator,numerator_elist_passing_reco_cuts,occupancy_ratio_MCscaled_pos,occupancy_ratio_MCscaled_neg,numerator_unweighted_mothers_MCscaled,numerator_weighted_mothers_MCscaled,numerator_diffvar_branches);

  std::cout << "processing denominator tree..." << std::endl;
  fill_mother_histograms(t_denominator,denominator_elist_passing_reco_cuts,occupancy_ratio_selfscaled_pos,occupancy_ratio_selfscaled_neg,denominator_unweighted_mothers_selfscaled,denominator_weighted_mothers_selfscaled,denominator_diffvar_branches);
  fill_mother_histograms(t_denominator,denominator_elist_passing_reco_cuts,occupancy_ratio_medianscaled_pos,occupancy_ratio_medianscaled_neg,denominator_unweighted_mothers_medianscaled,denominator_weighted_mothers_medianscaled,denominator_diffvar_branches);
  fill_mother_histograms(t_denominator,denominator_elist_passing_reco_cuts,occupancy_ratio_MCscaled_pos,occupancy_ratio_MCscaled_neg,denominator_unweighted_mothers_MCscaled,denominator_weighted_mothers_MCscaled,denominator_diffvar_branches);

  std::vector<TH1F*> numerator_residual_tracking_correction_selfscaled;
  std::vector<TH1F*> numerator_residual_tracking_correction_medianscaled;
  std::vector<TH1F*> numerator_residual_tracking_correction_MCscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_selfscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_medianscaled;
  std::vector<TH1F*> denominator_residual_tracking_correction_MCscaled;
  std::vector<TH1F*> tracking_efficiency_correction_selfscaled;
  std::vector<TH1F*> tracking_efficiency_correction_medianscaled;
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
    numerator_residual_tracking_correction_selfscaled[i]->Divide(numerator_weighted_mothers_selfscaled[i],numerator_unweighted_mothers_selfscaled[i]);
    denominator_residual_tracking_correction_selfscaled[i]->Divide(denominator_weighted_mothers_selfscaled[i],denominator_unweighted_mothers_selfscaled[i]);
    tracking_efficiency_correction_selfscaled[i]->Divide(numerator_residual_tracking_correction_selfscaled[i],denominator_residual_tracking_correction_selfscaled[i]);

    numerator_residual_tracking_correction_medianscaled[i]->Divide(numerator_weighted_mothers_medianscaled[i],numerator_unweighted_mothers_medianscaled[i]);
    denominator_residual_tracking_correction_medianscaled[i]->Divide(denominator_weighted_mothers_medianscaled[i],denominator_unweighted_mothers_medianscaled[i]);
    tracking_efficiency_correction_medianscaled[i]->Divide(numerator_residual_tracking_correction_medianscaled[i],denominator_residual_tracking_correction_medianscaled[i]);

    numerator_residual_tracking_correction_MCscaled[i]->Divide(numerator_weighted_mothers_MCscaled[i],numerator_unweighted_mothers_MCscaled[i]);
    denominator_residual_tracking_correction_MCscaled[i]->Divide(denominator_weighted_mothers_MCscaled[i],denominator_unweighted_mothers_MCscaled[i]);
    tracking_efficiency_correction_MCscaled[i]->Divide(numerator_residual_tracking_correction_MCscaled[i],denominator_residual_tracking_correction_MCscaled[i]);
  }

  for(const std::vector<TH1F*>& vh : {numerator_weighted_mothers_selfscaled, numerator_unweighted_mothers_selfscaled, denominator_weighted_mothers_selfscaled, denominator_unweighted_mothers_selfscaled, numerator_residual_tracking_correction_selfscaled, denominator_residual_tracking_correction_selfscaled, tracking_efficiency_correction_selfscaled, numerator_weighted_mothers_medianscaled, numerator_unweighted_mothers_medianscaled, denominator_weighted_mothers_medianscaled, denominator_unweighted_mothers_medianscaled, numerator_residual_tracking_correction_medianscaled, denominator_residual_tracking_correction_medianscaled, tracking_efficiency_correction_medianscaled, numerator_weighted_mothers_MCscaled, numerator_unweighted_mothers_MCscaled, denominator_weighted_mothers_MCscaled, denominator_unweighted_mothers_MCscaled, numerator_residual_tracking_correction_MCscaled, denominator_residual_tracking_correction_MCscaled, tracking_efficiency_correction_MCscaled})
  {
    for(TH1F* h : vh)
    {
      h->Write();
    }
  }

  f_out->Close();

}
