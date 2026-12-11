#ifndef CUTS_H
#define CUTS_H

#include "binning.h"
#include <boost/lexical_cast.hpp>

struct CutSettings
{
  std::string name = "";
  std::string mother_name = "";
  bool isData = false;
  bool isMBTriggered = false;

  int track_1_min_MVTX_nHits = -1;
  int track_2_min_MVTX_nHits = -1;
  int track_1_min_INTT_nHits = -1;
  int track_2_min_INTT_nHits = -1;
  int track_1_min_TPC_nHits = -1;
  int track_2_min_TPC_nHits = -1;

  float primary_vertex_max_z = FLT_MAX;
  float track_1_min_pT = -1.;
  float track_2_min_pT = -1.;
  float track_1_max_quality = FLT_MAX;
  float track_2_max_quality = FLT_MAX;

  float track_1_PV_min_DCA_xy = -1.;
  float track_2_PV_min_DCA_xy = -1.;
  float track_1_track_2_max_DCA = FLT_MAX;
  float track_1_track_2_max_DCA_xy = FLT_MAX;

  float min_DIRA = -FLT_MAX;
  float max_mother_vertex_volume = FLT_MAX;

  int max_background_order = 1;
  std::pair<float,float> left_sideband = {-FLT_MAX,FLT_MAX};
  std::pair<float,float> right_sideband = {-FLT_MAX,FLT_MAX};

  std::string misc_cutstring = "";
};

CutSettings add_misc_cutstring(const CutSettings& c, std::string newname, std::string newmisc_cutstring)
{
  CutSettings copy = c;
  copy.name = newname;
  copy.misc_cutstring = newmisc_cutstring;
  return copy;
}

CutSettings convert_to_MB(const CutSettings& c, std::string newname)
{
  CutSettings copy = c;
  copy.name = newname;
  copy.isMBTriggered = true;
  return copy;
}

CutSettings set_daughter_pT(const CutSettings& c, double new_min_pT, std::string newname)
{
  CutSettings copy = c;
  copy.name = newname;
  copy.track_1_min_pT = new_min_pT;
  copy.track_2_min_pT = new_min_pT;
  return copy;
}

std::string generate_fiducial_cuts(const std::string& particle_name,const std::vector<HistogramInfo> variables)
{
  std::string cut;
  bool has_rapidity_cut = std::any_of(variables.begin(),variables.end(),[&](HistogramInfo v){return (v.name == "rapidity");});
  for(size_t i=0;i<variables.size();i++)
  {
    if(variables[i].name=="pseudorapidity" && has_rapidity_cut)
    {
      continue;
    }
    cut += particle_name+"_"+variables[i].name+">="+std::to_string(variables[i].bins.front())
           +" && "+particle_name+"_"+variables[i].name+"<="+std::to_string(variables[i].bins.back());
    if(i<variables.size()-1) cut += " && ";
  }
  return cut;
}

std::string generate_selection_cutstring(const CutSettings& settings,const std::vector<HistogramInfo> variables)
{
  std::string daughter_pt_cuts = "track_1_pT>"+std::to_string(settings.track_1_min_pT)+" && track_2_pT>"+std::to_string(settings.track_2_min_pT);
  std::string fiducial_cuts = generate_fiducial_cuts(settings.mother_name,variables);

  // in data, basically all of this is handled by KFParticle settings
  if(settings.isData)
  {
    std::string crossing_and_trigger_cuts;
    if(!settings.isMBTriggered)
    {
      crossing_and_trigger_cuts = "track_1_bunch_crossing>0 && track_1_bunch_crossing<360 && track_2_bunch_crossing>0 && track_2_bunch_crossing<360";
    }
    else
    {
      crossing_and_trigger_cuts = "track_1_bunch_crossing==0 && track_2_bunch_crossing==0 && trigger_MBD_NandS_geq_1_vtx_l_10_cm==1";
    }

    std::string full_cuts = crossing_and_trigger_cuts+" && "+daughter_pt_cuts+" && "+fiducial_cuts;
    if(!settings.misc_cutstring.empty()) full_cuts += " && "+settings.misc_cutstring;
    return full_cuts;
  }

  // in MC, KFParticle applies no cuts, and also only populates crossing 0
  else
  {
    std::string crossing_cuts = "track_1_bunch_crossing==0 && track_2_bunch_crossing==0";

    std::string MC_PVz_cut = "fabs(primary_vertex_z)<="+std::to_string(settings.primary_vertex_max_z);

    std::string MC_nHits_cuts = "track_1_MVTX_nHits>"+std::to_string(settings.track_1_min_MVTX_nHits)
                              +" && track_2_MVTX_nHits>"+std::to_string(settings.track_2_min_MVTX_nHits)
                              +" && track_1_INTT_nHits>"+std::to_string(settings.track_1_min_INTT_nHits)
                              +" && track_2_INTT_nHits>"+std::to_string(settings.track_2_min_INTT_nHits)
                              +" && track_1_TPC_nHits>"+std::to_string(settings.track_1_min_TPC_nHits)
                              +" && track_2_TPC_nHits>"+std::to_string(settings.track_2_min_TPC_nHits);

    std::string MC_daughter_selection_cuts = "fabs(track_1_PV_DCA_xy)>="+std::to_string(settings.track_1_PV_min_DCA_xy)
                                           +" && fabs(track_2_PV_DCA_xy)>="+std::to_string(settings.track_2_PV_min_DCA_xy)
                                           +" && (track_1_chi2/track_1_nDoF)<="+std::to_string(settings.track_1_max_quality)
                                           +" && (track_2_chi2/track_2_nDoF)<="+std::to_string(settings.track_2_max_quality);

    std::string MC_mother_selection_cuts = settings.mother_name+"_DIRA>="+std::to_string(settings.min_DIRA)
                                         +" && track_1_track_2_DCA_xy<="+std::to_string(settings.track_1_track_2_max_DCA_xy)
                                         +" && track_1_track_2_DCA<="+std::to_string(settings.track_1_track_2_max_DCA)
                                         +" && "+settings.mother_name+"_vertex_volume<="+boost::lexical_cast<std::string>(settings.max_mother_vertex_volume);

    std::string full_cuts = daughter_pt_cuts+" && "+crossing_cuts+" && "+fiducial_cuts+" && "+MC_PVz_cut+" && "+MC_nHits_cuts+" && "+MC_daughter_selection_cuts+" && "+MC_mother_selection_cuts;
    if(!settings.misc_cutstring.empty()) full_cuts += " && "+settings.misc_cutstring;
    return full_cuts;
  }
}

namespace StandardCuts
{

  // (Lambda+anti-Lambda)/2Ks data
  CutSettings data_K_S0_cuts =
  {
    .name = "data_K_S0_cuts",
    .mother_name = "K_S0",
    .isData = true,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,

    .max_background_order = 6,
    .left_sideband = {0.42,0.45},
    .right_sideband = {0.55,0.6}
  };
  CutSettings data_Lambda0_cuts =
  {
    .name = "data_Lambda0_cuts",
    .mother_name = "Lambda0",
    .isData = true,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,

    .max_background_order = 4,
    .left_sideband = {1.1,1.105},
    .right_sideband = {1.13,1.135}
  };

  // Lambda/Ks data
  CutSettings data_Lambda0_pos_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_pos_cuts","track_1_charge==-1 && track_2_charge==1");

  // anti-Lambda/Ks data
  CutSettings data_Lambda0_neg_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_neg_cuts","track_1_charge==1 && track_2_charge==-1");

  // like-sign parity-separated cuts
  CutSettings data_Lambda0_likesign_pos_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_likesign_pos_cuts","track_1_charge==1 && track_2_charge==-1");
  CutSettings data_Lambda0_likesign_neg_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_likesign_neg_cuts","track_1_charge==-1 && track_2_charge==-1");

  // MB-triggered cuts
  CutSettings data_K_S0_MB_cuts = convert_to_MB(data_K_S0_cuts,"data_K_S0_cuts");
  CutSettings data_Lambda0_MB_cuts = convert_to_MB(data_Lambda0_cuts,"data_Lambda0_MB_cuts");
  CutSettings data_Lambda0_MB_pos_cuts = convert_to_MB(data_Lambda0_pos_cuts,"data_Lambda0_MB_pos_cuts");
  CutSettings data_Lambda0_MB_neg_cuts = convert_to_MB(data_Lambda0_neg_cuts,"data_Lambda0_MB_neg_cuts");
  CutSettings data_Lambda0_MB_likesign_pos_cuts = convert_to_MB(data_Lambda0_likesign_pos_cuts,"data_Lambda0_MB_likesign_pos_cuts");
  CutSettings data_Lambda0_MB_likesign_neg_cuts = convert_to_MB(data_Lambda0_likesign_neg_cuts,"data_Lambda0_MB_likesign_neg_cuts");

  // (Lambda+anti-Lambda)/2Ks MC
  CutSettings MC_K_S0_cuts =
  {
    .name = "MC_K_S0_cuts",
    .mother_name = "K_S0",
    .isData = false,

    .track_1_min_MVTX_nHits = 0,
    .track_2_min_MVTX_nHits = 0,
    .track_1_min_INTT_nHits = 0,
    .track_2_min_INTT_nHits = 0,
    .track_1_min_TPC_nHits = 19,
    .track_2_min_TPC_nHits = 19,

    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    .track_1_max_quality = FLT_MAX,
    .track_2_max_quality = FLT_MAX,

    .track_1_PV_min_DCA_xy = 0.05,
    .track_2_PV_min_DCA_xy = 0.05,
    .track_1_track_2_max_DCA = 0.025,
    .track_1_track_2_max_DCA_xy = 1.25,

    .min_DIRA = 0.99,
    .max_mother_vertex_volume = 1e-7,

    .max_background_order = 6,
    .left_sideband = {0.42,0.47},
    .right_sideband = {0.53,0.58}
  };

  CutSettings MC_Lambda0_cuts =
  {
    .name = "MC_Lambda0_cuts",
    .mother_name = "Lambda0",
    .isData = false,

    .track_1_min_MVTX_nHits = 0,
    .track_2_min_MVTX_nHits = 0,
    .track_1_min_INTT_nHits = 0,
    .track_2_min_INTT_nHits = 0,
    .track_1_min_TPC_nHits = 19,
    .track_2_min_TPC_nHits = 19,

    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    .track_1_max_quality = FLT_MAX,
    .track_2_max_quality = FLT_MAX,

    .track_1_PV_min_DCA_xy = 0.05,
    .track_2_PV_min_DCA_xy = 0.05,
    .track_1_track_2_max_DCA = 0.025,
    .track_1_track_2_max_DCA_xy = 1.25,

    .min_DIRA = 0.99,
    .max_mother_vertex_volume = 1e-7,

    .max_background_order = 4,
    .left_sideband = {1.1,1.106},
    .right_sideband = {1.127,1.14}
  };

  // Lambda/Ks MC 
  CutSettings MC_Lambda0_pos_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_pos_cuts","track_1_charge==-1 && track_2_charge==1");

  // anti-Lambda/Ks MC
  CutSettings MC_Lambda0_neg_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_neg_cuts","track_1_charge==1 && track_2_charge==-1");

  // p+pi+ likesign MC
  CutSettings MC_Lambda0_likesign_pos_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_likesign_pos_cuts","track_1_charge==1 && track_2_charge==1");

  // p-pi- likesign MC
  CutSettings MC_Lambda0_likesign_neg_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_likesign_neg_cuts","track_1_charge==-1 && track_2_charge==-1");

  // zero-daughter-pT cuts for systematic uncertainty evaluation
  CutSettings MC_K_S0_zerodaughterpT_cuts = set_daughter_pT(MC_K_S0_cuts,0.,"MC_K_S0_zerodaughterpT_cuts");
  CutSettings MC_Lambda0_zerodaughterpT_cuts = set_daughter_pT(MC_Lambda0_cuts,0.,"MC_Lambda0_zerodaughterpT_cuts");
  CutSettings MC_Lambda0_zerodaughterpT_pos_cuts = set_daughter_pT(MC_Lambda0_pos_cuts,0.,"MC_Lambda0_zerodaughterpT_pos_cuts");
  CutSettings MC_Lambda0_zerodaughterpT_neg_cuts = set_daughter_pT(MC_Lambda0_neg_cuts,0.,"MC_Lambda0_zerodaughterpT_neg_cuts");
  CutSettings MC_Lambda0_likesign_zerodaughterpT_pos_cuts = set_daughter_pT(MC_Lambda0_likesign_pos_cuts,0.,"MC_Lambda0_likesign_zerodaughterpT_pos_cuts");
  CutSettings MC_Lambda0_likesign_zerodaughterpT_neg_cuts = set_daughter_pT(MC_Lambda0_likesign_neg_cuts,0.,"MC_Lambda0_likesign_zerodaughterpT_neg_cuts");

  CutSettings MC_K_S0_160MeV_cuts = set_daughter_pT(MC_K_S0_cuts,0.16,"MC_K_S0_160MeV_cuts");
  CutSettings MC_Lambda0_160MeV_cuts = set_daughter_pT(MC_Lambda0_cuts,0.16,"MC_Lambda0_160MeV_cuts");
  CutSettings MC_Lambda0_160MeV_pos_cuts = set_daughter_pT(MC_Lambda0_pos_cuts,0.16,"MC_Lambda0_160MeV_pos_cuts");
  CutSettings MC_Lambda0_160MeV_neg_cuts = set_daughter_pT(MC_Lambda0_neg_cuts,0.16,"MC_Lambda0_160MeV_neg_cuts");
  CutSettings MC_Lambda0_likesign_160MeV_pos_cuts = set_daughter_pT(MC_Lambda0_likesign_pos_cuts,0.16,"MC_Lambda0_likesign_160MeV_pos_cuts");
  CutSettings MC_Lambda0_likesign_160MeV_neg_cuts = set_daughter_pT(MC_Lambda0_likesign_neg_cuts,0.16,"MC_Lambda0_likesign_160MeV_neg_cuts");

} // namespace StandardCuts

#endif // CUTS_H
