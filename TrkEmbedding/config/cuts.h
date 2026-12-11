#ifndef CUTS_H
#define CUTS_H

#include "binning.h"

struct CutSettings
{
  std::string name = "";
  std::string mother_name = "";
  bool isData = false;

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
  float max_vertex_volume = FLT_MAX;   // mother vertex volume (KFParticle setMaximumMotherVertexVolume)

  int max_background_order = 1;
  std::pair<float,float> left_sideband = {-FLT_MAX,FLT_MAX};
  std::pair<float,float> right_sideband = {-FLT_MAX,FLT_MAX};
  // K0S veto for Lambda: reject candidates whose pi-pi hypothesis mass is inside this window (inactive if first >= second)
  std::pair<float,float> pipi_mass_veto = {0.f,0.f};
  // final_rerun (2026-11-25, decision 3): fiducial SV inside MVTX layer 0: |SV_xy - c| - r0 < max_delta (inactive if FLT_MAX)
  float sv_layer0_max_delta = FLT_MAX;

  std::string misc_cutstring = "";
};

CutSettings add_misc_cutstring(const CutSettings& c, std::string newname, std::string newmisc_cutstring)
{
  CutSettings copy = c;
  copy.name = newname;
  copy.misc_cutstring = newmisc_cutstring;
  return copy;
}

// %g formatting: std::to_string prints small numbers like 1e-7 as "0.000000"
std::string cut_number(double x)
{
  char buf[64];
  snprintf(buf,sizeof(buf),"%.6g",x);
  return std::string(buf);
}

std::string generate_fiducial_cuts(const std::string& particle_name,const std::vector<HistogramInfo> variables)
{
  // fiducial cuts only from the kinematic variables (pT, eta, y, phi); decayTime / nTracksOfVertex only bin the sample
  std::string cut;
  for(size_t i=0;i<variables.size();i++)
  {
    if(!is_fiducial_variable(variables[i].name)) continue;
    if(!cut.empty()) cut += " && ";
    cut += particle_name+"_"+variables[i].name+">="+std::to_string(variables[i].bins.front())
           +" && "+particle_name+"_"+variables[i].name+"<="+std::to_string(variables[i].bins.back());
  }
  return cut;
}

// pi-pi hypothesis invariant mass of the two daughters (K0S reflection under the Lambda peak)
const std::string pipi_mass_expression = "sqrt(pow(sqrt(track_1_px*track_1_px+track_1_py*track_1_py+track_1_pz*track_1_pz+0.0194798)+sqrt(track_2_px*track_2_px+track_2_py*track_2_py+track_2_pz*track_2_pz+0.0194798),2)-pow(track_1_px+track_2_px,2)-pow(track_1_py+track_2_py,2)-pow(track_1_pz+track_2_pz,2))";
std::string pipi_veto_cut(const CutSettings& s)
{
  if(!(s.pipi_mass_veto.first < s.pipi_mass_veto.second)) return "";
  return "!(("+pipi_mass_expression+")>"+cut_number(s.pipi_mass_veto.first)+" && ("+pipi_mass_expression+")<"+cut_number(s.pipi_mass_veto.second)+")";
}

// MVTX layer-0 geometry (displaced barrel; hermes_tmp/study_k0step scripts/geom.py, re-checked on MC sample (d) in final_rerun)
const double SV_L0_CX = 0.75, SV_L0_CY = -0.15, SV_L0_R0 = 2.66;   // cm
std::string sv_fiducial_cut(const CutSettings& s)
{
  if(!(s.sv_layer0_max_delta < FLT_MAX)) return "";
  const std::string m = s.mother_name;
  return "(sqrt(pow("+m+"_x-("+cut_number(SV_L0_CX)+"),2)+pow("+m+"_y-("+cut_number(SV_L0_CY)+"),2))-"+cut_number(SV_L0_R0)+")<"+cut_number(s.sv_layer0_max_delta);
}

std::string generate_selection_cutstring(const CutSettings& settings,const std::vector<HistogramInfo> variables)
{
  std::string daughter_pt_cuts = "track_1_pT>"+std::to_string(settings.track_1_min_pT)+" && track_2_pT>"+std::to_string(settings.track_2_min_pT);
  std::string fiducial_cuts = generate_fiducial_cuts(settings.mother_name,variables);

  // in data, basically all of this is handled by KFParticle settings
  if(settings.isData)
  {
    std::string crossing_cuts = "track_1_bunch_crossing>0 && track_1_bunch_crossing<360 && track_2_bunch_crossing>0 && track_2_bunch_crossing<360";
    std::string full_cuts = crossing_cuts+" && "+daughter_pt_cuts+" && "+fiducial_cuts;
    // primary vertex z is not cut in the KFParticle data production -> apply offline
    if(settings.primary_vertex_max_z < FLT_MAX) full_cuts += " && fabs(primary_vertex_z)<="+cut_number(settings.primary_vertex_max_z);
    // MVTX hit requirement applied offline in data as well (aligned data/MC cuts, user decision 2026-11-25: nMVTX>=3 on both
    // daughters; '>' semantics as in MC; inactive if the field is < 0)
    if(settings.track_1_min_MVTX_nHits >= 0) full_cuts += " && track_1_MVTX_nHits>"+std::to_string(settings.track_1_min_MVTX_nHits);
    if(settings.track_2_min_MVTX_nHits >= 0) full_cuts += " && track_2_MVTX_nHits>"+std::to_string(settings.track_2_min_MVTX_nHits);
    if(!settings.misc_cutstring.empty()) full_cuts += " && "+settings.misc_cutstring;
    if(!pipi_veto_cut(settings).empty()) full_cuts += " && "+pipi_veto_cut(settings);
    if(!sv_fiducial_cut(settings).empty()) full_cuts += " && "+sv_fiducial_cut(settings);
    return full_cuts;
  }

  // in MC, KFParticle applies no cuts, and also only populates crossing 0
  else
  {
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
                                         +" && track_1_track_2_DCA<="+std::to_string(settings.track_1_track_2_max_DCA);
    if(settings.max_vertex_volume < FLT_MAX) MC_mother_selection_cuts += " && "+settings.mother_name+"_vertex_volume<="+cut_number(settings.max_vertex_volume);

    std::string full_cuts = daughter_pt_cuts+" && "+fiducial_cuts+" && "+MC_PVz_cut+" && "+MC_nHits_cuts+" && "+MC_daughter_selection_cuts+" && "+MC_mother_selection_cuts;
    if(!settings.misc_cutstring.empty()) full_cuts += " && "+settings.misc_cutstring;
    if(!pipi_veto_cut(settings).empty()) full_cuts += " && "+pipi_veto_cut(settings);
    if(!sv_fiducial_cut(settings).empty()) full_cuts += " && "+sv_fiducial_cut(settings);
    return full_cuts;
  }
}

// final_rerun (2026-11-25, decision 2): data/MC vertex-volume scale k re-tuned on MC sample (d) (CDF matching of the data and
// MC vertex-volume distributions below the production cut, study_lxydef ana4.C method; hermes_tmp/final_rerun/README.txt);
// MC cut = 1e-7/k, efficiency variants k-1 and k+1 (systematic sys_vvolk)
constexpr double MC_VVOL_K_K0S = 9.4;
constexpr double MC_VVOL_K_LAMBDA = 9;

namespace StandardCuts
{

  // (Lambda+anti-Lambda)/2Ks data
  CutSettings data_K_S0_cuts =
  {
    .name = "data_K_S0_cuts",
    .mother_name = "K_S0",
    .isData = true,
    // aligned cuts (2026-11-25): nMVTX >= 3 on both daughters ('>' cut), as in MC
    .track_1_min_MVTX_nHits = 2,
    .track_2_min_MVTX_nHits = 2,
    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    // U02: documentation only (data cut string does not use it; KFParticle production cut setMinimumTrackPV_DCA_XY(0.02))
    .track_1_PV_min_DCA_xy = 0.02,
    .track_2_PV_min_DCA_xy = 0.02,

    .max_background_order = 6,
    .left_sideband = {0.4,0.42},
    .right_sideband = {0.58,0.64},
    .sv_layer0_max_delta = -0.15
  };
  CutSettings data_Lambda0_cuts =
  {
    .name = "data_Lambda0_cuts",
    .mother_name = "Lambda0",
    .isData = true,
    // aligned cuts (2026-11-25): nMVTX >= 3 on both daughters ('>' cut), as in MC
    .track_1_min_MVTX_nHits = 2,
    .track_2_min_MVTX_nHits = 2,
    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    // U02: documentation only (data cut string does not use it; KFParticle production cut setMinimumTrackPV_DCA_XY(0.02))
    .track_1_PV_min_DCA_xy = 0.02,
    .track_2_PV_min_DCA_xy = 0.02,

    .max_background_order = 6,
    .left_sideband = {1.09,1.105},
    .right_sideband = {1.13,1.18},
    .pipi_mass_veto = {0.480,0.515},
    .sv_layer0_max_delta = -0.15
  };

  // Lambda/Ks data
  CutSettings data_Lambda0_pos_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_pos_cuts","track_1_charge==-1 && track_2_charge==1");

  // anti-Lambda/Ks data
  CutSettings data_Lambda0_neg_cuts = add_misc_cutstring(data_Lambda0_cuts,"data_Lambda0_neg_cuts","track_1_charge==1 && track_2_charge==-1");

  // (Lambda+anti-Lambda)/2Ks MC
  CutSettings MC_K_S0_cuts =
  {
    .name = "MC_K_S0_cuts",
    .mother_name = "K_S0",
    .isData = false,

    .track_1_min_MVTX_nHits = 2,   // aligned cuts (2026-11-25): nMVTX >= 3 on both daughters in data AND MC (was 0 = MVTX>=1)
    .track_2_min_MVTX_nHits = 2,
    .track_1_min_INTT_nHits = 0,
    .track_2_min_INTT_nHits = 0,
    .track_1_min_TPC_nHits = 19,
    .track_2_min_TPC_nHits = 19,

    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    // aligned to data production macros/data/HF_selections_Oct26_NN.C:
    // no track chi2/ndf cut, track |DCA_xy| > 0.02 cm (U02; was 0.05), daughter DCA < 0.025 cm, DCA_xy < 1.25 cm,
    // DIRA > 0.99, vertex volume < 1e-7; hits MVTX>=1, INTT>=1, TPC>=20 (nHits cuts above are '>')

    // U02 (user decision 2026-11-25): daughter |DCA_xy| >= 0.02 cm (was 0.05) in the data KFP production AND offline in MC
    .track_1_PV_min_DCA_xy = 0.02,
    .track_2_PV_min_DCA_xy = 0.02,
    // track-track DCA (DCA12) cut removed in MC (aligned cuts 2026-11-25): data daughters are stored after the SV constraint
    // (extrapolateTracksToSV default true) and pass the production cut (0.025 cm) by construction; the slim MC KFParticle
    // production applies no daughter-DCA cut (setMaximumDaughterDCA = FLT_MAX) -> no DCA12 cut on MC candidates at all
    // final_rerun (2026-11-25, decision 1): MC sample (d) stores SV-constrained daughters (extrapolateTracksToSV(true), as data)
    // -> the data production DCA12 cut (0.025 cm) is reproduced exactly by this offline cut on the stored value
    .track_1_track_2_max_DCA = 0.025,
    .track_1_track_2_max_DCA_xy = 1.25,

    .min_DIRA = 0.99,
    // vertex volume: data production cut 1e-7 at the measured data/MC scale k (k = 10.1 K0S, 8.7 Lambda) -> MC cut 1e-7/k, k = 9
    // (aligned cuts 2026-11-25); k = 8 and 10 are a systematic variation of the efficiency only
    .max_vertex_volume = 1e-7/MC_VVOL_K_K0S,

    .max_background_order = 3,
    .left_sideband = {0.42,0.46},
    .right_sideband = {0.52,0.58},
    .sv_layer0_max_delta = -0.15
  };

  CutSettings MC_Lambda0_cuts =
  {
    .name = "MC_Lambda0_cuts",
    .mother_name = "Lambda0",
    .isData = false,

    .track_1_min_MVTX_nHits = 2,   // aligned cuts (2026-11-25): nMVTX >= 3 on both daughters in data AND MC (was 0 = MVTX>=1)
    .track_2_min_MVTX_nHits = 2,
    .track_1_min_INTT_nHits = 0,
    .track_2_min_INTT_nHits = 0,
    .track_1_min_TPC_nHits = 19,
    .track_2_min_TPC_nHits = 19,

    .primary_vertex_max_z = 10.,
    .track_1_min_pT = 0.2,
    .track_2_min_pT = 0.2,
    // aligned to data production macros/data/HF_selections_Oct26_NN.C:
    // no track chi2/ndf cut, track |DCA_xy| > 0.02 cm (U02; was 0.05), daughter DCA < 0.025 cm, DCA_xy < 1.25 cm,
    // DIRA > 0.99, vertex volume < 1e-7; hits MVTX>=1, INTT>=1, TPC>=20 (nHits cuts above are '>')

    // U02 (user decision 2026-11-25): daughter |DCA_xy| >= 0.02 cm (was 0.05) in the data KFP production AND offline in MC
    .track_1_PV_min_DCA_xy = 0.02,
    .track_2_PV_min_DCA_xy = 0.02,
    // track-track DCA (DCA12) cut removed in MC (aligned cuts 2026-11-25): data daughters are stored after the SV constraint
    // (extrapolateTracksToSV default true) and pass the production cut (0.025 cm) by construction; the slim MC KFParticle
    // production applies no daughter-DCA cut (setMaximumDaughterDCA = FLT_MAX) -> no DCA12 cut on MC candidates at all
    // final_rerun (2026-11-25, decision 1): MC sample (d) stores SV-constrained daughters (extrapolateTracksToSV(true), as data)
    // -> the data production DCA12 cut (0.025 cm) is reproduced exactly by this offline cut on the stored value
    .track_1_track_2_max_DCA = 0.025,
    .track_1_track_2_max_DCA_xy = 1.25,

    .min_DIRA = 0.99,
    // vertex volume: data production cut 1e-7 at the measured data/MC scale k (k = 10.1 K0S, 8.7 Lambda) -> MC cut 1e-7/k, k = 9
    // (aligned cuts 2026-11-25); k = 8 and 10 are a systematic variation of the efficiency only
    .max_vertex_volume = 1e-7/MC_VVOL_K_LAMBDA,

    .max_background_order = 3,
    .left_sideband = {1.1,1.105},
    .right_sideband = {1.125,1.14},
    .pipi_mass_veto = {0.480,0.515},
    .sv_layer0_max_delta = -0.15
  };

  // Lambda/Ks MC 
  CutSettings MC_Lambda0_pos_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_pos_cuts","track_1_charge==-1 && track_2_charge==1");

  // anti-Lambda/Ks MC
  CutSettings MC_Lambda0_neg_cuts = add_misc_cutstring(MC_Lambda0_cuts,"MC_Lambda0_neg_cuts","track_1_charge==1 && track_2_charge==-1");

  // MC with the DATA fit configuration (sidebands + max background order), selection unchanged.
  // Used to check that the yield extraction as configured for data closes on MC.
  inline CutSettings with_data_fit(const CutSettings& mc, const CutSettings& data, std::string newname)
  {
    CutSettings c = mc;
    c.name = newname;
    c.left_sideband = data.left_sideband;
    c.right_sideband = data.right_sideband;
    c.max_background_order = data.max_background_order;
    return c;
  }
  CutSettings MC_K_S0_datafit_cuts = with_data_fit(MC_K_S0_cuts,data_K_S0_cuts,"MC_K_S0_datafit_cuts");
  CutSettings MC_Lambda0_datafit_cuts = with_data_fit(MC_Lambda0_cuts,data_Lambda0_cuts,"MC_Lambda0_datafit_cuts");
  CutSettings MC_Lambda0_pos_datafit_cuts = with_data_fit(MC_Lambda0_pos_cuts,data_Lambda0_cuts,"MC_Lambda0_pos_datafit_cuts");
  CutSettings MC_Lambda0_neg_datafit_cuts = with_data_fit(MC_Lambda0_neg_cuts,data_Lambda0_cuts,"MC_Lambda0_neg_datafit_cuts");

} // namespace StandardCuts

#endif // CUTS_H
