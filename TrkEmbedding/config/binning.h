#ifndef BINNING_H
#define BINNING_H

#include "../util/HistogramTools.h"

namespace BinInfo
{
  //static const HistogramInfo final_pt_bins("pT","pT",10,0.2,3.,"pT [GeV/c]");
  // special bins to sync with Tony's tracking efficiency
  // U02 (user decision 2026-11-26): last bins 2.4-2.7, 2.7-3.0, 3.0-4.0 merged into 2.4-4.0 (>=10 truth-matched MC candidates); was {...,2.4,2.7,3.,3.99999}
  static const HistogramInfo final_pt_bins("pT","pT",{0.6,0.7,0.8,0.9,1.,1.1,1.2,1.3,1.4,1.5,1.8,2.1,2.4,3.99999},"pT [GeV/c]");
  //  static const HistogramInfo final_pt_bins("pT","pT",{0.8,1.1,1.4,1.8,2.2,3.,3.9999},"pT [GeV/c]");
  static const HistogramInfo final_rapidity_bins("rapidity","rapidity",10,-0.5,0.5,"rapidity");   // was 15,-0.8,0.8
  static const HistogramInfo final_eta_bins("pseudorapidity","#eta",20,-1.0,1.0,"#eta");   // was 15,-0.8,0.8 (relaxed: |y|<0.5 defines the fiducial region)
  static const HistogramInfo final_phi_bins("phi","#phi",15,-M_PI,M_PI,"#phi");
  static const HistogramInfo final_ntrack_bins("ntrk","nTracks",makeLogBins(5,1.,20),"number of tracks");
  // additional differential variables
  //   decayTime: KFParticle proper decay time <mother>_decayTime [ps] (K_S0 ctau = 89.5 ps, Lambda ctau = 263 ps)
  //   nTracksOfVertex: number of tracks associated with the candidate's primary vertex (event-level branch)
  static const HistogramInfo final_decaytime_bins("decayTime","proper decay time",{0.,5.,10.,15.,20.,25.,30.,40.,50.,60.,80.,100.,150.,300.},"proper decay time [ps]");
  //   nSiClass* (nsiseeds3, hermes_tmp/nsiseeds2/README.txt section 7): silicon-seed multiplicity CLASS index from the friend tree
  //   "nss" (util/nss_friend.h). NOMINAL: seeds of the candidate's crossing with >=1 MVTX and >=1 INTT cluster whose helix passes
  //   the PV (DCA_xy<0.1, |dz|<0.3 cm), seeds sharing >=3 clusters counted once (MVTX strobe duplicates), minus the candidate's
  //   own daughters' groups; class = event-percentile class of the SAME sample (data and MC matched by percentile):
  //   0 = 70-100%, 1 = 50-70, 2 = 30-50, 3 = 20-30, 4 = 10-20, 5 = 5-10, 6 = 0-5%.
  static const HistogramInfo final_nsiclass_bins("nSiClass","Si-seed class (nominal: duplicate-grouped, daughter-excluded)",7,-0.5,6.5,"N_{Si} class (nominal: duplicate-grouped, daughter-excluded)");
  static const HistogramInfo final_nsiclassall_bins("nSiClassAll","Si-seed class (duplicate-grouped, all seeds)",7,-0.5,6.5,"N_{Si} class (duplicate-grouped, all seeds)");
  static const HistogramInfo final_nsiclasst_bins("nSiClassT","Si-seed class (duplicate-grouped, tight association 0.05/0.15 cm)",7,-0.5,6.5,"N_{Si} class (duplicate-grouped, tight association 0.05/0.15 cm)");
  static const HistogramInfo final_nsiclassl_bins("nSiClassL","Si-seed class (duplicate-grouped, loose association 0.2/0.6 cm)",7,-0.5,6.5,"N_{Si} class (duplicate-grouped, loose association 0.2/0.6 cm)");
  static const HistogramInfo final_nsiclassv2_bins("nSiClassV2","Si-seed class (V2 seeds, no duplicate grouping)",7,-0.5,6.5,"N_{Si} class (V2 seeds, no duplicate grouping)");
  static const HistogramInfo final_nsiclassdb_bins("nSiClassDB","Si-seed class (data class boundaries)",7,-0.5,6.5,"N_{Si} class (data class boundaries)");
  static const HistogramInfo final_nvtxtracks_bins("nTracksOfVertex","PV track multiplicity",{2.,4.,6.,8.,10.,12.,15.,20.,35.},"number of tracks in primary vertex");
  //   decayLength_xy: KFParticle transverse decay length <mother>_decayLength_xy [cm] (direct-efficiency variable; edges are a
  //   subset of the geometric-acceptance map all_candidates_pTvsdecayLength_xy; the MVTX-hit requirement ends the acceptance at ~4 cm)
  static const HistogramInfo final_decaylength_bins("decayLength_xy","transverse decay length",{0.,0.25,0.5,0.75,1.,1.25,1.5,2.,2.5,3.,3.5,4.},"L_{xy} [cm]");

  static const HistogramInfo pt_bins("pt","pT",100,0.,1.1,"pT [GeV/c]");
  static const HistogramInfo rapidity_bins("y","rapidity",100,-1.5,1.5,"y");
  static const HistogramInfo phi_bins("phi","#phi",100,-M_PI,M_PI,"#phi");
  static const HistogramInfo ntrack_bins("ntrk","nTracks",201,-0.5,200.5,"number of tracks");

  static const HistogramInfo K_S0_data_mass_bins("K_S0_mass","K^{0}_{S} mass",200,0.4,0.64,"mass [GeV/c^{2}]");
  static const HistogramInfo Lambda0_data_mass_bins("Lambda0_mass","#Lambda mass",200,1.09,1.18,"mass [GeV/c^{2}]");

  static const HistogramInfo K_S0_MC_mass_bins("K_S0_mass","K^{0}_{S} mass",300,0.42,0.58,"mass [GeV/c^{2}]");
  static const HistogramInfo Lambda0_MC_mass_bins("Lambda0_mass","#Lambda mass",300,1.1,1.14,"mass [GeV/c^{2}");

} // namespace BinInfo

// event-level variables are stored without the mother-particle prefix in the KFParticle tree
inline bool is_event_level_variable(const std::string& name)
{
  return (name=="nTracksOfVertex" || name=="nTracksOfBC" || name.rfind("nSiClass",0)==0);
}

// only the kinematic variables define the fiducial region; the new variables only bin it
inline bool is_fiducial_variable(const std::string& name)
{
  return (name=="pT" || name=="pseudorapidity" || name=="rapidity" || name=="phi");
}

// tree expression for a differential variable of a given mother particle
inline std::string variable_expression(const std::string& mother_name, const HistogramInfo& hinfo)
{
  return is_event_level_variable(hinfo.name) ? hinfo.name : mother_name+"_"+hinfo.name;
}

#endif // BINNING_H
