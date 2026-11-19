/*
 * trackCaloQA on data: same inputs, trigger, event selection and calo jets as
 * Fun4All_seedJetQA.C / Fun4All_polyTracks_CaloEEC.C. The truth part is switched off.
 * Run the same module on simulation with Fun4All_trackCaloQA_sim.C
 */
#include <fun4all/Fun4AllUtils.h>
//#include <fun4all/Fun4AllMemoryHistograms.h>
//#include <fun4all/Fun4AllMemoryTracker.h>
//#include <fun4all/Fun4AllMonitoring.h>
#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <mbd/MbdReco.h>
#include <GlobalVariables.C>
#include <QA.C>
//#include <Trkr_Clustering.C>
//#include <Trkr_Reco.C>
//#include <Trkr_RecoInit.C>
//#include <Trkr_TpcReadoutInit.C>
#include <Calo_Calib.C>


#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>

#include <cdbobjects/CDBTTree.h>

#include <tpccalib/PHTpcResiduals.h>

#include <globalvertex/GlobalVertexReco.h>
#include <caloreco/CaloTowerStatus.h>
#include <caloreco/CaloTowerCalib.h>
#include <caloreco/CaloTowerDefs.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbase/FastJetOptions.h>
#include <jetbase/JetCalib.h>
#include <jetbackground/TimingCut.h>



#include <calotrigger/TriggerRunInfoReco.h>

#include <tpcconditions/TpcConditionsReco.h>

#include <track_eec/triggerSelector.h>
#include <trackcaloqa/trackCaloQA.h>

#include <cstdio>
#include <fstream>
#include <string>


R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libTrackingDiagnostics.so)
R__LOAD_LIBRARY(libtrackingqa.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libTpcConditions.so)
R__LOAD_LIBRARY(libTrackEEC.so)  // triggerSelector
R__LOAD_LIBRARY(libTrackCaloQA.so)
void Fun4All_trackCaloQA_data(
    const int nEvents = 10,
    const int runnumber = 79597,
    const int segment = 0,
    const std::string& trackfilelist = "/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana538_2025p011_v001/DST_TRKR_SEED/run_00079500_00079600/DST_TRKR_SEED_run3pp_ana538_2025p011_v001-00079516-00009.root",
    const std::string& calofilelist = "",
    const std::string& outfilename = "trackCaloQA",
    const std::string& outdir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/data_Jet10MBD_ana581",
    const bool requireJetSiSeed = false)  // true: only calo jets with a crossing-0 Si seed pT > 0.5 in the cone  // v5: + h_gem_* (GEM current); v4 in .../trackCaloQA_v4, v3 (MBD-matched merged vertex, DCA_z track assoc) in .../trackCaloQA_v3
{

  std::cout << " run: " << runnumber
            << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample
            << " vdrift: " << G4TPC::tpc_drift_velocity_reco
            << std::endl;

  // distortion calibration mode
  /*
   * set to true to enable residuals in the TPC with
   * TPC clusters not participating to the ACTS track fit
   */
  G4TRACKING::SC_CALIBMODE = false;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;
  TRACKING::streaming_mode = true;
  
  TString outfile = outfilename + "_" + runnumber + "-" + segment + "-" + (segment+9);

  std::string theOutfile = outfile.Data();

  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  int verbosity = 0;

  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);
  //rc->set_IntFlag("RUNSEGMENT", segment);
  
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", runnumber);
  std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");

  Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);

  Fun4AllRunNodeInputManager *incalogeo = new Fun4AllRunNodeInputManager("CaloGeoIn");
  incalogeo->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(incalogeo);

  //TpcReadoutInit( runnumber );
  // these lines show how to override the drift velocity and time offset values set in TpcReadoutInit
  // G4TPC::tpc_drift_velocity_reco = 0.0073844; // cm/ns
  // TpcClusterZCrossingCorrection::_vdrift = G4TPC::tpc_drift_velocity_reco;
  // G4TPC::tpc_tzero_reco = -5*50;  // ns
  G4TPC::REJECT_LASER_EVENTS=true;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;

  // to turn on the default static corrections, enable the two lines below
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;

  //to turn on the average corrections, enable the three lines below
  //note: these are designed to be used only if static corrections are also applied
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = true;
   // to use a custom file instead of the database file:
  //G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

  G4MAGNET::magfield_rescale = 1;
  //TrackingInit();

  auto *caloin = new Fun4AllDstInputManager("CaloInputManager");
  caloin->AddListFile(calofilelist);   // all CALOFITTING segments covering this run
  se->registerInputManager(caloin);

  auto *hitsinseed = new Fun4AllDstInputManager("TrackInputManager");
  // seedJetQA needs the seed containers but not the clusters (seed eta/phi/pT are stored on the seeds)
  hitsinseed->BranchSelect("DST#TRKR#TRKR_CLUSTER_SEED", 0);
  hitsinseed->AddListFile(trackfilelist);
  se->registerInputManager(hitsinseed);

  //Reject_Laser_Events();

  TriggerRunInfoReco *trigReco = new TriggerRunInfoReco("TriggerRunInfoReco");
  trigReco->UseEmulator(false);
  se->registerSubsystem(trigReco);

  triggerSelector *trigSel = new triggerSelector("triggerSelector");
  trigSel->setTriggerName("Jet 10 GeV + MBD NS >= 1");
  se->registerSubsystem(trigSel);

  // TPC GEM load current (CDB TPC_CONDITIONS, interpolated at the GL1RAWHIT BCO of the event) into the
  // TpcConditions node: luminosity proxy for trackCaloQA's h_gem_* histograms.
  // NOTE: its process_event aborts events whose conditions entry has GainOK or FieldOK false
  // (a few minutes in some 815xx runs), so those events are now dropped from every histogram.
  TpcConditionsReco *tpcCond = new TpcConditionsReco();
  se->registerSubsystem(tpcCond);

  MbdReco *mbdreco = new MbdReco();
  se->registerSubsystem(mbdreco);

  // --- MBD vertex into GlobalVertexMap, so TowerJetInput (and through it JetCalib) uses it.
  // The SVTX vertex used before was the first one in the map, which is from crossing 0 in only
  // 37% of selected events; the MBD vertex always comes from the triggered crossing.
  GlobalVertexReco *gvertex = new GlobalVertexReco();
  gvertex->setVertexType(GlobalVertex::MBD);
  se->registerSubsystem(gvertex);

  Process_Calo_Calib();

  // --- retower EMCal to IHCal granularity
  RetowerCEMC *rcemc = new RetowerCEMC();
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1);
  rcemc->set_do_rescale(false);          // leave off for p+p
  rcemc->set_towerNodePrefix("TOWERINFO_CALIB");
  rcemc->Verbosity(verbosity);
  se->registerSubsystem(rcemc);

  // --- unsubtracted anti-kt R=0.4 tower jets
  TowerJetInput *inem = new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, "TOWERINFO_CALIB");
  TowerJetInput *inih = new TowerJetInput(Jet::HCALIN_TOWERINFO,       "TOWERINFO_CALIB");
  TowerJetInput *inoh = new TowerJetInput(Jet::HCALOUT_TOWERINFO,      "TOWERINFO_CALIB");
  inem->set_GlobalVertexType(GlobalVertex::MBD);
  inih->set_GlobalVertexType(GlobalVertex::MBD);
  inoh->set_GlobalVertexType(GlobalVertex::MBD);

  JetReco *towerjetreco = new JetReco();
  towerjetreco->add_input(inem);
  towerjetreco->add_input(inih);
  towerjetreco->add_input(inoh);
  FastJetOptions fj_opts({Jet::ANTIKT, JET_R, 0.4, VERBOSITY, verbosity});
  // FastJetAlgoSub (sPHENIX standard): stores the jet time (Jet::PROPERTY::prop_t) and the
  // EMCal/IHCal/OHCal fractions, which JetCalib's EM-fraction calibration and TimingCut need
  towerjetreco->add_algo(new FastJetAlgoSub(fj_opts), "AntiKt_Tower_r04");
  towerjetreco->set_algo_node("ANTIKT");
  towerjetreco->set_input_node("TOWER");
  towerjetreco->Verbosity(verbosity);
  se->registerSubsystem(towerjetreco);

  JetCalib *jetCalib04 = new JetCalib("JetCalib04");
  jetCalib04->set_InputNode("AntiKt_Tower_r04");
  jetCalib04->set_OutputNode("AntiKt_Tower_r04_calib");
  jetCalib04->set_JetRadius(0.4);
  //jetCalib04->set_ZvrtxNode("GlobalVertexMap");
  //jetCalib04->set_ApplyZvrtxDependentCalib(true);
  //jetCalib04->set_ApplyEtaDependentCalib(true);
  jetCalib04->set_ApplyResidualCalib(true);
  se->registerSubsystem(jetCalib04);

  // TimingCut on the raw FastJetAlgoSub jets (they carry the time); doAbort = false, so it only records
  // its decision in TimingCutParams, which trackCaloQA histograms (h_tcut_*). qa->setApplyTimingCut(true) drops failing events.
  // OFF: its OHCal-fraction time correction (CDB OHCAL_JET_TIME_FRACTION) exists only for Run 24 pp (runs 47289-53864);
  // for these Run 25 runs Init fails and every event is marked as failing
  const bool doTimingCut = false;
  if (doTimingCut)
  {
    TimingCut* tc = new TimingCut("AntiKt_Tower_r04","TimingCutModule",false);
    tc->Verbosity(0);
    se->registerSubsystem(tc);
  }

  gSystem->mkdir(outdir.c_str(), true);
  TString qaoutfile = outdir + "/" + theOutfile + "_trackCaloQA.root";

  trackCaloQA *qa = new trackCaloQA("trackCaloQA");
  qa->SetOutfileName(qaoutfile.Data());
  qa->setJetNodeName("AntiKt_Tower_r04_calib");
  qa->setJetPtMin(15.0);  // calibrated calo jets; sim stitching starts at Jet12
  // calo-jet cleaning on the FastJetAlgoSub fractions: OHCal fraction < 0.8 and 0.1 < EMCal fraction < 0.9
  qa->setJetOhFracMax(0.8);
  qa->setJetEmFracRange(0.1, 0.9);
  qa->setRequireJetSiSeed(requireJetSiSeed);
  qa->setVertexCut(10.0);
  qa->setMbdVertexCut(10.0);
  // track vertex: merge crossing-0 vertices within 1 cm, take the one closest to the MBD z (within 6 cm),
  // tracks belong to it by |DCA_z| < 2 cm. Cross-checks: setVertexChoice(trackCaloQA::kVtxMostTracks),
  // setRequireSingleVertex(true), setVertexAssoc(trackCaloQA::kAssocId)
  qa->setVertexChoice(trackCaloQA::kVtxMbdMatch);
  qa->setVertexMergeDz(1.0);
  qa->setVertexMbdMatchDz(6.0);
  qa->setRequireSingleVertex(false);
  qa->setVertexAssoc(trackCaloQA::kAssocDca);
  qa->setVertexAssocDz(2.0);
  qa->setDoTruth(false);
  qa->Verbosity(0);
  se->registerSubsystem(qa);

  //Fun4AllMemoryTracker::instance()->Enable(true);
  //Fun4AllMemoryHistograms::instance()->Enable();
  //Fun4AllMonitoring::instance()->OutFileName("memoryMonitor.txt");

  se->run(nEvents);
  se->End();
  se->PrintTimer();

  //se->PrintMemoryTracker();
  //Fun4AllMemoryHistograms::instance()->SaveHistos("memory_histos.root");

  std::cout << "CDB Files used:" << std::endl;
  CDBInterface::instance()->Print();
  
  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
