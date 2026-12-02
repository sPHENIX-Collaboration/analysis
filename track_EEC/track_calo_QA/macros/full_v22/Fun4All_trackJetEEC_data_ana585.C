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
#include <trackcaloqa/trackJetEEC.h>

#include <cstdio>
#include <fstream>
#include <map>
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
void Fun4All_trackJetEEC_data_ana585(
    const int nEvents = 10,
    const int runnumber = 79597,
    const int segment = 0,
    const std::string& trackfilelist = "/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana538_2025p011_v001/DST_TRKR_SEED/run_00079500_00079600/DST_TRKR_SEED_run3pp_ana538_2025p011_v001-00079516-00009.root",
    const std::string& calofilelist = "",
    const std::string& outfilename = "trackCaloQA",
    const std::string& outdir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/data_Jet10MBD_ana581",
    const bool requireJetSiSeed = false,  // true: only calo jets with a crossing-0 Si seed pT > 0.5 in the cone
    const bool towerFracCuts = false,     // true (v8): fractions from constituent towers / raw jet E (as TimingCut), 0.1<oh<0.9, ih<0.5, 0.1<em<0.9
    const std::string& timingPayload = "",
    const float leadOhCut = -1,             // v15: > 0 -> OHCal single-tower cut E_lead / E_OH(3x3) >= leadOhCut fails; outdir gets the passing jets
    const std::string& failOutdir = "",
    const bool withQA = false,
    const std::string& seedfilelist = "")  // ana585: DST_TRKR_SEED segments (the seed containers left DST_TRKR_TRACKS)  // v22: also run trackCaloQA (v21 configuration) for the closure test     // v15: with leadOhCut > 0, a second trackCaloQA instance with only the failing jets, written here  // non-empty (v8): run TimingCut with this local OHCAL_JET_TIME_FRACTION payload and drop failing events  // v5: + h_gem_* (GEM current); v4 in .../trackCaloQA_v4, v3 (MBD-matched merged vertex, DCA_z track assoc) in .../trackCaloQA_v3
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
  // v12: TRKR_CLUSTER_SEED is read for the TPC dE/dx (was BranchSelect-ed off before v12)
  hitsinseed->AddListFile(trackfilelist);
  se->registerInputManager(hitsinseed);

  // ana585: the Si / TPC / matched seed containers are only in DST_TRKR_SEED (same segment numbers); read just those
  if (!seedfilelist.empty())
  {
    auto *seedin = new Fun4AllDstInputManager("SeedInputManager");
    for (const char *b : {"DST#TRKR#TRKR_CLUSTER_SEED", "DST#TRKR#TRKR_CLUSTERCROSSINGASSOC", "DST#TRKR#LaserEventInfo", "DST#TRKR#LASER_CLUSTER", "DST#GL1#GL1RAWHIT"})
      seedin->BranchSelect(b, 0);
    seedin->AddListFile(seedfilelist);
    se->registerInputManager(seedin);
  }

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
  // its decision in TimingCutParams, which trackCaloQA histograms (h_tcut_*) and, with setApplyTimingCut(true), cuts on.
  // There is no Run 25 OHCAL_JET_TIME_FRACTION payload in the CDB (only Run 24 pp, runs 47289-53864), so the
  // local fit from jetTimingCalib is used: dump this run's CDB urls, append the payload, and switch CDBInterface
  // to that file (same as jetTimingCalib/macros/testTimingCutPayload.C). Must happen before TimingCut is registered.
  const bool doTimingCut = !timingPayload.empty();
  if (doTimingCut)
  {
    const char* scratch = gSystem->Getenv("_CONDOR_SCRATCH_DIR");
    const std::string calibs = std::string(scratch ? scratch : ".") + "/cdb_calibs_" + std::to_string(runnumber) + "_" + std::to_string(segment) + ".txt";
    CDBInterface::instance()->DumpCalibrations(calibs);
    {
      // file mode has no "<key>_default" fallback (getUrl does it against the DB), so add each key that only
      // has a _default payload for this run under its plain name (e.g. HCALIN_BadTowerMap, else CaloTowerStatus exits)
      std::map<std::string, std::string> urls;
      {
        std::ifstream in(calibs);
        std::string key, url;
        while (in >> key >> url) urls[key] = url;
      }
      std::ofstream out(calibs, std::ios::app);
      const std::string suf = "_default";
      for (const auto& [key, url] : urls)
      {
        if (key.size() > suf.size() && key.compare(key.size() - suf.size(), suf.size(), suf) == 0)
        {
          const std::string base = key.substr(0, key.size() - suf.size());
          if (!urls.count(base)) out << base << " " << url << std::endl;
        }
      }
      out << "OHCAL_JET_TIME_FRACTION " << timingPayload << std::endl;
    }
    CDBInterface::instance()->ReadCalibrationsFromFile(calibs);
    std::cout << "TimingCut payload: " << CDBInterface::instance()->getUrl("OHCAL_JET_TIME_FRACTION") << std::endl;

    TimingCut* tc = new TimingCut("AntiKt_Tower_r04","TimingCutModule",false);
    tc->Verbosity(0);
    se->registerSubsystem(tc);
  }

  gSystem->mkdir(outdir.c_str(), true);
  TString qaoutfile = outdir + "/" + theOutfile + "_trackCaloQA.root";

  // v15: one trackCaloQA instance per jet set (passing / failing the OHCal single-tower cut), same configuration
  auto makeQA = [&](const std::string &name, const std::string &file, int cutMode)
  {
    trackCaloQA *qa = new trackCaloQA(name);
    qa->SetOutfileName(file);
    qa->setJetNodeName("AntiKt_Tower_r04_calib");
    // v13: select on the matched raw jet pT >= 10 GeV (sim reco jets have no JES), every jet-pT axis in raw pT;
    // calibrated pT kept in h13_calRaw. Provisional calo phi offsets (data - sim from the v12 jet-track dphi):
    // EMCal 0.020, IHCal 0.020 (assumed), OHCal 0.041 rad, used only for the corrected-axis h13_* histograms
    qa->setJetSelectRaw(true);
    qa->setJetPtMin(10.0);
    qa->setCaloPhiOffset(0.020, 0.020, 0.041);
    if (towerFracCuts)
    {
      // v8: fractions as TimingCut / jetTimingCalib compute them (constituent tower E / raw jet E)
      qa->setJetFracFromTowers(true);
      qa->setJetOhFracRange(0.1, 0.9);
      qa->setJetIhFracMax(0.5);
      qa->setJetEmFracRange(0.1, 0.9);
    }
    else
    {
      // calo-jet cleaning on the FastJetAlgoSub fractions: OHCal fraction < 0.8 and 0.1 < EMCal fraction < 0.9
      qa->setJetOhFracMax(0.8);
      qa->setJetEmFracRange(0.1, 0.9);
    }
    if (doTimingCut)
    {
      // as VandyJetDSTSkimmer: keep events whose leading jet passes the corrected-time and jet-MBD Delta t cuts (no dijet requirement)
      qa->setApplyTimingCut(true);
      qa->setTimingCutMode(trackCaloQA::kTcLeadMbd);
    }
    qa->setRequireJetSiSeed(requireJetSiSeed);
    qa->setVertexCut(10.0);
    qa->setMbdVertexCut(10.0);
    // track vertex: merge crossing-0 vertices within 1 cm, take the one closest to the MBD z (within 6 cm),
    // tracks belong to it by |DCA_z| < 2 cm. Cross-checks: setVertexChoice(trackCaloQA::kVtxMostTracks),
    // setRequireSingleVertex(true), setVertexAssoc(trackCaloQA::kAssocId)
    qa->setVertexChoice(trackCaloQA::kVtxMbdMatch);
    qa->setVertexMergeDz(0);  // v12: no vertex merging
    qa->setVertexMbdMatchDz(6.0);
    qa->setRequireSingleVertex(false);
    qa->setVertexAssoc(trackCaloQA::kAssocList);  // v12: SvtxVertex track lists
    qa->setDCACuts(0.5, 0.2);                       // v12: |DCA_xy| < 0.5, |DCA_z| < 0.2 cm
    qa->setVertexAssocDz(2.0);
    qa->setDoTruth(false);
    qa->setTagProbe(15, 15, 1.0);  // v12 tag / probe patch thresholds, data patches unscaled
    qa->Verbosity(0);
    qa->setLeadOh3x3Cut(leadOhCut, cutMode);
    se->registerSubsystem(qa);
    return qa;
  };
  if (withQA) makeQA("trackCaloQA", qaoutfile.Data(), 0);

  // v22 (docs/v22_eec_plan.md): in-jet track EEC. Nominal: busiest crossing-0 vertex within 6 cm of the MBD vertex;
  // cross-check instance: the MBD-closest vertex (v12-v21 default), written next to it with suffix _mbdVtx
  auto makeEEC = [&](const std::string &name, const std::string &file, int vtxChoice)
  {
    auto *e = new trackJetEEC(name);
    e->SetOutfileName(file);
    e->setJetNodeName("AntiKt_Tower_r04_calib");
    e->setRawJetNodeName("AntiKt_Tower_r04");
    e->setCalJetNodeName("");  // data: the selection node is calibrated
    e->setJetPtMin(10.0, 10.0);
    e->setJetFracCuts(0.1, 0.9, 0.5, 0.1, 0.9);
    e->setApplyTimingCut(doTimingCut, trackJetEEC::kTcLeadMbd);
    e->setVertexChoice(vtxChoice);
    e->setVertexCut(10.0);
    e->setMbdVertexCut(10.0);
    e->setVertexMbdMatchDz(6.0);
    e->setDCACuts(0.5, 0.2);
    e->setSiShareMin(2);
    e->setDoTruth(false);
    e->setWriteTree(vtxChoice == trackJetEEC::kVtxBusiestNearMbd, 0);
    se->registerSubsystem(e);
    return e;
  };
  makeEEC("trackJetEEC", outdir + "/" + theOutfile + "_trackJetEEC.root", trackJetEEC::kVtxBusiestNearMbd);
  makeEEC("trackJetEEC_mbdVtx", outdir + "/" + theOutfile + "_trackJetEEC_mbdVtx.root", trackJetEEC::kVtxMbdMatch);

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
