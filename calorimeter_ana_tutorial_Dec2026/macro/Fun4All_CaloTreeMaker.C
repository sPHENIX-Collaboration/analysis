// Fun4All macro for the calorimeter tutorial: reconstructs towers, EMCal clusters, topoclusters, R = 0.4 jets,
// MBD, sEPD and ZDC, and writes them with CaloTreeMaker into a flat TTree. Runs on data and simulation:
//
//   data: one list of DST_CALOFITTING files (raw towers + GL1/MBD packets + TriggerRunInfo)
//     root -b -q 'Fun4All_CaloTreeMaker.C("data.list")'
//   sim:  DST_CALO_CLUSTER, DST_TRUTH_JET and G4Hits lists (same segments, same order)
//     root -b -q 'Fun4All_CaloTreeMaker.C("sim_calo.list", "sim_truth.list", "sim_g4hits.list")'
//
// Data or sim is decided from the run number of the first file (sim runs are < 1000), as in Calo_Calib.C.
#pragma once
#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 00, 0)

#include <Calo_Calib.C>  // Process_Calo_Calib(): tower status + calibration + EMCal clusters (official macro)

#include <calotreemaker/CaloTreeMaker.h>

#include <calotrigger/CaloTriggerEmulator.h>
#include <calotrigger/TriggerRunInfoReco.h>

#include <caloreco/RawClusterBuilderTopo.h>

#include <epd/EpdReco.h>
#include <g4epd/PHG4EPDModuleReco.h>
#include <g4mbd/MbdDigitization.h>
#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>
#include <zdcinfo/ZdcReco.h>

#include <jetbackground/RetowerCEMC.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbase/JetCalib.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <metadata/MetaDataTreeWriter.h>

#include <ffamodules/CDBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <fstream>
#include <iostream>
#include <string>

R__LOAD_LIBRARY(libcalotreemaker.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libepd.so)
R__LOAD_LIBRARY(libg4epd.so)
R__LOAD_LIBRARY(libg4mbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libmetadata.so)
R__LOAD_LIBRARY(libzdcinfo.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libfun4all.so)
#endif

void Fun4All_CaloTreeMaker(const std::string &list_calo,        // data: DST_CALOFITTING; sim: DST_CALO_CLUSTER
                           const std::string &list_truth = "",  // sim only: DST_TRUTH_JET
                           const std::string &list_g4hits = "", // sim only: G4Hits (MBD and sEPD hits)
                           const std::string &outfile = "calotree.root",
                           const int nevents = 100,
                           std::string trigger = "",  // empty: "Jet 10 GeV" (sim emulator) / "Jet 10 GeV + MBD NS >= 1" (data)
                           std::string cdbtag = "")   // empty: "MDC2" (sim) / "calo004" (data)
{
  // ---- run number from the first file decides data vs sim ----
  std::ifstream lf(list_calo);
  std::string first;
  if (!lf.is_open() || !std::getline(lf, first))
  {
    std::cout << "Cannot read " << list_calo << std::endl;
    return;
  }
  const int runnumber = Fun4AllUtils::GetRunSegment(first).first;
  const bool isSim = runnumber < 1000;
  if (cdbtag.empty()) cdbtag = isSim ? "MDC2" : "calo004";
  if (trigger.empty()) trigger = isSim ? "Jet 10 GeV" : "Jet 10 GeV + MBD NS >= 1";
  std::cout << "Run " << runnumber << (isSim ? " (simulation)" : " (data)") << ", CDB tag " << cdbtag
            << ", trigger \"" << trigger << "\"" << std::endl;

  Fun4AllServer *se = Fun4AllServer::instance();
  se->Verbosity(0);

  // ---- conditions database: global tag + timestamp (= run number) ----
  recoConsts *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", runnumber);

  // ---- input ----
  Fun4AllInputManager *in = new Fun4AllDstInputManager("DSTcalo");
  in->AddListFile(list_calo);
  se->registerInputManager(in);
  if (isSim)
  {
    // input managers read their files in parallel, event by event, so the lists must be in the same order
    for (const auto &[name, l] : {std::pair<std::string, std::string>{"DSTtruth", list_truth}, {"DSTg4hits", list_g4hits}})
    {
      if (l.empty()) continue;
      Fun4AllInputManager *insim = new Fun4AllDstInputManager(name);
      insim->AddListFile(l);
      se->registerInputManager(insim);
    }
  }

  // ---- triggers ----
  // data: TriggerRunInfo (names, prescales) is already in the DST, the GL1 packet (14001) gives the bits.
  // sim:  the LL1 trigger emulator decides the jet/photon triggers, TriggerRunInfoReco names them.
  if (isSim)
  {
    CaloTriggerEmulator *te = new CaloTriggerEmulator("CALOTRIGGEREMULATOR");
    te->setNSamples(12);
    te->setTriggerSample(6);
    te->setJetThreshold(8, 13, 17, 22);  // ADC thresholds of the four jet triggers
    te->setPhotonThreshold(8, 13, 17, 22);
    te->setTriggerDelay(5);
    te->SetIsData(false);
    se->registerSubsystem(te);

    TriggerRunInfoReco *trig = new TriggerRunInfoReco();
    trig->UseEmulator(true);
    se->registerSubsystem(trig);
  }

  // ---- MBD: charge/time per PMT and the z-vertex ----
  if (isSim) se->registerSubsystem(new MbdDigitization());  // G4 hits -> PMT signals
  se->registerSubsystem(new MbdReco());
  se->registerSubsystem(new GlobalVertexReco());  // GlobalVertexMap (MBD vertex) used by jets and clusters

  // ---- sEPD tiles (in MIPs) ----
  if (isSim)
  {
    PHG4EPDModuleReco *epd = new PHG4EPDModuleReco("EPDTileBuilder");  // G4 hits -> TOWERINFO_CALIB_EPD
    epd->Detector("EPD");
    epd->set_double_param("epdmpv", 2.064e-6);
    se->registerSubsystem(epd);
  }
  else
  {
    se->registerSubsystem(new EpdReco());  // TOWERS_SEPD -> TOWERINFO_CALIB_SEPD
  }

  // ---- ZDC (data only, there is no ZDC in these simulations) ----
  if (!isSim)
  {
    ZdcReco *zdc = new ZdcReco();  // TOWERS_ZDC -> Zdcinfo
    zdc->set_zdc1_cut(0.0);
    zdc->set_zdc2_cut(0.0);
    se->registerSubsystem(zdc);
  }

  // ---- calorimeter towers + EMCal clusters (official calibration macro, also loads the tower geometry) ----
  Process_Calo_Calib();

  // ---- topoclusters over all three layers ----
  RawClusterBuilderTopo *topo = new RawClusterBuilderTopo("TopoClusterAllCalo");
  topo->set_nodename("TOPOCLUSTER_ALLCALO");
  topo->set_enable_EMCal(true);
  topo->set_enable_HCal(true);
  topo->set_noise(0.0025, 0.006, 0.03);   // noise per layer (EMCal, IHCal, OHCal) [GeV]
  topo->set_significance(4.0, 2.0, 0.0);  // seed / grow / perimeter thresholds in units of noise
  topo->allow_corner_neighbor(true);
  topo->set_do_split(true);
  topo->set_minE_local_max(1.0, 2.0, 0.5);
  topo->set_R_shower(0.025);
  topo->set_use_only_good_towers(true);
  topo->set_absE(true);
  se->registerSubsystem(topo);

  // ---- R = 0.4 tower jets ----
  RetowerCEMC *rcemc = new RetowerCEMC();  // EMCal towers merged to the HCal granularity
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1.0);
  rcemc->set_towerNodePrefix("TOWERINFO_CALIB");
  se->registerSubsystem(rcemc);

  JetReco *jetreco = new JetReco("TOWERJETS");
  for (auto *input : {new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, "TOWERINFO_CALIB"),
                      new TowerJetInput(Jet::HCALIN_TOWERINFO, "TOWERINFO_CALIB"),
                      new TowerJetInput(Jet::HCALOUT_TOWERINFO, "TOWERINFO_CALIB")})
  {
    input->set_GlobalVertexType(GlobalVertex::MBD);  // tower eta w.r.t. the MBD vertex
    jetreco->add_input(input);
  }
  jetreco->add_algo(new FastJetAlgo(Jet::ANTIKT, 0.4), "AntiKt_TowerInfo_r04");
  jetreco->set_algo_node("ANTIKT");
  jetreco->set_input_node("TOWER");
  se->registerSubsystem(jetreco);

  JetCalib *jetcalib = new JetCalib("JetCalib04");  // JES calibration, written in place as Jet::get_pt_calib()
  jetcalib->set_InputNode("AntiKt_TowerInfo_r04");
  jetcalib->set_JetRadius(0.4);
  jetcalib->set_ApplyResidualCalib(true);
  se->registerSubsystem(jetcalib);

  // ---- the tree ----
  CaloTreeMaker *tree = new CaloTreeMaker("CaloTreeMaker", outfile);
  tree->setIsSim(isSim);
  tree->saveTowers(true);
  tree->saveJets(true);
  tree->saveClusters(true);
  tree->saveTopoClusters(true);
  tree->saveMBD(true);
  tree->saveSEPD(true);
  tree->saveZDC(!isSim);
  tree->saveTrigger(true);
  tree->setTrigger(trigger);
  // tree->requireTrigger(true);  // keep only events where the trigger fired
  if (isSim) tree->setSEPDNode("TOWERINFO_CALIB_EPD");  // the sim tile builder names its node after "EPD"
  tree->setTowerMinE(0.05);                            // towers above 50 MeV only, keeps the file small
  tree->setJetMinPt(1.0);                              // jets above 1 GeV (raw pT)
  se->registerSubsystem(tree);

  // ---- provenance (input files, CDB payloads, software version) into the same file ----
  se->registerSubsystem(new MetaDataTreeWriter("MetaDataTreeWriter", outfile));

  se->run(nevents);
  se->End();
  std::cout << "Done: " << outfile << std::endl;
  delete se;
  gSystem->Exit(0);
}
