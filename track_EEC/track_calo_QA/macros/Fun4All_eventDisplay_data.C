/*
 * Event displays of single data events: tracks, seeds, seed clusters, calo towers and calo jets.
 * Same inputs, trigger, MBD vertex and calo jets as Fun4All_trackCaloQA_data.C, plus the tracking
 * geometry (TrackingInit) to place the clusters, without distortion corrections (the DST clusters
 * already have them). Writes, into outdir,
 *   event_<run>_<event>.json   for https://www.sphenix.bnl.gov/edisplay/
 *   <outname>.root             TTree "evd", drawn with drawEventDisplay.C
 *
 * Events: automatic (calo jet pT > 15 GeV with >= minBad jet tracks at crossing != 0), or the
 * events of eventList, a text file with one "run event" pair per line (event = EvtSequence).
 *
 *   root -b -q 'Fun4All_eventDisplay_data.C(5000, 79510, "filelists/data_tracklist_79510_0.list",
 *                                           "filelists/data_calolist_79510_0.list")'
 */
#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <GlobalVariables.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>
#include <Calo_Calib.C>
#include <mbd/MbdReco.h>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbase/FastJetOptions.h>
#include <jetbase/JetCalib.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <calotrigger/TriggerRunInfoReco.h>

#include <track_eec/triggerSelector.h>
#include <trackcaloqa/trackCaloEventDisplay.h>

#include <fstream>
#include <sstream>
#include <string>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libTrackEEC.so)  // triggerSelector
R__LOAD_LIBRARY(libTrackCaloQA.so)

void Fun4All_eventDisplay_data(
    const int nEvents = 2000,
    const int runnumber = 79510,
    const std::string &trackfilelist = "filelists/data_tracklist_79510_0.list",
    const std::string &calofilelist = "filelists/data_calolist_79510_0.list",
    const std::string &outdir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/eventDisplay",
    const std::string &outname = "eventDisplay_79510",
    const int maxDisplays = 20,
    const int minBad = 2,
    const std::string &eventList = "")
{
  G4TRACKING::SC_CALIBMODE = false;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;
  TRACKING::streaming_mode = true;

  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  const int verbosity = 0;

  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", runnumber);

  auto *incalogeo = new Fun4AllRunNodeInputManager("CaloGeoIn");
  incalogeo->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(incalogeo);

  // TPC drift velocity / t0 for this run. No distortion corrections: the clusters in the DST are
  // already corrected in the clustering / seeding, so correcting again would move them twice
  TpcReadoutInit(runnumber);
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
  G4MAGNET::magfield_rescale = 1;
  TrackingInit();  // tracking geometry (CDB), ActsGeometry

  auto *caloin = new Fun4AllDstInputManager("CaloInputManager");
  caloin->AddListFile(calofilelist);
  se->registerInputManager(caloin);

  // tracks, seeds and the clusters used by the seeds (TRKR_CLUSTER_SEED)
  auto *trkin = new Fun4AllDstInputManager("TrackInputManager");
  trkin->AddListFile(trackfilelist);
  se->registerInputManager(trkin);

  auto *trigReco = new TriggerRunInfoReco("TriggerRunInfoReco");
  trigReco->UseEmulator(false);
  se->registerSubsystem(trigReco);

  auto *trigSel = new triggerSelector("triggerSelector");
  trigSel->setTriggerName("Jet 10 GeV + MBD NS >= 1");
  se->registerSubsystem(trigSel);

  se->registerSubsystem(new MbdReco());

  auto *gvertex = new GlobalVertexReco();
  gvertex->setVertexType(GlobalVertex::MBD);
  se->registerSubsystem(gvertex);

  Process_Calo_Calib();

  auto *rcemc = new RetowerCEMC();
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1);
  rcemc->set_do_rescale(false);
  rcemc->set_towerNodePrefix("TOWERINFO_CALIB");
  rcemc->Verbosity(verbosity);
  se->registerSubsystem(rcemc);

  auto *inem = new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, "TOWERINFO_CALIB");
  auto *inih = new TowerJetInput(Jet::HCALIN_TOWERINFO, "TOWERINFO_CALIB");
  auto *inoh = new TowerJetInput(Jet::HCALOUT_TOWERINFO, "TOWERINFO_CALIB");
  inem->set_GlobalVertexType(GlobalVertex::MBD);
  inih->set_GlobalVertexType(GlobalVertex::MBD);
  inoh->set_GlobalVertexType(GlobalVertex::MBD);
  auto *towerjetreco = new JetReco();
  towerjetreco->add_input(inem);
  towerjetreco->add_input(inih);
  towerjetreco->add_input(inoh);
  FastJetOptions fj_opts({Jet::ANTIKT, JET_R, 0.4, VERBOSITY, verbosity});
  towerjetreco->add_algo(new FastJetAlgo(fj_opts), "AntiKt_Tower_r04");
  towerjetreco->set_algo_node("ANTIKT");
  towerjetreco->set_input_node("TOWER");
  towerjetreco->Verbosity(verbosity);
  se->registerSubsystem(towerjetreco);

  auto *jetCalib04 = new JetCalib("JetCalib04");
  jetCalib04->set_InputNode("AntiKt_Tower_r04");
  jetCalib04->set_OutputNode("AntiKt_Tower_r04_calib");
  jetCalib04->set_JetRadius(0.4);
  jetCalib04->set_ApplyResidualCalib(true);
  se->registerSubsystem(jetCalib04);

  gSystem->mkdir(outdir.c_str(), true);
  auto *evd = new trackCaloEventDisplay("trackCaloEventDisplay");
  evd->setOutDir(outdir);
  evd->setOutFileName(outname);
  evd->setJetNodeName("AntiKt_Tower_r04_calib");
  evd->setClusterNodeName("TRKR_CLUSTER_SEED");
  evd->setJetPtMin(15.0);
  evd->setMbdVertexCut(10.0);
  evd->setTrackPtMin(0.5);
  evd->setMinBadJetTracks(minBad);
  evd->setMaxEvents(maxDisplays);
  if (!eventList.empty())
  {
    std::ifstream in(eventList);
    int r, e;
    while (in >> r >> e) evd->addEvent(r, e);
  }
  se->registerSubsystem(evd);

  se->run(nEvents);
  se->End();
  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
