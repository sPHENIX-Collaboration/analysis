/*
 * trackCaloQA on the MDC2 PYTHIA8 p+p 200 GeV jet samples without pileup (run 29, Jet12 ... Jet50).
 * Inputs, all with matching segments:
 *   G4Hits      (only G4TruthInfo is read)  -> truth particles
 *   DST_TRACKS                               -> SvtxTrackMap, SvtxVertexMap
 *   DST_TRACKSEEDS                           -> TPC / silicon / matched seed containers
 *   DST_CALO_CLUSTER                         -> TOWERINFO_CALIB_* towers
 *   DST_MBD_EPD                              -> MbdVertexMap, MbdOut
 *   DST_TRUTH_RECO                           -> SvtxPHG4ParticleMap (track -> truth particle)
 *   DST_TRUTH_JET                            -> AntiKt_Truth_r04, for the sample stitching cut
 * Sample stitching (Jet Structure TG wiki): events are kept only if the leading R = 0.4 truth
 * jet is in [truthLo, truthHi) and the leading uncalibrated R = 0.4 reco jet is below recoMax
 * (<= 0 switches a bound off). xsec [pb] is stored with the events processed in h_sampleNorm.
 * Calo jets are built the same way as in the data macros (retowered EMCal + IHCal + OHCal,
 * anti-kT R = 0.4, MBD global vertex, JetCalib).
 */
#include <G4_Global.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbase/FastJetOptions.h>
#include <jetbase/JetCalib.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <trackcaloqa/trackCaloQA.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>

#include <iostream>
#include <string>

// Some MDC2 run-29 DST_CALO_CLUSTER segments have every tower at exactly 0 energy for events
// 328-1000 (e.g. Jet12 006220, Jet40 008885). Those events have no calo information, and the
// ~4600 (0,0,0,0) constituents make FastJet's LazyTiling9 take minutes per event. Abort them
// before any module runs; they are therefore also left out of h_sampleNorm.
class CaloZeroGuard : public SubsysReco
{
 public:
  CaloZeroGuard()
    : SubsysReco("CaloZeroGuard")
  {
  }
  int process_event(PHCompositeNode *topNode) override
  {
    ++m_nSeen;
    for (const char *node : {"TOWERINFO_CALIB_CEMC", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT"})
    {
      auto *towers = findNode::getClass<TowerInfoContainer>(topNode, node);
      if (!towers) continue;
      for (unsigned int i = 0; i < towers->size(); ++i)
      {
        if (towers->get_tower_at_channel(i)->get_energy() != 0) return Fun4AllReturnCodes::EVENT_OK;
      }
    }
    ++m_nZero;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  int End(PHCompositeNode * /*topNode*/) override
  {
    std::cout << "CaloZeroGuard: aborted " << m_nZero << " of " << m_nSeen << " events with all calo towers at 0" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  long m_nSeen{0};
  long m_nZero{0};
};

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libcalo_io.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libTrackCaloQA.so)

void Fun4All_trackCaloQA_sim(
    const int nEvents = 10,
    const std::string &truthList = "filelists/sim_g4hits_0.list",
    const std::string &trackList = "filelists/sim_tracks_0.list",
    const std::string &seedList = "filelists/sim_seeds_0.list",
    const std::string &caloList = "filelists/sim_calo_0.list",
    const std::string &mbdList = "filelists/sim_mbd_0.list",
    const std::string &truthRecoList = "filelists/sim_truthreco_0.list",
    const std::string &truthJetList = "filelists/sim_truthjet_0.list",
    const std::string &outfile = "trackCaloQA_sim.root",
    const float truthLo = -1,
    const float truthHi = -1,
    const float recoMax = -1,
    const double xsec = 0,
    const bool requireJetSiSeed = false)  // true: only calo jets with a crossing-0 Si seed pT > 0.5 in the cone
{
  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  const int verbosity = 0;

  auto *rc = recoConsts::instance();
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "MDC2_ana.559");
  rc->set_uint64Flag("TIMESTAMP", 29);

  auto *incalogeo = new Fun4AllRunNodeInputManager("CaloGeoIn");
  incalogeo->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(incalogeo);

  // G4Hits: truth only. The hit containers are most of the file
  auto *inTruth = new Fun4AllDstInputManager("TruthIn");
  for (const char *b : {"DST#PHHepMCGenEventMap", "DST#MVTX#G4HIT_MVTX", "DST#INTT#G4HIT_INTT", "DST#TPC#G4HIT_TPC",
                        "DST#MICROMEGAS#G4HIT_MICROMEGAS", "DST#BBC#G4HIT_BBC", "DST#CEMC#G4HIT_CEMC", "DST#HCALIN#G4HIT_HCALIN",
                        "DST#HCALOUT#G4HIT_HCALOUT", "DST#EPD#G4HIT_EPD", "DST#G4HIT_BH_1"})
  {
    inTruth->BranchSelect(b, 0);
  }
  inTruth->AddListFile(truthList);
  se->registerInputManager(inTruth);

  auto *inTrk = new Fun4AllDstInputManager("TrackIn");
  inTrk->AddListFile(trackList);
  se->registerInputManager(inTrk);

  // seeds keep their cluster keys, the clusters themselves are not needed
  auto *inSeed = new Fun4AllDstInputManager("SeedIn");
  inSeed->BranchSelect("DST#TRKR#TRKR_CLUSTER", 0);
  inSeed->BranchSelect("DST#TRKR#TRKR_CLUSTERCROSSINGASSOC", 0);
  inSeed->AddListFile(seedList);
  se->registerInputManager(inSeed);

  auto *inCalo = new Fun4AllDstInputManager("CaloIn");
  for (const char *b : {"DST#CEMC#WAVEFORM_CEMC", "DST#HCALIN#WAVEFORM_HCALIN", "DST#HCALOUT#WAVEFORM_HCALOUT",
                        "DST#CEMC#TOWERS_CEMC", "DST#HCALIN#TOWERS_HCALIN", "DST#HCALOUT#TOWERS_HCALOUT", "DST#CEMC#CLUSTERINFO_CEMC"})
  {
    inCalo->BranchSelect(b, 0);
  }
  inCalo->AddListFile(caloList);
  se->registerInputManager(inCalo);

  auto *inMbd = new Fun4AllDstInputManager("MbdIn");
  inMbd->AddListFile(mbdList);
  se->registerInputManager(inMbd);

  auto *inTruthReco = new Fun4AllDstInputManager("TruthRecoIn");
  inTruthReco->AddListFile(truthRecoList);
  se->registerInputManager(inTruthReco);

  auto *inTruthJet = new Fun4AllDstInputManager("TruthJetIn");
  inTruthJet->AddListFile(truthJetList);
  se->registerInputManager(inTruthJet);

  // --- drop events whose calo towers are all exactly 0 (broken calo DST segments)
  se->registerSubsystem(new CaloZeroGuard());

  // --- MBD vertex into GlobalVertexMap, so TowerJetInput (and through it JetCalib) uses it (as in data).
  // The SVTX vertex used before was the first one in the map, often not from crossing 0 in data
  // (only 37% of events); the MBD vertex always comes from the triggered crossing.
  // DST track vertex ids, saved before GlobalVertexReco(MBD) resets every track's vertex id to 0
  auto *vidCache = new TrackVertexIdCache();
  se->registerSubsystem(vidCache);
  auto *gvertex = new GlobalVertexReco();
  gvertex->setVertexType(GlobalVertex::MBD);
  se->registerSubsystem(gvertex);

  // --- retower EMCal to IHCal granularity
  auto *rcemc = new RetowerCEMC();
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1);
  rcemc->set_do_rescale(false);
  rcemc->set_towerNodePrefix("TOWERINFO_CALIB");
  rcemc->Verbosity(verbosity);
  se->registerSubsystem(rcemc);

  // --- unsubtracted anti-kT R = 0.4 tower jets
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
  // FastJetAlgoSub (sPHENIX standard), as in data: jet time and calo-layer fractions
  towerjetreco->add_algo(new FastJetAlgoSub(fj_opts), "AntiKt_Tower_r04");
  towerjetreco->set_algo_node("ANTIKT");
  towerjetreco->set_input_node("TOWER");
  towerjetreco->Verbosity(verbosity);
  se->registerSubsystem(towerjetreco);

  auto *jetCalib04 = new JetCalib("JetCalib04");
  jetCalib04->set_InputNode("AntiKt_Tower_r04");
  jetCalib04->set_OutputNode("AntiKt_Tower_r04_calib");
  jetCalib04->set_JetRadius(0.4);
  //jetCalib04->set_ApplyZvrtxDependentCalib(true);
  //jetCalib04->set_ApplyEtaDependentCalib(true);
  jetCalib04->set_ApplyResidualCalib(true);
  se->registerSubsystem(jetCalib04);

  auto *qa = new trackCaloQA("trackCaloQA");
  qa->setVertexIdCache(vidCache);
  qa->SetOutfileName(outfile);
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
  qa->setDoTruth(true);
  qa->setTruthJetNodeName("AntiKt_Truth_r04");
  qa->setRawRecoJetNodeName("AntiKt_Tower_r04");
  qa->setLeadTruthJetWindow(truthLo, truthHi);
  qa->setLeadRecoJetMax(recoMax);
  qa->setCrossSection(xsec);
  qa->Verbosity(0);
  se->registerSubsystem(qa);

  se->run(nEvents);
  se->End();
  se->PrintTimer();

  std::cout << "CDB Files used:" << std::endl;
  CDBInterface::instance()->Print();

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
