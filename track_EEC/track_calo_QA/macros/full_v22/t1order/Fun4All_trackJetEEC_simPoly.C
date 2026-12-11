/*
 * trackCaloQA on the MDC2 PYTHIA8 p+p 200 GeV jet samples without pileup (run 29), with the TRACKING
 * REDONE using the poly-seeding chain of the run3pp data production (ana581), so data and sim use
 * the same TPC clustering / seeding. The MDC2 DST_TRACKS / DST_TRACKSEEDS were made with CA seeding.
 *
 * Tracking chain, mirroring sPHENIX-Collaboration/prodmacros run3pp/tracking_code:
 *   Fun4All_PolySeeding_Combined.C (seeding stage) : MVTX / INTT / TPOT clustering, silicon seeds +
 *     silicon vertexing, PHGarfield, TPC module / assembled tracks, TpcCrossingFinder,
 *     Tpc_PolyClusterizer, Tpc_PolyTrackReco, Tpc_PolyTrackVertexer, seed / cluster converters,
 *     Si-TPC + TPOT matching, DSTClusterPruning (-> TRKR_CLUSTER_SEED)
 *   Fun4All_JobC.C (fitting stage) : Si-TPC matching, Acts track fit, vertexing on TRKR_CLUSTER_SEED
 * Differences from data, all because this is MC: MDC2 CDB tag and geometry, the non-distorted-MC
 * switches of PHGarfield / TpcCrossingFinder / Tpc_PolyClusterizer (as in the release's
 * Trkr_Reco.C Tracking_Reco_PolySeed), no TpcReadoutInit, TpcConditionsReco, laser handling or MVTX
 * misalignment. TRACKING::streaming_mode = true as in data (pp mode of the matching / fit).
 *
 * Inputs, all with matching segments:
 *   DST_TRKR_HIT     -> TRKR_HITSET (MVTX / INTT / TPC / TPOT hits)
 *   DST_TRUTH        -> G4TruthInfo (truth particles)
 *   DST_CALO_CLUSTER -> TOWERINFO_CALIB_* towers
 *   DST_MBD_EPD      -> MbdVertexMap, MbdOut
 *   DST_TRUTH_JET    -> AntiKt_Truth_r04, for the sample stitching cut
 * DST_TRUTH_RECO is NOT read: its track -> truth map belongs to the CA tracks. Without it trackCaloQA
 * matches tracks to truth kinematically (as it does for seeds); h_trkOrigin* stay empty.
 * Optionally writes the new tracks / seeds to trackDst (empty string: no DST).
 * Calo jets and the trackCaloQA configuration are identical to Fun4All_trackCaloQA_sim.C.
 */
#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <Trkr_Clustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>

#include <tpctrackreco/TpcCrossingFinder.h>
#include <tpctrackreco/TpcPolyClusterTrkrClusterConverter.h>
#include <tpctrackreco/TpcPolyTrackSeedConverter.h>
#include <tpctrackreco/Tpc_AssembledTrackReco.h>
#include <tpctrackreco/Tpc_ModuleTrackReco.h>
#include <tpctrackreco/Tpc_PolyClusterizer.h>
#include <tpctrackreco/Tpc_PolyTrackReco.h>
#include <tpctrackreco/Tpc_PolyTrackVertexer.h>

#include <phgarfield/PHGarfield.h>

#include <trackreco/DSTClusterPruning.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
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
#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <trackcaloqa/trackCaloQA.h>
#include <trackcaloqa/trackJetEEC.h>
#include <functional>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>

#include <iostream>
#include <string>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libmvtx.so)
R__LOAD_LIBRARY(libintt.so)
R__LOAD_LIBRARY(libtpc.so)
R__LOAD_LIBRARY(libmicromegas.so)
R__LOAD_LIBRARY(libPHGarfield.so)
R__LOAD_LIBRARY(libtpctrackreco.so)
R__LOAD_LIBRARY(libcalo_io.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libTrackCaloQA.so)

// Some MDC2 run-29 DST_CALO_CLUSTER segments have every tower at exactly 0 energy for events
// 328-1000 (e.g. Jet12 006220, Jet40 008885). Abort those events (as in Fun4All_trackCaloQA_sim.C).
// Registered before the tracking, so those events also cost no reconstruction time.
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

// v15: calo pre-filter for the MB (Detroit) sample. Keeps an event only if some 9 x 9 window of the
// 24 x 64 calo grid (EMCal summed 4 x 4 into HCal towers, + IHCal + OHCal, positive towers only, E_T at
// z = 0) has E_T >= etMin. That sum bounds any R = 0.4 raw jet centred in the window from above, so raw
// jets well above etMin are kept. Registered before the tracking; the rejected events are added to the
// normalisation of every trackCaloQA instance in End (this End runs before theirs).
// v18: MB pre-filter on the raw calo jets (run before the tracking): keep events with a raw AntiKt_Tower_r04 jet
// pT >= ptMin in |eta| < 1.1. With ptMin below the raw jet selection (10 GeV) it loses no selected jet.
class JetPtFilter : public SubsysReco
{
 public:
  explicit JetPtFilter(float ptMin)
    : SubsysReco("JetPtFilter")
    , m_ptMin(ptMin)
  {
  }
  template <class M>
  void addTarget(M *qa) { m_qa.push_back([qa](long r, long n) { qa->addPrefilteredEvents(r, n); }); }
  int process_event(PHCompositeNode *topNode) override
  {
    ++m_nSeen;
    double best = 0;
    if (auto *jets = findNode::getClass<JetContainer>(topNode, "AntiKt_Tower_r04"))
    {
      for (auto *j : *jets)
        if (j && std::abs(j->get_eta()) < 1.1) best = std::max(best, (double) j->get_pt());
    }
    if (best >= m_ptMin) return Fun4AllReturnCodes::EVENT_OK;
    ++m_nRej;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  int End(PHCompositeNode * /*topNode*/) override
  {
    std::cout << "JetPtFilter: raw jet pT >= " << m_ptMin << " GeV, rejected " << m_nRej << " of " << m_nSeen << " events" << std::endl;
    for (auto &f : m_qa) f(m_nRej, m_nSeen);
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  float m_ptMin;
  long m_nSeen{0};
  long m_nRej{0};
  std::vector<std::function<void(long, long)>> m_qa;
};

class CaloPatchFilter : public SubsysReco
{
 public:
  explicit CaloPatchFilter(float etMin)
    : SubsysReco("CaloPatchFilter")
    , m_etMin(etMin)
  {
  }
  template <class M>
  void addTarget(M *qa) { m_qa.push_back([qa](long r, long n) { qa->addPrefilteredEvents(r, n); }); }
  int process_event(PHCompositeNode *topNode) override
  {
    ++m_nSeen;
    static double g[24][64];
    for (auto &r : g)
      for (double &x : r) x = 0;
    const char *nodes[3] = {"TOWERINFO_CALIB_CEMC", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT"};
    for (int k = 0; k < 3; k++)
    {
      auto *tc = findNode::getClass<TowerInfoContainer>(topNode, nodes[k]);
      if (!tc) continue;
      const int div = k == 0 ? 4 : 1;
      for (unsigned int ch = 0; ch < tc->size(); ++ch)
      {
        const double e = tc->get_tower_at_channel(ch)->get_energy();
        if (e <= 0) continue;
        const unsigned int key = tc->encode_key(ch);
        const int ie = tc->getTowerEtaBin(key) / div, ip = tc->getTowerPhiBin(key) / div;
        if (ie < 0 || ie >= 24 || ip < 0 || ip >= 64) continue;
        g[ie][ip] += e / std::cosh(-1.1 + (ie + 0.5) * 2.2 / 24);
      }
    }
    double best = 0;
    for (int a0 = 0; a0 < 24; a0++)
      for (int b0 = 0; b0 < 64; b0++)
      {
        double s = 0;
        for (int a = std::max(0, a0 - 4); a <= std::min(23, a0 + 4); a++)
          for (int db = -4; db <= 4; db++) s += g[a][(b0 + db + 64) % 64];
        best = std::max(best, s);
      }
    m_hBest[std::min(39, (int) best)]++;
    if (best >= m_etMin) return Fun4AllReturnCodes::EVENT_OK;
    ++m_nRej;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  int End(PHCompositeNode * /*topNode*/) override
  {
    std::cout << "CaloPatchFilter: E_T(9x9) >= " << m_etMin << " GeV, rejected " << m_nRej << " of " << m_nSeen << " events. Max-window E_T [1 GeV bins]:";
    for (long n : m_hBest) std::cout << " " << n;
    std::cout << std::endl;
    for (auto &f : m_qa) f(m_nRej, m_nSeen);
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  float m_etMin;
  long m_nSeen{0};
  long m_nRej{0};
  long m_hBest[40]{};
  std::vector<std::function<void(long, long)>> m_qa;
};

// ---- the run3pp data poly-seeding chain, MC switches on
void PolySeeding_MC()
{
  auto *se = Fun4AllServer::instance();
  const int verbosity = 0;

  Mvtx_Clustering();
  Intt_Clustering();
  Micromegas_Clustering();

  Tracking_Reco_SiliconSeed_run2pp();

  auto *converter = new TrackSeedTrackMapConverter("SiliconSeedToSvtxTrackMap");
  converter->setTrackSeedName("SiliconTrackSeedContainer");
  converter->setTrackMapName("SiliconSvtxTrackMap");
  converter->setClusterMapName("TRKR_CLUSTER");
  se->registerSubsystem(converter);

  auto *finder_svx = new PHSimpleVertexFinder("SiliconVertexFinder");
  finder_svx->Verbosity(verbosity);
  finder_svx->setDcaCut(0.1);
  finder_svx->setTrackPtCut(0.2);
  finder_svx->setBeamLineCut(1);
  finder_svx->setTrackQualityCut(500);
  finder_svx->setNmvtxRequired(3);
  finder_svx->setOutlierPairCut(0.1);
  finder_svx->setTrackMapName("SiliconSvtxTrackMap");
  finder_svx->setVertexMapName("SiliconSvtxVertexMap");
  se->registerSubsystem(finder_svx);

  // MC: no distortions, nominal CM voltage (data: TpcConditionsReco + measured conditions)
  auto *garfield = new PHGarfield();
  garfield->SetCMVoltageDefault(387.5);
  garfield->SetIsNonDistortedMC(true);
  garfield->Verbosity(verbosity);
  se->registerSubsystem(garfield);

  se->registerSubsystem(new Tpc_ModuleTrackReco());     // makes TPC_MODULETRACKS
  se->registerSubsystem(new Tpc_AssembledTrackReco());  // makes TPC_ASSEMBLEDTRACKS

  auto *crossingFinder = new TpcCrossingFinder();
  crossingFinder->Verbosity(verbosity);
  crossingFinder->setCMVoltageDefault(387.5);
  crossingFinder->setIsNonDistortedMC(true);
  crossingFinder->setInputNodeName("TPC_ASSEMBLEDTRACKS");
  crossingFinder->setOutputNodeName("TPC_CROSSING_DECISIONS");
  crossingFinder->setVertexMapNodeName("SiliconSvtxVertexMap");
  se->registerSubsystem(crossingFinder);

  auto *cluster = new Tpc_PolyClusterizer();  // makes TPC_POLYCLUSTERS
  cluster->setIsNonDistortedMC(true);
  cluster->setCMVoltageDefault(387.5);
  se->registerSubsystem(cluster);

  se->registerSubsystem(new Tpc_PolyTrackReco());                    // makes TPC_POLYTRACKS
  se->registerSubsystem(new Tpc_PolyTrackVertexer());                // makes TPC_POLYTRACKVERTICES
  se->registerSubsystem(new TpcPolyTrackSeedConverter());            // TPC_POLYTRACKS -> TpcTrackSeedContainer
  se->registerSubsystem(new TpcPolyClusterTrkrClusterConverter());   // TPC_POLYCLUSTERS -> TRKR_CLUSTER

  Tracking_Reco_TrackMatching_run2pp();

  auto *clusterPruner = new DSTClusterPruning("DSTClusterPruning");
  clusterPruner->pruneAllSeeds();
  se->registerSubsystem(clusterPruner);  // -> TRKR_CLUSTER_SEED, what the data fitting stage reads

  // ---- data fitting stage (Fun4All_JobC.C)
  Tracking_Reco_SiTpcTrackMatching_run2pp("TRKR_CLUSTER_SEED");
  Tracking_Reco_TrackFit_run2pp("", "TRKR_CLUSTER_SEED");
  Tracking_Reco_Vertex_run2pp("TRKR_CLUSTER_SEED");
}

void Fun4All_trackJetEEC_simPoly(
    const int nEvents = 10,
    const std::string &truthList = "filelists/simPoly_truth_0.list",
    const std::string &hitList = "filelists/simPoly_trkrhit_0.list",
    const std::string &caloList = "filelists/simPoly_calo_0.list",
    const std::string &mbdList = "filelists/simPoly_mbd_0.list",
    const std::string &truthJetList = "filelists/simPoly_truthjet_0.list",
    const std::string &outfile = "trackCaloQA_simPoly.root",
    const float truthLo = -1,
    const float truthHi = -1,
    const float recoMax = -1,
    const double xsec = 0,
    const std::string &trackDst = "",
    const bool requireJetSiSeed = false,  // true: only calo jets with a crossing-0 Si seed pT > 0.5 in the cone
    const bool towerFracCuts = false,     // true (v8): fractions from constituent towers / raw jet E (as TimingCut), 0.1<oh<0.9, ih<0.5, 0.1<em<0.9
    const float leadOhCut = -1,           // v15: > 0 -> OHCal single-tower cut E_lead / E_OH(3x3) >= leadOhCut fails; outfile gets the passing jets
    const std::string &failOutfile = "",  // v15: with leadOhCut > 0, a second trackCaloQA instance with only the failing jets
    const float prefilterEt = -1,         // v15: > 0 -> CaloPatchFilter before the tracking (MB sample)
    const float jetPrefilterPt = -1,      // v18: > 0 -> calo jets before the tracking + JetPtFilter (raw jet >= this; MB sample)
    const std::string &eecOutfile = "trackJetEEC_simPoly.root",  // v22: trackJetEEC output (the _mbdVtx cross-check next to it)
    const bool withQA = false)            // v22: also run trackCaloQA (v21 configuration, to outfile) for the closure test
{
  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  se->VerbosityDownscale(100);
  const int verbosity = 0;

  auto *rc = recoConsts::instance();
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "MDC2_ana.559");  // as Fun4All_trackCaloQA_sim.C
  rc->set_uint64Flag("TIMESTAMP", 29);
  rc->set_IntFlag("RUNNUMBER", 29);

  // tracking flags: MC without distortions or corrections, pp (streaming) mode as in data
  Enable::MVTX = true;
  Enable::INTT = true;
  Enable::TPC = true;
  Enable::MICROMEGAS = true;
  G4TPC::ENABLE_STATIC_DISTORTIONS = false;
  G4TPC::ENABLE_TIME_ORDERED_DISTORTIONS = false;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
  G4TPC::DO_HIT_ASSOCIATION = false;
  G4TRACKING::use_full_truth_track_seeding = false;
  TRACKING::streaming_mode = true;
  TRACKING::use_slim_tracks = true;  // as the data fitting stage

  se->registerSubsystem(new FlagHandler());

  auto *incalogeo = new Fun4AllRunNodeInputManager("CaloGeoIn");
  incalogeo->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(incalogeo);

  // ---- inputs
  auto *inHit = new Fun4AllDstInputManager("HitIn");
  inHit->AddListFile(hitList);
  se->registerInputManager(inHit);

  auto *inTruth = new Fun4AllDstInputManager("TruthIn");
  for (const char *b : {"DST#G4HIT_BH_1", "DST#TRKR#TRKR_HITTRUTHASSOC"}) inTruth->BranchSelect(b, 0);
  inTruth->AddListFile(truthList);
  se->registerInputManager(inTruth);

  auto *inCalo = new Fun4AllDstInputManager("CaloIn");
  for (const char *b : {"DST#CEMC#WAVEFORM_CEMC", "DST#HCALIN#WAVEFORM_HCALIN", "DST#HCALOUT#WAVEFORM_HCALOUT",
                        "DST#CEMC#TOWERS_CEMC", "DST#HCALIN#TOWERS_HCALIN", "DST#HCALOUT#TOWERS_HCALOUT"})  // v17: CLUSTERINFO_CEMC read (EMCal clusters in jets)
  {
    inCalo->BranchSelect(b, 0);
  }
  inCalo->AddListFile(caloList);
  se->registerInputManager(inCalo);

  auto *inMbd = new Fun4AllDstInputManager("MbdIn");
  inMbd->AddListFile(mbdList);
  se->registerInputManager(inMbd);

  auto *inTruthJet = new Fun4AllDstInputManager("TruthJetIn");
  inTruthJet->AddListFile(truthJetList);
  se->registerInputManager(inTruthJet);

  // ---- drop events with all calo towers at 0 before spending time on tracking
  se->registerSubsystem(new CaloZeroGuard());

  // ---- v15: MB pre-filter on the calo towers, before spending time on tracking
  CaloPatchFilter *preFilter = nullptr;
  if (prefilterEt > 0)
  {
    preFilter = new CaloPatchFilter(prefilterEt);
    se->registerSubsystem(preFilter);
  }

  // ---- calo jets (v18: a lambda, run before the tracking when the jet pre-filter is on)
  auto caloJets = [&]()
  {
  auto *gvertex = new GlobalVertexReco();
  gvertex->setVertexType(GlobalVertex::MBD);
  se->registerSubsystem(gvertex);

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
  towerjetreco->add_algo(new FastJetAlgoSub(fj_opts), "AntiKt_Tower_r04");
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

  // v13 cross-check: the data JES payload (newcdbtag JES_Calibration_EMfrac_v2, frozen copy) applied to sim
  auto *jetCalibData = new JetCalib("JetCalib04Data");
  jetCalibData->set_InputNode("AntiKt_Tower_r04");
  jetCalibData->set_OutputNode("AntiKt_Tower_r04_calibData");
  jetCalibData->set_JetRadius(0.4);
  jetCalibData->set_ApplyResidualCalib(true);
  jetCalibData->set_CalibFile("/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/macros/full_v13/JES_Calibration_EMfrac_v2_data.root");
  se->registerSubsystem(jetCalibData);

  };
  JetPtFilter *jetFilter = nullptr;
  if (jetPrefilterPt > 0)
  {
    caloJets();
    jetFilter = new JetPtFilter(jetPrefilterPt);
    se->registerSubsystem(jetFilter);
  }

  // ---- tracking
  MagnetFieldInit();
  TrackingInit();
  PolySeeding_MC();

  if (jetPrefilterPt <= 0) caloJets();

  // ---- trackCaloQA, configuration identical to Fun4All_trackCaloQA_sim.C; v15: one instance per jet set
  auto makeQA = [&](const std::string &name, const std::string &file, int cutMode)
  {
    auto *qa = new trackCaloQA(name);
    qa->SetOutfileName(file);
    qa->setJetNodeName("AntiKt_Tower_r04_calib");
    // v13: raw jet pT >= 10 GeV selection as in data; calibrated pT from the data-JES cross-check node; no phi offsets
    qa->setJetSelectRaw(true);
    qa->setJetPtMin(10.0);
    qa->setCalJetNodeName("AntiKt_Tower_r04_calibData");
    if (towerFracCuts)
    {
      qa->setJetFracFromTowers(true);
      qa->setJetOhFracRange(0.1, 0.9);
      qa->setJetIhFracMax(0.5);
      qa->setJetEmFracRange(0.1, 0.9);
    }
    else
    {
      qa->setJetOhFracMax(0.8);
      qa->setJetEmFracRange(0.1, 0.9);
    }
    qa->setRequireJetSiSeed(requireJetSiSeed);
    qa->setVertexCut(10.0);
    qa->setMbdVertexCut(10.0);
    qa->setVertexChoice(trackCaloQA::kVtxMbdMatch);
    qa->setVertexMergeDz(0);  // v12: no vertex merging
    qa->setVertexMbdMatchDz(6.0);
    qa->setRequireSingleVertex(false);
    qa->setVertexAssoc(trackCaloQA::kAssocList);  // v12: SvtxVertex track lists
    qa->setDCACuts(0.5, 0.2);                       // v12: |DCA_xy| < 0.5, |DCA_z| < 0.2 cm
    qa->setVertexAssocDz(2.0);
    qa->setDoTruth(true);
    qa->setTagProbe(15, 15, 0.73);  // v12: sim patches x 0.73 (data / sim patch response, trigTurnOn.C)
    qa->setClusterNodeName("TRKR_CLUSTER");
    qa->setTruthJetNodeName("AntiKt_Truth_r04");
    qa->setRawRecoJetNodeName("AntiKt_Tower_r04");
    qa->setLeadTruthJetWindow(truthLo, truthHi);
    qa->setLeadRecoJetMax(recoMax);
    qa->setCrossSection(xsec);
    qa->Verbosity(0);
    qa->setLeadOh3x3Cut(leadOhCut, cutMode);
    se->registerSubsystem(qa);
    if (preFilter) preFilter->addTarget(qa);
    if (jetFilter) jetFilter->addTarget(qa);
    return qa;
  };
  if (withQA) makeQA("trackCaloQA", outfile, 0);

  // ---- v22 (macros/v22_eec_plan.md): in-jet track EEC; nominal busiest crossing-0 vertex near the MBD vertex, plus the
  // MBD-closest vertex (v12-v21 default) as a cross-check
  auto makeEEC = [&](const std::string &name, const std::string &file, int vtxChoice)
  {
    auto *e = new trackJetEEC(name);
    e->SetOutfileName(file);
    e->setJetNodeName("AntiKt_Tower_r04_calib");
    e->setRawJetNodeName("AntiKt_Tower_r04");
    e->setCalJetNodeName("AntiKt_Tower_r04_calibData");  // sim: data JES (the MDC2 tag gives factor 1)
    e->setJetPtMin(10.0, 10.0);
    e->setJetFracCuts(0.1, 0.9, 0.5, 0.1, 0.9);
    e->setApplyTimingCut(false);
    e->setVertexChoice(vtxChoice);
    e->setVertexCut(10.0);
    e->setMbdVertexCut(10.0);
    e->setVertexMbdMatchDz(6.0);
    e->setDCACuts(0.5, 0.2);
    e->setSiShareMin(2);
    e->setT1OrderTest(vtxChoice == trackJetEEC::kVtxBusiestNearMbd);  // T1-order test (v = 2, 3)
    e->setDoTruth(true);
    e->setTruthJetNodeName("AntiKt_Truth_r04");
    e->setLeadTruthJetWindow(truthLo, truthHi);
    e->setLeadRecoJetMax(recoMax);
    e->setCrossSection(xsec);
    e->setWriteTree(vtxChoice == trackJetEEC::kVtxBusiestNearMbd, 0);
    se->registerSubsystem(e);
    if (preFilter) preFilter->addTarget(e);
    if (jetFilter) jetFilter->addTarget(e);
    return e;
  };
  std::string eecX = eecOutfile;
  eecX.insert(eecX.rfind(".root"), "_mbdVtx");
  makeEEC("trackJetEEC", eecOutfile, trackJetEEC::kVtxBusiestNearMbd);
  makeEEC("trackJetEEC_mbdVtx", eecX, trackJetEEC::kVtxMbdMatch);

  // ---- optional DST with the new tracks and seeds, to rerun trackCaloQA without the tracking
  if (!trackDst.empty())
  {
    auto *out = new Fun4AllDstOutputManager("TrackDstOut", trackDst);
    for (const char *n : {"Sync", "EventHeader", "SvtxTrackMap", "SvtxVertexMap", "TpcTrackSeedContainer", "SiliconTrackSeedContainer", "SvtxTrackSeedContainer"})
    {
      out->AddNode(n);
    }
    se->registerOutputManager(out);
  }

  se->run(nEvents);
  se->End();
  se->PrintTimer();

  std::cout << "CDB Files used:" << std::endl;
  CDBInterface::instance()->Print();

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
