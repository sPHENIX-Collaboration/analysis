// [emb-585] embedding version of the ana585_2026p006 production macro Fun4All_PolySeeding_Combined.C
// (/sphenix/u/sphnxpro/Production2026/run3pp_tracking_ana585_2026p006_v001/thisProd/tracking_code). That macro is identical to the
// ana591_2026p007 one, so this file is ../prod_ana591_2026p007/poly_emb591.C with the function renamed and without the EMBNOSECOND
// diagnostic (PHGarfield of ana.585 has no second-order switch). Changes (all marked [emb]):
//   EMBSKIP (skip data events = chunking), SIMDST/SIMDST2 (simulated hits, merged by EmbMerge3 after unpacking, before clustering),
//   HITOCC/HITOCCONLY (data occupancy pass for the TPC dead-pad mask), EMBSYS (pp|oo): the run3oo production sets
//   Tpc_PolyClusterizer::setUseSurveyGeometry(true), the run3pp one does not -> applied only for EMBSYS=oo (default oo).
/*
 * This macro shows a minimum working example of running the
 * TPC track reconstruction starting with hit unpackers
 */

// leave the GlobalVariables.C at the beginning, an empty line afterwards
// protects its position against reshuffling by clang-format
#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <G4_Mbd.C>
#include <QA.C>
#include <Trkr_Clustering.C>
#include <Trkr_LaserClustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <inttrawhitqa/InttQa.h>
#include <inttrawhitqa/InttRawHitQA.h>

#include <mvtxrawhitqa/MvtxRawHitQA.h>

#include <tpcqa/TpcLaserQA.h>
#include <tpcqa/TpcRawHitQA.h>

#include <trackingqa/InttClusterQA.h>
#include <trackingqa/MicromegasClusterQA.h>
#include <trackingqa/MvtxClusterQA.h>
#include <trackingqa/TpcClusterQA.h>
#include <trackingqa/SiliconSeedsQA.h>
#include <trackingqa/TpcSeedsQA.h>
#include <trackingqa/TpcSiliconQA.h>

#include <trackingdiagnostics/Tpc_AssembledTrackDisplay.h>
#include <trackingdiagnostics/Tpc_ModuleTrackDisplay.h>
#include <trackingdiagnostics/Tpc_PolyClusterDisplay.h>
#include <trackingdiagnostics/Tpc_PolyClusterResiduals.h>
#include <trackingdiagnostics/TrackResiduals.h>

#include <tpcconditions/TpcConditionsReco.h>

#include <tpctrackreco/TpcCrossingFinder.h>
#include <tpctrackreco/TpcPolyClusterTrkrClusterConverter.h>
#include <tpctrackreco/TpcPolyTrackSeedConverter.h>
#include <tpctrackreco/Tpc_AssembledTrackReco.h>
#include <tpctrackreco/Tpc_ModuleTrackReco.h>
#include <tpctrackreco/Tpc_PolyClusterizer.h>
#include <tpctrackreco/Tpc_PolyTrackReco.h>
#include <tpctrackreco/Tpc_PolyTrackVertexer.h>

#include <trackreco/DSTClusterPruning.h>

#include <phgarfield/PHGarfield.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <fun4all/Fun4AllMemoryHistograms.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <phool/recoConsts.h>


#include <TROOT.h>
#include <fun4all/Fun4AllNoSyncDstInputManager.h>  // [emb]
#include "EmbMerge3.h"  // [emb]
#include "EmbTruth.h"  // [emb-truthS] truth association in this macro set too
#include "EmbTruthNodes.h"  // [emb-truthS]
#include "HitOcc.h"  // [emb]

#include <format>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libTpcConditions.so)
R__LOAD_LIBRARY(libmvtx.so)
R__LOAD_LIBRARY(libintt.so)
R__LOAD_LIBRARY(libtpc.so)
R__LOAD_LIBRARY(libmicromegas.so)
R__LOAD_LIBRARY(libPHGarfield.so)
R__LOAD_LIBRARY(libtpctrackreco.so)
R__LOAD_LIBRARY(libTrackingDiagnostics.so)


// 'Golden' store of p+p
//.x Fun4All_raw_hit_TPC_reco.C(2, 79513, 0, ".", 0, "run3pp", "ana532_nocdbtag_v001","HITS_ppFieldOn")
//.x Fun4All_raw_hit_TPC_reco.C(2, 79516, 0, ".", 0, "run3pp", "ana532_nocdbtag_v001","HITS_ppFieldOn")

// 6x6       75570-75573 - 1mrad; 75574 - 0mrad
//.x Fun4All_raw_hit_TPC_reco.C(10, 75570, 0, ".", 0, "run3auau", "ana514_nocdbtag_v001","HITS_AuAu_ZeroField_1mrad")
//.x Fun4All_raw_hit_TPC_reco.C(10, 75574, 0, ".", 0, "run3auau", "ana514_nocdbtag_v001","HITS_AuAu_ZeroField_0mrad")

// 111x111 Au+Au Field On; 75391 - close to end of store, 75405 - beginning of the next store
//.x Fun4All_raw_hit_TPC_reco.C(2, 75391, 0, ".", 0, "run3auau", "ana514_nocdbtag_v001","HITS_AuAuFieldOn")
//.x Fun4All_raw_hit_TPC_reco.C(2, 75405, 0, ".", 0, "run3auau", "ana514_nocdbtag_v001","HITS_AuAuFieldOn")

// 111x111 O+O
//.x Fun4All_raw_hit_TPC_reco.C(2, 82626, 0, ".", 0, "run3oo", "ana537_nocdbtag_v001","HITS_OO")

void poly_emb585(
    const int nEvents = 10,
    const std::string &inputfile = "DST_STREAMING_EVENT_combined_run3pp_ana561_2025p013_v001-00081612-00000.root",
    const std::string &outfilename = "DST_TRACKSEEDS_run3pp_ana561_2025p013_v001-00081612-00000.root",
    const std::string &dbtag = "newcdbtag")
{
  Fun4AllMemoryHistograms::instance()->Enable();
//  const bool convertSeeds = false;
  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  se->VerbosityDownscale(100);
  auto *rc = recoConsts::instance();

  // tracking flags
  G4TPC::ENABLE_CENTRAL_MEMBRANE_CLUSTERING = true;
  // laser event rejection means that central production will not include any laser events and therefore useless for CM workflow
  // this should be false to include laser data for CM workflow in production
  G4TPC::REJECT_LASER_EVENTS = false;
  // Flag for running the tpc hit unpacker with zero suppression on
  TRACKING::tpc_zero_supp = true;
  
  Enable::CDB = true;

  G4TPC::sampa_tzero_bias = 0;

  // First order corrections will be applied from PHGarfield
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;

      std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(inputfile);
      int runNumber = runseg.first;
      int segment = runseg.second;
      rc->set_IntFlag("RUNNUMBER", runNumber);
      rc->set_IntFlag("RUNSEGMENT", segment);
      rc->set_uint64Flag("TIMESTAMP", runNumber);

    auto *hitsin = new Fun4AllDstInputManager("DSTin");
    hitsin->TTreeCacheSize(0);
    hitsin->fileopen(inputfile);
    se->registerInputManager(hitsin);
    if (getenv("EMBSKIP")) { hitsin->skip(atoi(getenv("EMBSKIP"))); std::cout << "EMBSKIP data events skipped " << getenv("EMBSKIP") << std::endl; }  // [emb] chunking
    if (getenv("SIMDST")) { auto* sin = new Fun4AllNoSyncDstInputManager("SIMIN", "DST", "TOPSIM"); sin->fileopen(getenv("SIMDST")); se->registerInputManager(sin); std::cout << "EMBPROD sim input " << getenv("SIMDST") << std::endl; }  // [emb] crossing 0
    if (getenv("SIMDST2")) { auto* sin2 = new Fun4AllNoSyncDstInputManager("SIMIN2", "DST", "TOPSIM2"); sin2->fileopen(getenv("SIMDST2")); se->registerInputManager(sin2); std::cout << "EMBPROD sim input 2 " << getenv("SIMDST2") << std::endl; }  // [emb] crossings 1..359


  CDBInterface::instance()->Verbosity(1);
  
  rc->set_StringFlag("CDB_GLOBALTAG", dbtag);
  rc->set_uint64Flag("TIMESTAMP", runNumber);

  
  std::cout << " run: " << runNumber
            << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample
            << " vdrift: " << G4TPC::tpc_drift_velocity_reco
            << std::endl;

  TRACKING::streaming_mode = true;

  FlagHandler *flag = new FlagHandler();
  se->registerSubsystem(flag);

  std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");

  Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);
  
  TpcReadoutInit(runNumber);

  TrackingInit();

  for (int felix = 0; felix < 6; felix++)
  {
    Mvtx_HitUnpacking(std::to_string(felix));
  }
  for (int server = 0; server < 8; server++)
  {
    Intt_HitUnpacking(std::to_string(server));
  }
  std::ostringstream ebdcname;
  for (int ebdc = 0; ebdc < 24; ebdc++)
  {
    for (int endpoint = 0; endpoint < 2; endpoint++)
    {
      ebdcname.str("");
      if (ebdc < 10)
      {
        ebdcname << "0";
      }
      ebdcname << ebdc << "_" << endpoint;
      Tpc_HitUnpacking(ebdcname.str());
    }
  }
  Micromegas_HitUnpacking();
  if (getenv("HITOCC")) { se->registerSubsystem(new HitOcc(getenv("HITOCC"))); if (getenv("HITOCCONLY")) { se->run(nEvents); se->End(); delete se; gSystem->Exit(0); return; } }  // [emb] data occupancy pass
  if (getenv("SIMDST")) se->registerSubsystem(new EmbMerge3(std::string(getenv("EMBPAIRS"))));  // [emb] simulated hits -> TRKR_HITSET, after unpacking, before clustering

  //==============================================================

  Mvtx_Clustering();
  Intt_Clustering();
  Micromegas_Clustering();

  //==============================================================


  //==============================================================

  Tracking_Reco_SiliconSeed_run2pp();

  
  auto *converter = new TrackSeedTrackMapConverter("SiliconSeedToSvtxTrackMap");
  converter->setTrackSeedName("SiliconTrackSeedContainer");
  converter->setTrackMapName("SiliconSvtxTrackMap");
  converter->setClusterMapName("TRKR_CLUSTER");
  se->registerSubsystem(converter);

  auto *finder_svx = new PHSimpleVertexFinder("SiliconVertexFinder");
  finder_svx->Verbosity(0);
  finder_svx->setDcaCut(0.1);
  finder_svx->setTrackPtCut(0.2);
  finder_svx->setBeamLineCut(1);
  finder_svx->setTrackQualityCut(500);
  finder_svx->setNmvtxRequired(3);
  finder_svx->setOutlierPairCut(0.1);
  finder_svx->setTrackMapName("SiliconSvtxTrackMap");
  finder_svx->setVertexMapName("SiliconSvtxVertexMap");
  se->registerSubsystem(finder_svx);

  //==============================================================
  se->registerSubsystem(new TpcConditionsReco());
  auto *garf = new PHGarfield();
  if (getenv("EMBRECONODIST")) { garf->SetIsNonDistortedMC(true); std::cout << "[emb] EMBRECONODIST: PHGarfield in non-distorted-MC mode (diagnostic only; data tracks are then wrong)" << std::endl; }  // [emb]
  if (getenv("EMBNODRIFTCORR")) { garf->SetUseCDBDriftCorrections(false); std::cout << "[emb] EMBNODRIFTCORR: CDB t0 / drift-velocity corrections off (diagnostic)" << std::endl; }  // [emb-diag]
  se->registerSubsystem(garf);

  se->registerSubsystem(new Tpc_ModuleTrackReco());     // makes TPC_MODULETRACKS
  se->registerSubsystem(new Tpc_AssembledTrackReco());  // makes TPC_ASSEMBLEDTRACKS

  auto *crossingFinder = new TpcCrossingFinder();
  crossingFinder->Verbosity(0);
  crossingFinder->setInputNodeName("TPC_ASSEMBLEDTRACKS");
  crossingFinder->setOutputNodeName("TPC_CROSSING_DECISIONS");
  crossingFinder->setVertexMapNodeName("SiliconSvtxVertexMap");  // optional, configurable
  se->registerSubsystem(crossingFinder);

  auto *cluster = new Tpc_PolyClusterizer();  // makes TPC_POLYCLUSTERS
  if (getenv("EMBTIER2")) { cluster->setMaxAcceptedTier(2); std::cout << "EMBPROD EMBTIER2: TPC tracks in crossings without a silicon vertex accepted (crossing tier 2; diagnostic, not the production setting)" << std::endl; }  // [emb-ref]
  if (std::string(getenv("EMBSYS") ? getenv("EMBSYS") : "oo") == "oo") cluster->setUseSurveyGeometry(true);  // [emb] run3oo production only
  se->registerSubsystem(cluster);

  se->registerSubsystem(new Tpc_PolyTrackReco());      // makes TPC_POLYTRACKS
  se->registerSubsystem(new Tpc_PolyTrackVertexer());  // makes TPC_POLYTRACKVERTICES

  se->registerSubsystem(new TpcPolyTrackSeedConverter());           // converts TPC_POLYTRACKS to TpcTrackSeed
  se->registerSubsystem(new TpcPolyClusterTrkrClusterConverter());  // converts TPC_POLYCLUSTERS to TRKR_CLUSTER
  if (getenv("SIMDST") && getenv("EMBTRUTHFILE")) se->registerSubsystem(new EmbTruth(getenv("EMBTRUTHFILE")));  // [emb-truthS] clusters with a hit of an embedded particle

  
  Tpc_LaserEventIdentifying();
  TPC_LaserClustering();
  TPC_LaserPadAggregating();

  Reject_Laser_Events();

  Tracking_Reco_TrackMatching_run2pp();
  
  auto *clusterPruner = new DSTClusterPruning("DSTClusterPruning");
  clusterPruner->pruneAllSeeds();
  se->registerSubsystem(clusterPruner);

  //! QA
  
  se->registerSubsystem(new MvtxClusterQA);
  se->registerSubsystem(new InttClusterQA);
  se->registerSubsystem(new TpcClusterQA);
  se->registerSubsystem(new MicromegasClusterQA);

  auto *mvtx = new MvtxRawHitQA;
  se->registerSubsystem(mvtx);

  se->registerSubsystem(new InttQa);

  auto *tpc = new TpcRawHitQA;
  se->registerSubsystem(tpc);

  auto *LaserQA = new TpcLaserQA;
  se->registerSubsystem(LaserQA);

  auto *siliconqa = new SiliconSeedsQA;
  siliconqa->setTrackMapName("SiliconSvtxTrackMap");
  siliconqa->setVertexMapName("SiliconSvtxVertexMap");
  se->registerSubsystem(siliconqa);

  auto *convertertpc = new TrackSeedTrackMapConverter("TpcSeedConverter");
  // Default set to full SvtxTrackSeeds. Can be set to
  // SiliconTrackSeedContainer or TpcTrackSeedContainer
  convertertpc->setTrackSeedName("TpcTrackSeedContainer");
  convertertpc->setTrackMapName("TpcSvtxTrackMap");
  convertertpc->setFieldMap(G4MAGNET::magfield_tracking);
  convertertpc->Verbosity(0);
  se->registerSubsystem(convertertpc);

  auto *findertpc = new PHSimpleVertexFinder("TpcSimpleVertexFinder");
  findertpc->Verbosity(0);
  findertpc->setDcaCut(1);
  findertpc->setTrackPtCut(0.2);
  findertpc->setBeamLineCut(1.5);
  findertpc->setTrackQualityCut(1000000000);
  // findertpc->setNmvtxRequired(3);
  findertpc->setRequireMVTX(false);
  findertpc->setOutlierPairCut(0.1);
  findertpc->setTrackMapName("TpcSvtxTrackMap");
  findertpc->setVertexMapName("TpcSvtxVertexMap");
  se->registerSubsystem(findertpc);

  auto *tpcqa = new TpcSeedsQA;
  tpcqa->setTrackMapName("TpcSvtxTrackMap");
  tpcqa->setVertexMapName("TpcSvtxVertexMap");
  tpcqa->setSegment(rc->get_IntFlag("RUNSEGMENT"));
  se->registerSubsystem(tpcqa);

  

  if (getenv("SIMDST") && getenv("EMBTRUTHFILE") && getenv("EMBTRUTHMAPS")) se->registerSubsystem(new EmbTruthNodes());  // [emb-truthS] last module
  Fun4AllOutputManager *out = new Fun4AllDstOutputManager("DSTOUT", outfilename);

  out->AddNode("Sync");
  out->AddNode("EventHeader");
  if (getenv("EMBTRUTHMAPS")) for (const char* n : {"G4TruthInfo", "G4HIT_MVTX", "G4HIT_INTT", "G4HIT_TPC", "TRKR_HITTRUTHASSOC", "TRKR_CLUSTERHITASSOC"}) out->AddNode(n);  // [emb-truthS]
  out->AddNode("TRKR_CLUSTER_SEED");
  if (getenv("KEEPCLUS")) out->AddNode("TRKR_CLUSTER");  // [emb-diag] full cluster container
  out->AddNode("TRKR_CLUSTERCROSSINGASSOC");
  out->AddNode("LaserEventInfo");
  out->AddNode("GL1RAWHIT");
  out->AddNode("LASER_AGGREGATED_PADS");
  if (G4TPC::ENABLE_CENTRAL_MEMBRANE_CLUSTERING)
  {
    out->AddNode("LASER_CLUSTER");
  }
  
  out->AddNode("TpcTrackSeedContainer");
  out->AddNode("SiliconTrackSeedContainer");
  out->AddNode("SvtxTrackSeedContainer");
  
  out->StripRunNode("CYLINDERGEOM_MVTX");
  out->StripRunNode("CYLINDERGEOM_INTT");
  out->StripRunNode("TPCGEOMCONTAINER");
  out->StripRunNode("CYLINDERGEOM_MICROMEGAS_FULL");
  out->StripRunNode("GEOMETRY_IO");
  
  se->registerOutputManager(out);
  
  auto *hm = QAHistManagerDef::getHistoManager();
  std::string histoout = "HIST_" + outfilename;
  hm->setOutfileName(histoout);
  
  if (nEvents < 0)
  {
    return;
  }
  se->run(nEvents);
  se->End();
  Fun4AllMemoryHistograms::instance()->SaveHistos("testarena.root");
  se->PrintTimer();
  
  QAHistManagerDef::saveQARootFile(histoout);
  
  CDBInterface::instance()->Print();
  delete se;
  gROOT->EndOfProcessCleanups();
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
