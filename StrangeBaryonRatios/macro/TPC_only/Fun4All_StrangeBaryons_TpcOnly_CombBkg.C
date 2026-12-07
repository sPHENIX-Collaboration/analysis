

#include <G4_ActsGeom.C>
#include <G4_Magnet.C>
#include <GlobalVariables.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <trackreco/PHActsTrkFitter.h>
#include <trackreco/PHActsVertexPropagator.h>
#include <trackreco/PHSiliconTpcTrackMatching.h>
#include <trackreco/PHSimpleVertexFinder.h>
#include <trackreco/PHTpcDeltaZCorrection.h>
#include <trackreco/PHTrackCleaner.h>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>


#include <collect/Collect.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "HF_selections_StrangeBaryons_TpcOnly_CombBkg.C"


using namespace StrangeBaryonReco;

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libtrack_reco.so)
R__LOAD_LIBRARY(/sphenix/user/mitrankova/analysis/Collect/install/lib/libcollect.so)

// ------------------------------------------------------------------------------------------
// switches
// ------------------------------------------------------------------------------------------
// KFParticle channels
bool do_lambda = false;
bool do_xi = false;
bool do_omega = false;
bool do_sigma1385 = false;  // Sigma* ntuple in the same job (cross-check of the same-event spectrum)
bool do_lambda_pool = true;
bool do_lambda_cascade_pool = true;

bool run_collect = true;
bool tpconly_into_default_maps = true;  // false: SvtxTrackMap_TpcOnly / SvtxVertexMap_TpcOnly
bool collect_tpc_only_tracks = true;     // Collect::setTpcOnlyTracks (Collect default: false)

bool apply_tpc_distortion_corrections = false;


bool use_tpc_crossing_in_matching = true;


const std::string clusterMapName = "TRKR_CLUSTER_SEED";
const std::string svtxTrackSeedMapName = "SvtxTrackSeedContainer";  // rebuilt by the Si-TPC matching

void Fun4All_StrangeBaryons_TpcOnly_CombBkg(
    const int nEvents = 1000,
    const std::string inputDST = "DST_TRKR_SEED_run3pp_ana581_2026p005_v001-00079513-00000.root",  // .root or .list
    const std::string outDir = "./",
    const int nSkip = 0)
{
  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  auto *rc = recoConsts::instance();

  //---------------- input ----------------
  const bool isList = inputDST.find(".list") != std::string::npos;
  const bool isRoot = inputDST.find(".root") != std::string::npos;
  if (!isList && !isRoot)
  {
    std::cout << "Input must be a .root DST or a .list file. Exit" << std::endl;
    gSystem->Exit(1);
  }

  std::string firstFile = inputDST;
  if (isList)
  {
    std::ifstream ifs(inputDST);
    if (!std::getline(ifs, firstFile))
    {
      std::cout << "Empty list file " << inputDST << ". Exit" << std::endl;
      gSystem->Exit(1);
    }
  }
  if (firstFile.find("DST_TRKR_SEED") == std::string::npos)
  {
    std::cout << "This macro runs on DST_TRKR_SEED (seeds + TRKR_CLUSTER_SEED; it does the TPC-only fit). Got: "
              << firstFile << ". Exit" << std::endl;
    gSystem->Exit(1);
  }

  const std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(firstFile);
  const int runnumber = runseg.first;
  const int segment = runseg.second;

  auto *in = new Fun4AllDstInputManager("InputManager");
  if (isList)
    in->AddListFile(inputDST);
  else
    in->fileopen(inputDST);
  se->registerInputManager(in);

  //---------------- conditions & geometry ----------------
  rc->set_IntFlag("RUNNUMBER", runnumber);
  rc->set_IntFlag("RUNSEGMENT", segment);
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", runnumber);

  auto *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(CDBInterface::instance()->getUrl("Tracking_Geometry"));
  se->registerInputManager(ingeo);

  TRACKING::streaming_mode = true;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;
  G4TRACKING::SC_CALIBMODE = false;

  TpcReadoutInit(runnumber);
  std::cout << " run: " << runnumber << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample << " vdrift: " << G4TPC::tpc_drift_velocity_reco << std::endl;
  G4TPC::REJECT_LASER_EVENTS = true;
  TRACKING::tpc_zero_supp = true;
  G4TPC::sampa_tzero_bias = 0;

  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = apply_tpc_distortion_corrections;
  G4TPC::ENABLE_STATIC_CORRECTIONS = apply_tpc_distortion_corrections;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = apply_tpc_distortion_corrections;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

  G4MAGNET::magfield_rescale = 1;
  TrackingInit();  // ActsGeometry, TPCGEOMCONTAINER, field map

  //---------------- output naming ----------------
  std::stringstream sRun, sSeg, sSkip;
  sRun << std::setw(8) << std::setfill('0') << runnumber;
  sSeg << std::setw(5) << std::setfill('0') << segment;
  sSkip << std::setw(5) << std::setfill('0') << nSkip;

  output_dir = outDir;
  if (!output_dir.empty() && output_dir.back() != '/') output_dir += "/";
  trailer = "_" + sRun.str() + "_" + sSeg.str() + "_" + sSkip.str() + ".root";

  if (tpconly_into_default_maps)
  {
    // no Si+TPC fit in this job, so the default nodes are free
    trackmap_tpconly_kfp = "SvtxTrackMap";
    vertexmap_tpconly_kfp = "SvtxVertexMap";
  }



  //---------------- delta-z correction (as in Tracking_Reco_TrackFit_run2pp) ----------------
  auto *deltazcorr = new PHTpcDeltaZCorrection;
  deltazcorr->Verbosity(0);
  deltazcorr->setTrkrClusterContainerName(clusterMapName);
  se->registerSubsystem(deltazcorr);

  //---------------- TPC-only fit (PR 4505: TPC seed crossing for unmatched seeds) ----------------
  auto *actsFit = new PHActsTrkFitter("PHActsTrkFitter_TpcOnly");
  actsFit->Verbosity(0);
  actsFit->commissioning(G4TRACKING::use_alignment);
  actsFit->setTrkrClusterContainerName(clusterMapName);
  actsFit->set_svtx_seed_map_name(svtxTrackSeedMapName);
  actsFit->fitSiliconMMs(false);
  actsFit->setUseMicromegas(false);
  actsFit->set_pp_mode(TRACKING::streaming_mode);
  actsFit->set_use_clustermover(true);
  actsFit->useActsEvaluator(false);
  actsFit->useOutlierFinder(false);
  actsFit->forceTpcOnlyFit(true);
  actsFit->set_track_map_name(trackmap_tpconly_kfp);
  actsFit->setFieldMap(G4MAGNET::magfield_tracking);
  se->registerSubsystem(actsFit);

  //---------------- duplicate removal: one track per TPC seed ----------------
  // PHTrackCleaner works on the node "SvtxTrackMap" (name hard-coded). The TPC-only
  // tracks still carry the matched silicon seed pointer (no silicon states), so in pp mode
  // it keeps, per TPC seed, the Si-matched track with the best chi2/ndf, keeps unmatched
  // tracks, and drops tracks with chi2/ndf > 2 x quality_cut (default 150).
  if (tpconly_into_default_maps)
  {
    auto *cleaner = new PHTrackCleaner("PHTrackCleaner_TpcOnly");
    cleaner->Verbosity(0);
    cleaner->set_pp_mode(TRACKING::streaming_mode);
    se->registerSubsystem(cleaner);
  }
  else
  {
    std::cout << "WARNING: PHTrackCleaner reads only SvtxTrackMap: with tpconly_into_default_maps = false "
              << "the TPC-only map keeps duplicate tracks of TPC seeds matched to several silicon seeds" << std::endl;
  }


  //---------------- TPC-only vertexing ----------------
  auto *finder = new PHSimpleVertexFinder("SvtxVertexFinder_TpcOnly");
  finder->Verbosity(0);
  finder->setBeamLineCut(1);
  finder->setDcaCut(1.0);
  finder->setTrackPtCut(0.2);
  finder->setBeamSpotCutX(-2, 2);
  finder->setBeamSpotCutY(-2, 2);
  finder->setTrackQualityCut(3000);
  finder->setRequireMVTX(false);
  finder->setOutlierPairCut(1.0);
  finder->set_pp_mode(TRACKING::streaming_mode);
  finder->setTrkrClusterContainerName(clusterMapName);
  finder->setTrackMapName(trackmap_tpconly_kfp);
  finder->setVertexMapName(vertexmap_tpconly_kfp);
  se->registerSubsystem(finder);

  auto *vtxProp = new PHActsVertexPropagator("PHActsVertexPropagator_TpcOnly");
  vtxProp->Verbosity(0);
  vtxProp->fieldMap(G4MAGNET::magfield_tracking);
  vtxProp->setVertexMapName(vertexmap_tpconly_kfp);  // PR 4505
  vtxProp->setTrackMapName(trackmap_tpconly_kfp);
  se->registerSubsystem(vtxProp);

  //---------------- KFParticle ----------------
  run_lambda_reco = do_lambda;
  run_xi_reco = do_xi;
  run_omega_reco = do_omega;
  run_sigma1385_reco = do_sigma1385;
  run_lambda_pool_reco = do_lambda_pool;
  run_lambda_cascade_pool_reco = do_lambda_cascade_pool;

  init_kfp_dependencies();
  setup_strange_baryon_kfp();

  //---------------- Collect: inclusive track tree ----------------
  std::string collect_file;
  if (run_collect)
  {
    if (!tpconly_into_default_maps)
    {
      std::cout << "WARNING: Collect reads SvtxTrackMap / SvtxVertexMap, which are not filled in this job "
                << "(tpconly_into_default_maps = false). Collect not registered." << std::endl;
    }
    else
    {
      const std::string collect_dir = output_dir + "collect/";
      gSystem->mkdir(collect_dir.c_str(), kTRUE);
      collect_file = collect_dir + "collect" + trailer;

      auto *myCollect = new Collect("myCollect");
      myCollect->setVerbosity(0);
      myCollect->setSegment(segment);
      myCollect->setRequireXingZero(false);       // keep all crossings, like KFParticle; select offline
      myCollect->setAddTowersToTrackTree(false);  // no calorimeter DSTs
      myCollect->setAddCaloSums(false);
      myCollect->setKillSplitTracks(false);       // split tracks removed offline
      myCollect->setMinTrackPt(0.0);              // KFParticle floor
      myCollect->setTpcOnlyTracks(collect_tpc_only_tracks);  // no silicon requirement, matched silicon seed ignored
      myCollect->setStoreTrackState(true);        // x, y, z, px, py, pz at the PCA
      myCollect->outfileName(collect_file);
      se->registerSubsystem(myCollect);
    }
  }

  std::cout << "TPC-only chain: clusters " << clusterMapName << ", seeds " << svtxTrackSeedMapName
            << ", tracks " << trackmap_tpconly_kfp << ", vertices " << vertexmap_tpconly_kfp << std::endl;

  //---------------- run ----------------
  se->skip(nSkip);
  se->run(nEvents);
  se->End();
  se->PrintTimer();

  end_strange_baryon_kfp();

  if (run_lambda_pool_reco) std::cout << "Lambda pool            : " << lambda_pool_output_dir << std::endl;
  if (run_lambda_cascade_pool_reco) std::cout << "Lambda pool (cascades) : " << lambda_cascade_pool_output_dir << std::endl;
  if (!collect_file.empty()) std::cout << "Track tree             : " << collect_file << std::endl;

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}