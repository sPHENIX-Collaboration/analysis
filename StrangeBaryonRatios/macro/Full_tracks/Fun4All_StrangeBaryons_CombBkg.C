

#include <G4_ActsGeom.C>
#include <G4_Magnet.C>
#include <GlobalVariables.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

// Collect, installed in the user area

#include </sphenix/user/mitrankova/analysis/Collect/install/include/collect/Collect.h>


#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "HF_selections_StrangeBaryons_Si_CombBkg.C"

using namespace StrangeBaryonReco;

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(/sphenix/user/mitrankova/analysis/Collect/install/lib/libcollect.so)


bool run_sigma1385_in_this_job = false;

void Fun4All_StrangeBaryons_CombBkg(
    const int nEvents = 10,
    const std::string inputDST = "DST_TRKR_TRACKS_run3pp_ana581_2026p005_v001-00079513-00000.root", // .root or .list
    const std::string outDir = "./",
    const int nSkip = 0)
{
  auto se = Fun4AllServer::instance();
  se->Verbosity(1);
  auto rc = recoConsts::instance();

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
  if (firstFile.find("DST_TRKR_TRACKS") == std::string::npos)
  {
    std::cout << "This macro runs only on DST_TRKR_TRACKS (no track reconstruction here). Got: "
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

  TpcReadoutInit(runnumber);
  G4TPC::REJECT_LASER_EVENTS = true;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = true;
  TRACKING::tpc_zero_supp = true;
  G4TPC::ENABLE_STATIC_CORRECTIONS = true;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = true;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

  G4MAGNET::magfield_rescale = 1;
  TrackingInit(); // ActsGeometry, TPCGEOMCONTAINER, field map (needed by KFParticle and Collect)

  //---------------- output naming ----------------
  std::stringstream sRun, sSeg, sSkip;
  sRun << std::setw(8) << std::setfill('0') << runnumber;
  sSeg << std::setw(5) << std::setfill('0') << segment;
  sSkip << std::setw(5) << std::setfill('0') << nSkip;

  output_dir = outDir;
  trailer = "_" + sRun.str() + "_" + sSeg.str() + "_" + sSkip.str() + ".root";

  //---------------- KFParticle: Lambda pool (+ optional Sigma*) ----------------
  run_lambda_reco = false;
  run_xi_reco = false;
  run_omega_reco = false;
  run_sigma1385_reco = run_sigma1385_in_this_job;
  run_lambda_pool_reco = true;
  run_lambda_cascade_pool_reco = true;

  create_hf_directories(lambda_pool_reconstruction_name, lambda_pool_output_dir, lambda_pool_output_reco_file);
  create_hf_directories(lambda_cascade_pool_reconstruction_name, lambda_cascade_pool_output_dir,
                        lambda_cascade_pool_output_reco_file);
  if (run_sigma1385_reco)
    create_hf_directories(sigma1385_reconstruction_name, sigma1385_output_dir, sigma1385_output_reco_file);

  init_kfp_dependencies();
  setup_strange_baryon_kfp();

  //---------------- Collect: inclusive track tree ----------------
  // KFParticle container names are not KFPrecoLA/AL/KS, so Collect's V0 tree
  // stays empty; the Lambdas come from the two KFParticle Lambda pools.
  const std::string collect_dir = output_dir + "collect/";
  gSystem->mkdir(collect_dir.c_str(), kTRUE);
  const std::string collect_file = collect_dir + "collect" + trailer;

  auto *myCollect = new Collect("myCollect");
  myCollect->setVerbosity(0);
  myCollect->setSegment(segment);
  myCollect->setRequireXingZero(false);      // keep all crossings, like KFParticle; select offline
  myCollect->setAddTowersToTrackTree(false); // no calorimeter DSTs
  myCollect->setAddCaloSums(false);
  myCollect->setKillSplitTracks(false);      // split tracks removed offline, same for same-event and mixed
  myCollect->setMinTrackPt(0.0);             // KFParticle floor (cascades: pT > 0; Sigma*: pT > 0.1 offline)
  myCollect->setMinMvtxHits(1);              // KFParticle floor (MVTX >= 1)
  myCollect->setStoreTrackState(true);       // x, y, z, px, py, pz at the PCA: helix for Xi / Omega mixing
  myCollect->outfileName(collect_file);
  se->registerSubsystem(myCollect);

  //---------------- run ----------------
  se->skip(nSkip);
  se->run(nEvents);
  se->End();
  se->PrintTimer();

  end_kfparticle(lambda_pool_output_reco_file, lambda_pool_output_dir);
  end_kfparticle(lambda_cascade_pool_output_reco_file, lambda_cascade_pool_output_dir);
  if (run_sigma1385_reco)
    end_kfparticle(sigma1385_output_reco_file, sigma1385_output_dir);

  std::cout << "Lambda pool : " << lambda_pool_output_dir << std::endl;
  std::cout << "Lambda pool (cascades) : " << lambda_cascade_pool_output_dir << std::endl;
  std::cout << "Track tree  : " << collect_file << std::endl;

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}