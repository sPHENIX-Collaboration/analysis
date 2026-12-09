#ifndef MACRO_FUN4ALLSINGLETRACKAN_C
#define MACRO_FUN4ALLSINGLETRACKAN_C

#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <QA.C>
#include <Trkr_Clustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>
#include <G4Setup_sPHENIX.C>

#include <tpccalib/PHTpcResiduals.h>

#include <trackingqa/SiliconSeedsQA.h>
#include <trackingqa/TpcSeedsQA.h>
#include <trackingqa/TpcSiliconQA.h>

#include <trackingdiagnostics/TrackResiduals.h>
#include <trackingdiagnostics/TrkrNtuplizer.h>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <uspin/SpinDBNode.h>

#include <phool/recoConsts.h>

#include <bcolumicount/BcoLumiReco.h>
#include <ffamodules/SyncReco.h>
#include <bcolumicount/StreamingBcoReco.h>
#include <bcolumicount/StreamingLumiReco.h>

#include <Trkr_BcoCounting.C>

// here you need your package name (set in configure.ac)
#include <singletrackan/SingleTrackAN.h>
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libsingletrackan.so)


void Fun4All_SingleTrackAN(const int nevnt = -1, 
  const char *inputfile = "/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana573_2026p003_v001/DST_TRKR_TRACKS/run_00079500_00079600/DST_TRKR_TRACKS_run3pp_ana573_2026p003_v001-00079516-00000.root",
  const std::string &inputfile_bco = "../streamingbcodsts/DST_BCOINFO-00079516.root",
  const std::string& outputdir = "/sphenix/tg/tg01/coldqcd/dillfitz/singletrackan/"
)
{


  Fun4AllServer *se = Fun4AllServer::instance();

  Fun4AllInputManager *in = new Fun4AllDstInputManager("DSTin");
  in->fileopen(inputfile);
  se->registerInputManager(in);

  Fun4AllInputManager *in_bco = new Fun4AllDstInputManager("DSTin_bco");
  in_bco->fileopen(inputfile_bco);
  se->registerInputManager(in_bco);
  

  G4TRACKING::convert_seeds_to_svtxtracks = false;
  std::cout << "Converting to seeds : " << G4TRACKING::convert_seeds_to_svtxtracks << std::endl;
  std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(inputfile);
  int runnumber = runseg.first;
  int segment = runseg.second;

  G4TRACKING::SC_CALIBMODE = false;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;
  TRACKING::streaming_mode = true;

  TString outfile = outputdir + runnumber + "-" + segment + ".root";

  std::string theOutfile = outfile.Data();


  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);
  rc->set_IntFlag("RUNSEGMENT", segment);

  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", runnumber);


  // if you want to rebuild the geometry before reconstructing data
  bool rebuild_tracking_geometry = true;
  if(rebuild_tracking_geometry)
    {
      // To make simulation geometry before running reconstruction
      
      Enable::MVTX = true;
      Enable::INTT = true;
      Enable::TPC = true;
      Enable::MICROMEGAS = true;
      
      G4TPC::tpc_survey_position = true; // to use TPC survey position, set to true
      G4Init();
      G4Setup();
    }

  TpcReadoutInit(runnumber);
 // these lines show how to override the drift velocity and time offset values set in TpcReadoutInit
  // G4TPC::tpc_drift_velocity_reco = 0.0073844; // cm/ns
  // TpcClusterZCrossingCorrection::_vdrift = G4TPC::tpc_drift_velocity_reco;
  // G4TPC::tpc_tzero_reco = -5*50;  // ns
  std::cout << " run: " << runnumber
            << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample
            << " vdrift: " << G4TPC::tpc_drift_velocity_reco
            << std::endl;

  if(!rebuild_tracking_geometry)
    {
      std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");
      Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
      ingeo->AddFile(geofile);
      se->registerInputManager(ingeo);
    }
  
  G4TPC::REJECT_LASER_EVENTS=true;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = true;

  // to turn on the default static corrections, enable the two lines below
  G4TPC::ENABLE_STATIC_CORRECTIONS = true;

  //to turn on the average corrections, enable the three lines below
  //note: these are designed to be used only if static corrections are also applied
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = true;

  G4MAGNET::magfield_rescale = 1;
  TrackingInit();

  // Populate StreamingBco and StreamingLumi nodes (replaces comment block below)
  StreamingBco();
  StreamingLumi();

  /*
  // Determines appropriate streaming window length based on distance between triggers
  // Determines which triggered BCOs can be used for streaming analysis
  StreamingBcoReco *streaming_bco = new StreamingBcoReco();
  //streaming_bco->Verbosity(10);
  se->registerSubsystem(streaming_bco);

  
  // Requires StreamingBcoReco module output on the node tree
  // Determines the luminosity in the streaming data (both per bunch ID and integrated)
  StreamingLumiReco *streaming_lumi = new StreamingLumiReco();
  streaming_lumi->Verbosity(2);
  se->registerSubsystem(streaming_lumi);
  */

  // ****************** register spin info *****************
  SpinDBNode *spin = new SpinDBNode();
  se->registerSubsystem(spin);


  SingleTrackAN *singleTrackAN = new SingleTrackAN("SingleTrackAN");
  singleTrackAN->set_output_filename(theOutfile);
  //SingleTrackAN->Verbosity(5);
  se->registerSubsystem(singleTrackAN);
  

  se->run(nevnt);
  se->End();
  delete se;
  gSystem->Exit(0);
}

#endif
