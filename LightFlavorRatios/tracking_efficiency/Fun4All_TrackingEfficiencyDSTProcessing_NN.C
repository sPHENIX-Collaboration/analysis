#ifndef MACRO_FUN4ALLG4SPHENIX_C
#define MACRO_FUN4ALLG4SPHENIX_C

#include "G4_Input.C"
#include <G4_Global.C>
#include <G4Setup_sPHENIX.C>

#include <Trkr_RecoInit.C>
#include <Trkr_Clustering.C>
#include <Trkr_TruthTables.C>
#include <Trkr_Reco.C>
#include <Trkr_Eval.C>

#include <phpythia8/PHPy8ParticleTrigger.h>

#include <decayfinder/DecayFinder.h>
#include <hftrackefficiency/HFTrackEfficiency.h>
#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <ffamodules/FlagHandler.h>
#include <ffamodules/HeadReco.h>
#include <ffamodules/SyncReco.h>
#include <ffamodules/CDBInterface.h>
#include <phool/PHRandomSeed.h>
#include <phool/recoConsts.h>

#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <simqa_modules/QAG4SimulationTracking.h>
#include <qautils/QAHistManagerDef.h>

#include <nodedump/Dumper.h>

//#include <geoacceptancenog4/GeoAcceptanceNoG4.h>
//#include <resonance_geometricacceptance/ResonanceGeometricAcceptance.h>
#include <bcoduplicateremover/BCODuplicateRemover.h>
#include <trackingefficiencydstprocessing/TrackingEfficiencyDSTProcessing.h>
#include <nnscalemap/nnscalemap.h>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphnodedump.so)
R__LOAD_LIBRARY(libBCODuplicateRemover.so)
R__LOAD_LIBRARY(libTrackingEfficiencyDSTProcessing.so)
R__LOAD_LIBRARY(libNNScaleMap.so)
//R__LOAD_LIBRARY(libResonanceGeometricAcceptance.so)
//R__LOAD_LIBRARY(libGeoAcceptanceNoG4.so)
//R__LOAD_LIBRARY(libdecayfinder.so)
//R__LOAD_LIBRARY(libhftrackefficiency.so)
//R__LOAD_LIBRARY(libsimqa_modules.so)

int Fun4All_TrackingEfficiencyDSTProcessing_NN(std::string infile = "/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana538_2025p011_v001/DST_TRKR_TRACKS/run_00079500_00079600/DST_TRKR_TRACKS_run3pp_ana538_2025p011_v001-00079516-00000.root")
{
  int nEvents = -1;

  //std::string infile = "/sphenix/user/mjpeters/analysis/LightFlavorRatios/geometric_acceptance/simulation/DST/lambdaKshort_DST_000000.root";
  //std::string infile = "test_DST.root";

  std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(infile);
  int runnumber = runseg.first;
  int segment = runseg.second;

  //F4A setup
  Fun4AllServer *se = Fun4AllServer::instance();
  se->Verbosity(1);

  PHRandomSeed::Verbosity(1);
  recoConsts *rc = recoConsts::instance();

  Input::READHITS = true;
  INPUTREADHITS::filename[0] = infile;

  //InputInit(); //does nothing in this case

  InputManagers();
/*
  // copy HepMC records into G4
  HepMCNodeReader *hr = new HepMCNodeReader();
  hr->Verbosity(5);
  //se->registerSubsystem(hr);
*/
  Enable::CDB = true;
  //rc->set_StringFlag("CDB_GLOBALTAG","MDC2");
  rc->set_StringFlag("CDB_GLOBALTAG",CDB::global_tag);
  //rc->set_StringFlag("CDB_GLOBALTAG","ProdA_2024");
  rc->set_uint64Flag("TIMESTAMP",CDB::timestamp);
  //rc->set_IntFlag("RUNNUMBER",29);

  FlagHandler *flag = new FlagHandler();
  se->registerSubsystem(flag);

  int geo_accept_verbosity = 1;

  const std::string kappaLookup = "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run79509to79516_20261102/kappa_lookup.csv";

  auto* momScale = new NNScaleMap("NNScaleMap");

  momScale->setUseCDB(false);  // NNScaleMap defaults to CDB lookup; use the fixed local file instead
  momScale->setKappaLookupFile(kappaLookup);
  momScale->setInputTrackMapName("SvtxTrackMap");
  momScale->setOutputTrackMapName("SvtxTrackMapMomentumScaleCorrected");
  momScale->setScaleCovariance(true);
  se->registerSubsystem(momScale);

  TrackingEfficiencyDSTProcessing* eff_hist_MB = new TrackingEfficiencyDSTProcessing("TrackingEfficiencyDSTProcessing_MB");
  eff_hist_MB->isData(true);
  eff_hist_MB->setTrackMapName("SvtxTrackMapMomentumScaleCorrected");
  eff_hist_MB->setCrossingRange(0,0);
  eff_hist_MB->setOutputFilename("output_NN_MB/eff_hist"+std::to_string(runnumber)+"_"+std::to_string(segment)+".root");
  se->registerSubsystem(eff_hist_MB);
/*
  BCODuplicateRemover* duplicate_remover = new BCODuplicateRemover();
  duplicate_remover->setTrackMapName("SvtxTrackMapMomentumScaleCorrected");
  duplicate_remover->enableDeltaBCOCut(1,350);
  duplicate_remover->Verbosity(0);
  se->registerSubsystem(duplicate_remover);
*/
  TrackingEfficiencyDSTProcessing* eff_hist = new TrackingEfficiencyDSTProcessing();
  eff_hist->isData(true);
  eff_hist->setTrackMapName("SvtxTrackMapMomentumScaleCorrected");
  eff_hist->setCrossingRange(1,350);
  eff_hist->setOutputFilename("output_NN/eff_hist_"+std::to_string(runnumber)+"_"+std::to_string(segment)+".root");
  se->registerSubsystem(eff_hist); 

  se->run(nEvents);

  se->End();

  gSystem->Exit(0);
}

#endif
