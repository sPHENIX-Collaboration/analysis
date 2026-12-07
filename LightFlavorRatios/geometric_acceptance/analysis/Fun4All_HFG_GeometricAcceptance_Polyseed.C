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

#include <simqa_modules/QAG4SimulationTracking.h>
#include <qautils/QAHistManagerDef.h>

#include <nodedump/Dumper.h>

//#include <geoacceptancenog4/GeoAcceptanceNoG4.h>
#include <resonance_geometricacceptance/ResonanceGeometricAcceptance.h>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphnodedump.so)
R__LOAD_LIBRARY(libResonanceGeometricAcceptance.so)
//R__LOAD_LIBRARY(libGeoAcceptanceNoG4.so)
//R__LOAD_LIBRARY(libdecayfinder.so)
//R__LOAD_LIBRARY(libhftrackefficiency.so)
//R__LOAD_LIBRARY(libsimqa_modules.so)

int Fun4All_HFG_GeometricAcceptance_Polyseed(std::string processID = "000001")
{
  int nEvents = -1;

  //std::string infile = "/sphenix/user/mjpeters/analysis/LightFlavorRatios/geometric_acceptance/simulation/DST/lambdaKshort_DST_000000.root";
  std::string infile = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/DST/lambdaKshort_DST_"+processID+".root";

  //std::string outDir = "./";
  std::string outDir = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/";

  std::string makeDirectory = "mkdir -p " + outDir + "geometricAcceptance";
  system(makeDirectory.c_str());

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
  rc->set_StringFlag("CDB_GLOBALTAG","newcdbtag");
  //rc->set_StringFlag("CDB_GLOBALTAG","ProdA_2024");
  rc->set_uint64Flag("TIMESTAMP",CDB::timestamp);
  rc->set_IntFlag("RUNNUMBER",29);

  FlagHandler *flag = new FlagHandler();
  se->registerSubsystem(flag);

  int geo_accept_verbosity = 1;

  int nominal_threshold = 15;
  int min_threshold = 10;
  int max_threshold = 40;

  ResonanceGeometricAcceptance* geoaccept_lambda = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaInclusive");
  geoaccept_lambda->setOutputFilename(outDir+"geometricAcceptance/Lambda0_geo_acceptance_"+processID+".root");
  geoaccept_lambda->setMotherName("Lambda0");
  geoaccept_lambda->setMotherPDGID(3122);
  geoaccept_lambda->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda->includeConjugate();
  geoaccept_lambda->setDaughterMinPt(0.2);
  geoaccept_lambda->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda);

  ResonanceGeometricAcceptance* geoaccept_lambda_pos = new ResonanceGeometricAcceptance("GeometricAcceptance_Lambda");
  geoaccept_lambda_pos->setOutputFilename(outDir+"geometricAcceptance/Lambda0_geo_acceptance_pos_"+processID+".root");
  geoaccept_lambda_pos->setMotherName("Lambda0");
  geoaccept_lambda_pos->setMotherPDGID(3122);
  geoaccept_lambda_pos->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_pos->includeConjugate(false);
  geoaccept_lambda_pos->setDaughterMinPt(0.2);
  geoaccept_lambda_pos->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda_pos->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_pos);

  ResonanceGeometricAcceptance* geoaccept_lambda_neg = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaBar");
  geoaccept_lambda_neg->setOutputFilename(outDir+"geometricAcceptance/Lambda0_geo_acceptance_neg_"+processID+".root");
  geoaccept_lambda_neg->setMotherName("Lambda0");
  geoaccept_lambda_neg->setMotherPDGID(-3122);
  geoaccept_lambda_neg->setDaughterPDGIDs({211,-2212});
  geoaccept_lambda_neg->includeConjugate(false);
  geoaccept_lambda_neg->setDaughterMinPt(0.2);
  geoaccept_lambda_neg->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda_neg->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_neg);

  ResonanceGeometricAcceptance* geoaccept_kshort = new ResonanceGeometricAcceptance("GeometricAcceptance_Kshort");
  geoaccept_kshort->setOutputFilename(outDir+"geometricAcceptance/K_S0_geo_acceptance_"+processID+".root");
  geoaccept_kshort->setMotherName("K_S0");
  geoaccept_kshort->setMotherPDGID(310);
  geoaccept_kshort->setDaughterPDGIDs({211,-211});
  geoaccept_kshort->setDaughterMinPt(0.2);
  geoaccept_kshort->includeConjugate(false);
  geoaccept_kshort->setTruthWeightThreshold(nominal_threshold);
  geoaccept_kshort->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_kshort);

  /////////////////////////////
  // systematics calculation //
  ////////////////////////////


  ResonanceGeometricAcceptance* geoaccept_lambda_ptcut160 = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaInclusive_PtCut160MeV");
  geoaccept_lambda_ptcut160->setOutputFilename(outDir+"geometricAcceptance/ptcut160/Lambda0_geo_acceptance_"+processID+".root");
  geoaccept_lambda_ptcut160->setMotherName("Lambda0");
  geoaccept_lambda_ptcut160->setMotherPDGID(3122);
  geoaccept_lambda_ptcut160->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_ptcut160->includeConjugate();
  geoaccept_lambda_ptcut160->setDaughterMinPt(0.16);
  geoaccept_lambda_ptcut160->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda_ptcut160->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_ptcut160);

  ResonanceGeometricAcceptance* geoaccept_lambda_pos_ptcut160 = new ResonanceGeometricAcceptance("GeometricAcceptance_Lambda_PtCut160MeV");
  geoaccept_lambda_pos_ptcut160->setOutputFilename(outDir+"geometricAcceptance/ptcut160/Lambda0_geo_acceptance_pos_"+processID+".root");
  geoaccept_lambda_pos_ptcut160->setMotherName("Lambda0");
  geoaccept_lambda_pos_ptcut160->setMotherPDGID(3122);
  geoaccept_lambda_pos_ptcut160->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_pos_ptcut160->includeConjugate(false);
  geoaccept_lambda_pos_ptcut160->setDaughterMinPt(0.16);
  geoaccept_lambda_pos_ptcut160->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda_pos_ptcut160->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_pos_ptcut160);

  ResonanceGeometricAcceptance* geoaccept_lambda_neg_ptcut160 = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaBar_PtCut160MeV");
  geoaccept_lambda_neg_ptcut160->setOutputFilename(outDir+"geometricAcceptance/ptcut160/Lambda0_geo_acceptance_neg_"+processID+".root");
  geoaccept_lambda_neg_ptcut160->setMotherName("Lambda0");
  geoaccept_lambda_neg_ptcut160->setMotherPDGID(-3122);
  geoaccept_lambda_neg_ptcut160->setDaughterPDGIDs({211,-2212});
  geoaccept_lambda_neg_ptcut160->includeConjugate(false);
  geoaccept_lambda_neg_ptcut160->setDaughterMinPt(0.16);
  geoaccept_lambda_neg_ptcut160->setTruthWeightThreshold(nominal_threshold);
  geoaccept_lambda_neg_ptcut160->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_neg_ptcut160);

  ResonanceGeometricAcceptance* geoaccept_kshort_ptcut160 = new ResonanceGeometricAcceptance("GeometricAcceptance_Kshort_PtCut160MeV");
  geoaccept_kshort_ptcut160->setOutputFilename(outDir+"geometricAcceptance/ptcut160/K_S0_geo_acceptance_"+processID+".root");
  geoaccept_kshort_ptcut160->setMotherName("K_S0");
  geoaccept_kshort_ptcut160->setMotherPDGID(310);
  geoaccept_kshort_ptcut160->setDaughterPDGIDs({211,-211});
  geoaccept_kshort_ptcut160->setDaughterMinPt(0.16);
  geoaccept_kshort_ptcut160->includeConjugate(false);
  geoaccept_kshort_ptcut160->setTruthWeightThreshold(nominal_threshold);
  geoaccept_kshort_ptcut160->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_kshort_ptcut160);

  ResonanceGeometricAcceptance* geoaccept_lambda_minthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaInclusive_minthreshold");
  geoaccept_lambda_minthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_minthreshold/Lambda0_geo_acceptance_minthreshold_"+processID+".root");
  geoaccept_lambda_minthreshold->setMotherName("Lambda0");
  geoaccept_lambda_minthreshold->setMotherPDGID(3122);
  geoaccept_lambda_minthreshold->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_minthreshold->includeConjugate();
  geoaccept_lambda_minthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_minthreshold->setTruthWeightThreshold(min_threshold);
  geoaccept_lambda_minthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_minthreshold);

  ResonanceGeometricAcceptance* geoaccept_lambda_maxthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaInclusive_maxthreshold");
  geoaccept_lambda_maxthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_maxthreshold/Lambda0_geo_acceptance_maxthreshold_"+processID+".root");
  geoaccept_lambda_maxthreshold->setMotherName("Lambda0");
  geoaccept_lambda_maxthreshold->setMotherPDGID(3122);
  geoaccept_lambda_maxthreshold->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_maxthreshold->includeConjugate();
  geoaccept_lambda_maxthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_maxthreshold->setTruthWeightThreshold(max_threshold);
  geoaccept_lambda_maxthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_maxthreshold);

  ResonanceGeometricAcceptance* geoaccept_lambda_pos_minthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_Lambda_minthreshold");
  geoaccept_lambda_pos_minthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_minthreshold/Lambda0_geo_acceptance_pos_minthreshold_"+processID+".root");
  geoaccept_lambda_pos_minthreshold->setMotherName("Lambda0");
  geoaccept_lambda_pos_minthreshold->setMotherPDGID(3122);
  geoaccept_lambda_pos_minthreshold->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_pos_minthreshold->includeConjugate(false);
  geoaccept_lambda_pos_minthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_pos_minthreshold->setTruthWeightThreshold(min_threshold);
  geoaccept_lambda_pos_minthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_pos_minthreshold);

  ResonanceGeometricAcceptance* geoaccept_lambda_pos_maxthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_Lambda_maxthreshold");
  geoaccept_lambda_pos_maxthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_maxthreshold/Lambda0_geo_acceptance_pos_maxthreshold_"+processID+".root");
  geoaccept_lambda_pos_maxthreshold->setMotherName("Lambda0");
  geoaccept_lambda_pos_maxthreshold->setMotherPDGID(3122);
  geoaccept_lambda_pos_maxthreshold->setDaughterPDGIDs({-211,2212});
  geoaccept_lambda_pos_maxthreshold->includeConjugate(false);
  geoaccept_lambda_pos_maxthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_pos_maxthreshold->setTruthWeightThreshold(max_threshold);
  geoaccept_lambda_pos_maxthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_pos_maxthreshold);

  ResonanceGeometricAcceptance* geoaccept_lambda_neg_minthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaBar_minthreshold");
  geoaccept_lambda_neg_minthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_minthreshold/Lambda0_geo_acceptance_neg_minthreshold_"+processID+".root");
  geoaccept_lambda_neg_minthreshold->setMotherName("Lambda0");
  geoaccept_lambda_neg_minthreshold->setMotherPDGID(-3122);
  geoaccept_lambda_neg_minthreshold->setDaughterPDGIDs({211,-2212});
  geoaccept_lambda_neg_minthreshold->includeConjugate(false);
  geoaccept_lambda_neg_minthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_neg_minthreshold->setTruthWeightThreshold(min_threshold);
  geoaccept_lambda_neg_minthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_neg_minthreshold);

  ResonanceGeometricAcceptance* geoaccept_lambda_neg_maxthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_LambdaBar_maxthreshold");
  geoaccept_lambda_neg_maxthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_maxthreshold/Lambda0_geo_acceptance_neg_maxthreshold_"+processID+".root");
  geoaccept_lambda_neg_maxthreshold->setMotherName("Lambda0");
  geoaccept_lambda_neg_maxthreshold->setMotherPDGID(-3122);
  geoaccept_lambda_neg_maxthreshold->setDaughterPDGIDs({211,-2212});
  geoaccept_lambda_neg_maxthreshold->includeConjugate(false);
  geoaccept_lambda_neg_maxthreshold->setDaughterMinPt(0.2);
  geoaccept_lambda_neg_maxthreshold->setTruthWeightThreshold(max_threshold);
  geoaccept_lambda_neg_maxthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_lambda_neg_maxthreshold);

  ResonanceGeometricAcceptance* geoaccept_kshort_minthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_Kshort_minthreshold");
  geoaccept_kshort_minthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_minthreshold/K_S0_geo_acceptance_"+processID+".root");
  geoaccept_kshort_minthreshold->setMotherName("K_S0");
  geoaccept_kshort_minthreshold->setMotherPDGID(310);
  geoaccept_kshort_minthreshold->setDaughterPDGIDs({211,-211});
  geoaccept_kshort_minthreshold->setDaughterMinPt(0.2);
  geoaccept_kshort_minthreshold->includeConjugate(false);
  geoaccept_kshort_minthreshold->setTruthWeightThreshold(min_threshold);
  geoaccept_kshort_minthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_kshort_minthreshold);

  ResonanceGeometricAcceptance* geoaccept_kshort_maxthreshold = new ResonanceGeometricAcceptance("GeometricAcceptance_Kshort_maxthreshold");
  geoaccept_kshort_maxthreshold->setOutputFilename(outDir+"geometricAcceptance/systematics_maxthreshold/K_S0_geo_acceptance_"+processID+".root");
  geoaccept_kshort_maxthreshold->setMotherName("K_S0");
  geoaccept_kshort_maxthreshold->setMotherPDGID(310);
  geoaccept_kshort_maxthreshold->setDaughterPDGIDs({211,-211});
  geoaccept_kshort_maxthreshold->setDaughterMinPt(0.2);
  geoaccept_kshort_maxthreshold->includeConjugate(false);
  geoaccept_kshort_maxthreshold->setTruthWeightThreshold(max_threshold);
  geoaccept_kshort_maxthreshold->Verbosity(geo_accept_verbosity);
  se->registerSubsystem(geoaccept_kshort_maxthreshold);

/*
  GeoAcceptanceNoG4* geoacc = new GeoAcceptanceNoG4();
  //se->registerSubsystem(geoacc);

  Dumper* truth_dump = new Dumper("truth_dump");
  truth_dump->SetOutDir(".");
  se->registerSubsystem(truth_dump);
*/
  se->run(nEvents);

  se->End();

  gSystem->Exit(0);
}

#endif
