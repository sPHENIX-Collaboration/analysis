// [emb-585] embedding version of the ana585_2026p006 production macro Fun4All_JobC.C (run3pp copy:
// /sphenix/u/sphnxpro/Production2026/run3pp_tracking_ana585_2026p006_v001/thisProd/tracking_code). Changes (marked [emb]):
//   EMBJCSKIP: skip input events (vertex pre-pass on a production DST_TRKR_SEED segment);
//   extra output nodes SvtxTrackSeedContainer, TpcTrackSeedContainer, SiliconTrackSeedContainer, TRKR_CLUSTER_SEED (used by trkeff.C).
// The run3oo copy of this production differs only in the cuts of the KFParticle modules inside the macro, which the embedding does not use.
/*
 * This macro is run in our daily CI and is intended as a minimum working
 * example showing how to unpack the raw hits into the offline tracker hit
 * format. No other reconstruction or analysis is performed
 */
// GlobalVariables.C has to be first, leave empty line after it so clang-format
// does not reshuffle it
#include <GlobalVariables.C>

#include <G4_KFParticle.C>
#include <QA.C>
#include <Trkr_Clustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <trackingqa/TpcSiliconQA.h>
#include <trackingqa/TrackFittingQA.h>
#include <trackingqa/VertexQA.h>

#include <kfparticleqa/QAKFParticle.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wundefined-internal"
#include <kfparticle_sphenix/KFParticle_sPHENIX.h>
#pragma GCC diagnostic pop

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <g4eval/SvtxTruthRecoTableEval.h>  // [emb-truthS]
#include "EmbTruthMaps.h"  // [emb-truthS]

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libmvtx.so)
R__LOAD_LIBRARY(libintt.so)
R__LOAD_LIBRARY(libtpc.so)
R__LOAD_LIBRARY(libmicromegas.so)
R__LOAD_LIBRARY(libtrack_reco.so)
R__LOAD_LIBRARY(libtrackingqa.so)
R__LOAD_LIBRARY(libkfparticle_sphenix.so)

void reconstruct_pipi_mass()
{
  Fun4AllServer *se = Fun4AllServer::instance();

  std::string pipi_reconstruction_name = "pipi_reco";
  KFParticle_sPHENIX *kfparticle = new KFParticle_sPHENIX(pipi_reconstruction_name);

  kfparticle->setDecayDescriptor("K_S0 -> pi^+ pi^-");
  kfparticle->saveOutput();

  kfparticle->usePID(false);
  kfparticle->dontUseGlobalVertex();
  kfparticle->requireTrackVertexBunchCrossingMatch();
  kfparticle->allowZeroMassTracks();
  kfparticle->saveDST();
  kfparticle->setContainerName(pipi_reconstruction_name);
  kfparticle->magFieldFile("FIELDMAP_TRACKING");
  kfparticle->saveLightweightNTupleToQA();

  // PV to SV cuts
  kfparticle->constrainToPrimaryVertex();
  kfparticle->setMotherPV_DCA_StdDev(100);
  kfparticle->setFlightDistancechi2(-1.);
  kfparticle->setMinDIRA(0.95);
  kfparticle->setDecayLengthRange(0.8, FLT_MAX);

  // Track parameters
  kfparticle->setMinimumTrackPT(0.0);
  kfparticle->setMinTPChits(25);
  kfparticle->setMinMVTXhits(0);
  kfparticle->setMinINTThits(0);
  kfparticle->setMinimumTrackPV_DCA(0.05);
  kfparticle->setMinimumTrackPV_DCA_XY(0.05);

  // Vertex parameters
  kfparticle->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle->setMaximumDaughterDCA(0.05);
  kfparticle->setMaximumDaughterDCA_XY(100);

  // Parent parameters
  kfparticle->setMotherPT(0);
  kfparticle->setMinimumMass(0.40);
  kfparticle->setMaximumMass(0.60);
  kfparticle->setMaximumMotherVertexVolume(0.1);

  se->registerSubsystem(kfparticle);

  QAKFParticle *kfpqa = new QAKFParticle("QAKFParticle_K_S0", "K_S0", 0.4, 0.6);
  kfpqa->setKFParticleNodeName(pipi_reconstruction_name);
  se->registerSubsystem(kfpqa);
}

void reconstruct_KK_mass()
{
  Fun4AllServer *se = Fun4AllServer::instance();

  std::string KK_reconstruction_name = "KK_reco";
  KFParticle_sPHENIX *kfparticle = new KFParticle_sPHENIX(KK_reconstruction_name);

  kfparticle->setDecayDescriptor("phi -> K^+ K^-");
  kfparticle->saveOutput(false);

  kfparticle->usePID();
  kfparticle->setPIDacceptFraction(0.6);
  kfparticle->dontUseGlobalVertex();
  kfparticle->requireTrackVertexBunchCrossingMatch();
  kfparticle->allowZeroMassTracks();
  kfparticle->saveDST();
  kfparticle->setContainerName(KK_reconstruction_name);
  kfparticle->magFieldFile("FIELDMAP_TRACKING");

  // PV to SV cuts
  kfparticle->constrainToPrimaryVertex();
  kfparticle->setMotherPV_DCA_StdDev(100);
  kfparticle->setFlightDistancechi2(-1.);

  // Track parameters
  kfparticle->setMinimumTrackPT(0.1);
  kfparticle->setMaximumTrackPT(0.7);
  kfparticle->setMaximumTrackchi2nDOF(50.);
  kfparticle->setMinTPChits(25);
  kfparticle->setMinMVTXhits(1);
  kfparticle->setMinINTThits(0);

  // Vertex parameters
  kfparticle->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle->setMaximumDaughterDCA(0.05);
  kfparticle->setMaximumDaughterDCA_XY(100);

  // Parent parameters
  kfparticle->setMotherPT(0);
  kfparticle->setMinimumMass(0.98);
  kfparticle->setMaximumMass(1.1);
  kfparticle->setMaximumMotherVertexVolume(0.1);

  se->registerSubsystem(kfparticle);

  QAKFParticle *kfpqa = new QAKFParticle("QAKFParticle_phi", "phi", 0.98, 1.1);
  kfpqa->setKFParticleNodeName(KK_reconstruction_name);
  se->registerSubsystem(kfpqa);
}

void reconstruct_ppi_mass()
{
  Fun4AllServer *se = Fun4AllServer::instance();

  std::string ppi_reconstruction_name = "ppi_reco";
  KFParticle_sPHENIX *kfparticle = new KFParticle_sPHENIX(ppi_reconstruction_name);

  kfparticle->setDecayDescriptor("[Lambda0 -> proton^+ pi^-]cc");
  kfparticle->saveOutput();

  kfparticle->usePID(false);
  kfparticle->dontUseGlobalVertex();
  kfparticle->requireTrackVertexBunchCrossingMatch();
  kfparticle->allowZeroMassTracks();
  kfparticle->saveDST();
  kfparticle->setContainerName(ppi_reconstruction_name);
  kfparticle->magFieldFile("FIELDMAP_TRACKING");
  kfparticle->saveLightweightNTupleToQA();

  // PV to SV cuts
  kfparticle->constrainToPrimaryVertex(true);
  kfparticle->setMotherPV_DCA_StdDev(100);
  kfparticle->setFlightDistancechi2(-1.);
  kfparticle->setMinDIRA(0.95);
  kfparticle->setDecayLengthRange(0.8, FLT_MAX);

  // Track parameters
  kfparticle->setMinimumTrackPT(0.1);
  kfparticle->setMinTPChits(25);
  kfparticle->setMinMVTXhits(0);
  kfparticle->setMinINTThits(0);
  kfparticle->setMinimumTrackPV_DCA(0.05);
  kfparticle->setMinimumTrackPV_DCA_XY(0.05);

  // Vertex parameters
  kfparticle->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle->setMaximumDaughterDCA(0.05);
  kfparticle->setMaximumDaughterDCA_XY(100);

  // Parent parameters
  kfparticle->setMotherPT(0);
  kfparticle->setMinimumMass(1.08);
  kfparticle->setMaximumMass(1.15);
  kfparticle->setMaximumMotherVertexVolume(0.1);

  se->registerSubsystem(kfparticle);

  QAKFParticle *kfpqa = new QAKFParticle("QAKFParticle_Lambda0", "Lambda0", 1.08, 1.15);
  kfpqa->setKFParticleNodeName(ppi_reconstruction_name);
  se->registerSubsystem(kfpqa);
}

void reconstruct_Kpi_mass()
{
  Fun4AllServer *se = Fun4AllServer::instance();

  std::string Kpi_reconstruction_name = "Kpi_reco";
  KFParticle_sPHENIX *kfparticle = new KFParticle_sPHENIX(Kpi_reconstruction_name);
  kfparticle->Verbosity(0);

  kfparticle->setDecayDescriptor("[D0 -> K^- pi^+]cc");
  kfparticle->saveOutput(false);

  kfparticle->usePID(false);
  kfparticle->dontUseGlobalVertex();
  kfparticle->requireTrackVertexBunchCrossingMatch();
  kfparticle->allowZeroMassTracks();
  kfparticle->saveDST();
  kfparticle->setContainerName(Kpi_reconstruction_name);
  kfparticle->magFieldFile("FIELDMAP_TRACKING");

  // PV to SV cuts
  kfparticle->constrainToPrimaryVertex(true);
  kfparticle->setMotherPV_DCA_StdDev(100);
  kfparticle->setMotherPV_DCA(0.02);
  kfparticle->setMotherPV_DCA_XY(0.02);
  kfparticle->setFlightDistancechi2(-1.);
  kfparticle->setMinDIRA(0.98);
  kfparticle->setMinDIRA_XY(-1.1);
  kfparticle->setDecayLengthRange_XY(0.006, 0.12);

  // Track parameters
  kfparticle->setMinimumTrackPT(0.0);
  kfparticle->setMaximumTrackchi2nDOF(50.);
  kfparticle->setMinTPChits(25);
  kfparticle->setMinMVTXhits(1);
  kfparticle->setMinINTThits(0);
  kfparticle->setMinimumTrackPV_DCA(-1.);
  kfparticle->setMinimumTrackPV_DCA_XY(0.005);

  // Vertex parameters
  kfparticle->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle->setMaximumDaughterDCA(0.05);
  kfparticle->setMaximumDaughterDCA_XY(100);  // 5 mm

  // Parent parameters
  kfparticle->setMotherPT(1.0);
  kfparticle->setMinimumMass(1.70);
  kfparticle->setMaximumMass(2.00);
  kfparticle->setMaximumMotherVertexVolume(0.1);

  se->registerSubsystem(kfparticle);

  QAKFParticle *kfpqa = new QAKFParticle("QAKFParticle_D0", "D0", 1.75, 1.95);
  kfpqa->setKFParticleNodeName(Kpi_reconstruction_name);
  se->registerSubsystem(kfpqa);
}

void jobc_emb585(
    const int nEvents = 2,
    const std::string &outfilename = "cosmictrack",
    const std::string &dbtag = "2024p001",
    const std::string &filelist = "filelist.list")
{
  gSystem->Load("libg4dst.so");

  ACTSGEOM::mvtx_applymisalignment = true;
  Enable::MVTX_APPLYMISALIGNMENT = true;

  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  auto *rc = recoConsts::instance();
  CDBInterface::instance()->Verbosity(1);

  rc->set_StringFlag("CDB_GLOBALTAG", dbtag);

  FlagHandler *flag = new FlagHandler();
  se->registerSubsystem(flag);

  std::ifstream ifs(filelist);
  std::string filepath;
  int i = 0;
  int runnumber = 0;
  while (std::getline(ifs, filepath))
  {
    if (i == 0)
    {
      std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(filepath);
      runnumber = runseg.first;
      // int segment = runseg.second;
      rc->set_IntFlag("RUNNUMBER", runnumber);
      rc->set_uint64Flag("TIMESTAMP", runnumber);
    }
    std::string inputname = "InputManager" + std::to_string(i);
    auto *hitsin = new Fun4AllDstInputManager(inputname);
    hitsin->fileopen(filepath);
    se->registerInputManager(hitsin);
    if (i == 0 && getenv("EMBJCSKIP")) { hitsin->skip(atoi(getenv("EMBJCSKIP"))); std::cout << "EMBJCSKIP input events skipped " << getenv("EMBJCSKIP") << std::endl; }  // [emb]
    i++;
  }

  TpcReadoutInit(runnumber);
  std::cout << " run: " << runnumber
            << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample
            << " vdrift: " << G4TPC::tpc_drift_velocity_reco
            << std::endl;

  TRACKING::use_slim_tracks = getenv("EMBTRUTHMAPS") == nullptr;  // [emb-truthS] EMBTRUTH=2, 3: full tracks (seed pointers) for the truth table
  
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;

  // to turn on the default static corrections, enable the two lines below
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;

  // to turn on the average corrections, enable the three lines below
  // note: these are designed to be used only if static corrections are also applied
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

  std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");
  Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);

  /*
   * flags for tracking
   */
  G4TPC::REJECT_LASER_EVENTS = true;
  TRACKING::streaming_mode = true;
  TrackingInit();

  // reject laser events if G4TPC::REJECT_LASER_EVENTS is true
  Reject_Laser_Events();

  Tracking_Reco_SiTpcTrackMatching_run2pp("TRKR_CLUSTER_SEED");
  Tracking_Reco_TrackFit_run2pp("", "TRKR_CLUSTER_SEED");
  if (getenv("EMBTRUTHMAPS") && !getenv("EMBTRUTHFULL"))
  {  // [emb-truthS] EMBTRUTH=2, as the release macro does for slim tracks: no per-cluster track states
    auto* fit = dynamic_cast<PHActsTrkFitter*>(Fun4AllServer::instance()->getSubsysReco("PHActsTrkFitter"));
    if (fit) fit->setUpdateSvtxTrackStates(false);
    std::cout << "EMBJOBC per-cluster track states off: fitter found " << (fit != nullptr) << std::endl;
  }
  Tracking_Reco_Vertex_run2pp("TRKR_CLUSTER_SEED");

  auto *tpcsiliconqa = new TpcSiliconQA;
  se->registerSubsystem(tpcsiliconqa);

  se->registerSubsystem(new TrackFittingQA);
  se->registerSubsystem(new VertexQA);

  reconstruct_pipi_mass();
  reconstruct_KK_mass();
  reconstruct_ppi_mass();
  reconstruct_Kpi_mass();

  if (getenv("EMBTRUTHMAPS"))
  {  // [emb-truthS] official truth-reco table, then slim copies of the tracks (EMBTRUTH=2); last modules of the stage
    se->registerSubsystem(new EmbClusNode(true));
    se->registerSubsystem(new SvtxTruthRecoTableEval());
    se->registerSubsystem(new EmbSlim(getenv("EMBTRUTHFULL") == nullptr));
    se->registerSubsystem(new EmbClusNode(false));
  }
  Fun4AllOutputManager *out = new Fun4AllDstOutputManager("DSTOUT", outfilename);
  out->AddNode("Sync");
  out->AddNode("EventHeader");
  out->AddNode("GL1RAWHIT");
  out->AddNode("SvtxTrackMap");
  out->AddNode("SvtxVertexMap");
  if (getenv("EMBTRUTHMAPS")) for (const char* n : {"SvtxPHG4ParticleMap", "PHG4ParticleSvtxMap", "G4TruthInfo", "G4HIT_MVTX", "G4HIT_INTT", "G4HIT_TPC", "TRKR_HITTRUTHASSOC"}) out->AddNode(n);  // [emb-truthS]
  if (getenv("KEEPCLUS")) out->AddNode("TRKR_CLUSTER");  // [emb-diag] full cluster container
  for (const char* n : {"SvtxTrackSeedContainer", "TpcTrackSeedContainer", "SiliconTrackSeedContainer", "TRKR_CLUSTER_SEED"}) out->AddNode(n);  // [emb] for trkeff.C
  se->registerOutputManager(out);

  se->run(nEvents);
  se->End();

  TString qaname = "HIST_" + outfilename;
  std::string qaOutputFileName(qaname.Data());
  QAHistManagerDef::saveQARootFile(qaOutputFileName);

  CDBInterface::instance()->Print();
  se->PrintTimer();

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
