#ifndef HF_SELECTIONS_STRANGE_BARYONS_SI_COMBBKG_C
#define HF_SELECTIONS_STRANGE_BARYONS_SI_COMBBKG_C



#include <cfloat>
#include <fstream>
#include <string>
#include <utility>
#include <vector>
#include <cstdlib>

#include <fun4all/Fun4AllServer.h>
#include <calotrigger/TriggerRunInfoReco.h>
#include <globalvertex/GlobalVertexReco.h>
#include <kfparticleqa/QAKFParticle.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wundefined-internal"
#include <kfparticle_sphenix/KFParticle_sPHENIX.h>
#pragma GCC diagnostic pop

R__LOAD_LIBRARY(libkfparticle_sphenix.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libkfparticleqa.so)

namespace StrangeBaryonReco
{
  int VERBOSITY_HF = 1;

  bool run_lambda_reco = true;
  bool run_xi_reco = true;
  bool run_omega_reco = true;
  // Enabled: descriptor now uses the TDatabasePDG name "Sigma*-".
  bool run_sigma1385_reco = true;
  // Lambda pool for Sigma(1385) mixed-event background (Sigma-like Lambda cuts).
  bool run_lambda_pool_reco = true;
  // Lambda pool for the Xi / Omega mixed-event background (cascade-like Lambda cuts).
  bool run_lambda_cascade_pool_reco = true;

  std::string output_dir = "Output_SiMatched/";
  std::string kfp_header = "outputKFParticle_";
  std::string processing_folder = "inReconstruction/";
  std::string trailer = ".root";
  std::string trackMapName = "SvtxTrackMap";

  // Supported descriptors use PDG/TDatabasePDG particle names.
  std::string lambda_decay_descriptor = "[Lambda0 -> proton^+ pi^-]cc";
  std::string xi_decay_descriptor = "[Xi- -> {Lambda0 -> proton^+ pi^-} pi^-]cc";
  std::string omega_decay_descriptor = "[Omega- -> {Lambda0 -> proton^+ pi^-} K^-]cc";
  // TDatabasePDG name for PDG 3114 (Sigma(1385)-) is "Sigma*-".
  // Verify in your ROOT: TDatabasePDG::Instance()->GetParticle(3114)->GetName().
  // The Sigma(1385)+ -> Lambda0 pi+ channel (PDG 3224, "Sigma*+") would need a
  // separate KFParticle instance; "cc" of Sigma*- is Sigma*-_bar, not Sigma*+.
  std::string sigma1385_decay_descriptor = "[Sigma*- -> {Lambda0 -> proton^+ pi^-} pi^-]cc";

  std::string lambda_reconstruction_name = "lambda_si_reco";
  std::string xi_reconstruction_name = "xi_si_reco";
  std::string omega_reconstruction_name = "omega_si_reco";
  std::string sigma1385_reconstruction_name = "sigma1385_si_reco";
  std::string lambda_pool_reconstruction_name = "lambda_pool_si_reco";
  std::string lambda_cascade_pool_reconstruction_name = "lambda_cascade_pool_si_reco";

  std::string lambda_output_reco_file, lambda_output_dir;
  std::string xi_output_reco_file, xi_output_dir;
  std::string omega_output_reco_file, omega_output_dir;
  std::string sigma1385_output_reco_file, sigma1385_output_dir;
  std::string lambda_pool_output_reco_file, lambda_pool_output_dir;
  std::string lambda_cascade_pool_output_reco_file, lambda_cascade_pool_output_dir;

  bool save_kfpntuple = true;
  bool save_tracks_to_DST = true;
  bool use_pid = false;
  float pid_frac = 0.6f;
  bool dont_use_global_vertex = true;
  bool require_track_and_vertex_match = true;
  bool save_all_vtx_info = true;
  bool use_2D_matching = false;
  bool get_trigger_info = false;
  bool get_detector_info = true;
  bool get_dEdx_info = true;
  bool constrain_lambda_mass_in_cascades = true;

  struct Cuts
  {
    float minTrackPt;
    float minTrackPV_DCA_XY;
    int minMVTXhits;
    int minINTThits;
    int minTPChits;
    float maxTrackChi2Ndf;
    float maxVertexChi2Ndf;
    float maxDaughterDCA;
    float maxDaughterDCA_XY;
    float minDIRA;
    float minDecayLength;
    float minMass;
    float maxMass;
    float maxMotherVertexVolume;
    float maxDecayLength;
    // Mother flight-distance chi2 w.r.t. the PV. Default: no cut.
    // Only the Lambda pool sets it (it mirrors the Lambda FD chi2 cut in Sigma*).
    float minFDchi2 = -1.f;
  };


  Cuts lambda_cuts    = {0.0f, 0.05f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f,  0.99f, -1.0f, 0.88f, 1.35f, 1e-7f, FLT_MAX}; // == LF ppi_reco
  Cuts xi_cuts        = {0.0f, 0.05f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f,  0.99f, -1.0f, 1.28f, 1.36f, 1e-7f, FLT_MAX};
  Cuts omega_cuts     = {0.0f, 0.05f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f,  0.99f, -1.0f, 1.63f, 1.72f, 1e-7f, FLT_MAX};

  Cuts sigma1385_cuts = {0.1f, 0.00f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f, -1.10f, -1.0f, 1.25f, 1.70f, 1e-7f, 1.0f};


  Cuts lambda_pool_cuts = {0.1f, 0.00f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f, 0.99f, -1.0f, 1.100f, 1.132f, 1e-7f, FLT_MAX, 50.f};


  Cuts lambda_cascade_pool_cuts = {0.0f, 0.05f, 1, 1, 20, FLT_MAX, FLT_MAX, 0.025f, 1.25f, -1.10f, -1.0f, 1.09f, 1.14f, 1e-7f, FLT_MAX};

  struct IntermediateCuts
  {
    std::pair<float, float> massRange;
    float minDIRA;
    float minFDchi2;
    float maxVertexVolume;
  };


  IntermediateCuts lambda_in_cascades = {{1.09f, 1.14f}, 0.99f, -1.f, 1e-7f};


  IntermediateCuts lambda_in_sigma1385 = {{1.100f, 1.132f}, 0.99f, 50.f, 1e-7f};

  // Kept for backward compatibility with macros that read these names.
  std::pair<float, float> lambda_intermediate_mass_range = lambda_in_cascades.massRange;
  float lambda_intermediate_min_dira = lambda_in_cascades.minDIRA;
}

using namespace StrangeBaryonReco;

void init_kfp_dependencies()
{
  Fun4AllServer *se = Fun4AllServer::instance();
  // Do not call this helper if the main reconstruction already registers GlobalVertexReco.
  GlobalVertexReco *gblvertex = new GlobalVertexReco();
  gblvertex->Verbosity(VERBOSITY_HF);
  se->registerSubsystem(gblvertex);
  if (get_trigger_info)
  {
    TriggerRunInfoReco *triggerruninforeco = new TriggerRunInfoReco();
    se->registerSubsystem(triggerruninforeco);
  }
}

void create_hf_directories(std::string reconstruction_name,
                           std::string &final_output_dir,
                           std::string &output_reco_file)
{
  std::string output_file_name = kfp_header + reconstruction_name + trailer;
  final_output_dir = output_dir + reconstruction_name + "/";
  std::string output_reco_dir = final_output_dir + processing_folder;
  output_reco_file = output_reco_dir + output_file_name;
  std::string makeDirectory = "mkdir -p \"" + output_reco_dir + "\"";
  system(makeDirectory.c_str());
}

// Shared configuration; the existing KFParticle interface treats all final
// charged daughters alike, including daughters from intermediate states.
void configure_strange_kfp(KFParticle_sPHENIX *kfparticle,
                            const std::string &descriptor,
                            const std::string &reconstruction_name,
                            const std::string &output_reco_file,
                            const Cuts &cuts,
                            const IntermediateCuts *intermediate)
{
  kfparticle->Verbosity(VERBOSITY_HF);
  kfparticle->setDecayDescriptor(descriptor);
  kfparticle->saveOutput(save_kfpntuple);
  kfparticle->setTrackMapNodeName(trackMapName);
  kfparticle->usePID(use_pid);
  kfparticle->setPIDacceptFraction(pid_frac);
  if (get_dEdx_info) kfparticle->get_dEdx_info();
  kfparticle->dontUseGlobalVertex(dont_use_global_vertex);
  kfparticle->requireTrackVertexBunchCrossingMatch(require_track_and_vertex_match);
  kfparticle->getAllPVInfo(save_all_vtx_info);
  kfparticle->allowZeroMassTracks();
  kfparticle->use2Dmatching(use_2D_matching);
  kfparticle->getTriggerInfo(get_trigger_info);
  kfparticle->getDetectorInfo(get_detector_info);
  kfparticle->saveDST(save_tracks_to_DST);
  kfparticle->setContainerName(reconstruction_name);
  kfparticle->saveParticleContainer(true);
  kfparticle->magFieldFile("FIELDMAP_TRACKING");

  // Keep the source macro's vertex-association behavior.
  // This does NOT mean the decay-vertex position is forced to the PV.
  kfparticle->constrainToPrimaryVertex();
  kfparticle->setMotherPV_DCA_StdDev(FLT_MAX);
  kfparticle->setFlightDistancechi2(cuts.minFDchi2);
  kfparticle->setMinDIRA(cuts.minDIRA);
  kfparticle->setMinDIRA_XY(-1.1f);
  kfparticle->setDecayLengthRange(cuts.minDecayLength, cuts.maxDecayLength); // LF: -1, FLT_MAX
  kfparticle->setDecayLengthRange_XY(-10.f, FLT_MAX);
  kfparticle->setDecayTimeRange_XY(-10000.f, FLT_MAX);
  kfparticle->setDecayTimeRange(-10000.f, FLT_MAX);
  kfparticle->setMinDecayTimeSignificance(-1e5f);
  kfparticle->setMinDecayLengthSignificance(-1e5f);
  kfparticle->setMinDecayLengthSignificance_XY(-1e5f);

  kfparticle->setMinimumTrackPT(cuts.minTrackPt);
  kfparticle->setMinimumTrackPV_DCA_StdDev(-1.f);
  kfparticle->setMinimumTrackPV_DCA_StdDev_XY(-1.f);
  kfparticle->setMinimumTrackPV_DCA(-1.f);
  kfparticle->setMinimumTrackPV_DCA_XY(cuts.minTrackPV_DCA_XY);
  kfparticle->setMaximumTrackchi2nDOF(cuts.maxTrackChi2Ndf);
  kfparticle->setMinMVTXhits(cuts.minMVTXhits);
  kfparticle->setMinINTThits(cuts.minINTThits);
  kfparticle->setMinTPChits(cuts.minTPChits);

  kfparticle->setMaximumVertexchi2nDOF(cuts.maxVertexChi2Ndf);
  kfparticle->setMaximumDaughterDCA(cuts.maxDaughterDCA);
  kfparticle->setMaximumDaughterDCA_XY(cuts.maxDaughterDCA_XY);
  kfparticle->setMotherPT(0.f);
  kfparticle->setMinimumMass(cuts.minMass);
  kfparticle->setMaximumMass(cuts.maxMass);
  kfparticle->setMaximumMotherVertexVolume(cuts.maxMotherVertexVolume);

  if (intermediate)
  {
    // Lambda0 -> p pi- intermediate in all three nested channels.
    // Selection window is applied before optional mass constraint.
    kfparticle->setIntermediateMassRange({intermediate->massRange});
    kfparticle->constrainIntermediateMasses(constrain_lambda_mass_in_cascades);
    kfparticle->setIntermediateMinPT({0.f});
    kfparticle->setIntermediateMinDIRA({intermediate->minDIRA});
    kfparticle->setIntermediateMinFDchi2({intermediate->minFDchi2});

    // REQUIRED for every intermediate state. KFParticle_sPHENIX has NO defaults
    // for these vectors: KFParticle_Tools::buildMother() reads
    // m_intermediate_vertex_volume[i] and KFParticle_eventReconstruction reads
    // the four intermediate PV-DCA min/max vectors[i]. Leaving any of them unset
    // indexes an empty std::vector -> SIGSEGV in buildMother (seen for Xi).
    // NOTE: these setters APPEND; use only the *Range* variants so min and max
    // vectors stay aligned, and call each exactly once per KFParticle instance.
    kfparticle->setIntermediateMaxVertexVolume({intermediate->maxVertexVolume});
    kfparticle->setIntermediatePV_DCARange({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCARange_XY({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCA_StdDevRange({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCA_StdDevRange_XY({{-1.f, FLT_MAX}});
  }
  kfparticle->setOutputName(output_reco_file);
}

void reconstruct_lambda_mass()
{
  if (lambda_output_reco_file.empty())
    create_hf_directories(lambda_reconstruction_name, lambda_output_dir, lambda_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(lambda_reconstruction_name);
  configure_strange_kfp(kfp, lambda_decay_descriptor, lambda_reconstruction_name,
                        lambda_output_reco_file, lambda_cuts, nullptr);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_xi_mass()
{
  if (xi_output_reco_file.empty())
    create_hf_directories(xi_reconstruction_name, xi_output_dir, xi_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(xi_reconstruction_name);
  configure_strange_kfp(kfp, xi_decay_descriptor, xi_reconstruction_name,
                        xi_output_reco_file, xi_cuts, &lambda_in_cascades);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_omega_mass()
{
  if (omega_output_reco_file.empty())
    create_hf_directories(omega_reconstruction_name, omega_output_dir, omega_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(omega_reconstruction_name);
  configure_strange_kfp(kfp, omega_decay_descriptor, omega_reconstruction_name,
                        omega_output_reco_file, omega_cuts, &lambda_in_cascades);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_sigma1385_mass()
{
  if (sigma1385_output_reco_file.empty())
    create_hf_directories(sigma1385_reconstruction_name, sigma1385_output_dir,
                          sigma1385_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(sigma1385_reconstruction_name);
  configure_strange_kfp(kfp, sigma1385_decay_descriptor, sigma1385_reconstruction_name,
                        sigma1385_output_reco_file, sigma1385_cuts, &lambda_in_sigma1385);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_lambda_pool_mass()
{
  if (lambda_pool_output_reco_file.empty())
    create_hf_directories(lambda_pool_reconstruction_name, lambda_pool_output_dir,
                          lambda_pool_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(lambda_pool_reconstruction_name);
  configure_strange_kfp(kfp, lambda_decay_descriptor, lambda_pool_reconstruction_name,
                        lambda_pool_output_reco_file, lambda_pool_cuts, nullptr);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_lambda_cascade_pool_mass()
{
  if (lambda_cascade_pool_output_reco_file.empty())
    create_hf_directories(lambda_cascade_pool_reconstruction_name, lambda_cascade_pool_output_dir,
                          lambda_cascade_pool_output_reco_file);
  auto *kfp = new KFParticle_sPHENIX(lambda_cascade_pool_reconstruction_name);
  configure_strange_kfp(kfp, lambda_decay_descriptor, lambda_cascade_pool_reconstruction_name,
                        lambda_cascade_pool_output_reco_file, lambda_cascade_pool_cuts, nullptr);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void setup_strange_baryon_kfp()
{
  if (run_lambda_reco) reconstruct_lambda_mass();
  if (run_lambda_pool_reco) reconstruct_lambda_pool_mass();
  if (run_lambda_cascade_pool_reco) reconstruct_lambda_cascade_pool_mass();
  if (run_xi_reco) reconstruct_xi_mass();
  if (run_omega_reco) reconstruct_omega_mass();
  if (run_sigma1385_reco) reconstruct_sigma1385_mass();
}

// Same optional helper as the original macro.
void end_kfparticle(std::string full_file_name, std::string final_path)
{
  std::ifstream file(full_file_name.c_str());
  if (file.good())
  {
    std::string moveOutput = "mv \"" + full_file_name + "\" \"" + final_path + "\"";
    system(moveOutput.c_str());
  }
}

#endif // HF_SELECTIONS_STRANGE_BARYONS_SI_COMBBKG_C