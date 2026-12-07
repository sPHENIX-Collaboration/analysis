#ifndef HF_SELECTIONS_STRANGE_BARYONS_TPCONLY_COMBBKG_C
#define HF_SELECTIONS_STRANGE_BARYONS_TPCONLY_COMBBKG_C




#include <cfloat>
#include <cstdlib>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include <calotrigger/TriggerRunInfoReco.h>
#include <fun4all/Fun4AllServer.h>
#include <globalvertex/GlobalVertexReco.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wundefined-internal"
#include <kfparticle_sphenix/KFParticle_sPHENIX.h>
#pragma GCC diagnostic pop

R__LOAD_LIBRARY(libkfparticle_sphenix.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libglobalvertex.so)

namespace StrangeBaryonReco
{
  int VERBOSITY_HF = 0;

  bool run_lambda_reco = true;
  bool run_xi_reco = true;
  bool run_omega_reco = true;
  bool run_sigma1385_reco = true;
  bool run_lambda_pool_reco = true;          // Sigma(1385) mixed-event pool
  bool run_lambda_cascade_pool_reco = true;  // Xi / Omega mixed-event pool

  std::string output_dir = "Output_TpcOnly/";
  std::string kfp_header = "outputKFParticle_";
  std::string processing_folder = "inReconstruction/";
  std::string trailer = ".root";

  // TPC-only track and vertex maps (filled by PHActsTrkFitter / PHSimpleVertexFinder
  // in the Fun4All macro; the Fun4All macro may rename them before setup)
  std::string trackmap_tpconly_kfp = "SvtxTrackMap_TpcOnly";
  std::string vertexmap_tpconly_kfp = "SvtxVertexMap_TpcOnly";

  std::string lambda_decay_descriptor = "[Lambda0 -> proton^+ pi^-]cc";
  std::string xi_decay_descriptor = "[Xi- -> {Lambda0 -> proton^+ pi^-} pi^-]cc";
  std::string omega_decay_descriptor = "[Omega- -> {Lambda0 -> proton^+ pi^-} K^-]cc";
  std::string sigma1385_decay_descriptor = "[Sigma*- -> {Lambda0 -> proton^+ pi^-} pi^-]cc";

  std::string lambda_reconstruction_name = "lambda_tpconly_reco";
  std::string xi_reconstruction_name = "xi_tpconly_reco";
  std::string omega_reconstruction_name = "omega_tpconly_reco";
  std::string sigma1385_reconstruction_name = "sigma1385_tpconly_reco";
  std::string lambda_pool_reconstruction_name = "lambda_pool_tpconly_reco";
  std::string lambda_cascade_pool_reconstruction_name = "lambda_cascade_pool_tpconly_reco";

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
  // With PR 4505 the TPC-only tracks carry their crossing (INTT crossing for
  // Si-matched seeds, TPC seed crossing otherwise), so the track-vertex crossing
  // match is meaningful. Tracks at crossing 0 without silicon are exempt from it
  // inside KFParticle (KFParticle_Tools::isTPConlyAtZeroCrossing).
  bool require_track_and_vertex_match = true;
  bool save_all_vtx_info = true;
  bool use_2D_matching = false;
  bool get_trigger_info = false;
  bool get_detector_info = true;
  bool get_dEdx_info = true;
  bool use_tpc_only_tracks = true;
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
    float minFDchi2 = -1.f;  // mother flight-distance chi2 w.r.t. the PV; -1 = no cut
  };

  // All distances in cm, masses in GeV/c^2, pT in GeV/c, volumes in cm^3.
  // Field order:
  //  minTrackPt, minTrackPV_DCA_XY, minMVTX, minINTT, minTPC, maxTrackChi2Ndf,
  //  maxVertexChi2Ndf, maxDaughterDCA, maxDaughterDCA_XY, minDIRA,
  //  minDecayLength, minMass, maxMass, maxMotherVertexVolume, maxDecayLength
  //  [, minFDchi2]
  //
  // LF TPC-only reference (lf_cuts_* in HF_selections.C, ppi_tpconly_reco):
  //  pT > 0, PV_DCA_XY > 0.05, MVTX >= 0, INTT >= 0, TPC >= 20, track chi2/ndf < 300,
  //  vertex chi2 unbounded, pair DCA < 1, pair DCA_XY < 1, DIRA > 0.85,
  //  decay length > 0.05, vertex volume < 0.1.
  // NOTE: track and pair-DCA cuts are GLOBAL in KFParticle_sPHENIX (they also apply
  // to the Lambda0-bachelor pair at the cascade / Sigma* vertex).
  Cuts lambda_cuts    = {0.0f, 0.05f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.0f,  0.85f,  0.05f, 1.08f, 1.15f, 0.1f, FLT_MAX};  // == LF ppi_tpconly_reco
  Cuts xi_cuts        = {0.0f, 0.05f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.25f, 0.99f, -1.0f,  1.28f, 1.36f, 0.1f, FLT_MAX};  // DIRA: RETUNE
  Cuts omega_cuts     = {0.0f, 0.05f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.25f, 0.99f, -1.0f,  1.63f, 1.72f, 0.1f, FLT_MAX};  // DIRA: RETUNE
  // Sigma(1385): prompt resonance -> no mother DIRA, no track PV-DCA cut (global, would
  // remove the prompt bachelor), -1 < decay length < 1 cm (RETUNE: TPC-only vertex
  // resolution), 1.55-1.70 normalisation region for the mixed-event templates.
  Cuts sigma1385_cuts = {0.1f, 0.00f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.25f, -1.10f, -1.0f, 1.25f, 1.70f, 0.1f, 1.0f};

  // Lambda pool for the Sigma(1385) mixed-event background: the Lambda inside
  // sigma1385_tpconly_reco (track / pair cuts of sigma1385_cuts, Lambda cuts of
  // lambda_in_sigma1385), here w.r.t. the PV (Sigma* is prompt). Not mass constrained;
  // offline E = sqrt(p^2 + m_PDG^2).
  Cuts lambda_pool_cuts = {0.1f, 0.00f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.25f, 0.99f, -1.0f, 1.100f, 1.132f, 0.1f, FLT_MAX, 50.f};

  // Lambda pool for the Xi / Omega mixed-event background: track / pair cuts of
  // xi_cuts / omega_cuts, mass of lambda_in_cascades, NO DIRA / FD chi2 (applied offline
  // w.r.t. the cascade vertex).
  Cuts lambda_cascade_pool_cuts = {0.0f, 0.05f, 0, 0, 20, 300.f, FLT_MAX, 1.0f, 1.25f, -1.10f, -1.0f, 1.09f, 1.14f, 0.1f, FLT_MAX};

  // Lambda0 intermediate. DIRA and FD chi2 are w.r.t. the MOTHER decay vertex.
  struct IntermediateCuts
  {
    std::pair<float, float> massRange;
    float minDIRA;
    float minFDchi2;
    float maxVertexVolume;
  };

  // Mass windows as in the Si version; the TPC-only Lambda peak is wider: check that
  // peak + sidebands still fit (pools and intermediates must keep the SAME windows).
  IntermediateCuts lambda_in_cascades = {{1.09f, 1.14f}, 0.99f, -1.f, 0.1f};
  // FD chi2 > 50 w.r.t. the Sigma* vertex (RETUNE: TPC-only errors are larger, so real
  // Lambdas have smaller FD chi2; keep it equal to lambda_pool_cuts.minFDchi2).
  IntermediateCuts lambda_in_sigma1385 = {{1.100f, 1.132f}, 0.99f, 50.f, 0.1f};
}  // namespace StrangeBaryonReco

using namespace StrangeBaryonReco;

void init_kfp_dependencies()
{
  Fun4AllServer *se = Fun4AllServer::instance();
  // Harmless with dont_use_global_vertex = true; reads SvtxVertexMap if present.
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

  // TPC-only maps
  kfparticle->setTrackMapNodeName(trackmap_tpconly_kfp);
  kfparticle->setVertexMapNodeName(vertexmap_tpconly_kfp);
  kfparticle->useTPConlyTracks(use_tpc_only_tracks);

  kfparticle->usePID(use_pid);
  kfparticle->setPIDacceptFraction(pid_frac);
  kfparticle->get_dEdx_info(get_dEdx_info);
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

  // vertex association only; the decay vertex is not forced to the PV
  kfparticle->constrainToPrimaryVertex();
  kfparticle->setMotherPV_DCA_StdDev(FLT_MAX);
  kfparticle->setFlightDistancechi2(cuts.minFDchi2);
  kfparticle->setMinDIRA(cuts.minDIRA);
  kfparticle->setMinDIRA_XY(-1.1f);
  kfparticle->setDecayLengthRange(cuts.minDecayLength, cuts.maxDecayLength);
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
    kfparticle->setIntermediateMassRange({intermediate->massRange});
    kfparticle->constrainIntermediateMasses(constrain_lambda_mass_in_cascades);
    kfparticle->setIntermediateMinPT({0.f});
    kfparticle->setIntermediateMinDIRA({intermediate->minDIRA});
    kfparticle->setIntermediateMinFDchi2({intermediate->minFDchi2});
    // REQUIRED for every intermediate state (no defaults -> SIGSEGV in buildMother).
    // These setters APPEND: call each exactly once per instance.
    kfparticle->setIntermediateMaxVertexVolume({intermediate->maxVertexVolume});
    kfparticle->setIntermediatePV_DCARange({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCARange_XY({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCA_StdDevRange({{-1.f, FLT_MAX}});
    kfparticle->setIntermediatePV_DCA_StdDevRange_XY({{-1.f, FLT_MAX}});
  }
  kfparticle->setOutputName(output_reco_file);
}

void register_kfp(const std::string &name, const std::string &descriptor, std::string &outDir, std::string &outFile,
                  const Cuts &cuts, const IntermediateCuts *intermediate)
{
  if (outFile.empty()) create_hf_directories(name, outDir, outFile);
  auto *kfp = new KFParticle_sPHENIX(name);
  configure_strange_kfp(kfp, descriptor, name, outFile, cuts, intermediate);
  Fun4AllServer::instance()->registerSubsystem(kfp);
}

void reconstruct_lambda_mass()
{
  register_kfp(lambda_reconstruction_name, lambda_decay_descriptor, lambda_output_dir, lambda_output_reco_file, lambda_cuts, nullptr);
}

void reconstruct_xi_mass()
{
  register_kfp(xi_reconstruction_name, xi_decay_descriptor, xi_output_dir, xi_output_reco_file, xi_cuts, &lambda_in_cascades);
}

void reconstruct_omega_mass()
{
  register_kfp(omega_reconstruction_name, omega_decay_descriptor, omega_output_dir, omega_output_reco_file, omega_cuts, &lambda_in_cascades);
}

void reconstruct_sigma1385_mass()
{
  register_kfp(sigma1385_reconstruction_name, sigma1385_decay_descriptor, sigma1385_output_dir, sigma1385_output_reco_file,
               sigma1385_cuts, &lambda_in_sigma1385);
}

void reconstruct_lambda_pool_mass()
{
  register_kfp(lambda_pool_reconstruction_name, lambda_decay_descriptor, lambda_pool_output_dir, lambda_pool_output_reco_file,
               lambda_pool_cuts, nullptr);
}

void reconstruct_lambda_cascade_pool_mass()
{
  register_kfp(lambda_cascade_pool_reconstruction_name, lambda_decay_descriptor, lambda_cascade_pool_output_dir,
               lambda_cascade_pool_output_reco_file, lambda_cascade_pool_cuts, nullptr);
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

// move every produced ntuple from inReconstruction/ to its final directory
void end_kfparticle(const std::string &full_file_name, const std::string &final_path)
{
  if (full_file_name.empty()) return;
  std::ifstream file(full_file_name.c_str());
  if (file.good())
  {
    std::string moveOutput = "mv \"" + full_file_name + "\" \"" + final_path + "\"";
    system(moveOutput.c_str());
  }
}

void end_strange_baryon_kfp()
{
  end_kfparticle(lambda_output_reco_file, lambda_output_dir);
  end_kfparticle(lambda_pool_output_reco_file, lambda_pool_output_dir);
  end_kfparticle(lambda_cascade_pool_output_reco_file, lambda_cascade_pool_output_dir);
  end_kfparticle(xi_output_reco_file, xi_output_dir);
  end_kfparticle(omega_output_reco_file, omega_output_dir);
  end_kfparticle(sigma1385_output_reco_file, sigma1385_output_dir);
}

#endif  // HF_SELECTIONS_STRANGE_BARYONS_TPCONLY_COMBBKG_C