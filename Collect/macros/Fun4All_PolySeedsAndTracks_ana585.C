/*
 * ---------------------------------------------------------------------------
 * Example Fun4All macro for Collect (analysis repo Collect/macros/), as used
 * for our KS/Lambda/anti-Lambda production on ana585_2026p006_v001 DSTs
 * (run3pp and run3oo), release ana.585:
 *   root -b -q 'Fun4All_PolySeedsAndTracks_ana585.C("<DST_TRKR_TRACKS .root or list>", <nEvents>, "<outDir>/", <saveKFPtrees>, <TpcOnlyTracks>)'
 * It shows how we read TRACKS + SEED DSTs, how we configure the three
 * KFParticle_sPHENIX instances (all our cuts), how Collect is set up, and how
 * the job provenance (CDB tag/payloads, input files) is written into the
 * Collect file (MetaDataTree, libmetadata).
 *
 * Note for other users: we run KFParticle_sPHENIX built from coresoftware
 * (5a5daf145 = ana.585) with a few local changes. The API is the same as
 * the release, so this macro works with the release library, but the PID
 * selection is not: our get_dEdx_fitValue() scales the expected dE/dx by
 * 0.65 (the release's expected values are ~2x the measured cluster-charge
 * dE/dx of these productions) and buildMother() uses a fixed pion lower
 * bound. With the release KFP, usePID(true) below cuts very differently.
 * We also cache dE/dx per track per event (identical output, ~11x faster
 * in O+O, 3.7x in pp). Contact the Collect authors for the patch.
 * The README_*.md files named in the comments are the authors' local notes.
 * ---------------------------------------------------------------------------
 *
 * TpcOnlyTracks (5th argument, default false):
 *   false: DEFAULT. Fully reconstructed Si+TPC production tracks and
 *      vertices (SvtxTrackMap/SvtxVertexMap from DST_TRKR_TRACKS). V0 decay
 *      radius reach ~3-4 cm (daughters need MVTX hits).
 *   true: TPC-only tracking, as in M. Mitrankova's StrangeBaryonRatios
 *      TPC-only macro. Only DST_TRKR_SEED is read: the Si-TPC matched seeds
 *      (SvtxTrackSeedContainer, matched and unmatched TPC seeds; copies with
 *      the same TPC seed and crossing removed first, TpcOnlySeedDedup) are fitted
 *      with PHActsTrkFitter forceTpcOnlyFit (no silicon clusters; a matched
 *      seed keeps the crossing of its silicon seed), PHTrackCleaner keeps one
 *      track per TPC seed, and vertices are found from these tracks
 *      (PHSimpleVertexFinder). Tracks and vertices go to the default
 *      SvtxTrackMap/SvtxVertexMap (PHTrackCleaner only works on SvtxTrackMap),
 *      which KFP (useTPConlyTracks) and Collect (setTpcOnlyTracks) read. Extends
 *      the V0 decay radius reach beyond 30 cm. Output file names get
 *      "_tpconly". Needs coresoftware PR 4505 (TPC-seed crossing in the
 *      fitter, PHActsVertexPropagator::setVertexMapName): until it is in a
 *      release, run with a build of it first in LD_LIBRARY_PATH and
 *      ROOT_INCLUDE_PATH. The macro stops if it isn't. ~10x slower.
 *      TPC distortion corrections are switched off in this mode (see
 *      the G4TPC settings below).
 * KFP cut set: chosen from TpcOnlyTracks and the input path (run3pp /
 * run3oo), printed as "CUT MODE" - see applyCutSet() below.
 *
 * Fun4All_PolySeedsAndTracks_ana585.C (2026-11-20): ana585 copy of
 * Fun4All_PolySeedingNoCalo_ana581.C for ana585_2026p006_v001 DSTs, run
 * under ana.585 with KFP (re-based on 5a5daf145) + Collect from
 * ~/install_ana585, global tag 2026p006.
 *
 * The one real change: ana585 DST_TRKR_TRACKS files are slim - they hold
 * only GL1/Sync/EventHeader + SvtxTrackMap/SvtxVertexMap. The clusters
 * (TRKR_CLUSTER_SEED) and the three seed containers, which KFP's seed-id
 * fallback and Collect's cluster variables need, are only in
 * DST_TRKR_SEED (README_ana585.md). So this macro reads BOTH, with two
 * Fun4AllDstInputManagers, and Fun4All rebuilds each event from its two
 * parts by syncing on the DST#Sync object (run/segment/event). Events that
 * are only in one of the two streams (e.g. 998 SEED vs 990 TRACKS events
 * in a segment) are skipped by the sync manager.
 *
 * Input is the same as before: one DST_TRKR_TRACKS .root, or a chunk list
 * of them from one run (check_ana585_dsts.sh only puts segments with both
 * files in its lists). Each SEED partner is found by name
 * (DST_TRKR_TRACKS -> DST_TRKR_SEED, in path and filename); a missing
 * partner is a fatal error, so a job never runs on half its input.
 *
 * The comments below from the ana581/ana573 macros still apply, except
 * that the TRACKS DST no longer carries the clusters/seeds (now SEED).
 *
 * ana581 copy (2026-10-30) of Fun4All_PolySeedingNoCalo_ana578.C, for
 * ana581_2026p005_v001 DSTs: run under the ana.581 release with KFP + Collect
 * from ~/install_ana581 (run_PolySeedingNoCalo_ana581.sh), global tag
 * 2026p005. Otherwise identical; the ana573 comments below still apply.
 *
 * ana573_2026p003_v001, DST_TRKR_TRACKS version: reads the production's own
 * fitted tracks + vertices (SvtxTrackMap/SvtxVertexMap, already propagated
 * to the vertex - checked 2026-09-26 on 79515 seg 0: 79% of tracks sit
 * within 1 mm of their vertex) and runs only KFParticle KS/LA/AL and
 * Collect on top. No PHActsTrkFitter / PHTrackCleaner / PHSimpleVertexFinder
 * / PHActsVertexPropagator of our own - so track and vertex settings are the
 * production's, not ours. Sibling of Fun4All_PolySeeding_ana573seeds.C (seed DST
 * + our own fit).
 *
 * The TRACKS DST also carries TRKR_CLUSTER_SEED and the three seed
 * containers, so Collect's cluster-based variables (dE/dx, siclukey,
 * tpcsector...) still work (Collect falls back to TRKR_CLUSTER_SEED).
 *
 * Input is one DST_TRKR_TRACKS .root path, or a list of them from ONE run
 * (20-segment chunks for production). Run and segments come from the
 * filenames.
 *
 * NoCalo variant (2026-10-16) of Fun4All_PolySeeding_ana573.C: reads the
 * TRACKS DST only. No DST_CALOFITTING input, no DST_GEO/Process_Calo_Calib,
 * CaloValid, MbdReco, ZdcReco or CaloProjection, and Collect's etot*
 * branches are not booked (setAddCaloSums(false)). Collect's calo-geometry
 * check in InitRun just reports no calo and carries on. GL1RAWHIT (trigVec,
 * bco) is in the TRACKS DST itself, so it is unaffected. Track/v0 content
 * should be identical to the calo macro's.
 */

// GlobalVariables.C has to be first, an empty line afterwards
// protects its position against reshuffling by clang-format
#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <QA.C>
#include <Trkr_Clustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>


#include <tpccalib/PHTpcResiduals.h>

#include <trackingqa/SiliconSeedsQA.h>
#include <trackingqa/TpcSeedsQA.h>
#include <trackingqa/TpcSiliconQA.h>

#include <trackingdiagnostics/TrackResiduals.h>
#include <trackingdiagnostics/TrkrNtuplizer.h>


#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <collect/Collect.h>
#include <collect/TpcOnlySeedDedup.h>
#include <collect/TrackVertexAssocFix.h>

#include <trackreco/PHActsTrkFitter.h>
#include <trackreco/PHActsVertexPropagator.h>
#include <trackreco/PHSimpleVertexFinder.h>
#include <trackreco/PHTrackCleaner.h>
#include <trackreco/PHTpcDeltaZCorrection.h>

#include <TInterpreter.h>
#include <TNamed.h>

#include <metadata/MetaDataTree.h>

#include <TFile.h>
#include <TTree.h>

#include <cctype>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>

#include <stdio.h>
#include <fstream>
#include <map>
#include <vector>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <filesystem>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libTrackingDiagnostics.so)
R__LOAD_LIBRARY(libtrackingqa.so)
R__LOAD_LIBRARY(libkfparticle_sphenix.so)
R__LOAD_LIBRARY(libcollect.so)
R__LOAD_LIBRARY(libmetadata.so)
R__LOAD_LIBRARY(libtrack_reco.so)
R__LOAD_LIBRARY(libtpctrackreco.so)

namespace
{
  // tracksInput is either one DST_TRKR_TRACKS .root path, or a text file
  // listing several (one per line) - e.g. a 20-segment chunk written by
  // check_ana573_dsts.sh. Returns the .root paths.
  std::vector<std::string> tracksFiles(const std::string &tracksInput)
  {
    std::vector<std::string> out;
    if (tracksInput.size() > 5 && tracksInput.substr(tracksInput.size() - 5) == ".root")
    {
      out.push_back(tracksInput);
      return out;
    }
    std::ifstream fl(tracksInput);
    std::string path;
    while (std::getline(fl, path))
    {
      if (!path.empty()) out.push_back(path);
    }
    return out;
  }

  // DST_TRKR_SEED partner of a DST_TRKR_TRACKS path: same run/segment,
  // "DST_TRKR_TRACKS" -> "DST_TRKR_SEED" in both the directory and the
  // filename. Empty string if the result is not an existing file.
  std::string seedPartner(const std::string &tracksPath)
  {
    std::string p = tracksPath;
    const std::string from = "DST_TRKR_TRACKS";
    const std::string to = "DST_TRKR_SEED";
    size_t pos = 0;
    int n = 0;
    while ((pos = p.find(from, pos)) != std::string::npos)
    {
      p.replace(pos, from.size(), to);
      pos += to.size();
      ++n;
    }
    if (n == 0 || !std::filesystem::exists(p)) return "";
    return p;
  }

  // KFP cut sets (2026-12-06), applied on top of the baseline set in the
  // macro. species: 0 KS, 1 LA, 2 AL. The pp Si+TPC set (S/sqrt(N) optimum on
  // ana591 run 81585, 2026-12-13; ana581 e-cuts before) stays in the UseEcuts
  // blocks of the macro. Derivation names in the authors' notes: OO_SiTPC =
  // "oo1", pp_TPConly = "tpcppE", OO_TPConly = "tpcoo1", pp_SiTPC = "pp591".
  //   OO_SiTPC   : O+O, Si+TPC tracks. S/sqrt(N) optimum, incl. the preselection
  //                it was evaluated with (KS pair DCA <= 0.1, vertex chi2/nDoF <= 30)
  //   pp_TPConly : pp, TPC-only tracks. Efficiency first ("e-cuts"): stacked
  //                efficiency 0.93 (KS) / ~1.0 (LA) / 0.95 (AL) vs DIRA >= 0.97
  //   OO_TPConly : O+O, TPC-only tracks. S/sqrt(N) optimum (no e-cut set
  //                exists for O+O TPC-only: no narrow peak at loose cuts)
  // setMinTPChits counts TPC fit states; the offline cut was on TPC seed
  // clusters (26 = offline ">= 25.5").
  // Upper transverse decay length of the TPC-only sets. Was 30 cm, which cut
  // the TPC-only K0S off sharply at 30 cm (pp 79513, ana585). 80 cm = outer
  // edge of the TPC; in practice the daughters' TPC hit floor limits the reach
  // first.
  const float maxDecayLengthXY_TPConly = 80.;
  // Same for the Si+TPC sets (pp_SiTPC e-cut blocks, OO_SiTPC). Was 30 cm.
  // Daughters need MVTX >= 2 and INTT >= 1 hits; the outer MVTX layer is at
  // ~4 cm, so real V0s end at ~3-4 cm and candidates further out are fakes.
  const float maxDecayLengthXY_SiTPC = 5.;
  void applyCutSet(KFParticle_sPHENIX *k, const std::string &set, int species)
  {
    const bool ks = (species == 0);
    if (set == "OO_SiTPC")
    {
      k->setDecayLengthRange_XY(0, maxDecayLengthXY_SiTPC);
      k->setMaximumVertexchi2nDOF(30);
      if (ks)
      {
        k->setMinDIRA(0.98);
        k->setDecayLengthRange(0.08, FLT_MAX);
        k->setMotherPV_DCA(0.065);
        k->setMaximumTrackchi2nDOF(8);
        k->setMaximumDaughterDCA(0.1);
        k->setMinimumTrackPV_DCA_StdDev(36);
        k->setMinimumTrackPV_DCA(0.025);
      }
      else
      {
        k->setMinDIRA(0.996);
        k->setMotherPV_DCA(0.08);
        k->setMaximumTrackchi2nDOF(6.5);
        k->setMaximumDaughterDCA(0.02);
        k->setMinimumTrackPV_DCA_StdDev(24);
        k->setMinimumTrackPV_DCA(0.022);
      }
    }
    else if (set == "pp_TPConly")
    {
      k->setMinDIRA(0.97);
      if (ks)
      {
        k->setDecayLengthRange_XY(0.5, maxDecayLengthXY_TPConly);
        k->setMotherPV_DCA(2.6);
        k->setMaximumTrackchi2nDOF(9);
        k->setMaximumDaughterDCA(0.4);
        k->setMinimumTrackPT(0.11);
        k->setMinimumTrackPV_DCA(0.1);
        k->setMaximumVertexchi2nDOF(50);
      }
      else
      {
        k->setDecayLengthRange_XY(1.2, maxDecayLengthXY_TPConly);
        k->setMaximumTrackchi2nDOF(40);
        k->setMinimumTrackPT(0.14);
      }
    }
    else if (set == "OO_TPConly")
    {
      k->setMinTPChits(26);
      if (ks)
      {
        k->setMinDIRA(0.98);
        k->setDecayLengthRange_XY(2.5, maxDecayLengthXY_TPConly);
        k->setMotherPV_DCA(1.0);
        k->setMaximumTrackchi2nDOF(9);
        k->setMaximumDaughterDCA(0.3);
        k->setMinimumTrackPT(0.17);
        k->setMinimumTrackPV_DCA_StdDev(40);
        k->setMinimumTrackPV_DCA(1.5);
      }
      else
      {
        k->setMinDIRA(0.988);
        k->setDecayLengthRange_XY(4, maxDecayLengthXY_TPConly);
        k->setMotherPV_DCA(1.0);
        k->setMaximumTrackchi2nDOF(20);
        k->setMaximumDaughterDCA(0.2);
        k->setMinimumTrackPT(0.14);
        k->setMinimumTrackPV_DCA_StdDev(20);
        k->setMinimumTrackPV_DCA(1.0);
        k->setMaximumVertexchi2nDOF(30);
      }
    }
  }
}

void Fun4All_PolySeedsAndTracks_ana585(
    // one DST_TRKR_TRACKS .root, or a list of them (all from ONE run)
    const std::string &tracksInput = "/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana585_2026p006_v001/DST_TRKR_TRACKS/81609/DST_TRKR_TRACKS_run3pp_ana585_2026p006_v001-00081609-00000.root",
    const int nEvents = -1,
    const std::string &outDir = "root/",
    // write the standalone outputKFParticle{KS,LA,AL}_*.root trees too
    // (false for pp production; true for the first O+O passes, where the
    // KFP cuts still have to be set - 2026-12-04)
    const bool SaveKFPRootfiles = false,
    // false (default): Si+TPC production tracks; true: TPC-only tracking
    // (all TPC seeds, own vertices; V0s beyond 30 cm) - see top
    const bool TpcOnlyTracks = false)
{
  const std::vector<std::string> tracksDsts = tracksFiles(tracksInput);
  if (tracksDsts.empty())
  {
    std::cout << "ERROR: no DST_TRKR_TRACKS files in " << tracksInput << std::endl;
    gSystem->Exit(1);
  }
  // run/segment of the first file label the job and its output; Collect's
  // "segment" branch is set per event from the file actually being read.
  const auto [runnumber, segment] = Fun4AllUtils::GetRunSegment(tracksDsts.front());
  const int lastSegment = Fun4AllUtils::GetRunSegment(tracksDsts.back()).second;
  const std::string segLabel = (tracksDsts.size() == 1) ? std::to_string(segment)
                                                        : std::to_string(segment) + "-" + std::to_string(lastSegment);

  // every file must be from the same run (one job = one run, one set of
  // run-dependent calibrations)
  for (const std::string &f : tracksDsts)
  {
    const int run = Fun4AllUtils::GetRunSegment(f).first;
    if (run != runnumber)
    {
      std::cout << "ERROR: " << f << " is run " << run << ", not " << runnumber
                << " - a job must not mix runs" << std::endl;
      gSystem->Exit(1);
    }
  }
  // every TRACKS file needs its SEED partner (clusters + seeds)
  std::vector<std::string> seedDsts;
  for (const std::string &f : tracksDsts)
  {
    const std::string sp = seedPartner(f);
    if (sp.empty())
    {
      std::cout << "ERROR: no DST_TRKR_SEED partner for " << f << std::endl;
      gSystem->Exit(1);
    }
    seedDsts.push_back(sp);
  }
  std::cout << "run " << runnumber << ": " << tracksDsts.size() << " SEED+TRACKS segment pair(s) " << segLabel
            << ", no calo" << std::endl;

  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);

  Enable::CDB = true;
  // see Fun4All_TrackSeeding.C for why this doesn't need to match the input
  // productions' own tags - CDB payloads are looked up by run-number
  // timestamp regardless of which tag's schema version is requested.
  rc->set_StringFlag("CDB_GLOBALTAG", "2026p006");  // ana585's own tag (ana581 used 2026p005)
  rc->set_uint64Flag("TIMESTAMP", runnumber);
  std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");

  TpcReadoutInit(runnumber);
  std::cout << " run: " << runnumber
            << " samples: " << TRACKING::reco_tpc_maxtime_sample
            << " pre: " << TRACKING::reco_tpc_time_presample
            << " vdrift: " << G4TPC::tpc_drift_velocity_reco
            << std::endl;

  // Separate directory from Fun4All_TrackSeeding.C's "myKShortReco/":
  // that macro's job "segment" is just a sequential condor $(process)
  // label (0-19), while this one's "segment" is the real cluster-
  // equivalent segment number - they collide at label 0, and mixing the
  // two pipelines' output in one directory would make them impossible
  // to tell apart anyway.
  // output-name tag (see top)
  const std::string modeTag = TpcOnlyTracks ? "_tpconly" : "";
  // track and vertex maps that KFP and Collect read: the default names in both
  // modes (TpcOnlyTracks: our own fit fills them; DST_TRKR_TRACKS is not read)
  const std::string trackMapName = "SvtxTrackMap";
  const std::string vertexMapName = "SvtxVertexMap";
  std::cout << "TpcOnlyTracks = " << TpcOnlyTracks << " (track map " << trackMapName << ", vertex map " << vertexMapName << ")" << std::endl;
  std::string outputRecoDir = outDir + "inReconstruction/";
  std::string outputRecoFile_ks = outputRecoDir + "outputKFParticleKS" + modeTag + "_" + std::to_string(runnumber) + "_" + segLabel + ".root";
  std::string outputRecoFile_la = outputRecoDir + "outputKFParticleLA" + modeTag + "_" + std::to_string(runnumber) + "_" + segLabel + ".root";
  std::string outputRecoFile_al = outputRecoDir + "outputKFParticleAL" + modeTag + "_" + std::to_string(runnumber) + "_" + segLabel + ".root";

  std::string makeMainDirectory = "mkdir -p " + outDir;
  system(makeMainDirectory.c_str());
  std::string makeDirectory = "mkdir -p " + outputRecoDir;
  system(makeDirectory.c_str());

  G4TRACKING::SC_CALIBMODE = false;
  TRACKING::streaming_mode = true;

  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;

  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);

  Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);

  G4TPC::REJECT_LASER_EVENTS=true;
  // TPC distortion corrections (module edge, static, average). Si+TPC: on, as
  // in the production fit of the DST_TRKR_TRACKS tracks (Collect's TPC cluster
  // positions then match it). TpcOnlyTracks: off for our own TPC-only fit,
  // following M. Mitrankova (StrangeBaryonRatios): the distortions are already
  // accounted for in the maps used upstream, so enabling them again here would
  // correct twice.
  const bool applyTpcDistortionCorrections = !TpcOnlyTracks;
  std::cout << "TPC distortion corrections: " << (applyTpcDistortionCorrections ? "ON" : "OFF") << std::endl;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = applyTpcDistortionCorrections;

  G4TPC::ENABLE_STATIC_CORRECTIONS = applyTpcDistortionCorrections;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;

  G4TPC::ENABLE_AVERAGE_CORRECTIONS = applyTpcDistortionCorrections;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

  G4MAGNET::magfield_rescale = 1;
  TrackingInit();

  // Two DST streams, synced event by event on DST#Sync (run/segment/event)
  // by Fun4All. Collect takes its per-event segment from the TRACKS manager.
  // Tested 2026-11-20 on 81609 segs 0-1 (README_ana585.md): every TRACKS
  // event is processed, the 8 SEED-only events per segment (TRACKS has 990-
  // 992 of SEED's 998-1000) are skipped, the segment boundary is clean, and
  // registering SEED first gives an identical Collect tree - order does not
  // matter.
  // TpcOnlyTracks: only the SEED stream is registered, so all its events are
  // processed (the ~8 per segment that DST_TRKR_TRACKS lacks included).
  auto *tracksin = new Fun4AllDstInputManager("TracksInputManager");
  for (const std::string &f : tracksDsts)
  {
    tracksin->AddFile(f);
  }
  auto *seedin = new Fun4AllDstInputManager("SeedInputManager");
  for (const std::string &f : seedDsts)
  {
    seedin->AddFile(f);
  }
  // TpcOnlyTracks: SEED only - its GL1/EventHeader/Sync, clusters and seeds are
  // all the TPC-only chain needs, and the production SvtxTrackMap/SvtxVertexMap
  // must not occupy the default nodes our own fit writes.
  if (!TpcOnlyTracks) se->registerInputManager(tracksin);
  se->registerInputManager(seedin);

  //run KFParticle
  // ReqXing0 is also used by Collect, registered further below.
  const bool ReqXing0 = false;
  // UseEcuts: false = baseline DIRA only (cut-derivation samples) -
  // everything else left open for downstream cut-tuning.
  // true = additionally apply the pp Si+TPC cuts per species (ana591 run
  // 81585 S/sqrt(N) optimum, 2026-12-13; ana581 e-cuts before) directly at
  // KFParticle_sPHENIX reconstruction time, layered on top of the
  // DIRA>=0.99 baseline below. Not a macro parameter (need not be settable externally per
  // author request 2026-09-18) - edit this line directly to switch modes.
  // 2026-12-05: chosen from the input path, so pp and O+O jobs can run at the
  // same time from this one file and pp data never gets O+O cuts (or vice
  // versa) - the first O+O pass went out with pp e-cuts:
  //   run3pp: UseEcuts = true,  baseline DIRA 0.99 (= pp wave 1, ana581 e-cuts)
  //   run3oo: UseEcuts = false, baseline DIRA 0.98 (= the ana585oo passes;
  //           O+O cut sets added 2026-12-06, see below)
  // Anything else is a fatal error.
  const bool isOO = tracksDsts.front().find("run3oo") != std::string::npos;
  const bool isPP = tracksDsts.front().find("run3pp") != std::string::npos;
  if (isOO == isPP)
  {
    std::cout << "ERROR: cannot tell pp from O+O from the input path " << tracksDsts.front() << std::endl;
    gSystem->Exit(1);
  }
  // TPC-only tracks: baseline DIRA 0.97 (TPC-only pointing is worse). The
  // pp e-cuts were derived on silicon tracks (~50 um pointing) and remove
  // almost every TPC-only V0, so TPC-only tracks have their own sets.
  // Cut set per (system, tracks), 2026-12-06 (applyCutSet above):
  //   pp  + Si+TPC  : pp_SiTPC   (UseEcuts blocks, ana591 cuts 2026-12-13), baseline DIRA 0.99
  //   O+O + Si+TPC  : OO_SiTPC,   baseline DIRA 0.98
  //   pp  + TPC-only: pp_TPConly, baseline DIRA 0.97
  //   O+O + TPC-only: OO_TPConly, baseline DIRA 0.97
  // ApplyCutSets = false: baseline DIRA only, everything else open (cut-
  // derivation samples). Not a macro argument (author request 2026-09-18):
  // edit this line to switch.
  const bool ApplyCutSets = true;
  std::string cutSet = "baseline";
  if (ApplyCutSets)
  {
    if (!TpcOnlyTracks) cutSet = isPP ? "pp_SiTPC" : "OO_SiTPC";
    else cutSet = isPP ? "pp_TPConly" : "OO_TPConly";
  }
  const bool UseEcuts = (cutSet == "pp_SiTPC");
  const double baselineDIRA = TpcOnlyTracks ? 0.97 : (isPP ? 0.99 : 0.98);
  std::cout << "CUT MODE: " << (isPP ? "pp (run3pp)" : "O+O (run3oo)") << ", TpcOnlyTracks " << TpcOnlyTracks
            << ", cut set " << cutSet << ", baseline DIRA " << baselineDIRA << std::endl;

  // Output name tag, also from the input file name (2026-12-14): production
  // tag ana<NNN> + pp/oo (+ _tpconly, _xing0), e.g. ana591pp, ana591oo_tpconly.
  // Collect file: Collect_<tag>_<run>_<segments>.root.
  std::string anaTag = "anaUnknown";
  {
    const std::string &first = tracksDsts.front();
    const std::string base = first.substr(first.find_last_of('/') + 1);
    const size_t p = base.find("_ana");
    size_t e = (p == std::string::npos) ? 0 : p + 4;
    while (p != std::string::npos && e < base.size() && std::isdigit(static_cast<unsigned char>(base[e]))) ++e;
    if (p != std::string::npos && e > p + 4) anaTag = base.substr(p + 1, e - p - 1);
    else std::cout << "WARNING: no _ana<NNN>_ production tag in " << base << ", output tag uses " << anaTag << std::endl;
  }
  const std::string outTag = anaTag + (isPP ? "pp" : "oo") + modeTag + (ReqXing0 ? "_xing0" : "");
  std::cout << "OUTPUT TAG: " << outTag << std::endl;
  // No setAddTowersToTrackTree() here: the tower grids need calo input,
  // which this macro doesn't read (see Fun4All_PolySeeding_ana573.C).

  // GlobalVertexReco: Si+TPC only. KFP runs with dontUseGlobalVertex and
  // Collect does not read GlobalVertexMap; in TPC-only mode the vertices are
  // only made further below (as in M. Mitrankova's macro, no Global_Reco).
  if (!TpcOnlyTracks) Global_Reco();



  // TPC-only tracking (TpcOnlyTracks), library modules only, as in
  // M. Mitrankova's StrangeBaryonRatios TPC-only macro (2026-12-07). Needs
  // coresoftware PR 4505 (checked below).
  if (TpcOnlyTracks)
  {
    const std::string clusterNode = "TRKR_CLUSTER_SEED";  // clusters live in DST_TRKR_SEED
    // the production Si-TPC matching output: matched seeds plus the unmatched
    // TPC seeds (no silicon seed); a TPC seed matched to several silicon seeds
    // appears once per match (PHTrackCleaner below keeps one)
    const std::string seedMapName = "SvtxTrackSeedContainer";

    // as in Tracking_Reco_TrackFit_run2pp(): not stored in the SEED DST
    auto *deltazcorr = new PHTpcDeltaZCorrection("PHTpcDeltaZCorrectionTpcOnly");
    deltazcorr->Verbosity(0);
    deltazcorr->setTrkrClusterContainerName(clusterNode);
    se->registerSubsystem(deltazcorr);

    // A TPC seed matched to several silicon seeds appears once per match. The
    // TPC-only fit uses only the TPC seed and the crossing, so copies with the
    // same TPC seed and crossing give the same track, and PHTrackCleaner keeps
    // at most one: erase them before the fit. Same tracks, vertices and V0s
    // (checked event by event); the fit is ~3x (pp) to ~8x (O+O) faster.
    auto *dedup = new TpcOnlySeedDedup("TpcOnlySeedDedup");
    dedup->setSeedMapName(seedMapName);
    se->registerSubsystem(dedup);

    // production fit settings (Tracking_Reco_TrackFit_run2pp) +
    // forceTpcOnlyFit: start point and direction from the TPC seed, only TPC
    // source links. A matched seed keeps the crossing of its silicon (INTT)
    // seed; with no silicon seed, PR 4505 takes the crossing from the TPC seed
    // (otherwise 0) and corrects the start z for it.
    auto *fit = new PHActsTrkFitter("PHActsTrkFitterTpcOnly");
    fit->Verbosity(0);
    fit->commissioning(G4TRACKING::use_alignment);
    fit->setTrkrClusterContainerName(clusterNode);
    fit->set_svtx_seed_map_name(seedMapName);
    fit->fitSiliconMMs(false);
    fit->setUseMicromegas(false);
    fit->forceTpcOnlyFit(true);
    fit->set_pp_mode(TRACKING::streaming_mode);
    fit->set_use_clustermover(true);
    fit->useActsEvaluator(false);
    fit->useOutlierFinder(false);
    fit->setFieldMap(G4MAGNET::magfield_tracking);
    fit->set_track_map_name(trackMapName);
    se->registerSubsystem(fit);

    // duplicate removal (works on "SvtxTrackMap" only, name hard-coded): in pp
    // mode one track per TPC seed - the Si-matched one with the best chi2/ndf -
    // unmatched tracks kept, chi2/ndf > 2 x quality_cut (default 150) dropped
    auto *cleaner = new PHTrackCleaner("PHTrackCleanerTpcOnly");
    cleaner->Verbosity(0);
    cleaner->set_pp_mode(TRACKING::streaming_mode);
    se->registerSubsystem(cleaner);

    // vertices from the TPC-only tracks (settings from Mariia Mitrankova,
    // 2026-12-05). In pp mode the finder skips crossing-0 tracks with no
    // silicon seed (library behaviour).
    auto *finder = new PHSimpleVertexFinder("PHSimpleVertexFinderTpcOnly");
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
    finder->setTrkrClusterContainerName(clusterNode);
    finder->setTrackMapName(trackMapName);
    finder->setVertexMapName(vertexMapName);
    se->registerSubsystem(finder);

    auto *prop = new PHActsVertexPropagator("PHActsVertexPropagatorTpcOnly");
    prop->Verbosity(0);
    prop->fieldMap(G4MAGNET::magfield_tracking);
    prop->setTrackMapName(trackMapName);
    // setVertexMapName() comes with PR 4505. Called through the interpreter
    // so that the default mode still runs with the release headers; if the setter
    // is missing, the PR build isn't in ROOT_INCLUDE_PATH -> stop.
    int perr = 0;
    gInterpreter->ProcessLine(Form("((PHActsVertexPropagator*)%p)->setVertexMapName(\"%s\");", (void *) prop, vertexMapName.c_str()), (TInterpreter::EErrorCode *) &perr);
    const std::string trkLib = gSystem->DynamicPathName("libtrack_reco.so", true) ? gSystem->DynamicPathName("libtrack_reco.so", true) : "";
    std::cout << "TpcOnlyTracks: libtrack_reco = " << trkLib << std::endl;
    // perr != 0: the setter isn't in the headers -> not a PR 4505 build
    if (perr != 0)
    {
      std::cout << "ERROR: TpcOnlyTracks needs coresoftware PR 4505 (or a release that has it): put a build of it first in"
                << " LD_LIBRARY_PATH and ROOT_INCLUDE_PATH" << std::endl;
      gSystem->Exit(1);
    }
    se->registerSubsystem(prop);
  }

  // Vertex ids of tracks not used in a vertex fit. PHSimpleVertexFinder gives
  // every such track in a crossing the id of a vertex of that crossing, at any
  // distance in z and not always the nearest one (it stores the signed dz).
  // GlobalVertexReco (Si+TPC, above) then gives tracks still without one the id
  // of a vertex of any crossing. Collect's primary flag, vtxntr and
  // hottest-vertex choice read these ids. TrackVertexAssocFix gives every track
  // that no vertex lists the nearest vertex of its crossing within 1.5 cm in z,
  // or none; tracks a vertex lists are not changed. KFP does not read the track
  // vertex id. Workaround until the vertex finder is replaced.
  // PropagateFixedTracks: also move the stored track states to the new vertex
  // (they stay at the closest approach to the old one; < 1 cm in z).
  const bool FixLeftoverVertexIds = true;
  const bool PropagateFixedTracks = false;
  if (FixLeftoverVertexIds)
  {
    auto *vtxfix = new TrackVertexAssocFix();
    vtxfix->setTrackMapName(trackMapName);
    vtxfix->setVertexMapName(vertexMapName);
    vtxfix->setMaxDz(1.5);
    se->registerSubsystem(vtxfix);
    if (PropagateFixedTracks)
    {
      auto *fixprop = new PHActsVertexPropagator("PHActsVertexPropagatorVertexFix");
      fixprop->Verbosity(0);
      fixprop->fieldMap(G4MAGNET::magfield_tracking);
      fixprop->setTrackMapName(trackMapName);  // vertex map: default SvtxVertexMap
      se->registerSubsystem(fixprop);
    }
  }

  //KFParticle setup - K0_S, Lambda, AntiLambda
  // Same cuts as Fun4All_TrackSeeding.C - see README_myFastDecayReco.md and
  // the "// intermediate retighten" / "// loosened" comments there for the
  // full history of these values.
  const bool KFPconstrainToPrimaryVertex = true;
  const bool KFPlooseMassCut = true;
  // Analysis now runs exclusively off Collect's own trees (which carry plenty
  // of KFP cut variables in the v0 branches already) - the standalone
  // outputKFParticle{KS,LA,AL}_*.root files aren't used anymore (2026-09-19).
  // saveOutput(false) stops KFParticle_sPHENIX writing them to disk at all
  // (saveDST() below is separate - that's what feeds Collect via the DST node
  // maps, and stays on regardless). Flip this back to true if a future need
  // for the standalone per-species files comes up.
  // SaveKFPRootfiles is now a macro argument (default false; 2026-12-04).
  std::cout << "SaveKFPRootfiles = " << SaveKFPRootfiles << std::endl;

  KFParticle_sPHENIX *kfparticle_ks = new KFParticle_sPHENIX("myKShortRecoKS");
  kfparticle_ks->Verbosity(0);
  kfparticle_ks->setDecayDescriptor("K_S0 -> pi^+ pi^-");
  kfparticle_ks->setContainerName("KFPrecoKS");
  kfparticle_ks->saveDST();  // the DST containers only feed Collect
  kfparticle_ks->saveOutput(SaveKFPRootfiles);
  kfparticle_ks->setOutputName(outputRecoFile_ks);
  kfparticle_ks->magFieldFile("FIELDMAP_TRACKING");
  kfparticle_ks->getAllPVInfo(false);
  kfparticle_ks->allowZeroMassTracks(false);  // 2026-09-10: confirmed real, independent purity gain for LA/AL (clueless survey); applied to KS too for consistency
  kfparticle_ks->getDetectorInfo(true);
  kfparticle_ks->useFakePrimaryVertex(false);
  kfparticle_ks->dontUseGlobalVertex(true);
  kfparticle_ks->useMbdVertex(false);
  kfparticle_ks->setTrackMapNodeName(trackMapName);  // per TpcOnlyTracks (see top)
  kfparticle_ks->setVertexMapNodeName(vertexMapName);  // TpcOnlyTracks: filled by our own TPC-only vertexing
  kfparticle_ks->useTPConlyTracks(TpcOnlyTracks);  // TPC-only: daughters must have no silicon states
  kfparticle_ks->constrainToPrimaryVertex(KFPconstrainToPrimaryVertex);
  kfparticle_ks->bunchCrossingZeroOnly(ReqXing0);
  kfparticle_ks->requireBunchCrossingMatch(true);
  kfparticle_ks->requireTrackVertexBunchCrossingMatch(true);
  kfparticle_ks->use2Dmatching(false);

  // Production cut: DIRA>=0.99 only, everything else left open so the
  // written-out sample stays usable for downstream cut-tuning (explorecuts/
  // diagnosecuts/evalcombo) - see README_settingKFPcuts.md. usePID(true) as of 2026-09-18, as a
  // level-0/base cut for all 3 species: the earlier DIRA99_pid finding that
  // PID lowered KS purity was measured against a dE/dx PID cut that was
  // silently applying an expected-dE/dx table ~2x higher than this
  // production's real cluster-charge dE/dx (see README_localKFPchanges.md,
  // 2026-09-18 dE/dx scale hack entry) - that result doesn't hold now that
  // the scale is fixed, so re-testing with PID on for KS too.
  kfparticle_ks->setMinDIRA(baselineDIRA);  // 0.99 pp, 0.98 O+O, 0.97 TPC-only (see CUT MODE above)
  kfparticle_ks->setMinimumTrackPV_DCA(-1.);
  kfparticle_ks->usePID(true);
  kfparticle_ks->setPIDacceptFraction(0.4);
  kfparticle_ks->setMotherPV_DCA_StdDev(FLT_MAX);
  kfparticle_ks->setFlightDistancechi2(-1.);
  kfparticle_ks->setDecayLengthRange(0, FLT_MAX);
  kfparticle_ks->setDecayLengthRange_XY(0, FLT_MAX);
  kfparticle_ks->setDecayTimeRange(-1*FLT_MAX, FLT_MAX);
  kfparticle_ks->setMinMVTXhits(TpcOnlyTracks ? 0 : 2);  // TpcOnlyTracks: 0 (no silicon). MVTX>=2 (2026-10-30; was 3 = Pedro Nieto-Marin's cut). Same as Collect's nmvtmin, so V0 daughters and track rows share one floor; nmvtx is in the tree, so >=3 can still be cut at analysis level
  kfparticle_ks->setMinINTThits(TpcOnlyTracks ? 0 : 1);  // as MVTX
  kfparticle_ks->setMinTPChits(20);
  kfparticle_ks->setMinimumTrackPT(-1.);
  kfparticle_ks->setMaximumTrackPTchi2(FLT_MAX);
  kfparticle_ks->setMinimumTrackPV_DCA_StdDev(-1.);
  kfparticle_ks->setMinimumTrackPV_DCA_XY(-1.);
  kfparticle_ks->setMinimumTrackPV_DCA_StdDev_XY(-1.);
  kfparticle_ks->setMaximumTrackchi2nDOF(FLT_MAX);
  kfparticle_ks->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle_ks->setMaximumDaughterDCA(FLT_MAX);
  kfparticle_ks->setMaximumDaughterDCA_XY(FLT_MAX);
  kfparticle_ks->setMotherPT(0);
  kfparticle_ks->setMaximumMotherVertexVolume(FLT_MAX);
  if (UseEcuts){
    // pp Si+TPC cuts for ana591, derived 2026-12-13 from a DIRA>=0.99-only
    // sample of run 81585 (9000 segments, Nmvtx>=2) by maximizing the peak
    // significance S/sqrt(N) (coordinate ascent over the cuts below, signal
    // from a fixed-shape template fit), then rounding. Vs |PVz|<10 &&
    // decayLength_xy<=5 && nPrimaryVerticesOfBC==1 (the sample Corral keeps):
    // signal 0.98, purity 0.95, S/sqrt(N) 1144 (the ana581 cuts on the same
    // data: 0.93 / 0.97 / 1129). Only track PV_DCA_StdDev and the decay
    // length do real work; mother PV_DCA, track chi2/nDoF, pair DCA and
    // vertex chi2/nDoF are the loose limits the optimization started from.
    // PV_DCA_StdDev = the tree's track_N_PV_DCA_sig (KFP uses only PVs in the
    // track's crossing, so for nvtxXing==1 it is the own-vertex value).
    // Derived at high rate (81585); not checked on the low-rate golden runs.
    kfparticle_ks->setMinDIRA(0.99);
    kfparticle_ks->setDecayLengthRange(0.06, FLT_MAX);
    kfparticle_ks->setDecayLengthRange_XY(0, maxDecayLengthXY_SiTPC);
    kfparticle_ks->setMotherPV_DCA(0.5);
    kfparticle_ks->setMaximumTrackchi2nDOF(60);
    kfparticle_ks->setMaximumDaughterDCA(0.1);
    kfparticle_ks->setMaximumVertexchi2nDOF(30);
    kfparticle_ks->setMinimumTrackPV_DCA_StdDev(12);
  }
  applyCutSet(kfparticle_ks, cutSet, 0);  // O+O and TPC-only sets (2026-12-06)

  if (KFPlooseMassCut)
  {
    kfparticle_ks->setMinimumMass(0.4);
    kfparticle_ks->setMaximumMass(0.6);
  }
  else
  {
    kfparticle_ks->setMinimumMass(0.47);
    kfparticle_ks->setMaximumMass(0.51);
  }
  se->registerSubsystem(kfparticle_ks);

  KFParticle_sPHENIX *kfparticle_la = new KFParticle_sPHENIX("myKShortRecoLA");
  kfparticle_la->Verbosity(0);
  kfparticle_la->setDecayDescriptor("Lambda0 -> proton^+ pi^-");
  kfparticle_la->setContainerName("KFPrecoLA");
  kfparticle_la->saveDST();  // the DST containers only feed Collect
  kfparticle_la->saveOutput(SaveKFPRootfiles);
  kfparticle_la->setOutputName(outputRecoFile_la);
  kfparticle_la->magFieldFile("FIELDMAP_TRACKING");
  kfparticle_la->getAllPVInfo(false);
  kfparticle_la->allowZeroMassTracks(false);  // 2026-09-10: confirmed real purity gain, uncorrelated with hit-count/chi2 quality metrics already ruled out (clueless survey follow-up)
  kfparticle_la->getDetectorInfo(true);
  kfparticle_la->useFakePrimaryVertex(false);
  kfparticle_la->dontUseGlobalVertex(true);
  kfparticle_la->useMbdVertex(false);
  kfparticle_la->setTrackMapNodeName(trackMapName);  // per TpcOnlyTracks (see top)
  kfparticle_la->setVertexMapNodeName(vertexMapName);  // TpcOnlyTracks: filled by our own TPC-only vertexing
  kfparticle_la->useTPConlyTracks(TpcOnlyTracks);  // TPC-only: daughters must have no silicon states
  kfparticle_la->constrainToPrimaryVertex(KFPconstrainToPrimaryVertex);
  kfparticle_la->bunchCrossingZeroOnly(ReqXing0);
  kfparticle_la->requireBunchCrossingMatch(true);
  kfparticle_la->requireTrackVertexBunchCrossingMatch(true);
  kfparticle_la->use2Dmatching(false);

  // Production cut: DIRA>=0.99 only, everything else left open - see the
  // KS block above for why. usePID stays true - no-PID Lambda purity was
  // very poor (README_settingKFPcuts.md), not something this is meant to
  // re-derive.
  kfparticle_la->setMinDIRA(baselineDIRA);
  kfparticle_la->setMinimumTrackPV_DCA(-1.);
  kfparticle_la->usePID(true);
  kfparticle_la->setPIDacceptFraction(0.4);
  kfparticle_la->setMotherPV_DCA(FLT_MAX);
  kfparticle_la->setMotherPV_DCA_StdDev(FLT_MAX);
  kfparticle_la->setFlightDistancechi2(-1.);
  kfparticle_la->setDecayLengthRange(0, FLT_MAX);
  kfparticle_la->setDecayLengthRange_XY(0, FLT_MAX);
  kfparticle_la->setDecayTimeRange(-1*FLT_MAX, FLT_MAX);
  kfparticle_la->setMinMVTXhits(TpcOnlyTracks ? 0 : 2);  // TpcOnlyTracks: 0 (no silicon). MVTX>=2 (2026-10-30; was 3 = Pedro Nieto-Marin's cut). Same as Collect's nmvtmin, so V0 daughters and track rows share one floor; nmvtx is in the tree, so >=3 can still be cut at analysis level
  kfparticle_la->setMinINTThits(TpcOnlyTracks ? 0 : 1);  // as MVTX
  kfparticle_la->setMinTPChits(20);
  kfparticle_la->setMinimumTrackPT(-1.);
  kfparticle_la->setMaximumTrackPTchi2(FLT_MAX);
  kfparticle_la->setMinimumTrackPV_DCA_StdDev(-1.);
  kfparticle_la->setMinimumTrackPV_DCA_XY(-1.);
  kfparticle_la->setMaximumTrackchi2nDOF(FLT_MAX);
  kfparticle_la->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle_la->setMaximumDaughterDCA(FLT_MAX);
  kfparticle_la->setMaximumDaughterDCA_XY(FLT_MAX);
  kfparticle_la->setMotherPT(0);
  kfparticle_la->setMaximumMotherVertexVolume(FLT_MAX);
  if (UseEcuts){
    // pp Si+TPC cuts for ana591 (see the K_S0 block): S/sqrt(N) optimum on
    // run 81585, rounded, same values for LA and AL. Vs |PVz|<10 &&
    // decayLength_xy<=5 && nPrimaryVerticesOfBC==1:
    // signal 0.94, purity 0.87, S/sqrt(N) 353 (ana581 cuts: 0.94 / 0.75 / 328).
    // Track chi2/nDoF, track PV_DCA_StdDev and the decayLength_xy lower limit
    // do the work; no track pT cut (it only cost signal), DIRA at the 0.99
    // floor of the derivation sample. Not checked on the low-rate golden runs.
    kfparticle_la->setMinDIRA(0.99);
    kfparticle_la->setDecayLengthRange_XY(0.09, maxDecayLengthXY_SiTPC);
    kfparticle_la->setMotherPV_DCA(1.0);
    kfparticle_la->setMaximumDaughterDCA(0.025);
    kfparticle_la->setMaximumTrackchi2nDOF(11);
    kfparticle_la->setMaximumVertexchi2nDOF(30);
    kfparticle_la->setMinimumTrackPV_DCA_StdDev(11);
  }
  applyCutSet(kfparticle_la, cutSet, 1);

  if (KFPlooseMassCut)
  {
    kfparticle_la->setMinimumMass(1.085);	// set 2026-09-19 from direct look at run_ecuts_cf output on the WSU grid - was 1.02
    kfparticle_la->setMaximumMass(1.145);	// was 1.22
  }
  else
  {
    kfparticle_la->setMinimumMass(1.106);
    kfparticle_la->setMaximumMass(1.124);
  }
  se->registerSubsystem(kfparticle_la);

  KFParticle_sPHENIX *kfparticle_al = new KFParticle_sPHENIX("myKShortRecoAL");
  kfparticle_al->Verbosity(0);
  kfparticle_al->setDecayDescriptor("Lambda0_bar -> pi^+ antiproton^-");
  kfparticle_al->setContainerName("KFPrecoAL");
  kfparticle_al->saveDST();  // the DST containers only feed Collect
  kfparticle_al->saveOutput(SaveKFPRootfiles);
  kfparticle_al->setOutputName(outputRecoFile_al);
  kfparticle_al->magFieldFile("FIELDMAP_TRACKING");
  kfparticle_al->getAllPVInfo(false);
  kfparticle_al->allowZeroMassTracks(false);  // 2026-09-10: confirmed real purity gain, uncorrelated with hit-count/chi2 quality metrics already ruled out (clueless survey follow-up)
  kfparticle_al->getDetectorInfo(true);
  kfparticle_al->useFakePrimaryVertex(false);
  kfparticle_al->dontUseGlobalVertex(true);
  kfparticle_al->useMbdVertex(false);
  kfparticle_al->setTrackMapNodeName(trackMapName);  // per TpcOnlyTracks (see top)
  kfparticle_al->setVertexMapNodeName(vertexMapName);  // TpcOnlyTracks: filled by our own TPC-only vertexing
  kfparticle_al->useTPConlyTracks(TpcOnlyTracks);  // TPC-only: daughters must have no silicon states
  kfparticle_al->constrainToPrimaryVertex(KFPconstrainToPrimaryVertex);
  kfparticle_al->bunchCrossingZeroOnly(ReqXing0);
  kfparticle_al->requireBunchCrossingMatch(true);
  kfparticle_al->requireTrackVertexBunchCrossingMatch(true);
  kfparticle_al->use2Dmatching(false);

  // Production cut: DIRA>=0.99 only, everything else left open - see the
  // KS block above for why. usePID stays true - no-PID anti-Lambda purity
  // was very poor (README_settingKFPcuts.md), not something this is meant
  // to re-derive. Unlike the old locked e-cuts/p-cuts (which used DIRA_xy
  // for AL, not plain DIRA), the DIRA99 baseline is plain DIRA for all 3
  // species uniformly.
  kfparticle_al->setMinDIRA(baselineDIRA);
  kfparticle_al->setMinimumTrackPV_DCA(-1.);
  kfparticle_al->usePID(true);
  kfparticle_al->setPIDacceptFraction(0.4);
  kfparticle_al->setMotherPV_DCA(FLT_MAX);
  kfparticle_al->setMotherPV_DCA_StdDev(FLT_MAX);
  kfparticle_al->setFlightDistancechi2(-1.);
  kfparticle_al->setDecayLengthRange(0, FLT_MAX);
  kfparticle_al->setDecayLengthRange_XY(0, FLT_MAX);
  kfparticle_al->setDecayTimeRange(-1*FLT_MAX, FLT_MAX);
  kfparticle_al->setMinMVTXhits(TpcOnlyTracks ? 0 : 2);  // TpcOnlyTracks: 0 (no silicon). MVTX>=2 (2026-10-30; was 3 = Pedro Nieto-Marin's cut). Same as Collect's nmvtmin, so V0 daughters and track rows share one floor; nmvtx is in the tree, so >=3 can still be cut at analysis level
  kfparticle_al->setMinINTThits(TpcOnlyTracks ? 0 : 1);  // as MVTX
  kfparticle_al->setMinTPChits(20);
  kfparticle_al->setMinimumTrackPT(-1.);
  kfparticle_al->setMaximumTrackPTchi2(FLT_MAX);
  kfparticle_al->setMinimumTrackPV_DCA_StdDev(-1.);
  kfparticle_al->setMinimumTrackPV_DCA_XY(-1.);
  kfparticle_al->setMaximumTrackchi2nDOF(FLT_MAX);
  kfparticle_al->setMaximumVertexchi2nDOF(FLT_MAX);
  kfparticle_al->setMaximumDaughterDCA(FLT_MAX);
  kfparticle_al->setMaximumDaughterDCA_XY(FLT_MAX);
  kfparticle_al->setMotherPT(0);
  kfparticle_al->setMaximumMotherVertexVolume(FLT_MAX);
  if (UseEcuts){
    // pp Si+TPC cuts for ana591 (see the K_S0 block): S/sqrt(N) optimum on
    // run 81585, rounded, same values for LA and AL. Vs |PVz|<10 &&
    // decayLength_xy<=5 && nPrimaryVerticesOfBC==1:
    // signal 0.93, purity 0.87, S/sqrt(N) 305 (ana581 cuts: 0.95 / 0.74 / 283).
    // Track chi2/nDoF, track PV_DCA_StdDev and the decayLength_xy lower limit
    // do the work; no track pT cut (it only cost signal), DIRA at the 0.99
    // floor of the derivation sample. Not checked on the low-rate golden runs.
    kfparticle_al->setMinDIRA(0.99);
    kfparticle_al->setDecayLengthRange_XY(0.09, maxDecayLengthXY_SiTPC);
    kfparticle_al->setMotherPV_DCA(1.0);
    kfparticle_al->setMaximumDaughterDCA(0.025);
    kfparticle_al->setMaximumTrackchi2nDOF(11);
    kfparticle_al->setMaximumVertexchi2nDOF(30);
    kfparticle_al->setMinimumTrackPV_DCA_StdDev(11);
  }
  applyCutSet(kfparticle_al, cutSet, 2);

  if (KFPlooseMassCut)
  {
    kfparticle_al->setMinimumMass(1.085);	// set 2026-09-19 from direct look at run_ecuts_cf output on the WSU grid - was 1.02
    kfparticle_al->setMaximumMass(1.145);	// was 1.22
  }
  else
  {
    kfparticle_al->setMinimumMass(1.106);
    kfparticle_al->setMaximumMass(1.124);
  }
  se->registerSubsystem(kfparticle_al);

  // NoCalo: everything Fun4All_PolySeeding_ana573.C registers here (DST_GEO,
  // Process_Calo_Calib, CaloValid, MbdReco, ZdcReco, CaloProjection,
  // CaloInManager) is dropped - nothing downstream reads it (2026-10-16).
  // Global_Reco() above is still the one and only GlobalVertexReco - see the
  // calo macro for why there must not be a second one.

  // Collect: single-pass track + KFParticle-v0 analysis tree, reading the
  // KFPreco{KS,LA,AL} containers/track maps registered above - see
  // README_CollectFirstLook.md.
  const std::string collFile = outDir + "Collect_" + outTag + "_" + std::to_string(runnumber) + "_" + segLabel + ".root";

  Collect *myCollect = new Collect("myCollect");
  myCollect->setVerbosity(0);
  myCollect->setSegment(segment);
  // per-event segment for multi-segment jobs (TpcOnlyTracks: only SEED is read)
  myCollect->setSegmentFromInputManager(TpcOnlyTracks ? "SeedInputManager" : "TracksInputManager");
  myCollect->setRequireXingZero(ReqXing0);
  myCollect->setAddTowersToTrackTree(false);
  myCollect->setAddCaloSums(false);  // no etot* branches - no calo input
  myCollect->setTrackMapName(trackMapName);
  myCollect->setVertexMapName(vertexMapName);
  // TPC-only fit: ignore the matched silicon seed (nmvtx = nintt = 0), floors 0
  myCollect->setTpcOnlyTracks(TpcOnlyTracks);
  myCollect->outfileName(collFile.c_str());
  se->registerSubsystem(myCollect);

  se->run(nEvents);
  se->End();

  // Provenance (CDB global tag + timestamp, every CDB payload used, every
  // input file with run/segment) as tree "provenance" in the Collect file,
  // as in analysis/userinfotest. Not via the MetaDataTreeWriter module:
  // that shares its file through PHTFileServer, but Collect opens its own
  // TFile, and two TFiles writing one file corrupt it. So write it here,
  // after Collect::End() has closed the file, with the same
  // MetaDataTree::Make() the module calls (needs the input managers, so
  // before `delete se`). 2026-12-04.
  {
    const std::string provFile = collFile;
    TFile *fcoll = TFile::Open(provFile.c_str(), "UPDATE");
    if (fcoll && !fcoll->IsZombie())
    {
      // tracks used for this file
      TNamed trkmode("Tracks", TpcOnlyTracks ? "TPC-only: Si-TPC matched seeds (duplicate TPC seed+crossing removed) fitted TPC-only (forceTpcOnlyFit), PHTrackCleaner, TPC-only vertices (SvtxTrackMap, SvtxVertexMap from DST_TRKR_SEED only; coresoftware PR 4505)" : "Si+TPC: production tracks and vertices (SvtxTrackMap, SvtxVertexMap)");
      trkmode.Write();
      TNamed cutset("KFPcutSet", cutSet.c_str());
      cutset.Write();
      TTree *prov = MetaDataTree::Make(fcoll);
      if (prov)
      {
        prov->Write();
        std::cout << "provenance tree written to " << provFile << std::endl;
      }
      else
      {
        std::cout << "WARNING: MetaDataTree::Make failed, no provenance tree" << std::endl;
      }
      fcoll->Close();
    }
    else
    {
      std::cout << "WARNING: cannot open " << provFile << " for provenance" << std::endl;
    }
    delete fcoll;
  }
  se->PrintTimer();
  CDBInterface::instance()->Print();

  for (const std::string &outputRecoFile : {outputRecoFile_ks, outputRecoFile_la, outputRecoFile_al})
  {
    std::ifstream file(outputRecoFile.c_str());
    if (file.good())
    {
      std::string moveOutput = "mv " + outputRecoFile + " " + outDir;
      system(moveOutput.c_str());
    }
  }

  delete se;
  std::cout << "Finished" << std::endl;
  gSystem->Exit(0);
}
