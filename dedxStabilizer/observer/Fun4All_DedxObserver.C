/*
 * Fun4All_DedxObserver.C: observer pass of dedxStabilizer (see ../README.md).
 *
 * input: one DST_TRKR_SEED .root file or a list file of them, all from one run (one job = a set of segments).
 *   DST_TRKR_TRACKS files are accepted too: the SEED partner is found by name and both are read, and each seed is
 *   flagged as used by a production track or not.
 * Tracking geometry and TPC corrections are set up as in the production reconstruction, so the dE/dx here is the
 * dE/dx KFParticle and Collect compute. cdbGlobalTag must be the tag of the production being observed.
 * One output ROOT file per job; maxEventsPerSegment < 0: all events of each segment.
 * corrMap (optional): the cluster correction map file (TH3F corr_<run>_south / _north, from buildCorrMap.C, merged
 *   over runs) -> each seed's dE/dx is also computed with the run's map applied to every cluster (branch dedxc, with
 *   its status corrst). corrWithTrack: also apply the track-level factor corr_<run>_trk (from trackResid.C), as the
 *   calibration pass does. See ../README.md, "Running the calibration".
 */

#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Magnet.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <dedxobs/DedxObserver.h>

#include <ffamodules/CDBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <phool/recoConsts.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libdedxobs.so)

namespace
{
  std::vector<std::string> inputFiles(const std::string &in)
  {
    std::vector<std::string> out;
    if (in.size() > 5 && in.substr(in.size() - 5) == ".root")
    {
      out.push_back(in);
      return out;
    }
    std::ifstream fl(in);
    std::string path;
    while (std::getline(fl, path))
    {
      if (!path.empty()) out.push_back(path);
    }
    return out;
  }

  std::string replaceAll(std::string s, const std::string &from, const std::string &to)
  {
    size_t pos = 0;
    while ((pos = s.find(from, pos)) != std::string::npos)
    {
      s.replace(pos, from.size(), to);
      pos += to.size();
    }
    return s;
  }
}

void Fun4All_DedxObserver(
    const std::string &input = "",
    const int nEvents = -1,
    const std::string &outFile = "dedxobs.root",
    const int maxEventsPerSegment = -1,
    const int minTpcClusters = 20,
    const bool verifyDedx = false,
    const std::string &cdbGlobalTag = "2026p006",
    const std::string &corrMap = "",
    const bool corrWithTrack = false)
{
  const std::vector<std::string> files = inputFiles(input);
  if (files.empty())
  {
    std::cout << "ERROR: no input files in " << input << std::endl;
    gSystem->Exit(1);
  }
  const bool withTracks = files.front().find("DST_TRKR_TRACKS") != std::string::npos;
  const int runnumber = Fun4AllUtils::GetRunSegment(files.front()).first;
  std::vector<std::string> seedFiles;
  for (const auto &f : files)
  {
    if (Fun4AllUtils::GetRunSegment(f).first != runnumber)
    {
      std::cout << "ERROR: " << f << " is not run " << runnumber << std::endl;
      gSystem->Exit(1);
    }
    const std::string s = withTracks ? replaceAll(f, "DST_TRKR_TRACKS", "DST_TRKR_SEED") : f;
    if (!std::filesystem::exists(s))
    {
      std::cout << "ERROR: missing " << s << std::endl;
      gSystem->Exit(1);
    }
    seedFiles.push_back(s);
  }
  std::cout << "run " << runnumber << ": " << files.size() << " segment(s), "
            << (withTracks ? "SEED+TRACKS (matched flag on)" : "SEED only") << std::endl;

  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", cdbGlobalTag);
  rc->set_uint64Flag("TIMESTAMP", runnumber);
  const std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");
  TpcReadoutInit(runnumber);

  G4TRACKING::SC_CALIBMODE = false;
  TRACKING::streaming_mode = true;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;

  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);

  auto *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);

  G4TPC::REJECT_LASER_EVENTS = true;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = true;
  G4TPC::ENABLE_STATIC_CORRECTIONS = true;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = true;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");
  G4MAGNET::magfield_rescale = 1;
  TrackingInit();

  auto *seedin = new Fun4AllDstInputManager("SeedInputManager");
  for (const auto &f : seedFiles) seedin->AddFile(f);
  if (withTracks)
  {
    auto *tracksin = new Fun4AllDstInputManager("TracksInputManager");
    for (const auto &f : files) tracksin->AddFile(f);
    se->registerInputManager(tracksin);
  }
  se->registerInputManager(seedin);

  auto *obs = new DedxObserver("DedxObserver");
  obs->setOutputFile(outFile);
  obs->setSegmentInputManager("SeedInputManager");
  obs->setTrackMapName(withTracks ? "SvtxTrackMap" : "");
  obs->setMaxEventsPerSegment(maxEventsPerSegment);
  obs->setMinTpcClusters(minTpcClusters);
  obs->setVerifyDedx(verifyDedx);
  if (!corrMap.empty())
  {
    obs->setCorrectionMap(corrMap, "corr_" + std::to_string(runnumber), corrWithTrack);  // the run's map, as the Stabilizer reads it
  }
  se->registerSubsystem(obs);

  TStopwatch sw;
  sw.Start();
  se->run(nEvents);
  se->End();
  sw.Stop();
  std::cout << "DedxObserver job: wall " << sw.RealTime() << " s, cpu " << sw.CpuTime() << " s" << std::endl;
  delete se;
  gSystem->Exit(0);
}
