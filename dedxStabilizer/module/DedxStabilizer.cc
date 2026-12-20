#include "DedxStabilizer.h"

#include "DedxClusterCorr.h"
#include "TrackDedxMap.h"

#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TrkrClusterContainer.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>

#include <TFile.h>
#include <TNamed.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>

DedxStabilizer::DedxStabilizer(const std::string &name)
  : SubsysReco(name)
{
}

bool DedxStabilizer::loadTable()
{
  m_table.clear();
  std::unique_ptr<TFile> f(TFile::Open(m_tableFile.c_str()));
  if (!f || f->IsZombie())
  {
    std::cout << Name() << ": cannot open dE/dx table " << m_tableFile << std::endl;
    return false;
  }
  auto *tag = dynamic_cast<TNamed *>(f->Get("tag"));
  auto *t = dynamic_cast<TTree *>(f->Get("segs"));
  if (!tag || !t || !t->GetBranch("g_s") || !t->GetBranch("delta_s"))
  {
    std::cout << Name() << ": " << m_tableFile << " is not a dE/dx table (needs TNamed tag, TTree segs with g_s, delta_s)" << std::endl;
    return false;
  }
  m_tag = tag->GetTitle();
  // table v002+: measured on z/angle-corrected dE/dx; it carries the maps it was measured with (TNamed "corrmap").
  // Only those maps go with it, and a table without maps takes no map: the two cannot be mismatched.
  if (f->Get("corrmap"))
  {
    if (!m_userMapFile.empty() && m_userMapFile != m_tableFile)
    {
      std::cout << Name() << ": table " << m_tableFile << " carries its own correction maps - refusing map file " << m_userMapFile
                << " (do not set one)" << std::endl;
      return false;
    }
    m_mapFile = m_tableFile;
  }
  else if (!m_userMapFile.empty())
  {
    std::cout << Name() << ": table " << m_tableFile << " was measured without the z/angle correction - refusing map file "
              << m_userMapFile << std::endl;
    return false;
  }
  else
  {
    m_mapFile.clear();
  }
  int run = 0, seg = 0, flag = 0;
  double g = 0, d = 0;
  t->SetBranchAddress("run", &run);
  t->SetBranchAddress("seg", &seg);
  t->SetBranchAddress("g_s", &g);
  t->SetBranchAddress("delta_s", &d);
  t->SetBranchAddress("flag", &flag);
  for (Long64_t i = 0; i < t->GetEntries(); ++i)
  {
    t->GetEntry(i);
    if (flag == 0 && !(std::isfinite(g) && std::isfinite(d) && g > 0))
    {
      flag = 3;
    }
    m_table[run].push_back({seg, g, d, flag});
  }
  for (auto &[r, v] : m_table)
  {
    std::sort(v.begin(), v.end(), [](const Sample &a, const Sample &b) { return a.seg < b.seg; });
  }
  std::cout << Name() << ": dE/dx table " << m_tableFile << " (production " << m_tag << "), " << m_table.size() << " runs"
            << (m_mapFile.empty() ? ", no z/angle correction" : ", z/angle correction maps from the table file") << std::endl;
  return true;
}

bool DedxStabilizer::calibration(int run, int segment, double &g, double &delta) const
{
  auto it = m_table.find(run);
  if (it == m_table.end() || it->second.empty())
  {
    return false;
  }
  const auto &v = it->second;
  auto hi = std::lower_bound(v.begin(), v.end(), segment, [](const Sample &s, int x) { return s.seg < x; });
  const Sample *a = nullptr;
  const Sample *b = nullptr;
  if (hi == v.end())
  {
    a = &v.back();  // after the last sampled segment
  }
  else if (hi->seg == segment || hi == v.begin())
  {
    a = &*hi;  // a sampled segment, or before the first one
  }
  else
  {
    a = &*(hi - 1);
    b = &*hi;
  }
  if (a->flag != 0 || (b && b->flag != 0))
  {
    return false;
  }
  if (!b)
  {
    g = a->g;
    delta = a->delta;
    return true;
  }
  const double fr = double(segment - a->seg) / double(b->seg - a->seg);
  g = a->g + fr * (b->g - a->g);
  delta = a->delta + fr * (b->delta - a->delta);
  return true;
}

DedxStabilizer::~DedxStabilizer() = default;

int DedxStabilizer::InitRun(PHCompositeNode *topNode)
{
  if (!loadTable())
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *geom = findNode::getClass<PHG4TpcGeomContainer>(topNode, "TPCGEOMCONTAINER");
  if (!geom)
  {
    std::cout << Name() << ": no TPCGEOMCONTAINER" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  // one layer per TPC region, the rule of TrackAnalysisUtils::calc_dedx (as in KFParticle_util::get_dEdx)
  constexpr std::array<int, 4> layerOfRegion = {7, 8, 27, 50};
  for (size_t i = 0; i < layerOfRegion.size(); ++i)
  {
    PHG4TpcGeom *layer = geom->GetLayerCellGeom(layerOfRegion[i]);
    if (!layer)
    {
      std::cout << Name() << ": no TPC geometry for layer " << layerOfRegion[i] << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_thickness[i] = layer->get_thickness();
  }

  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << Name() << ": no DST node" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_out = findNode::getClass<TrackDedxMap>(topNode, m_outputNodeName);
  if (!m_out)
  {
    m_out = new TrackDedxMap();
    dstNode->addNode(new PHIODataNode<PHObject>(m_out, m_outputNodeName, "PHObject"));
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int DedxStabilizer::process_event(PHCompositeNode *topNode)
{
  ++m_nEvents;
  m_out->Reset();

  Fun4AllInputManager *im = Fun4AllServer::instance()->getInputManager(m_segmentInputManager);
  if (!im)
  {
    std::cout << Name() << ": no input manager " << m_segmentInputManager << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const std::string file = im->FileName();
  const auto [run, seg] = Fun4AllUtils::GetRunSegment(file);
  ++m_segEvents[{run, seg}];
  if (run != m_curRun || seg != m_curSeg)
  {
    m_curRun = run;
    m_curSeg = seg;
    if (file.find(m_tag) == std::string::npos)
    {
      std::cout << Name() << ": input " << file << " is not production " << m_tag << " of the dE/dx table" << std::endl;
      m_curOk = false;
    }
    else
    {
      m_curOk = calibration(run, seg, m_curG, m_curDelta);
    }
    if (m_curOk && !m_mapFile.empty() && run != m_mapRun)
    {
      // cluster correction map + track-level residual R(|eta|) of this run; either missing or incomplete = no calibration
      m_mapRun = run;
      m_map = std::make_unique<dedxcorr::ClusterCorrMap>();
      if (!m_map->load(m_mapFile, Form("corr_%d", run), true))
      {
        std::cout << Name() << ": no complete cluster correction map + track factor corr_" << run << "(_trk) in " << m_mapFile << std::endl;
        m_map.reset();
      }
    }
    if (!m_mapFile.empty() && !m_map)
    {
      m_curOk = false;
    }
    std::cout << Name() << ": run " << run << " segment " << seg;
    if (m_curOk)
    {
      std::cout << " g " << m_curG << " delta " << m_curDelta << std::endl;
    }
    else
    {
      std::cout << " NO CALIBRATION" << (m_keepUncalibrated ? " - stabilized dE/dx NaN" : " - events dropped") << std::endl;
    }
  }
  if (!m_curOk && !m_keepUncalibrated)
  {
    ++m_nDropped;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, m_trackMapName);
  auto *clusters = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER");
  if (!clusters)
  {
    clusters = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER_SEED");
  }
  auto *acts = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  auto *seeds = findNode::getClass<TrackSeedContainer>(topNode, m_tpcSeedName);
  if (!trackmap || !clusters || !acts)
  {
    std::cout << Name() << ": missing " << (!trackmap ? m_trackMapName : !clusters ? "TRKR_CLUSTER" : "ActsGeometry") << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const float nan = std::numeric_limits<float>::quiet_NaN();
  for (const auto &[id, track] : *trackmap)
  {
    if (!track)
    {
      continue;
    }
    // TPC seed as in KFParticle_util::get_dEdx: by index for SvtxTrack_v5, else the seed pointer
    TrackSeed *tpcseed = nullptr;
    if (track->InheritsFrom("SvtxTrack_v5"))
    {
      const unsigned int sid = track->get_tpc_seed_id();
      if (seeds && sid < seeds->size())
      {
        tpcseed = seeds->get(sid);
      }
    }
    else
    {
      tpcseed = track->get_tpc_seed();
    }
    if (!tpcseed)
    {
      ++m_nNoSeed;
      continue;
    }
    // shared code with the observer: cluster list once, raw (= calc_dedx) and corrected (map, if any) from it
    const short crossing = track->get_crossing();
    dedxcorr::trackClusters(tpcseed, clusters, acts, m_thickness.data(), crossing, m_clus);
    int st = 0;
    const float raw = dedxcorr::dedxFromClusters(m_clus, crossing, nullptr, st);
    float base = raw;
    if (m_map)
    {
      base = dedxcorr::dedxFromClusters(m_clus, crossing, m_map.get(), st);
      if (st != dedxcorr::kCorrected)
      {
        ++m_nNoCrossing;
        base = nan;  // no valid crossing: cannot be z-corrected, never silently uncorrected
      }
      else
      {
        base *= m_map->trackFactor(std::abs(track->get_eta()));  // second stage: track-level residual in |eta|
      }
    }
    const float stab = (m_curOk && std::isfinite(base) && base > 0) ? float((base - m_curDelta) / m_curG) : nan;
    if (Verbosity() > 1 && m_nTracks < 20)
    {
      std::cout << Name() << ": track " << id << " crossing " << crossing << " |eta| " << std::abs(track->get_eta()) << " raw " << raw << " map*R " << base
                << " R " << (m_map ? m_map->trackFactor(std::abs(track->get_eta())) : 1.f) << " stab " << stab << std::endl;
    }
    m_out->set(id, raw, stab);
    ++m_nTracks;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int DedxStabilizer::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << ": " << m_nEvents << " events, " << m_nDropped << " dropped (no calibration), " << m_nTracks
            << " tracks stabilized, " << m_nNoSeed << " tracks without TPC seed, " << m_segEvents.size() << " segments" << std::endl;
  if (!m_mapFile.empty())
  {
    std::cout << Name() << ": cluster correction map " << m_mapFile << ": " << m_nNoCrossing << " tracks without a valid crossing (stabilized NaN)" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
