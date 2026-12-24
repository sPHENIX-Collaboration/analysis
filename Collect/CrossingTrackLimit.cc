#include "CrossingTrackLimit.h"

#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/getClass.h>
#include <trackbase/InttDefs.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>

#include <TH1.h>
#include <TH2.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iterator>
#include <map>
#include <set>

namespace
{
  constexpr int kInttLadders = 56;
  // first number of each INTT layer (tracking layers 3-6, with 12, 12, 16, 16 ladders)
  constexpr std::array<int, 5> kFirstLadder = {0, 12, 24, 40, kInttLadders};

  constexpr int kLogBins = 126;  // 20 per decade
  std::vector<double> logEdges()
  {
    const double lo = std::log10(0.5);
    const double hi = 6.;
    std::vector<double> edges(kLogBins + 1);
    for (int i = 0; i <= kLogBins; ++i)
    {
      edges[i] = std::pow(10., lo + (hi - lo) * i / kLogBins);
    }
    return edges;
  }

  std::unique_ptr<TH1> logHistogram(const char *name, const char *title)
  {
    auto h = std::make_unique<TH1D>(name, title, kLogBins, logEdges().data());
    h->SetDirectory(nullptr);
    return h;
  }
}  // namespace

CrossingTrackLimit::CrossingTrackLimit(const std::string &name)
  : SubsysReco(name)
  , m_hVtx(logHistogram("hntrkXingVtx", "Tracks per crossing with a vertex, before the track limit;tracks in crossing;crossings"))
  , m_hAll(logHistogram("hntrkXingAll", "Tracks per crossing, with or without a vertex, before the track limit;tracks in crossing;crossings"))
  , m_hIntt(logHistogram("hnclusInttMax", "Clusters in the hottest INTT ladder, before the limit;clusters in ladder;frames"))
  , m_hLadder(std::make_unique<TH2D>("hnclusInttLadder", "Clusters per INTT ladder and frame, before the limit;ladder (layers 3, 4, 5, 6 from 0, 12, 24, 40);clusters in ladder",
                                     kInttLadders, -0.5, kInttLadders - 0.5, kLogBins, logEdges().data()))
{
  m_hLadder->SetDirectory(nullptr);
}

CrossingTrackLimit::~CrossingTrackLimit() = default;

int CrossingTrackLimit::process_event(PHCompositeNode *topNode)
{
  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, m_trackMapName);
  auto *vertexmap = findNode::getClass<SvtxVertexMap>(topNode, m_vertexMapName);
  auto *clusters = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER");
  if (!clusters)
  {
    clusters = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER_SEED");
  }
  if (!trackmap || !vertexmap || !clusters)
  {
    std::cout << Name() << ": missing " << m_trackMapName << ", " << m_vertexMapName << " or the clusters" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_nFrames;

  Skipped frame;
  if (!m_segmentInputManager.empty())
  {
    auto *in = Fun4AllServer::instance()->getInputManager(m_segmentInputManager);
    if (in && !in->FileName().empty())
    {
      frame.segment = Fun4AllUtils::GetRunSegment(in->FileName()).second;
    }
  }
  Counts &counts = m_counts[frame.segment];
  ++counts.seen;

  // clusters, and the hottest INTT ladder
  const auto count = [clusters](const TrkrDefs::hitsetkey key)
  {
    const auto range = clusters->getClusters(key);
    return static_cast<int>(std::distance(range.first, range.second));
  };
  for (const auto key : clusters->getHitSetKeys(TrkrDefs::mvtxId))
  {
    frame.nmvtx += count(key);
  }
  for (const auto key : clusters->getHitSetKeys(TrkrDefs::tpcId))
  {
    frame.ntpc += count(key);
  }
  std::array<int, kInttLadders> ladders{};
  for (const auto key : clusters->getHitSetKeys(TrkrDefs::inttId))
  {
    const int n = count(key);
    frame.nintt += n;
    const int layer = static_cast<int>(TrkrDefs::getLayer(key)) - 3;
    if (layer < 0 || layer > 3)
    {
      continue;
    }
    const int ladder = kFirstLadder[layer] + InttDefs::getLadderPhiId(key);
    if (ladder < kFirstLadder[layer + 1])
    {
      ladders[ladder] += n;
    }
  }
  for (int layer = 0; layer < 4; ++layer)
  {
    for (int ladder = kFirstLadder[layer]; ladder < kFirstLadder[layer + 1]; ++ladder)
    {
      const int n = ladders[ladder];
      m_hLadder->Fill(ladder, n);
      if (n > frame.ninttLadder)
      {
        frame.ninttLadder = n;
        frame.inttLayer = layer + 3;
        frame.inttPhi = ladder - kFirstLadder[layer];
      }
    }
  }
  m_hIntt->Fill(frame.ninttLadder);

  // tracks per crossing
  std::map<int, int> ntracks;
  for (const auto &[key, track] : *trackmap)
  {
    if (track)
    {
      ++ntracks[track->get_crossing()];
    }
  }
  std::set<int> vertexed;
  for (const auto &[key, vertex] : *vertexmap)
  {
    if (vertex)
    {
      vertexed.insert(vertex->get_beam_crossing());
    }
  }
  for (const auto &[crossing, n] : ntracks)
  {
    m_hAll->Fill(n);
    if (n > frame.ntrkXing)
    {
      frame.ntrkXing = n;
      frame.xing = crossing;
    }
  }
  for (const int crossing : vertexed)
  {
    const auto found = ntracks.find(crossing);
    const int n = (found == ntracks.end()) ? 0 : found->second;
    m_hVtx->Fill(n);
    frame.ntrkXingVtx = std::max(frame.ntrkXingVtx, n);
  }

  if (m_maxInttLadder && frame.ninttLadder > static_cast<int>(m_maxInttLadder))
  {
    frame.reason |= 1;
  }
  if (m_maxTracks && (m_requireVertex ? frame.ntrkXingVtx : frame.ntrkXing) > static_cast<int>(m_maxTracks))
  {
    frame.reason |= 2;
  }
  if (!frame.reason)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  frame.ntrk = trackmap->size();
  frame.nvtx = vertexmap->size();
  if (const auto *header = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    frame.evt = header->get_EvtSequence();
  }
  if (auto *gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1RAWHIT"))
  {
    frame.bco = gl1->getBCO();
  }
  ++counts.skipped;
  m_skipped.push_back(frame);
  std::cout << Name() << ": skipping event " << frame.evt << " (reason " << frame.reason << "): " << frame.ninttLadder
            << " clusters in INTT layer " << frame.inttLayer << " ladder " << frame.inttPhi << ", " << frame.ntrk
            << " tracks, up to " << frame.ntrkXing << " in a crossing (with a vertex: " << frame.ntrkXingVtx << ")" << std::endl;
  return Fun4AllReturnCodes::ABORTEVENT;
}

int CrossingTrackLimit::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << ": " << provenance() << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

void CrossingTrackLimit::write() const
{
  m_hVtx->Write();
  m_hAll->Write();
  m_hIntt->Write();
  m_hLadder->Write();

  Skipped s;
  TTree skipped("skippedFrames", "Trigger frames skipped by CrossingTrackLimit");
  skipped.Branch("segment", &s.segment, "segment/I");
  skipped.Branch("evt", &s.evt, "evt/I");
  skipped.Branch("bco", &s.bco, "bco/l");
  skipped.Branch("reason", &s.reason, "reason/I");
  skipped.Branch("ntrk", &s.ntrk, "ntrk/I");
  skipped.Branch("nvtx", &s.nvtx, "nvtx/I");
  skipped.Branch("xing", &s.xing, "xing/I");
  skipped.Branch("ntrkXing", &s.ntrkXing, "ntrkXing/I");
  skipped.Branch("ntrkXingVtx", &s.ntrkXingVtx, "ntrkXingVtx/I");
  skipped.Branch("nmvtx", &s.nmvtx, "nmvtx/I");
  skipped.Branch("nintt", &s.nintt, "nintt/I");
  skipped.Branch("ntpc", &s.ntpc, "ntpc/I");
  skipped.Branch("inttLayer", &s.inttLayer, "inttLayer/I");
  skipped.Branch("inttPhi", &s.inttPhi, "inttPhi/I");
  skipped.Branch("ninttLadder", &s.ninttLadder, "ninttLadder/I");
  for (const auto &frame : m_skipped)
  {
    s = frame;
    skipped.Fill();
  }
  skipped.Write();

  int segment = -1;
  Counts n;
  TTree counts("frameCounts", "Trigger frames per input segment, before CrossingTrackLimit");
  counts.Branch("segment", &segment, "segment/I");
  counts.Branch("seen", &n.seen, "seen/I");
  counts.Branch("skipped", &n.skipped, "skipped/I");
  for (const auto &[seg, c] : m_counts)
  {
    segment = seg;
    n = c;
    counts.Fill();
  }
  counts.Write();
}

std::string CrossingTrackLimit::provenance() const
{
  const auto limit = [](const unsigned int n) { return n ? std::to_string(n) : std::string("none"); };
  return "maxInttLadderClusters=" + limit(m_maxInttLadder) + "; maxTracksPerCrossing=" + limit(m_maxTracks) +
         "; crossings=" + (m_requireVertex ? "with vertex" : "all") + "; action=skip frame" +
         "; framesSeen=" + std::to_string(m_nFrames) + "; framesSkipped=" + std::to_string(m_skipped.size());
}
