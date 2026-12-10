#include "TrackVertexAssocFix.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace
{
  // z of the track at its closest transverse approach to (bx, by),
  // straight line from the stored state
  float zAtTransverseApproach(const SvtxTrack *track, const float bx, const float by)
  {
    const float px = track->get_px();
    const float py = track->get_py();
    const float pt2 = px * px + py * py;
    if (pt2 <= 0)
    {
      return track->get_z();
    }
    const float s = -((track->get_x() - bx) * px + (track->get_y() - by) * py) / pt2;
    return track->get_z() + s * track->get_pz();
  }
}  // namespace

TrackVertexAssocFix::TrackVertexAssocFix(const std::string &name)
  : SubsysReco(name)
{
}

int TrackVertexAssocFix::process_event(PHCompositeNode *topNode)
{
  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, m_trackMapName);
  auto *vertexmap = findNode::getClass<SvtxVertexMap>(topNode, m_vertexMapName);
  if (!trackmap || !vertexmap)
  {
    std::cout << Name() << ": missing " << m_trackMapName << " or " << m_vertexMapName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_nEvents;

  const unsigned int noVertex = std::numeric_limits<unsigned int>::max();
  std::set<std::pair<unsigned int, unsigned int>> listed;  // (vertex, track)
  std::map<short, std::vector<const SvtxVertex *>> verticesByCrossing;
  for (const auto &[vtxid, vertex] : *vertexmap)
  {
    if (!vertex)
    {
      continue;
    }
    verticesByCrossing[vertex->get_beam_crossing()].push_back(vertex);
    for (auto it = vertex->begin_tracks(); it != vertex->end_tracks(); ++it)
    {
      listed.insert({vtxid, *it});
    }
  }

  for (const auto &[trackkey, track] : *trackmap)
  {
    if (!track)
    {
      continue;
    }
    ++m_nTracks;
    const unsigned int oldid = track->get_vertex_id();
    if (oldid != noVertex && listed.count({oldid, trackkey}))
    {
      ++m_nListed;
      continue;
    }

    unsigned int newid = noVertex;
    float mindz = std::numeric_limits<float>::max();
    auto found = verticesByCrossing.find(track->get_crossing());
    if (found != verticesByCrossing.end())
    {
      for (const SvtxVertex *vertex : found->second)
      {
        const float dz = std::abs(zAtTransverseApproach(track, vertex->get_x(), vertex->get_y()) - vertex->get_z());
        if (dz < mindz)
        {
          mindz = dz;
          newid = vertex->get_id();
        }
      }
    }
    if (mindz >= m_maxDz)
    {
      newid = noVertex;
    }

    if (oldid == noVertex)
    {
      ++(newid == noVertex ? m_nNone : m_nAdded);
    }
    else if (newid == oldid)
    {
      ++m_nSame;
    }
    else if (newid == noVertex)
    {
      ++m_nCleared;
    }
    else
    {
      ++m_nMoved;
    }
    track->set_vertex_id(newid);
    if (Verbosity() > 1)
    {
      std::cout << Name() << ": track " << trackkey << " crossing " << track->get_crossing()
                << " vertex " << oldid << " -> " << newid << " (|dz| " << mindz << ")" << std::endl;
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackVertexAssocFix::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << " (maxDz " << m_maxDz << " cm): " << m_nEvents << " events, " << m_nTracks
            << " tracks: " << m_nListed << " in their vertex list; with another vertex id: " << m_nSame << " kept, "
            << m_nMoved << " moved, " << m_nCleared << " cleared; without vertex id: " << m_nAdded << " given one, "
            << m_nNone << " left without" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
