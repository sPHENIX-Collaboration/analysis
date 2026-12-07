#include "TpcSeedsAsTracks.h"

#include <trackbase_historic/SvtxTrackSeed_v3.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeedContainer_v1.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <climits>
#include <iostream>
#include <memory>

TpcSeedsAsTracks::TpcSeedsAsTracks(const std::string &name)
  : SubsysReco(name)
{
}

int TpcSeedsAsTracks::InitRun(PHCompositeNode *topNode)
{
  m_outSeeds = findNode::getClass<TrackSeedContainer>(topNode, m_outSeedName);
  if (!m_outSeeds)
  {
    PHNodeIterator iter(topNode);
    auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
    if (!dstNode)
    {
      std::cout << PHWHERE << " no DST node - aborting run" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_outSeeds = new TrackSeedContainer_v1;
    dstNode->addNode(new PHIODataNode<PHObject>(m_outSeeds, m_outSeedName, "PHObject"));
  }
  std::cout << Name() << ": " << m_tpcSeedName << " -> " << m_outSeedName
            << " (one seed per TPC seed, no silicon; min TPC clusters " << m_minTpcClusters << ")" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int TpcSeedsAsTracks::process_event(PHCompositeNode *topNode)
{
  auto *tpcSeeds = findNode::getClass<TrackSeedContainer>(topNode, m_tpcSeedName);
  if (!tpcSeeds)
  {
    std::cout << PHWHERE << " missing " << m_tpcSeedName << " - aborting run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_nEvents;
  m_outSeeds->Reset();

  for (auto it = tpcSeeds->begin(); it != tpcSeeds->end(); ++it)
  {
    const TrackSeed *tpcseed = *it;
    if (!tpcseed)  // erased slot
    {
      continue;
    }
    ++m_nTpc;
    if (tpcseed->size_cluster_keys() < m_minTpcClusters)
    {
      continue;
    }
    // as PHSiliconTpcTrackMatching does for an unmatched TPC seed
    auto svtxseed = std::make_unique<SvtxTrackSeed_v3>();
    svtxseed->set_tpc_seed_index(tpcSeeds->index(it));
    m_outSeeds->insert(svtxseed.get());
    ++m_nOut;
    const short xing = tpcseed->get_crossing();
    if (xing == SHRT_MAX)
    {
      ++m_nXingNA;
    }
    else if (xing == 0)
    {
      ++m_nXing0;
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TpcSeedsAsTracks::End(PHCompositeNode * /*topNode*/)
{
  const double n = m_nEvents > 0 ? double(m_nEvents) : 1.;
  std::cout << Name() << " End: " << m_nEvents << " events; per event: TPC seeds " << m_nTpc / n
            << ", made " << m_nOut / n << " (crossing 0: " << m_nXing0 / n
            << ", no estimate: " << m_nXingNA / n << ")" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
