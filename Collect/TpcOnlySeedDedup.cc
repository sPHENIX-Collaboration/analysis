#include "TpcOnlySeedDedup.h"

#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/getClass.h>
#include <phool/phool.h>

#include <climits>
#include <iostream>
#include <set>
#include <tuple>
#include <vector>

TpcOnlySeedDedup::TpcOnlySeedDedup(const std::string &name)
  : SubsysReco(name)
{
}

int TpcOnlySeedDedup::process_event(PHCompositeNode *topNode)
{
  auto *seeds = findNode::getClass<TrackSeedContainer>(topNode, m_seedName);
  auto *siSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  if (!seeds || !siSeeds)
  {
    std::cout << PHWHERE << " missing " << m_seedName << " or SiliconTrackSeedContainer - aborting run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_nEvents;

  // (TPC seed index, has silicon seed, crossing, crossing estimate if no crossing)
  std::set<std::tuple<unsigned int, bool, short, short>> seen;
  std::vector<std::size_t> drop;
  for (auto it = seeds->begin(); it != seeds->end(); ++it)
  {
    const TrackSeed *s = *it;
    if (!s)  // erased slot
    {
      continue;
    }
    ++m_nIn;
    const bool hasSi = siSeeds->get(s->get_silicon_seed_index()) != nullptr;  // as PHActsTrkFitter
    const short xing = s->get_crossing();
    const short est = (xing == SHRT_MAX) ? s->get_crossing_estimate() : 0;
    if (seen.emplace(s->get_tpc_seed_index(), hasSi, xing, est).second)
    {
      ++m_nKept;
    }
    else
    {
      drop.push_back(seeds->index(it));
    }
  }
  for (const auto idx : drop)
  {
    seeds->erase(idx);
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TpcOnlySeedDedup::End(PHCompositeNode * /*topNode*/)
{
  const double n = m_nEvents > 0 ? double(m_nEvents) : 1.;
  std::cout << Name() << " End: " << m_nEvents << " events; " << m_seedName << " entries per event "
            << m_nIn / n << ", kept " << m_nKept / n << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
