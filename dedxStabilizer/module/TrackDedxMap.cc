#include "TrackDedxMap.h"

#include <limits>

float TrackDedxMap::raw(unsigned int trackId) const
{
  auto it = m_map.find(trackId);
  return it == m_map.end() ? std::numeric_limits<float>::quiet_NaN() : it->second.first;
}

float TrackDedxMap::stabilized(unsigned int trackId) const
{
  auto it = m_map.find(trackId);
  return it == m_map.end() ? std::numeric_limits<float>::quiet_NaN() : it->second.second;
}

void TrackDedxMap::identify(std::ostream &os) const
{
  os << "TrackDedxMap: " << m_map.size() << " tracks" << std::endl;
}
