#ifndef DEDXSTAB_TRACKDEDXMAP_H
#define DEDXSTAB_TRACKDEDXMAP_H

#include <phool/PHObject.h>

#include <cmath>
#include <iostream>
#include <map>
#include <utility>

// dE/dx per track (key: SvtxTrack id): the raw value (TrackAnalysisUtils::calc_dedx on the track's TPC seed) and the
// stabilized value (raw mapped onto the reference runs of the calibration table). Filled by DedxStabilizer.
class TrackDedxMap : public PHObject
{
 public:
  TrackDedxMap() = default;
  ~TrackDedxMap() override = default;

  void identify(std::ostream &os = std::cout) const override;
  void Reset() override { m_map.clear(); }
  int isValid() const override { return 1; }

  void set(unsigned int trackId, float raw, float stabilized) { m_map[trackId] = {raw, stabilized}; }
  bool has(unsigned int trackId) const { return m_map.count(trackId) != 0; }
  // NaN if the track is not in the map
  float raw(unsigned int trackId) const;
  float stabilized(unsigned int trackId) const;
  std::size_t size() const { return m_map.size(); }

 private:
  std::map<unsigned int, std::pair<float, float>> m_map;

  ClassDefOverride(TrackDedxMap, 1);
};

#endif
