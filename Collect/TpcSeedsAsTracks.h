//  -*- C++ -*-.
#ifndef TPCSEEDSASTRACKS_H
#define TPCSEEDSASTRACKS_H

// TpcSeedsAsTracks (2026-12-05): input for TPC-only tracking (TpcOnlyTracks
// in macros/Fun4All_PolySeedsAndTracks_ana585.C). Makes one SvtxTrackSeed per TPC
// seed, with NO silicon seed, in its own SvtxTrackSeedContainer (default
// "SvtxTrackSeedContainerTpcOnly"), which PHActsTrkFitter then reads
// (set_svtx_seed_map_name, forceTpcOnlyFit).
//
// It is exactly what PHSiliconTpcTrackMatching already does for the TPC
// seeds it could not match ("Also make the unmatched TPC seeds into
// SvtxTrackSeeds": SvtxTrackSeed_v3 with only the TPC seed index set),
// applied to ALL TPC seeds. Nothing else is changed: the TPC seeds keep their
// own crossing estimate, which the fitter uses for a track without a silicon
// seed (coresoftware PR 4505; without it the crossing is 0).
//
// No seed cleaning (PHTrackCleaner / ghost rejection) is done; the TPC seed
// container from the poly seeder is used as it is. Optional floor on the
// number of TPC clusters (default 0 = all; the seeder already requires 20).

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class TrackSeedContainer;

class TpcSeedsAsTracks : public SubsysReco
{
 public:
  explicit TpcSeedsAsTracks(const std::string &name = "TpcSeedsAsTracks");
  ~TpcSeedsAsTracks() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setTpcSeedMapName(const std::string &n) { m_tpcSeedName = n; }
  void setOutputSeedMapName(const std::string &n) { m_outSeedName = n; }
  void setMinTpcClusters(unsigned int n) { m_minTpcClusters = n; }

 private:
  std::string m_tpcSeedName = "TpcTrackSeedContainer";
  std::string m_outSeedName = "SvtxTrackSeedContainerTpcOnly";
  unsigned int m_minTpcClusters = 0;
  TrackSeedContainer *m_outSeeds = nullptr;

  long m_nEvents = 0;
  long m_nTpc = 0;     // non-empty TPC seeds
  long m_nOut = 0;     // SvtxTrackSeeds made
  long m_nXing0 = 0;   // of those, TPC seed crossing 0
  long m_nXingNA = 0;  // of those, no crossing estimate (SHRT_MAX -> fitter uses 0)
};

#endif  // TPCSEEDSASTRACKS_H
