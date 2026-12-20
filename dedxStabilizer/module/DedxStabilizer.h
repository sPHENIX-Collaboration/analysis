#ifndef DEDXSTAB_DEDXSTABILIZER_H
#define DEDXSTAB_DEDXSTABILIZER_H

#include <fun4all/SubsysReco.h>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class PHCompositeNode;
class TrackDedxMap;

namespace dedxcorr
{
  class ClusterCorrMap;
  struct ClusterInfo;
}

// DedxStabilizer: per-segment TPC dE/dx stabilization from a calibration table (makeDedxTable output).
//
// For every track in the track map: raw = TrackAnalysisUtils::calc_dedx on its TPC seed (the value KFParticle and
// Collect compute), stabilized = (raw - delta) / g with (g, delta) of the current segment, so that the dE/dx of every
// calibrated segment sits on the reference runs of the table. Both go into a TrackDedxMap node (key: track id).
//
// Table: TTree "segs" (run seg g_s delta_s flag) of sampled segments + TNamed "tag" (production tag). For a segment
// between two sampled segments (g, delta) are interpolated linearly in segment number when both are good (flag 0);
// before the first / after the last sampled segment the nearest one is used. Anything else has no calibration.
// The run and segment come from the file name of an input manager (default: the SEED DST input manager).
//
// No calibration for the current segment (run not in the table, flagged stretch, or input not of the table's
// production): the event is dropped (ABORTEVENT), unless setKeepUncalibrated(true), which keeps it with a NaN
// stabilized value. Jobs are meant to see calibrated segments only (the job lists and the macro pre-check filter).
//
// z/angle correction: a table made with correction maps (TNamed "corrmap"; tables/v002) carries, per run, the cluster
// correction map (TH3F corr_<run>_south / _north, the format of dedxcorr::ClusterCorrMap). Each cluster value is multiplied by the map factor (side, region, crossing-corrected |z|,
// |tan lambda|) before the truncated mean - dedxcorr::dedxFromClusters, the same code as the observer - and the table's
// track-level residual R(|eta|) (TH1F corr_<run>_trk) multiplies the result (second stage: the truncated mean responds to
// the shape of the cluster distribution, not only its median), and the table's (g, delta) are applied to that:
//   stab = (dedx_map * R(|eta|) - delta) / g.
// A run without a complete map and R has no calibration (as above). A track without a valid crossing cannot be
// z-corrected: its stabilized value is NaN (counted). raw stays calc_dedx.
class DedxStabilizer : public SubsysReco
{
 public:
  explicit DedxStabilizer(const std::string &name = "DedxStabilizer");
  ~DedxStabilizer() override;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setTableFile(const std::string &f) { m_tableFile = f; }
  void setSegmentInputManager(const std::string &n) { m_segmentInputManager = n; }
  void setTrackMapName(const std::string &n) { m_trackMapName = n; }
  void setTpcSeedContainerName(const std::string &n) { m_tpcSeedName = n; }
  void setOutputNodeName(const std::string &n) { m_outputNodeName = n; }
  void setKeepUncalibrated(bool b) { m_keepUncalibrated = b; }
  // not needed: a table with maps uses its own; any other file given here is refused, and so is a map with a table that
  // has none (table and map cannot be mismatched)
  void setCorrectionMapFile(const std::string &f) { m_userMapFile = f; }

  // (g, delta) for run/segment; false if there is no calibration
  bool calibration(int run, int segment, double &g, double &delta) const;
  bool loadTable();

 private:
  struct Sample
  {
    int seg;
    double g, delta;
    int flag;
  };

  std::string m_tableFile;
  std::string m_tag;
  std::string m_segmentInputManager = "SeedInputManager";
  std::string m_trackMapName = "SvtxTrackMap";
  std::string m_tpcSeedName = "TpcTrackSeedContainer";
  std::string m_outputNodeName = "TrackDedxStabilized";
  bool m_keepUncalibrated = false;

  std::map<int, std::vector<Sample>> m_table;
  std::string m_userMapFile;
  std::string m_mapFile;  // in use: the table file (table v002+) or none
  std::unique_ptr<dedxcorr::ClusterCorrMap> m_map;  // map of m_curRun (null: no map file, or none for the run)
  int m_mapRun = -1;
  long m_nNoCrossing = 0;
  std::array<float, 4> m_thickness{};
  std::vector<dedxcorr::ClusterInfo> m_clus;
  TrackDedxMap *m_out = nullptr;

  int m_curRun = -1, m_curSeg = -1;
  bool m_curOk = false;
  double m_curG = 1, m_curDelta = 0;

  long m_nEvents = 0, m_nDropped = 0, m_nTracks = 0, m_nNoSeed = 0;
  std::map<std::pair<int, int>, long> m_segEvents;  // events per (run, segment) seen
};

#endif
