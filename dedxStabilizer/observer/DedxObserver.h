// DedxObserver: the observer pass of dedxStabilizer.
//
// Loops over all TPC seeds (TpcTrackSeedContainer) of the events of each segment and computes each seed's dE/dx exactly
// as TrackAnalysisUtils::calc_dedx() (the value KFParticle's dE/dx cut uses). Output:
//   TTree "seeds": one entry per seed (p, eta, charge, number of TPC clusters, dE/dx, mean cluster |z|, ...);
//   TTree "segs": events seen / used per segment;
//   per segment: per-cluster histograms (|z_c| x cluster value x |tan lambda|, north and south) of clean pion-like seeds.
// summarizeObs2.C turns this into dE/dx peaks per segment, species and momentum bin; summarizeObs.C into per-run z-curves;
// makeDedxTable.C into the calibration table read by DedxStabilizer. See ../README.md.

#ifndef DEDXOBSERVER_H
#define DEDXOBSERVER_H

#include <fun4all/SubsysReco.h>

#include <array>
#include <chrono>
#include <map>
#include <string>

class PHCompositeNode;
class TFile;
class TTree;
class TH3F;

class DedxObserver : public SubsysReco
{
 public:
  explicit DedxObserver(const std::string &name = "DedxObserver");
  ~DedxObserver() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setOutputFile(const std::string &f) { m_outFileName = f; }
  // input manager whose current file name gives the segment number
  void setSegmentInputManager(const std::string &im) { m_segmentInputManager = im; }
  // production track map for the matched flag; "" = no matching
  void setTrackMapName(const std::string &n) { m_trackMapName = n; }
  // only the first N events of each segment are used (-1 = all)
  void setMaxEventsPerSegment(int n) { m_maxEventsPerSegment = n; }
  void setMinTpcClusters(int n) { m_minTpcClusters = n; }
  void setClusterMapName(const std::string &n) { m_clusterMapName = n; }
  // also call TrackAnalysisUtils::calc_dedx and count seeds where it differs from our own dedx
  void setVerifyDedx(bool b) { m_verifyDedx = b; }
  void setMomentumRange(float pmin, float pmax)
  {
    m_pMin = pmin;
    m_pMax = pmax;
  }

 private:
  // per segment: [south norm, north norm, south pion, north pion]
  std::array<TH3F *, 4> &segHists(int seg);
  std::map<int, std::array<TH3F *, 4>> m_segHists;

  std::string m_outFileName = "dedxobs.root";
  std::string m_segmentInputManager;
  std::string m_trackMapName;
  std::string m_clusterMapName = "TRKR_CLUSTER_SEED";  // name in DST_TRKR_SEED
  bool m_verifyDedx = false;
  long m_nVerified = 0;
  long m_nVerifyMismatch = 0;
  double m_maxVerifyDiff = 0;
  int m_maxEventsPerSegment = -1;
  int m_minTpcClusters = 20;
  float m_pMin = 0.1;
  float m_pMax = 2.0;

  std::array<float, 4> m_thickness{};
  TFile *m_file = nullptr;
  TTree *m_tree = nullptr;
  TTree *m_segTree = nullptr;

  // per segment: events seen, events used
  std::map<int, std::pair<long, long>> m_segEvents;
  long m_nStored = 0;
  long m_nEventsUsed = 0;
  long m_nEventsSeen = 0;
  double m_moduleSeconds = 0;
  bool m_warnedNoTrackMap = false;
  bool m_warnedNoSiSeeds = false;

  // tree branches
  int b_run = 0;
  int b_seg = 0;
  int b_evt = 0;
  float b_p = 0;
  float b_pt = 0;
  float b_eta = 0;
  short b_q = 0;
  short b_ntpc = 0;
  float b_dedx = 0;      // = TrackAnalysisUtils::calc_dedx (what KFP and Collect's dedxKFP use)
  short b_clean = 0;     // 1 = Si-matched with a measured crossing != 0 (v4: replaces dedx_dl, the old calib correction overshoots)
  short b_nsimatch = 0;  // number of Si+TPC seed pairs (SvtxTrackSeedContainer) with this TPC seed
  short b_xing = 0;      // crossing on the Si+TPC pair seeds if all agree; SHRT_MAX no match; SHRT_MIN pairs disagree
  float b_zmean = 0;     // mean raw cluster z (crossing 0 assumed: a drift-time proxy)
  float b_zabsmean = 0;  // mean |z|
  float b_sidefrac = 0;
  float b_zcabsmean = -1;  // mean crossing-corrected |z| (0 = CM = longest drift), only for clean seeds, else -1  // fraction of clusters with z > 0
  short b_matched = 0;   // 1 = TPC seed of a production track
  float b_trkp = -1;
  float b_trkpt = -1;
  float b_trkquality = -1;
  short b_trknsil = -1;
  short b_trkcrossing = -1;
};

#endif
