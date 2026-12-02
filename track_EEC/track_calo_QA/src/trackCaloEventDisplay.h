#ifndef TRACKCALOQA_TRACKCALOEVENTDISPLAY_H
#define TRACKCALOQA_TRACKCALOEVENTDISPLAY_H

/*
 * Event display output for single data events with tracks, seeds, clusters, calo towers and jets.
 *
 * For every selected event it writes
 *   1. <outdir>/event_<run>_<event>.json : sPHENIX web event display format
 *      (https://www.sphenix.bnl.gov/edisplay/), laid out like the sPHENIXDisplayEventCache files
 *      with calorimeters and tracks: helix tracks coloured by crossing in two collections (JET =
 *      within dR < 0.4 of a jet, ALL = the others), seed clusters (ALL hits), calo towers
 *      (CEMC / HCALIN / HCALOUT) and calibrated jets.
 *      event_<run>_<event>_xing0.json: the same with only the crossing-0 tracks and their clusters.
 *   2. one entry in the TTree "evd" of <outdir>/<filename>.root, read by drawEventDisplay.C, with
 *      everything needed to redraw the event for any crossing hypothesis: every TPC cluster has
 *      z at crossing 0 and dz per crossing (from the geometry, distortion corrections included).
 *
 * Event selection: either an explicit list of (run, event) (addEvent), or automatic: an MBD
 * crossing-0 vertex with |z| < mbdZCut, a calibrated jet with pT > jetPtMin and |eta| < jetEtaMax,
 * and at least minBadJetTracks tracks (pT > trkPtMin, dR < 0.4 to such a jet) whose crossing is
 * not 0 (unset counts as not 0). minBadJetTracks = 0 takes every jet event. At most maxEvents
 * events are written.
 *
 * Needs the ActsGeometry node (TrackingInit) and the clusters, in data the TRKR_CLUSTER_SEED
 * container of the DST_TRKR_TRACKS / DST_TRKR_SEED files (only clusters used by seeds).
 */

#include <fun4all/SubsysReco.h>

#include <tpc/TpcGlobalPositionWrapper.h>

#include <climits>
#include <set>
#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;
class TFile;
class TTree;

class trackCaloEventDisplay : public SubsysReco
{
 public:
  explicit trackCaloEventDisplay(const std::string &name = "trackCaloEventDisplay");
  ~trackCaloEventDisplay() override = default;

  int Init(PHCompositeNode *topNode) override;
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setOutDir(const std::string &d) { m_outDir = d; }
  void setOutFileName(const std::string &f) { m_outFile = f; }  // without .root
  void setJetNodeName(const std::string &n) { m_jetNode = n; }
  void setClusterNodeName(const std::string &n) { m_clusNode = n; }
  void setJetPtMin(float v) { m_jetPtMin = v; }
  void setJetEtaMax(float v) { m_jetEtaMax = v; }
  void setMbdVertexCut(float v) { m_mbdZCut = v; }
  void setTrackPtMin(float v) { m_trkPtMin = v; }
  void setMinBadJetTracks(int n) { m_minBadJetTracks = n; }
  void setMaxEvents(int n) { m_maxEvents = n; }
  void setTowerEMin(float e) { m_towerEMin = e; }
  // TPC distortion corrections when placing clusters: off, the DST clusters are already corrected
  void setApplyDistortionCorrections(bool b) { m_applyDistortion = b; }
  // radius [cm] the JSON track helices are drawn out to (default: OHCal front face of the display);
  // tracks too soft to reach it, or all tracks if <= 0, end at their outermost cluster
  void setTrackDrawRadius(float r) { m_trkDrawR = r; }
  void setWriteJson(bool b) { m_writeJson = b; }
  // also write event_<run>_<event>_xing0.json: only crossing-0 tracks and their clusters
  void setWriteXing0Json(bool b) { m_writeXing0Json = b; }
  void addEvent(int run, int evt) { m_eventList.insert({run, evt}); }

 private:
  void resetBranches();
  void writeJson(const std::string &fname, bool xing0Only) const;

  // ---------------- settings
  std::string m_outDir{"."};
  std::string m_outFile{"eventDisplay"};
  std::string m_jetNode{"AntiKt_Tower_r04_calib"};
  std::string m_clusNode{"TRKR_CLUSTER_SEED"};
  float m_jetPtMin{15};
  float m_jetEtaMax{0.7};
  float m_mbdZCut{10};
  float m_trkPtMin{0.5};
  int m_minBadJetTracks{2};
  int m_maxEvents{50};
  bool m_applyDistortion{false};
  float m_trkDrawR{183.3};
  float m_towerEMin{0.05};  // as in the sPHENIXDisplayEventCache files
  bool m_writeJson{true};
  bool m_writeXing0Json{true};
  std::set<std::pair<int, int>> m_eventList;

  int m_nWritten{0};
  long m_nSeen{0};
  TpcGlobalPositionWrapper m_globalPos;

  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};

  // ---------------- tree contents (one entry per selected event)
  int b_run{0};
  int b_evt{0};
  float b_mbdZ{0};
  float b_vdrift{0};  // cm/ns, from ActsGeometry
  // SVTX vertices
  std::vector<float> v_x, v_y, v_z;
  std::vector<int> v_id, v_xing, v_ntrk;
  // calibrated jets (all with pT > 5 GeV)
  std::vector<float> j_pt, j_eta, j_phi, j_e;
  // towers above threshold: calo 0 = EMCal, 1 = IHCal, 2 = OHCal; eta at z = 0 and from the MBD vertex
  std::vector<int> t_calo;
  std::vector<float> t_eta, t_etaV, t_phi, t_e;
  // clusters: det 0 MVTX, 1 INTT, 2 TPC, 3 TPOT. z0 = z for crossing 0, dzdx = dz per crossing
  // (0 outside the TPC); dispXing = crossing used for the display (track, else seed, else 0)
  std::vector<float> c_x, c_y, c_z0, c_dzdx, c_adc;
  std::vector<int> c_layer, c_det, c_dispXing;
  // tracks; their clusters are trkClu[t_first .. t_first + t_n)
  std::vector<int> k_id, k_q, k_xing, k_nmvtx, k_nintt, k_ntpc, k_ntpot, k_vtxid, k_siIdx, k_tpcIdx, k_first, k_n;
  std::vector<float> k_pt, k_eta, k_phi, k_quality, k_dcaxy, k_dcaz, k_dRjet, k_pcax, k_pcay, k_pcaz;
  std::vector<int> trkClu;
  // silicon seeds (index in SiliconTrackSeedContainer)
  std::vector<int> s_idx, s_xing, s_first, s_n;
  std::vector<float> s_pt, s_eta, s_phi, s_z;
  std::vector<int> siClu;
  // TPC seeds (index in TpcTrackSeedContainer)
  std::vector<int> p_idx, p_q, p_xing, p_first, p_n;
  std::vector<float> p_pt, p_eta, p_phi, p_z;
  std::vector<int> tpcClu;
  // TPC-Si pairs of SvtxTrackSeedContainer: pair crossing, geometric estimate, decision category
  // (0 Si = TPC, 1 took Si, 2 took TPC, 3 unset, 4 other)
  std::vector<int> m_tpcIdx, m_siIdx, m_xing, m_est, m_cat;
};

#endif  // TRACKCALOQA_TRACKCALOEVENTDISPLAY_H
