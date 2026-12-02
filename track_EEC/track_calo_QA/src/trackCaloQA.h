// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef TRACKCALOQA_H
#define TRACKCALOQA_H

// Track / seed vs calo jet QA that runs on simulation and data with the same code.
//
// Reco (data and sim): calo jets, then tracks and TPC / silicon / matched seeds within
// dR < 0.4 of the jet axis. Counts and summed pT per jet for charged pT > 0.2, 0.5, 1.0 GeV,
// at successive cut levels. Vertex counts, toward/transverse/away regions, track-to-jet
// geometry, DCA vs phi, crossing assignment, cluster counts and silicon-TPC matching.
//
// Truth (sim only, filled when G4TruthInfo is present): anti-kT R = 0.4 jets from all visible
// primary particles, then the same counts with charged primaries. Truth-reco jet matching,
// tracking and seeding efficiency (inclusive and in jets), and track truth origin.
//
// Event selection for the reco part is the same as trackEEC / seedJetQA.

#include <fun4all/SubsysReco.h>

#include <array>
#include <climits>
#include <cmath>
#include <cstdint>
#include <deque>
#include <map>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TH1;
class TH1D;
class TH2D;
class TH3D;
class TTree;
class PHG4TruthInfoContainer;
class Jet;
class TowerInfoContainer;

// Snapshot of SvtxTrack::get_vertex_id() as read from the DST. GlobalVertexReco re-associates every
// track whose vertex id is not a GlobalVertexMap key; with setVertexType(GlobalVertex::MBD) that map
// holds only the MBD vertex (id 0), so afterwards every track reads 0. Register this module BEFORE
// GlobalVertexReco and pass it to trackCaloQA::setVertexIdCache().
class TrackVertexIdCache : public SubsysReco
{
 public:
  explicit TrackVertexIdCache(const std::string &name = "TrackVertexIdCache")
    : SubsysReco(name)
  {
  }
  int process_event(PHCompositeNode *topNode) override;
  // DST vertex id of the track, UINT_MAX if the track was not in the SvtxTrackMap this event
  unsigned int get(unsigned int trackKey) const
  {
    const auto it = m_ids.find(trackKey);
    return it == m_ids.end() ? UINT_MAX : it->second;
  }

 private:
  std::map<unsigned int, unsigned int> m_ids;
};

class trackCaloQA : public SubsysReco
{
 public:
  trackCaloQA(const std::string &name = "trackCaloQA");
  ~trackCaloQA() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetOutfileName(const std::string &name) { m_outfileName = name; }
  void setJetNodeName(const std::string &name) { m_jetNodeName = name; }
  void setVertexCut(float cut) { m_vtxZCut = cut; }
  void setMbdVertexCut(float cut) { m_mbdZCut = cut; }
  void setJetPtMin(float cut) { m_jetPtMin = cut; }
  // calo-jet cleaning on the calo energy fractions of the raw jet: keep ohMin < OHCal fraction < ohMax,
  // IHCal fraction < ihMax and emMin < EMCal fraction < emMax. A value < 0 switches that bound off; with any
  // bound on, jets without finite fractions are dropped
  void setJetOhFracMax(float ohMax) { m_jetOhFracMax = ohMax; }
  void setJetOhFracRange(float ohMin, float ohMax)
  {
    m_jetOhFracMin = ohMin;
    m_jetOhFracMax = ohMax;
  }
  void setJetIhFracMax(float ihMax) { m_jetIhFracMax = ihMax; }
  void setJetEmFracRange(float emMin, float emMax)
  {
    m_jetEmFracMin = emMin;
    m_jetEmFracMax = emMax;
  }
  // false (default): fractions from FastJetAlgoSub (Jet::get_ohcal_frac / get_emcal_frac, no IHCal fraction).
  // true: as TimingCut and jetTimingCalib, sum of the raw jet's constituent tower energies in
  // TOWERINFO_CALIB_HCALOUT / _HCALIN / _CEMC_RETOWER divided by the raw jet E
  void setJetFracFromTowers(bool b) { m_jetFracFromTowers = b; }
  // read the TimingCut decision (PdbParameterMap m_timingCutNode on the PAR node) into the h_tcut_* histograms;
  // with setApplyTimingCut(true) events failing it are also dropped. Which flags must pass is set by setTimingCutMode:
  // kTcAny (default): failAnyTimeCut must be 0 (lead-jet time and dijet Delta t, plus MBD only if TimingCut aborts on it);
  // kTcLeadMbd: passLeadtCut and passMbdDtCut (as VandyJetDSTSkimmer, no dijet requirement)
  enum TimingCutMode { kTcAny = 0, kTcLeadMbd = 1 };
  void setTimingCutNodeName(const std::string &name) { m_timingCutNode = name; }
  void setApplyTimingCut(bool b) { m_applyTimingCut = b; }
  void setTimingCutMode(int mode) { m_timingCutMode = mode; }
  // keep only calo jets with at least one crossing-0 Si seed p_T > 0.5 within the cone (removes the data jets
  // with no in-time silicon activity: fakes, background, other crossings). Needs the seed containers; applied
  // after the calo-fraction cuts and before every per-jet histogram (h_jetFrac and the truth part are unaffected)
  void setRequireJetSiSeed(bool b) { m_requireJetSiSeed = b; }
  void setDCACuts(float xy, float z)
  {
    m_dcaXYCut = xy;
    m_dcaZCut = z;
  }
  void setMinInttHits(int n) { m_minInttHits = n; }
  void setMinMvtxHits(int n) { m_minMvtxHits = n; }
  void setMinTPCHits(int n) { m_minTPCHits = n; }        // n_TPC >= n
  void setQualityCut(float cut) { m_qualityCut = cut; }  // SvtxTrack::get_quality() < cut
  // seeds have no vertex id: a seed is "in" a vertex if |z_seed - z_vtx| < this
  void setSeedDzCut(float cut) { m_seedDzCut = cut; }

  // ---- track-vertex choice
  // Crossing-0 SvtxVertices closer than mergeDz in z are merged first (one collision split by
  // PHSimpleVertexFinder's 0.05 cm pair-DCA linking); position = track-weighted mean.
  //   kVtxMbdMatch:   the merged vertex closest in z to the crossing-0 MBD vertex (the one the
  //                   tower jets are built with), required within mbdMatchDz. The MBD only picks
  //                   which vertex; every position used afterwards is the track vertex.
  //   kVtxMostTracks: the merged vertex with the most tracks (previous default; biases toward
  //                   the higher-multiplicity collision when there is pileup in crossing 0)
  enum VtxChoice
  {
    kVtxMbdMatch = 0,
    kVtxMostTracks,
    kVtxBusiestNearMbd  // v13: the vertex with the most tracks among those within the MBD match window
  };
  void setVertexChoice(int c) { m_vtxChoice = c; }
  void setVertexMergeDz(float dz) { m_vtxMergeDz = dz; }
  void setVertexMbdMatchDz(float dz) { m_vtxMbdMatchDz = dz; }
  // cross-check: keep only events with exactly one merged crossing-0 vertex
  void setRequireSingleVertex(bool b) { m_requireSingleVtx = b; }
  // track-to-vertex membership for crossing-0 tracks:
  //   kAssocDca: the merged vertex with the smallest |DCA_z| is the track's, if |DCA_z| < assocDz
  //   kAssocId:  SvtxTrack::get_vertex_id() is one of the merged vertex's ids. Unreliable with
  //              more than one crossing-0 vertex: PHSimpleVertexFinder gives tracks outside any
  //              vertex fit (e.g. < 3 MVTX clusters) a vertex with a signed-dz comparison bug.
  //              The id is overwritten by GlobalVertexReco; it is read from the DST through a
  //              TrackVertexIdCache (setVertexIdCache), without one kAssocId and h_trkAssoc_id_dca are wrong
  enum VtxAssoc
  {
    kAssocDca = 0,
    kAssocId
  };
  void setVertexAssoc(int a) { m_vtxAssoc = a; }
  // v12: kAssocList, the track belongs to the vertex whose SvtxVertex track list contains it (default from v12)
  static constexpr int kAssocList = 2;
  // ---- v12 options
  // TPC dE/dx: cluster node (data DST_TRKR_TRACKS: TRKR_CLUSTER_SEED, sim: TRKR_CLUSTER) and TPC geometry node
  void setClusterNodeName(const std::string &name) { m_clusterNode = name; }
  // tag / probe from the offline 0.8 x 0.8 trigger patches: tag = own patch E_T > tagMin, probe = patch not
  // overlapping the jet > probeMin. Sim patches are multiplied by patchScale first (data / sim patch response, 0.73)
  void setTagProbe(float tagMin, float probeMin, float patchScale)
  {
    m_tagOwnMin = tagMin;
    m_probeOtherMin = probeMin;
    m_patchScale = patchScale;
  }
  // track projection to the calorimeters: solenoid field and the radius where it ends (straight line beyond)
  void setFieldProjection(float bTesla, float coilR) { m_bField = bTesla; m_coilR = coilR; }
  void setVertexAssocDz(float dz) { m_vtxAssocDz = dz; }
  // DST track vertex ids saved before GlobalVertexReco (see TrackVertexIdCache)
  void setVertexIdCache(const TrackVertexIdCache *c) { m_vidCache = c; }
  // ---- v13 options (macros/v13_plan.md)
  // select calo jets by the matched raw (uncalibrated) jet pT >= setJetPtMin; every jet-pT axis then uses raw pT
  void setJetSelectRaw(bool b) { m_selectRaw = b; }
  // node whose jet with id = raw index gives the "calibrated" pT recorded next to raw pT (sim: data JES cross-check);
  // empty: the selection node (setJetNodeName)
  void setCalJetNodeName(const std::string &name) { m_calJetNode = name; }
  // calo phi offsets [rad] (EMCal, IHCal, OHCal) added to the jet axis for the corrected-axis histograms (h13_*C)
  void setCaloPhiOffset(float em, float ih, float oh)
  {
    m_phiOff[0] = em;
    m_phiOff[1] = ih;
    m_phiOff[2] = oh;
  }
  // switch off the truth part even if truth nodes are found
  void setDoTruth(bool b) { m_doTruth = b; }
  // TPC GEM load current (median over the undamaged GEM G4 IMon channels, interpolated at the event
  // BCO) from the TpcConditions node that TpcConditionsReco makes: a luminosity / collision-rate
  // proxy. The h_gem_* histograms are filled only in events where it is available (data)
  void setTpcConditionsNodeName(const std::string &name) { m_tpcCondNode = name; }

  // jet-sample stitching (sPHENIX Jet Structure TG prescription). Events are dropped before
  // anything else is filled when the leading truth jet in m_truthJetNode is outside [lo, hi),
  // or when the leading uncalibrated reco jet in m_rawRecoJetNode is above recoMax.
  // A value <= 0 switches that bound off. Every histogram fill (except h_sampleNorm) is weighted
  // by the cross section (pb) when it is set, and it is also stored in h_sampleNorm.
  void setLeadTruthJetWindow(float lo, float hi) { m_leadTruthLo = lo; m_leadTruthHi = hi; }
  void setTruthJetNodeName(const std::string &name) { m_truthJetNode = name; }
  void setLeadRecoJetMax(float max) { m_leadRecoMax = max; }
  void setRawRecoJetNodeName(const std::string &name) { m_rawRecoJetNode = name; }
  void setCrossSection(double pb) { m_xsec = pb; }
  // v15: OHCal single-tower jet cut. A selected jet whose highest-E constituent tower is in the OHCal fails when
  // E_lead / E_OH(3x3) >= fracMax (3x3 = lead tower + good neighbouring OHCal towers). mode 0 off, 1 keep the
  // passing jets, 2 keep only the failing jets (run two instances with modes 1 and 2 for the pass / fail sets)
  void setLeadOh3x3Cut(float fracMax, int mode)
  {
    m_leadOh3x3Max = fracMax;
    m_leadOhCutMode = mode;
  }
  // v15: events dropped by a filter registered before this module (MB pre-filter); called from that filter's End
  // (before this module's End). Added to h_sampleNorm bins 1 and 2 so the per-event normalisation stays right.
  void addPrefilteredEvents(long nRejected, long nSeen);
  // v16: GL1 scaler bit whose raw rate is used as the instantaneous-luminosity proxy (MBD N&S), node of the GL1 packet
  void setRateBit(int bit) { m_rateBit = bit; }
  void setGl1NodeName(const std::string &name) { m_gl1Node = name; }

  // charged-particle pT thresholds
  static constexpr int kNPt = 3;
  // objects: final tracks, TPC seeds, silicon seeds, matched (silicon + TPC) seeds, and matched
  // seeds that keep only the Si candidate closest in z to the TPC seed (one per TPC seed)
  enum ObjType
  {
    kTrk = 0,
    kTpc,
    kSi,
    kMatch,
    kMatchBest,
    kNObj
  };
  // cumulative track cut levels
  enum TrkLevel
  {
    kLvlAll = 0,
    kLvlXing0,
    kLvlLeadVtx,
    kLvlDCA,
    kLvlNIntt,
    kLvlNMvtx,
    kLvlNTPC,
    kLvlQuality,
    kNTrkLvl
  };
  // cumulative seed cut levels: all, crossing 0, |dz| to the lead vertex
  static constexpr int kNSeedLvl = 3;
  static constexpr int kNLvl = kNTrkLvl;  // level axis size of the shared histograms
  static constexpr int kNEffVar = 5;     // efficiency variables

 private:
  // one track or seed, with the highest cumulative level it passes. vtxLevel[v] is the
  // highest level it passes with vertex v (0 = lead, 1 = sub-lead crossing-0 vertex) as the
  // reference, or -1 if it is not in that vertex
  struct Cand
  {
    float pt{0};
    float eta{0};
    float phi{0};
    int charge{0};
    int level{-1};
    int vtxLevel[2]{-1, -1};
    short int xing{32767};  // crossing used for the crossing-0 level (32767 = SHRT_MAX = unset)
  };
  struct TruthPart
  {
    int id{0};
    float pt{0};
    float eta{0};
    float phi{0};
    int charge{0};
    int vtxId{0};
  };

  struct JetAxis
  {
    float pt{0};
    float eta{0};
    float phi{0};
    float t{std::numeric_limits<float>::quiet_NaN()};       // calo jets: E-weighted tower time [ns]
    float ohFrac{std::numeric_limits<float>::quiet_NaN()};  // calo jets: OHCal energy fraction
    float emFrac{std::numeric_limits<float>::quiet_NaN()};  // calo jets: EMCal energy fraction
    float ihFrac{std::numeric_limits<float>::quiet_NaN()};  // calo jets: IHCal energy fraction (tower method only)
    int rawId{-1};                                          // calo jets: index of the raw (uncalibrated) jet
    float ptCal{std::numeric_limits<float>::quiet_NaN()};   // v13: calibrated pT (pt is raw pT with setJetSelectRaw)
  };

  // counts and summed pT of cands with pT > each cut, per level, in each jet cone and in the
  // perpendicular cones (cands already in a jet cone are not counted there), and per event in the
  // toward / transverse / away regions of jets[0]. n, s index: ((c * 2 + cone) * nJets + ij) * nLvl + L;
  // reg index: (c * 3 + region) * nLvl + L
  void countCones(const std::vector<Cand> &cands, int nLvl, const std::vector<JetAxis> &jets,
                  std::vector<double> &n, std::vector<double> &s, std::vector<double> &reg) const;

  static double dphi(double a, double b);  // signed, in [-pi, pi]
  int pdgCharge(int pid);
  int nLevels(int obj) const { return obj == kTrk ? (int) kNTrkLvl : kNSeedLvl; }

  void bookReco();
  void bookTruth();
  TH1D *H1(const std::string &name, const std::string &title, int nx, double xlo, double xhi);
  TH1D *H1(const std::string &name, const std::string &title, int nx, const double *xb);
  TH2D *H2(const std::string &name, const std::string &title, int nx, double xlo, double xhi, int ny, double ylo, double yhi);
  TH2D *H2(const std::string &name, const std::string &title, int nx, const double *xb, int ny, double ylo, double yhi);
  TH3D *H3(const std::string &name, const std::string &title, int nx, double xlo, double xhi, int ny, double ylo, double yhi, int nz, double zlo, double zhi);
  TH3D *H3(const std::string &name, const std::string &title, int nx, const double *xb, int ny, const double *yb, int nz, const double *zb);
  void labelLevels(TH1 *h, int obj, char axis);

  TFile *outfile{nullptr};
  std::vector<TH1 *> m_hists;
  std::map<int, int> m_chargeCache;

  std::string m_outfileName{"trackCaloQA.root"};
  std::string m_jetNodeName{"AntiKt_Tower_r04_calib"};

  float m_vtxZCut{10};
  float m_mbdZCut{10};
  float m_jetPtMin{15};  // calo and truth jets; sim stitching starts at Jet12 (truth jets > 14 GeV)
  float m_jetEtaMax{0.7};
  float m_jetOhFracMin{-1};
  float m_jetOhFracMax{-1};
  float m_jetIhFracMax{-1};
  float m_jetEmFracMin{-1};
  float m_jetEmFracMax{-1};
  bool m_jetFracFromTowers{false};
  std::string m_timingCutNode{"TimingCutParams"};
  bool m_applyTimingCut{false};
  int m_timingCutMode{kTcAny};
  bool m_requireJetSiSeed{false};
  float m_coneR{0.4};
  float m_partEtaMax{1.1};
  float m_dcaXYCut{0.5};
  float m_dcaZCut{0.2};
  int m_minInttHits{1};
  int m_minMvtxHits{2};
  int m_minTPCHits{25};    // n_TPC > 24
  float m_qualityCut{10};  // track quality < 10
  float m_seedDzCut{2};
  int m_vtxChoice{kVtxMbdMatch};
  float m_vtxMergeDz{0};       // cm; v12: 0 = no merging, each crossing-0 vertex on its own
  float m_vtxMbdMatchDz{6.0};  // cm, ~3 x the MBD - track vertex resolution in sim
  bool m_requireSingleVtx{false};
  int m_vtxAssoc{kAssocList};
  float m_vtxAssocDz{2.0};     // cm, looser than the DCA_z level so that level still cuts
  bool m_doTruth{true};
  std::string m_tpcCondNode{"TpcConditions"};
  bool m_gemOk{false};  // this event has a GEM current
  float m_gem{-1};      // this event's GEM load current
  float m_leadTruthLo{-1};
  float m_leadTruthHi{-1};
  float m_leadRecoMax{-1};
  std::string m_truthJetNode{"AntiKt_Truth_r04"};
  std::string m_rawRecoJetNode{"AntiKt_Tower_r04"};
  double m_xsec{0};
  double m_w{1};  // per-event fill weight: m_xsec, or 1 when no cross section is set

  // per-file normalisation, sums correctly under hadd. bins: 1 events processed,
  // 2 cross section [pb] x events processed (so sigma = bin 2 / bin 1), 3 events passing the
  // sample cuts, 4 events dropped by the truth-jet window, 5 dropped by the reco-jet maximum.
  // A sample's weight per event is sigma / (events processed).
  TH1D *h_sampleNorm{nullptr};
  TH1D *h_leadTruthJetPt{nullptr};     // before / after the sample cuts: see bin labels
  TH1D *h_leadTruthJetPt_acc{nullptr};
  TH1D *h_leadRawRecoJetPt_acc{nullptr};

  // ---------------- reco: event, vertices, jets
  TH1D *h_evtCutflow{nullptr};
  TH1D *h_nJets{nullptr};  // selected calo jets; per-jet normalisation
  TH1D *h_jetPt{nullptr};
  TH2D *h_jetEtaPhi{nullptr};
  // selected calo jets: x eta, y phi, z 0 = no crossing-0 Si seed pT > 0.5 in cone & 15 <= pT < 20, 1 = with one & 15-20,
  // 2 = none & pT >= 20, 3 = with one & pT >= 20 (where the jets without in-time silicon activity sit)
  TH3D *h_jetEtaPhi_si{nullptr};
  // QA of jets without a crossing-0 Si seed (h_ns_*). "class" axis everywhere = as h_jetEtaPhi_si:
  // 0 = no crossing-0 Si seed pT > 0.5 in cone & 15 <= pT < 20, 1 = some & 15-20, 2 = none & pT >= 20, 3 = some & pT >= 20.
  // Tower quantities use the raw-jet constituents (TOWERINFO_CALIB_*); calo 0 = EMCal (retowered), 1 = IHCal, 2 = OHCal.
  TH3D *h_ns_leadFrac{nullptr};    // x lead tower E / raw jet E, y calo of the lead tower, z class
  TH3D *h_ns_leadMap{nullptr};     // x lead tower ieta, y iphi, z class * 3 + calo
  TH3D *h_ns_leadTime{nullptr};    // x lead tower time [samples], y calo, z class
  TH3D *h_ns_leadChi2{nullptr};    // x log10 lead tower chi2, y calo, z class
  TH2D *h_ns_leadStatus{nullptr};  // x status bit of the lead tower, y class
  TH3D *h_ns_lead2{nullptr};       // x lead tower E / raw jet E, y 2nd tower E / lead tower E, z class
  TH2D *h_ns_nTwr{nullptr};        // x constituent towers with E > 0.1 GeV, y class
  TH2D *h_ns_width{nullptr};       // x E-weighted <dR> of constituent towers to the jet axis, y class
  TH3D *h_ns_frac{nullptr};        // x OHCal fraction, y EMCal fraction, z class
  TH3D *h_ns_mbdQ_nSi{nullptr};    // x MBD charge sum N+S, y crossing-0 Si seeds pT > 0.5 in cone, z 0 = 15-20 GeV, 1 = >= 20 GeV
  TH3D *h_ns_mbdQNS{nullptr};      // x MBD charge S, y MBD charge N, z class
  TH3D *h_ns_mbdNpmt{nullptr};     // x MBD PMTs hit S, y N, z class
  TH3D *h_ns_nSiEvt{nullptr};      // x crossing-0 Si seeds pT > 0.5 in the event outside the jet cone, y in cone, z 0 = 15-20 GeV, 1 = >= 20 GeV
  TH2D *h_ns_nSiAnyX{nullptr};     // x Si seeds pT > 0.5 in cone, any crossing (incl. unset), y class
  TH2D *h_ns_siXing{nullptr};      // x crossing of Si seeds pT > 0.5 in cone (last bin unset), y class
  TH2D *h_ns_nTrkEvt{nullptr};     // x tracks passing all cuts pT > 0.5 in the event outside the cone, y class
  TH2D *h_ns_vtxNtrk{nullptr};     // x tracks in the lead vertex, y class
  TH2D *h_ns_nVtx0{nullptr};       // x crossing-0 track vertices, y class
  TH2D *h_ns_vtxMbdDz{nullptr};    // x z_vtx - z_MBD [cm], y class
  TH2D *h_ns_vtxZ{nullptr};        // x lead vertex z [cm], y class
  TH3D *h_ns_lead{nullptr};        // x 0 = leading selected jet, 1 = not, y selected jets in the event, z class
  TH3D *h_ns_dijet{nullptr};       // x |dphi| to the highest-pT other selected jet (-0.1 = none), y pT_other / pT, z class
  TH2D *h_ns_run{nullptr};         // x run, y class
  // beam-halo test (tower grid 24 x 64, all calos): a halo muon runs along z at fixed phi through the whole OHCal
  TH3D *h_ns_shape{nullptr};       // x E-weighted RMS of constituent tower ieta, y RMS of iphi (around the lead tower), z class
  TH2D *h_ns_colFrac{nullptr};     // x largest single-iphi column energy / jet constituent energy, y class
  TH3D *h_ns_tGrad{nullptr};       // x slope of OHCal constituent tower time vs ieta [samples / tower] (E > 0.3, >= 3 towers), y 0 = jet eta < 0, 1 = >= 0, z class
  TH3D *h_ns_stripN{nullptr};      // x OHCal towers E > 0.2 GeV in the lead tower's iphi +-1 strip with |dieta| > 4 (outside the jet), y same 16 iphi away (control), z class
  TH3D *h_ns_stripE{nullptr};      // x OHCal energy in that strip outside the jet [GeV], y control strip, z class
  TH3D *h_ns_stripIH{nullptr};     // x IHCal towers E > 0.1 GeV in that strip outside the jet, y control strip, z class
  TH2D *h_jetEta_vtxZ{nullptr};
  TH2D *h_jetEta_mbdZ{nullptr};
  TH1D *h_nVtx_all{nullptr};
  TH1D *h_nVtx_xing0{nullptr};
  TH2D *h_vtxNtrk_lead_sub{nullptr};
  TH1D *h_vtxZ{nullptr};
  TH2D *h_vtxXY{nullptr};
  TH2D *h_vtxZ_mbdZ{nullptr};
  TH1D *h_vtx_dz_lead_sub{nullptr};
  // vertex-choice diagnostics, events passing the MBD |z| cut (before the vertex choice)
  TH2D *h_vtxGrp_nRaw_nMerged{nullptr};  // crossing-0 vertices before / after merging
  TH2D *h_vtxGrp_mbdDz_12{nullptr};      // >= 2 merged: |z - z_MBD| of the closest (x) and 2nd closest (y)
  TH1D *h_vtxGrp_choice{nullptr};        // 1 merged vertex / >= 2 and MBD-closest = most tracks / >= 2 and they differ
  TH1D *h_vtxSel_mbdDz{nullptr};         // z_chosen - z_MBD before the match cut
  // crossing-0 tracks in events with a chosen vertex: membership by vertex id (x) vs by DCA_z (y)
  TH2D *h_trkAssoc_id_dca{nullptr};
  TH1D *h_mbdQsum{nullptr};
  // the vertex the tower jets were actually built with, read from the raw jet container
  // (m_rawRecoJetNode: has_zvertex / get_vertex_z), whatever vertex type the macro chose
  TH1D *h_jetVtx_has{nullptr};         // 0 = jets built without a vertex (z = 0), 1 = with one
  TH1D *h_jetVtx_dz{nullptr};          // z_jet vertex - z_lead crossing-0 track vertex
  TH1D *h_jetVtx_dzMbd{nullptr};       // z_jet vertex - z_MBD (crossing-0 MBD vertex)
  TH2D *h_dEta_jetVtxDz{nullptr};      // tracks pT > 0.5 at lead-vtx level, |dphi| < R: x z_jet vtx - z_lead, y deta

  // wrong-crossing fraction of the jet-associated multiplicity with proper errors, pT > 0.2.
  // Per jet x = N_jet(all) - N_perp(all), y = x(all) - x(crossing 0) (objects that fail the
  // crossing-0 cut). y bins: 0 sum w x, 1 sum w y, 2 sum w^2 x^2, 3 sum w^2 y^2, 4 sum w^2 x y,
  // 5 sum w (jets). f = sum w y / sum w x, var(f) = (S_yy - 2 f S_xy + f^2 S_xx) / (sum w x)^2.
  TH2D *h_lostSums[kNObj]{};
  // crossing of objects with pT > 0.2 in the jet cone (y = 0) and the perpendicular cone (y = 1),
  // x = crossing (last bin = unset), z = jet pT. Tracks: track crossing; Si / TPC seeds: their own;
  // matched: a crossing-0 pair if any, else the first pair; closest-dz matched: that pair
  TH3D *h_xingCone[kNObj]{};

  // ---------------- reco: the requested per-jet counts. [obj][pT cut]([cone: 0 jet, 1 perp])
  // x = jet pT, y = count or summed pT, z = cut level
  TH3D *h_nCone[kNObj][kNPt][2]{};
  TH3D *h_sumPtCone[kNObj][kNPt][2]{};
  TH3D *h_chFrac[kNObj][kNPt]{};  // summed pT in jet cone / jet pT
  // per event, relative to the leading calo jet: [region 0 toward, 1 transverse, 2 away]
  TH3D *h_nRegion[kNObj][kNPt][3]{};
  // objects in [0] the lead and [1] the sub-lead crossing-0 vertex: x = level, y = count
  TH2D *h_nInVtx[kNObj][kNPt][2]{};

  // ---------------- reco: geometry relative to the calo jet axis (objects with pT > 0.5 unless noted)
  TH3D *h_dEtaDPhi[kNObj]{};     // x dphi, y deta, z level
  TH3D *h_dEta_vtxZ[kNObj]{};    // x lead vertex z, y deta (|dphi| < R), z level
  TH3D *h_dPhi_pt[kNObj][2]{};   // [charge -, +]: x dphi (|deta| < R), y pT (all pT), z level
  TH3D *h_dR_pt[kNObj]{};        // radial profile: x dR, y pT (all pT), z level

  // ---------------- reco: inclusive object QA (events passing the full selection)
  TH3D *h_etaPhi[kNObj]{};       // x eta, y phi, z level
  TH2D *h_pt_lvl[kNObj]{};
  TH2D *h_nMvtx_lvl{nullptr};
  TH2D *h_nIntt_lvl{nullptr};
  TH2D *h_nTpc_lvl{nullptr};
  TH2D *h_nTpot_lvl{nullptr};
  TH2D *h_chi2_lvl{nullptr};
  TH2D *h_quality_lvl{nullptr};   // SvtxTrack::get_quality() vs level
  TH3D *h_quality_dRjet{nullptr};
  TH3D *h_dcaXY_phi{nullptr};     // DCA_xy to the lead vertex vs track phi, crossing-0 tracks
  TH3D *h_dcaXY0_phi{nullptr};    // DCA_xy to (0, 0, z_vtx) vs track phi
  TH3D *h_dcaXY_pt{nullptr};
  TH3D *h_dcaZ_eta{nullptr};
  TH2D *h_xing_nIntt{nullptr};    // all tracks, crossing (last bin = unset) vs INTT clusters
  TH3D *h_xingStat_pt_eta{nullptr};  // x pT, y eta, z: 0 crossing 0, 1 other crossing, 2 unset
  TH2D *h_xingStat_nSil{nullptr};
  TH3D *h_nTpc_dRjet{nullptr};    // x dR to the closest selected calo jet, y TPC clusters, z level
  TH3D *h_nSil_dRjet{nullptr};
  TH3D *h_chi2_dRjet{nullptr};
  TH3D *h_nTrk_mbdQ{nullptr};     // tracks pT > 0.2 per event: x MBD charge sum, y count, z level

  // ---------------- reco: silicon-TPC matching
  TH3D *h_tpcMatch_pt_eta{nullptr};  // TPC seeds: z = 0 no Si candidate, 1 candidate, 2 crossing-0 candidate
  TH2D *h_tpcMatch_phi{nullptr};
  TH2D *h_tpcMatch_dRjet{nullptr};
  TH2D *h_candDEta_pt{nullptr};
  TH2D *h_candDPhi_pt{nullptr};
  TH2D *h_candDZ_pt{nullptr};         // crossing-0 candidates
  TH2D *h_tpcNCand_pt{nullptr};
  // per TPC-Si pair (entry of SvtxTrackSeedContainer): how its crossing was decided.
  // category: 0 Si crossing = TPC crossing, 1 pair took the Si crossing (TPC differs),
  // 2 pair took the TPC crossing (Si differs), 3 pair crossing unset, 4 none of these.
  // x = TPC seed pT, y = category, z = 0 all pairs, 1 TPC seed within R of a selected calo jet
  TH3D *h_pairXingCat{nullptr};
  TH2D *h_pairXing_siTpc{nullptr};    // x Si-seed crossing, y TPC-seed crossing (unset in the last bin)
  TH2D *h_pairXing_estDiff{nullptr};  // x TPC seed pT, y pair crossing - geometric (z-mismatch) estimate
  // x number of Si candidates of the TPC seed, y z_TPC - z_Si, z = 0 every pair, 1 crossing-0 pairs
  TH3D *h_candDZ_nCand{nullptr};
  // distinct Si seeds per TPC seed (duplicate pairs counted once) vs the raw pair count
  TH2D *h_tpcNCandUnique_pt{nullptr};
  TH2D *h_tpcNCand_rawUnique{nullptr};  // x raw candidates, y distinct Si seeds
  // calo jet timing (E-weighted constituent tower time, towers > 0.2 GeV) per selected jet
  TH3D *h_tc_nSi{nullptr};    // x jet pT, y crossing-0 Si seeds pT > 0.5 in the cone, z jet time - MBD t0
  TH3D *h_tc_nTrk{nullptr};   // same, tracks pT > 0.5 passing all cuts
  TH3D *h_tc_leadT{nullptr};  // x jet pT, y jet time, z = 0 no / 1 some crossing-0 Si seeds pT > 0.5 in the cone
  TH3D *h_tc_dtMbd{nullptr};  // x jet pT, y jet time - MBD t0, same z
  // OHCal energy fraction of the calo jet (FastJetAlgoSub), z = 0 no crossing-0 Si seeds p_T > 0.5 in the cone,
  // 1 a crossing-0 track + with 0.75 < p_T < 2 and 0.3 < (phi - phi_jet) p_T < 0.65 (its OHCal impact point),
  // 2 the mirrored window for a - track (control), 3 other jets
  TH3D *h_oh_cls{nullptr};
  // crossing-0 tracks 0.75 < p_T < 2, |Delta eta| < 0.4, jets 15-30 GeV: x (phi - phi_jet) p_T, y jet OHCal fraction, z 0 = -, 1 = +
  TH3D *h_oh_dphiPt{nullptr};
  // calo jets passing pT and eta, before the calo-fraction cuts: x OHCal fraction, y EMCal fraction, z 0 = fails, 1 = passes them
  TH3D *h_jetFrac{nullptr};
  // same jets: x IHCal fraction (tower method; NaN otherwise, not filled), y jet pT, z 0 = fails, 1 = passes the fraction cuts
  TH3D *h_jetIhFrac{nullptr};
  // TimingCut, events with a selected calo jet (before m_applyTimingCut): x leading jet time, y corrected time
  // (corrMaxJett), z leading-jet OHCal fraction as TimingCut computes it
  TH3D *h_tcut_t{nullptr};
  // x leading selected calo jet pT, y bits passLeadt | passDeltat << 1 | passMbdDt << 2 (8 = no TimingCut node),
  // z 0 = no / 1 = some crossing-0 Si seeds p_T > 0.5 in the leading jet cone
  TH3D *h_tcut_flags{nullptr};
  // x leading selected calo jet pT, y corrMaxJett - mbd_time
  TH2D *h_tcut_dtMbd{nullptr};

  // Jet-trigger emulation: E_T sums of calibrated good towers (retowered EMCal + IHCal + OHCal, 24 x 64 grid) in
  // 8 x 8 (0.8 x 0.8) windows, stride 2 in eta and phi (phi wraps), like the L1 jet patches. Per selected calo jet:
  // own = max patch whose window contains the jet axis, other = max patch that does not overlap the jet cone
  // (|deta| > 0.8 or |dphi| > 0.8 between patch centre and jet axis), event = max patch of the event.
  // Selected calo jets (after all jet cuts), tracks pT > 0.5 passing all cuts / crossing-0 Si seeds pT > 0.5:
  // x jet pT, y count, z patch E_T [GeV]
  TH3D *h_trg_nTrk[3]{};  // own, other, event
  TH3D *h_trg_nSi[3]{};
  // x jet pT, y own patch E_T, z other patch E_T
  TH3D *h_trg_ownOther{nullptr};
  // x jet pT, y EMCal fraction, z own patch E_T
  TH3D *h_trg_emFrac{nullptr};
  // x jet pT, y tracks (all cuts) in cone, z EMCal fraction
  TH3D *h_trg_nTrkEm{nullptr};
  // events with a selected calo jet: x leading jet pT, y event max patch E_T
  TH2D *h_trg_evtPatch{nullptr};
  std::string m_towerPrefix{"TOWERINFO_CALIB"};
  bool m_trgWarned{false};
  int m_tcFlags{8};

  // Si seeds: crossing (last bin = unset) vs INTT clusters on the seed, and crossing status
  // (0 crossing 0, 1 other, 2 unset) vs INTT (y) and MVTX (z) clusters
  TH2D *h_siXing_nIntt{nullptr};
  TH3D *h_siXingStat_nIntt_nMvtx{nullptr};
  // inclusive crossing of each object type, pT > 0.2 (matched: the pair used, see h_xingCone)
  TH1D *h_xingAll[kNObj]{};
  // wrong-crossing sums (as h_lostSums) for 15 < pT^jet < 70 GeV, x = number of track vertices
  // not at crossing 0 in the event (out-of-time pileup proxy)
  TH2D *h_lostSumsVtx[kNObj]{};

  // ---------------- reco vs the TPC GEM load current (x axis of every h_gem_* histogram; data only).
  // Each mirrors an existing histogram with the GEM current as an extra axis.
  TH1D *h_gem_avail{nullptr};    // all events reaching the reco selection: 0 = no GEM current, 1 = available
  TH2D *h_gem_cutflow{nullptr};  // y = h_evtCutflow step
  TH2D *h_gem_run{nullptr};      // selected events: x run number, y GEM current
  TH3D *h_gem_nVtx{nullptr};     // selected events: y vertices, z 0 all, 1 crossing 0, 2 not crossing 0, 3 merged crossing 0
  TH2D *h_gem_mbdQ{nullptr};     // selected events: y MBD charge sum
  TH3D *h_gem_nTrk{nullptr};     // tracks pT > 0.2 per selected event: y count, z level (h_nTrk_mbdQ)
  TH3D *h_gem_xingStat{nullptr}; // all tracks, selected events: y pT, z 0 xing 0, 1 other, 2 unset (h_xingStat_pt_eta)
  TH3D *h_gem_nTpc{nullptr};     // tracks: y TPC clusters, z level (h_nTpc_lvl)
  TH3D *h_gem_nSil{nullptr};     // tracks: y MVTX + INTT clusters, z level
  TH2D *h_gem_jetPt{nullptr};    // selected calo jets: y jet pT (h_jetPt), per-jet normalisation
  TH3D *h_gem_nCone[kNObj][kNPt][2]{};  // selected calo jets: y count in [jet / perp] cone, z level (h_nCone)
  TH3D *h_gem_nSiJet{nullptr};   // selected calo jets: y jet pT, z crossing-0 Si seeds pT > 0.5 in the cone (h_tc_nSi)
  TH3D *h_gem_nTrkJet{nullptr};  // same, tracks pT > 0.5 passing all cuts (h_tc_nTrk)
  TH3D *h_gem_ohFrac{nullptr};   // selected calo jets: y OHCal fraction, z 0 = no / 1 = some crossing-0 Si seeds pT > 0.5
  TH2D *h_gem_lostSums[kNObj]{}; // wrong-crossing sums as h_lostSums, 15 < pT^jet < 70
  TH2D *h_gem_tpcMatch{nullptr}; // TPC seeds pT > 0.5: y 0 no Si cand, 1 Si cand, 2 xing-0 Si cand (h_tpcMatch_phi)

  // ---------------- truth
  TH1D *h_truthEvtCutflow{nullptr};
  TH1D *h_tNJets{nullptr};
  TH1D *h_tJetPt{nullptr};
  TH2D *h_tJetEtaPhi{nullptr};
  TH2D *h_tNCone[kNPt][2]{};      // x truth jet pT, y charged count
  TH2D *h_tSumPtCone[kNPt][2]{};
  TH2D *h_tChFrac[kNPt]{};
  TH2D *h_tNRegion[kNPt][3]{};
  TH1D *h_tNVtx{nullptr};
  TH2D *h_tNInVtx[2]{};           // x pT cut, y charged primaries from the [lead / sub-lead] truth vertex
  TH2D *h_tDEtaDPhi{nullptr};
  TH2D *h_tDPhi_pt[2]{};
  TH2D *h_tDR_pt{nullptr};
  // charged truth primaries relative to the reco calo jet axis (reco-selected events)
  TH2D *h_tcDEta_vtxZ{nullptr};
  TH2D *h_tcDPhi_pt[2]{};
  TH2D *h_tcDR_pt{nullptr};

  // truth - reco jet matching (reco-selected events)
  TH1D *h_jetMatchDR{nullptr};
  TH2D *h_jetResp{nullptr};       // x truth jet pT, y reco / truth
  TH2D *h_jetDEta_tVtxZ{nullptr};  // reco - truth jet eta vs truth vertex z
  TH2D *h_jetDPhi_tPt{nullptr};
  TH2D *h_vtxDZ_truth{nullptr};   // x truth z, y lead reco vertex z - truth z
  TH1D *h_vtxDX_truth{nullptr};
  TH1D *h_vtxDY_truth{nullptr};
  TH3D *h_nTruth_nReco[kNObj][kNPt]{};  // matched jets: x truth charged in truth cone, y reco in reco cone, z level

  // efficiency: truth charged primaries |eta| < 1.1, pT > 0.2, in vertex-selected events.
  // variables: 0 pT, 1 eta, 2 phi, 3 truth vertex z, 4 dR to the closest truth jet. y: 0 all, 1 in a truth jet cone
  TH2D *h_effDen[kNEffVar]{};
  TH3D *h_effNum[kNObj][kNEffVar]{};  // z = level reached
  TH3D *h_dupl[kNObj]{};              // x truth pT, y reco objects matched to it, z level
  TH3D *h_trkOrigin{nullptr};         // x track pT, y origin, z level
  TH3D *h_trkOrigin_jet{nullptr};     // same, tracks in calo jet cones

  // =====================================================================================================
  // v12 (see macros/v12_plan.md). Tracks are "all cuts" (kLvlQuality, lead vertex) unless stated.
  // Jet category cat = si + 2 * role: si 0 = no crossing-0 Si seed pT > 0.5 in the cone, 1 = some;
  // role 0 all jets, 1 tag, 2 probe, 3 untagged (a jet can be tag and probe). Jet pT bins 15-20-25-30-40-60(+).
  std::string m_clusterNode{"TRKR_CLUSTER_SEED"};
  float m_tagOwnMin{15};
  float m_probeOtherMin{15};
  float m_patchScale{1};
  float m_bField{1.4};
  float m_coilR{1.5};
  bool m_dedxWarned{false};
  const TrackVertexIdCache *m_vidCache{nullptr};
  bool m_vidWarned{false};
  void bookV12();
  // section 1: per-jet QA by category
  TH2D *h12_jetPt{nullptr};       // x jet pT, y cat
  TH3D *h12_jetEtaPhi{nullptr};   // x eta, y phi, z cat
  TH3D *h12_ohFrac{nullptr};      // x OHCal fraction, y jet pT bin, z cat
  TH3D *h12_emFrac{nullptr};      // x EMCal fraction, y jet pT bin, z cat
  TH3D *h12_chFrac{nullptr};      // x sum pT (tracks pT > 0.2) / jet pT, y jet pT bin, z cat
  TH3D *h12_trkPt{nullptr};       // x track pT, y jet pT bin, z (cat * 2 + charge) * 2 + region (0 cone, 1 perp cone)
  TH3D *h12_dPhi{nullptr};        // x dphi (|deta| < R), y track pT, z (cat * 2 + charge) * 2 + (jet pT >= 25)
  TH3D *h12_dEta{nullptr};        // x deta (|dphi| < R), same y, z
  TH3D *h12_dR{nullptr};          // x dR, y track pT, z cat * 2 + charge
  // section 2: tag-probe pairs (|dphi| > 3pi/4), pair category = si_tag + 2 si_probe
  TH3D *h12_tpPair{nullptr};      // x tag pT, y probe pT, z pair category
  TH3D *h12_tpBal{nullptr};       // x probe pT / tag pT, y tag pT bin, z pair category
  TH2D *h12_tpDphi{nullptr};      // x |dphi|, y pair category
  // section 3: positive-track excess
  TH3D *h12_qPtEta{nullptr};      // x pT, y eta, z charge * 3 + region (0 event, 1 in a jet cone, 2 transverse to the lead jet)
  TH3D *h12_qPhi{nullptr};        // x phi, y pT, z charge * 3 + region
  TH3D *h12_qVz{nullptr};         // x vertex z, y pT, z charge
  TH3D *h12_qRun{nullptr};        // x run, y pT, z charge
  TH3D *h12_qGem{nullptr};        // x GEM current, y pT, z charge
  TH3D *h12_qLvl{nullptr};        // cut tracing: x level reached (filled for every level up to it), y pT, z charge * 2 + in cone
  TH3D *h12_qSeed{nullptr};       // all tracks (no cuts): x pT, y seed type (0 TPC+Si, 1 TPC only, 2 Si only), z charge * 2 + in cone
  TH3D *h12_ratTpc{nullptr};      // x track pT / TPC seed pT, y track pT, z charge * 2 + in cone
  TH3D *h12_ratSi{nullptr};       // x track pT / Si seed pT, same
  TH3D *h12_dqpt{nullptr};        // x q/pT(track) - q/pT(seed) [1/GeV], y track pT, z charge * 2 + (0 TPC seed, 1 Si seed)
  TH3D *h12_candDPhi{nullptr};    // Si candidates of TPC seeds: x TPC seed pT, y phi_TPC - phi_Si, z TPC seed charge
  TH3D *h12_tQ{nullptr};          // truth charged primaries in reco-selected events: x pT, y eta, z charge * 2 + in a reco jet cone
  // section 4: bending variable dphi * pT, jets 15-30 GeV, tracks |deta| < R
  TH3D *h12_bend{nullptr};        // x dphi * pT, y track pT, z charge * 17 + split (0-3 jet eta, 4-11 jet phi, 12-16 OHCal fraction)
  // section 5 / C: charged-track axis
  TH3D *h12_dRch{nullptr};        // x dR to the charged axis (pT-weighted, tracks pT > 0.5 in cone, >= 2), y track pT, z cat * 2 + charge
  TH3D *h12_axisOff{nullptr};     // x dphi(calo - charged axis), y jet net track charge, z si + 2 * (jet pT >= 25)
  TH3D *h12_axisOffEta{nullptr};  // x deta(calo - charged axis), same
  TH3D *h12_effNN{nullptr};       // sim: x dR to the nearest other truth charged pT > 0.2, y truth pT, z (0 den, 1 found at all cuts) * 2 + in truth jet
  // A / G: isolated tracks projected to the calorimeters
  TH3D *h12_isoE{nullptr};        // x E(3x3) / p, y track pT, z calo (0 EM, 1 IH, 2 OH, 3 sum) * 2 + charge
  TH3D *h12_isoAng{nullptr};      // x OHCal E(3x3) / p, y crossing angle to the tile plane [deg], z charge * 4 + pT bin
  TH3D *h12_isoEta{nullptr};      // x OHCal E(3x3) / p, y track eta, z charge * 4 + pT bin
  TH3D *h12_isoPos{nullptr};      // x OHCal E(3x3) / p, y position of the impact point in the OHCal tower in phi (0-1), z charge * 4 + pT bin
  // B: jets whose OHCal lead tower is near one track's projected OHCal impact
  TH3D *h12_spFrac{nullptr};      // x jet pT bin, y 0 lead not OHCal, 1 no track, 2 negative, 3 positive, z cat
  TH3D *h12_spEp{nullptr};        // x lead tower E / p, y track pT, z si * 2 + charge
  TH3D *h12_spNTrk{nullptr};      // x jet pT, y tracks pT > 0.5 in cone, z si * 2 + (lead tower E / p > 2 from one track pT < 3)
  // D: charged-only jets (anti-kT 0.4 on tracks pT > 0.2)
  TH3D *h12_chJet{nullptr};       // x charged-jet pT, y eta, z 0 crossing-0 tracks, 1 all cuts, 2 truth charged (sim)
  // E: raw jet pT
  TH3D *h12_rawSi{nullptr};       // x raw jet pT, y OHCal fraction, z si
  TH3D *h12_rawQ{nullptr};        // x raw jet pT, y 0 bent window, 1 mirrored, 2 other (tracks 0.75-2 GeV, |deta| < R), z charge
  TH3D *h12_rawNTrk{nullptr};     // x raw jet pT, y tracks pT > 0.5 in cone, z si
  // F: TPC dE/dx (truncated mean of the lowest 70% of TPC clusters, >= 20 clusters, ADC / cm)
  TH3D *h12_dedx{nullptr};        // x p, y dE/dx, z charge * 4 + (0 event, 1 jet cone, 2 bent window, 3 |DCA_xy| > 0.1)
  TH2D *h12_dedxRun{nullptr};     // negative tracks p 0.4-0.6 (MIP pions): x run, y dE/dx
  // I: vertex choice
  TH2D *h12_assoc{nullptr};       // crossing-0 tracks passing all cuts by DCA to the lead vertex: x in its track list, y 0
  TH2D *h12_assocMiss{nullptr};   // those not in the list: x nMvtx, y nIntt
  TH1D *h12_vtxNearDz{nullptr};   // z(lead) - z(nearest other crossing-0 vertex)
  // events with >= 2 crossing-0 vertices: A = MBD-closest (lead), B = busiest other; last axis 0 = A is the busiest, 1 = B is
  TH3D *h_xVtx_mbdDz{nullptr};    // x |z_A - z_MBD|, y |z_B - z_MBD|
  TH3D *h_xVtx_ntrk{nullptr};     // x tracks in A's list, y in B's list
  TH2D *h_xVtx_dz{nullptr};       // x z_B - z_A
  // events where B is the busiest: last axis 0 = A as the reference, 1 = B
  TH3D *h_xVtx_nCone{nullptr};    // x jet pT, y tracks pT > 0.5 in [cone / perp] (y offset 0 / 40), z si * 2 + choice
  TH3D *h_xVtx_chFrac{nullptr};   // x jet pT, y sum pT / jet pT, z si * 2 + choice
  TH3D *h_xVtx_dEtaDPhi{nullptr}; // x dphi, y deta (tracks pT > 0.5), z choice
  TH3D *h_xVtx_dPhi{nullptr};     // x dphi (|deta| < R), y track pT, z charge * 2 + choice
  TH3D *h_xVtx_dR{nullptr};       // x dR, y track pT, z choice
  TH3D *h_xVtx_trkPt{nullptr};    // event-wide: x pT, y charge, z choice
  TH3D *h_xVtx_dca{nullptr};      // crossing-0 tracks in the vertex list: x DCA_xy, y DCA_z, z choice

  // ---- v13
  bool m_selectRaw{false};
  std::string m_calJetNode;
  bool m_calWarned{false};
  float m_phiOff[3]{0, 0, 0};
  void bookV13();
  TH3D *h13_calRaw{nullptr};    // selected jets: x raw pT, y calibrated pT, z si
  TH3D *h13_isoCen{nullptr};    // isolated tracks: x E-weighted 5x5 phi centroid - projected phi, y pT, z calo * 2 + charge
  TH3D *h13_isoCenPhi{nullptr}; // same, pT > 2: x dphi, y projected tower iphi, z calo * 2 + charge
  TH3D *h13_isoCenEta{nullptr}; // same, pT > 2: x dphi, y track eta, z calo * 2 + charge
  TH3D *h13_isoCenDEta{nullptr};// x E-weighted eta centroid - projected detector eta, y pT, z calo * 2 + charge
  TH3D *h13_dPhiC{nullptr};     // corrected axis: x dphi (|deta| < R), y track pT, z (si * 2 + charge) * 2 + hiJ
  TH3D *h13_dRC{nullptr};       // corrected axis: x dR, y track pT, z si * 2 + charge
  TH3D *h13_bendC{nullptr};     // corrected axis: x dphi * pT, y pT, z charge * 5 + OHCal fraction bin
  TH3D *h13_siDef{nullptr};     // selected jets: x jet pT, y OHCal fraction, z def * 2 + si (def 0 R0.4, 1 R0.6, 2 bend-aware corrected axis)
  TH3D *h13_siDefCh{nullptr};   // x sum pT / jet pT, y jet pT bin, z def * 2 + si
  TH2D *h13_noSiPhi{nullptr};   // x jet phi (256 bins), y def * 2 + si
  TH3D *h13_jetEvSi{nullptr};   // x jet pT, y si, z event has a crossing-0 Si seed pT > 0.5
  TH3D *h13_tpPairEv{nullptr};  // tag-probe pairs: x tag pT, y pair category, z event Si

  // ---- v14: jets (raw pT < 22) whose lead tower is in the OHCal; m = 1 no all-cut track (0.5-3 GeV) projected within 1 tower,
  // 2 negative, 3 positive track projected there (as h12_spFrac). z6 = (m - 1) * 2 + si; "other" = the other all-cut tracks 0.5-3 GeV in those jets' cones
  void bookV14();
  TH3D *h14_leadMap{nullptr};   // x lead OHCal tower ieta, y iphi, z z6 (raw 10-15 only)
  TH3D *h14_leadTime{nullptr};  // x lead tower time [samples], y lead tower E, z z6
  TH3D *h14_leadChi2{nullptr};  // x log10 lead tower chi2, y lead tower E, z z6
  TH3D *h14_leadShape{nullptr}; // x E_lead / E_OH(3x3), y E_front(EM + IH 3x3) / E_lead, z z6
  TH3D *h14_leadFrac{nullptr};  // x E_lead / E_raw jet, y OHCal towers > 0.3 GeV in the jet, z z6
  TH3D *h14_leadE{nullptr};     // matched jets: x lead tower E, y matched track p, z charge * 2 + si
  TH3D *h14_mPos{nullptr};      // matched track: x q * (phi_proj - phi_lead tower) / tower width, y (eta_proj - eta_lead tower) / width, z charge * 2 + si
  TH3D *h14_mCl{nullptr};       // x TPC clusters, y MVTX * 5 + INTT clusters, z charge * 2 + matched (0 other, 1 matched)
  TH3D *h14_mDca{nullptr};      // x DCA_xy, y DCA_z, z charge * 2 + matched
  TH3D *h14_mQual{nullptr};     // x quality, y track eta, z charge * 2 + matched
  TH3D *h14_mDedx{nullptr};     // x p, y dE/dx, z charge * 2 + matched
  TH3D *h14_mAng{nullptr};      // x track angle to the OHCal tile plane [deg], y track pT, z charge * 2 + matched
  TH3D *h14_run{nullptr};       // jets raw 10-15: x run, y m (0 lead not OHCal, 1-3 as above), z si

  // ---- v15 (macros/v15_plan.md): OHCal single-tower cut and jets below the selection threshold
  float m_leadOh3x3Max{-1};
  int m_leadOhCutMode{0};
  struct LeadOH
  {
    int cal{-1};       // calorimeter of the highest-E constituent tower (0 EM retowered, 1 IH, 2 OH), -1 none
    int ie{-1};
    int ip{-1};
    double e{0};
    double frac{-1};   // OHCal lead only: E_lead / (E_lead + good OHCal neighbours > 0 in the 3x3)
    bool dead{false};  // OHCal lead only: a neighbour in the 3x3 (inside the eta range) is not a good tower
  };
  double m_gOH[24][64]{};  // OHCal good-tower energies (0 for bad towers), filled per event by prepV15
  bool m_bOH[24][64]{};    // true for a good tower
  bool m_v15Ok{false};
  TowerInfoContainer *m_v15tc[3]{};
  void bookV15();
  void prepV15(PHCompositeNode *topNode);
  LeadOH leadOH(Jet *raw) const;
  static int fracBin(const LeadOH &L);  // 0 lead not OHCal, 1-8 OHCal lead with frac in the h15 y bins
  void fillV15(PHCompositeNode *topNode, const std::vector<Cand> &tr, float zv);
  TH1D *h15_prefilter{nullptr};  // bin 1 events seen by the pre-filter, bin 2 rejected (weighted by 1, not the cross section)
  TH3D *h15_selFrac{nullptr};    // jets passing every other selection cut: x raw pT, y lead class (fracBin), z 0 dropped / 1 kept by the v15 cut
  TH3D *h15_lowJet{nullptr};     // every raw jet pT >= 4, |eta| < jet eta max: x raw pT, y fracBin, z track at the lead (0 none, 1 -, 2 +) * 2 + dead neighbour
  TH3D *h15_resp{nullptr};       // sim, same jets: x matched truth jet pT (-1..0: no truth jet within dR 0.3), y raw pT, z fracBin * 3 + track class

  // ---- v16 (macros/v16_plan.md): what are the jets without a crossing-0 Si seed?
  // c16 (selected jets) = (role * 4 + raw pT bin) * 2 + si; role 0 all, 1 probe; pT bins 10-15, 15-20, 20-30, >= 30; si 0 none / 1 some
  // TPC seeds are put in the cone by their eta at the calo radius seen from the event vertex, using their own z0
  // (eta_det = asinh((z0 + R sinh(eta) - z_vtx) / R)), so seeds of a displaced collision land where its calo energy is.
  // TPC seed status: 0 no Si candidate, 1 Si candidate(s) at non-zero crossing only, 2 a crossing-0 Si candidate
  int m_rateBit{10};
  std::string m_gl1Node{"GL1RAWHIT"};
  bool m_gl1Warned{false};
  std::deque<std::pair<uint64_t, std::array<uint64_t, 64>>> m_gl1Hist;  // (BCO, raw scalers) of the last events, for rates
  double m_rate[64]{};  // raw scaler rates [kHz] over the last <= 32 events, -1 when not available
  int m_bunch{-1};
  void bookV16();
  void readGl1(PHCompositeNode *topNode);
  struct TrueP16
  {
    float pt;
    float eta;
    float phi;
    int vtx;
  };
  // every raw jet >= 4 GeV: Si class, TPC-seed class and (sim) the collision that gave most of its truth pT
  void fillV16Low(PHCompositeNode *topNode, const std::vector<Cand> &si, const std::vector<Cand> &tpc, const std::vector<float> &tpcZ0,
                  float zv, const std::vector<TrueP16> &tAll);
  TH3D *h16_tpcN{nullptr};      // x TPC seeds pT > 0.5 per jet (cone or perp cone), y region * 4 + status (3 = all), z c16
  TH3D *h16_tpcDz{nullptr};     // per TPC seed pT > 0.5: x z0 - z_vtx [cm], y region * 3 + status, z c16
  TH3D *h16_tpcMed{nullptr};    // jets with >= 2 TPC seeds in the cone: x median z0 - z_vtx, y half inter-quartile range of z0, z c16
  TH3D *h16_tpcEta{nullptr};    // same jets: x pT-weighted TPC seed eta - calo eta, y same - calo eta re-seen from the median z0, z c16
  TH3D *h16_tpcFrac{nullptr};   // x sum pT of TPC seeds pT > 0.5 in the cone / jet pT, y 0 all seeds, 1 status-0 seeds, z c16
  TH3D *h16_mbdRms{nullptr};    // x MBD south hit-time RMS [ns], y north, z c16
  TH3D *h16_mbdGap{nullptr};    // x largest gap between consecutive sorted hit times, south [ns], y north, z c16
  TH2D *h16_bunch{nullptr};     // x GL1 bunch number, y c16
  TH2D *h16_rate{nullptr};      // x raw rate of m_rateBit [kHz], y c16
  TH1D *h16_evBunch{nullptr};   // selected events: GL1 bunch number
  TH1D *h16_evRate{nullptr};    // selected events: rate of m_rateBit
  TH2D *h16_rateBits{nullptr};  // every event after the trigger selection: x GL1 bit, y raw rate [kHz]
  TH3D *h16_tTruth{nullptr};    // sim: x truth charged primaries pT > 0.5 in the cone, y of them with a kinematically matched TPC seed, z c16
  TH3D *h16_tTruthSi{nullptr};  // sim: same x, y of them with a matched crossing-0 Si seed, z c16
  TH3D *h16_lowJet{nullptr};    // raw jets >= 4 GeV: x raw pT, y origin, z si * 3 + TPC class (0 no seed, 1 median |z0 - z_vtx| < 10, 2 >= 10)
                                // origin (sim): 0 signal collision, 1 other in-time |dz| < 25, 2 other in-time |dz| >= 25, 3 out-of-time,
                                // 4 no truth pT in the cone; 5 no truth (data)
  TH3D *h16_preSel{nullptr};    // jets raw >= 10, |eta| < max, every event after the trigger: x raw pT, y event status
                                // (0 no crossing-0 MBD vertex, 1 |z_MBD| > cut, 2 no track vertex, 3 vertex-MBD mismatch, 4 |z_vtx| > cut, 5 selected), z si
  TH3D *h16_preMbdZ{nullptr};   // same jets: x z_MBD (-200 = none), y raw pT bin, z si

  // ---- v17 (macros/v17_plan.md): are the no-Si jets bad, can the calorimeter tell, Si partner of the paired TPC seeds.
  // Jet Si definitions (bit set = the jet HAS one in the cone, R < m_coneR of the calo axis):
  //   d1 (bit 0): Si seed with its own crossing 0 and pT > 0.5 (the v6-v16 class)
  //   d2 (bit 1): TPC seed pT > 0.5, |z0 - z_vtx| < 10, paired with a crossing-0 Si candidate (TPC direction, eta seen from the vertex)
  //   d3 (bit 2): SvtxTrack with crossing 0, >= 1 MVTX cluster, pT > 0.5
  //   d4 (bit 3): Si seed with its own crossing 0, any pT
  // c17 = raw pT bin (10-15, 15-20, 20-30, >= 30) * 4 + cls4, cls4 = d1 + 2 * d2 (0 neither, 1 d1 only, 2 d2 only, 3 both)
  // "vertex TPC seeds" = TPC seeds pT > 0.5 with |z0 - z_vtx| < 10 cm, in the cone by eta seen from the vertex (as v16)
  void bookV17();
  void bookV18();
  // v18 (macros/v18_plan.md): cut tracing by d1 and d2, the Si seed of in-cone tracks, INTT / crossing rates of crossing-0 tracks
  TH2D *h18_lvlSum{nullptr};   // selected jets: x level (0 all .. 7 all cuts) * 2 + region (0 cone, 1 perp), y c17; weight = n tracks pT > 0.5
  TH2D *h18_lvlSum2{nullptr};  // same, weight n^2 (per-jet variance)
  TH2D *h18_nm1Sum{nullptr};   // x cut (0 lead vtx, 1 DCA, 2 n_INTT, 3 n_MVTX, 4 n_TPC, 5 quality) * 2 + region, y c17; crossing-0 tracks passing all other cuts
  TH2D *h18_nm1Sum2{nullptr};
  TH3D *h18_firstFail{nullptr};  // in-cone crossing-0 tracks pT > 0.5: x first failed cut (1 lead vtx .. 6 quality, 7 none), y pT bin, z c17
  TH3D *h18_siA{nullptr};        // in-cone crossing-0 tracks: x Si seed n_INTT (0,1,2+) * 4 + own crossing (0, !=0, unset, no Si seed), y passAll * 4 + pT bin, z c17
  TH3D *h18_siB{nullptr};        // x pair category (0 Si=TPC=trk, 1 trk=Si, 2 trk=TPC, 3 unset, 4 other), y Si n_MVTX (0-2, 3, 4+) * 2 + passAll, z c17
  TH3D *h18_siPt{nullptr};       // x Si seed pT / track pT, y passAll, z c17
  TH2D *h18_trkCat{nullptr};     // selected events, crossing-0 lead-vertex tracks pT > 0.5: x pT, y category (see bookV18)
  TH3D *h18_trkMap{nullptr};     // x eta, y phi, z category
  TH2D *h18_trkRun{nullptr};     // x run, y category
  long m_v18Mismatch{0};         // consistency check: per-cut bits vs cumulative level
  int m_v18Dump{0};              // first events: status codes of the HepMC partons (check of the hard-parton selection)

  // v19 (macros/v19_plan.md): close-pair losses in jet cores (the O+O "notch": neighbouring TPC seeds offered the same Si seed)
  // probe seeds: TPC seeds pT > 0.5, |eta| < 1.1, >= 20 TPC clusters, |z0 - z_lead| < 2 cm, DCA_xy to the lead vertex < 1 cm
  // stage (cumulative): 0 probe, 1 >= 1 Si candidate, 2 fitted SvtxTrack, 3 + crossing 0, lead vertex, DCA,
  //   4 + n_INTT, n_MVTX, n_TPC, 5 + quality (= all analysis cuts)
  // jet bin jb = raw pT 10-15, 15-20, 20-30, >= 30 (good jets: d1 or d2); pair pT class ptc = min pT 0.5-1, 1-2, > 2
  static constexpr int kNStage19 = 6;
  struct Probe19
  {
    unsigned int tpcIdx{0};
    float pt{0}, eta{0}, phi{0}, z0{0};
    int q{0};
    std::vector<unsigned int> si;  // distinct Si seed candidates
    int nCandX[3]{0, 0, 0};       // candidate pairs with pair crossing 0 / non-zero / unset
    bool anyX0{false};
    int trk{-1};                   // index of the fitted track (cands[kTrk] / trkX order)
    unsigned int trkSi{UINT_MAX};  // Si seed of that track
    int stage{0};
  };
  struct Jet19
  {
    float eta{0}, phi{0}, rawPt{0}, Rj{1.5};
    int pb{0};
    bool good{false};
    int cls{0};  // v20: d1 + 2 d2
  };
  void bookV19();
  void fillV19(const std::vector<Probe19> &pr, const std::vector<Jet19> &jets, float zv, const std::map<unsigned int, int> &siUse,
               const int nSiX[3]);
  void fillV19Truth(const std::vector<TruthPart> &tc, const std::vector<JetAxis> &tj, const std::vector<Jet19> &jets,
                    const std::vector<int> &lvlOO, const std::vector<int> &lvlKin);
  TH3D *h19_pair{nullptr};          // jet-strip probe pairs: x |dphi|, y |deta|, z (stage * 3 + ptc) * 4 + jb; both seeds at >= stage
  TH3D *h19_pairPerp{nullptr};      // same in the perpendicular strip (|dphi to phi_jet + pi/2| < 0.5)
  TH3D *h19_pairQ{nullptr};         // x |dphi|, y |deta|, z ((like-sign * 2 + (stage 5)) * 4 + jb), filled at stages 0 and 5
  TH3D *h19_pairShare{nullptr};     // stage-0 pairs: x |dphi|, y |deta|, z ((share * 3 + outcome at stage 5) * 3 + ptc) * 4 + jb
  TH3D *h19_pairShareFit{nullptr};  // same with the outcome at stage 2 (fitted track)
  TH3D *h19_siUse{nullptr};         // fitted probes in strips: x ptc, y flags (bit 0 its Si seed is a candidate of another strip probe, bit 1 used by >= 2 tracks), z jb * 2 + stage 5
  TH3D *h19_lost{nullptr};          // strip probes: x stage reached, y (cands include the kept neighbour's Si seed) + 2 (fitted with it), 4 = no kept neighbour in |dphi| < 0.3, |deta| < 0.9; z ptc * 4 + jb
  TH2D *h19_siOcc{nullptr};         // per event: x Si seeds, y own crossing (0, non-zero, unset)
  TH2D *h19_candX{nullptr};         // probe seeds: x candidates, y (0 crossing-0 pairs, 1 non-zero, 2 unset, 3 distinct Si seeds)
  TH3D *h19_seedNN{nullptr};        // probe seeds: x dR to the nearest other probe, y stage, z ptc * 5 + region (jb, 4 = away from jets)
  TH3D *h19_seedNNphi{nullptr};     // same, x |dphi| to the nearest other probe with |deta| < 0.9
  TH3D *h19_pairRL{nullptr};        // probe pairs within R 0.4 of the axis: x R_L, y stage, z weight (0 none, 1 pT1 pT2 / pT_jet^2) * 4 + jb
  TH3D *h19_truthRL{nullptr};       // sim truth charged pairs pT > 0.5 in truth jets: x R_L, y status (0 all, 1 one-to-one matched at all cuts, 2 kinematic) * 2 + weighted, z side * 5 + bin
  TH1D *h19_nJet{nullptr};          // good jets per jb (strip normalisation); bins 4-8: truth jets per truth bin
  long m_v19Probe{0}, m_v19Pair{0};  // counters printed at End

  // v20 (macros/v20_plan.md): what are the extra close all-cut track pairs in data (split TPC seeds, wrong Si seed,
  // conversions, out-of-time Si seeds, or real pairs that sim loses)
  // cleanup variants: 0 C0 nominal all cuts, 1 C1 one track per Si seed (lowest chi2/ndf), 2 C1b same keeping the
  //   smallest TPC-Si mismatch, 3 C2 = C1 + no shared TPC clusters (keep more TPC clusters), 4 C3 = C1 + conversion veto
  //   (unlike-sign, m_ee < 0.05 GeV, 3D opening angle < 0.05), 5 sim truth (charged primaries pT > 0.5 around the
  //   matched truth jet, reco-jet raw pT in the weight)
  static constexpr int kNVar20 = 6;
  struct Trk20
  {
    float pt{0}, eta{0}, phi{0}, px{0}, py{0}, pz{0}, z0{0};
    int q{0}, level{-1};
    float quality{999};
    int ndf{0}, nMv{0}, nIn{0}, nTp{0};
    int layLo{-1}, layHi{-1}, side{-1}, sector{-1};
    float dedx{NAN}, dcaXY{NAN}, dcaZ{NAN};
    short int xTrk{SHRT_MAX}, xSi{SHRT_MAX}, xTpc{SHRT_MAX};
    unsigned int tpcId{UINT_MAX}, siId{UINT_MAX};
    float ptT{NAN}, etaT{NAN}, phiT{NAN}, ptS{NAN}, etaS{NAN}, phiS{NAN};
    int qT{0}, qS{0};
    std::vector<uint64_t> kTpc, kSi;  // sorted cluster keys of the TPC and Si seeds
    int siUsers{0};                   // tracks with this Si seed (all tracks of the event)
    int siRank{0};                    // 0 Si seed not shared, 1 shared and lowest chi2/ndf, 2 shared and not the lowest
    int nCand{-1}, stage{-1};         // its TPC seed as a v19 probe: distinct Si candidates, stage (-1 not a probe)
    int tKin{-1}, nKin{0}, tOO{-1};   // sim: tCharged index of the closest kinematic match, matches in the box, one-to-one
    int keep21{0};                    // v21: bit v set = kept by cleanup variant Tv (v = 0-5); 0 for tracks outside the C0 set
    int grp21{0};                     // v21: 0 shares < 1 Si cluster with any C0 track, 1 shares exactly 1 (max), 2 in a >= 2 group
  };
  void bookV20();
  void fillV20(const std::vector<Trk20> &tr, const std::vector<Probe19> &pr, const std::vector<Jet19> &jets, float zv, int run, int evt,
               PHG4TruthInfoContainer *truthinfo, const std::vector<TruthPart> &tc, const std::vector<JetAxis> &tj);
  TH3D *h20_eecRL{nullptr};    // jet cones: x R_L, y variant * 2 + EEC-weighted, z jb
  TH3D *h20_pairCat{nullptr};  // C0 pairs in jet cones: x R_L, y category (0 same TPC seed, 1 same Si seed, 2 shared Si clusters, 3 >= 3 shared TPC clusters, 4 disjoint), z (jb * 2 + like) * 2 + weighted
  TH3D *h20_siMatch{nullptr};  // tracks pT > 0.5 crossing 0 with both seeds: x q (phi_TPC - phi_Si), y eta_TPC - eta_Si, z ((region * 3 + siRank) * 2 + all cuts) * 3 + ptc
  TH3D *h20_siMatchQ{nullptr}; // same: x (q/pT_Si - q/pT_TPC) / |q/pT_TPC|, y ptc, z (region * 3 + siRank) * 2 + all cuts
  TH3D *h20_siSeed{nullptr};   // Si seeds: x n_MVTX, y n_INTT, z own crossing (0, non-zero, unset)
  TH3D *h20_siSeedPtZ{nullptr};  // Si seeds: x pT, y z0, z own crossing
  TH1D *h20_nJet{nullptr};     // good jets per jb with the v20 cone loop (normalisation)
  TTree *m_t20{nullptr};
  struct T20
  {
    int run{0}, evt{0}, type{0}, jb{0}, jcls{0}, cat{0}, nShSi{0}, nShTpc{0}, layOv{0}, like{0}, keep{0}, sameT{0};
    float w{0}, jetPt{0}, jetEta{0}, jetPhi{0}, RL{0}, dphi{0}, deta{0}, dz0{0}, mee{0}, ang{0}, eecW{0};
    float pt[2], eta[2], phi[2], z0[2], ptT[2], etaT[2], phiT[2], ptS[2], etaS[2], phiS[2], chi2[2], dedx[2], dcaXY[2], dcaZ[2];
    float tPt[2], tDist[2];
    int q[2], ndf[2], nMv[2], nIn[2], nTp[2], layLo[2], layHi[2], side[2], sector[2], xTrk[2], xSi[2], xTpc[2];
    int siUsers[2], siRank[2], nCand[2], stage[2], level[2], hasTrk[2], tId[2], nKin[2], tOO[2], tPid[2], tPrim[2], tParPid[2];
    int keep21[2], grp21[2];  // v21 decisions of each member (see Trk20)
  } m_v20;
  long m_v20Pair{0}, m_v20Tree{0};

  // v21 (macros/v21_plan.md): track-level silicon-sharing cleanup. C0 tracks (all cuts, pT > 0.5, event-wide) are linked when
  // their Si seeds share >= N Si clusters (same Si seed = linked); groups = connected components. Variants:
  //   T0 all; T1 N=2 keep lowest chi2/ndf; T2 N=2 keep smallest TPC-Si seed mismatch; T3 N=2 keep most TPC clusters;
  //   T4 N=1 keep lowest chi2/ndf; T5 N=2 drop every member of a group. Variant 6 in h21_eecRL = sim truth.
  static constexpr int kNVar21 = 6;
  void bookV21();
  void fillV21(std::vector<Trk20> &tr, const std::vector<Jet19> &jets, int run, bool sim, const std::vector<TruthPart> &tc,
               const std::vector<JetAxis> &tj, float zv);
  TH3D *h21_eecRL{nullptr};   // good-jet cones: x R_L, y variant (0-5 T0-T5, 6 sim truth) * 2 + EEC-weighted, z jb
  TH3D *h21_trkPt{nullptr};   // tracks in good-jet cones: x pT, y variant, z jb
  TH3D *h21_trkR{nullptr};    // tracks in good-jet cones: x distance to the jet axis, y variant, z jb
  TH3D *h21_grp{nullptr};     // C0 tracks in good-jet cones: x pT, y grp21 (0, 1, 2), z jb
  TH2D *h21_grpN{nullptr};    // C0 tracks in good-jet cones: x C0 tracks in the cone, y grp21
  TH3D *h21_rmClass{nullptr}; // sim, removed in-cone tracks: x variant (1-5), y class (0 duplicate of a kept/other member, 1 other primary, 2 no primary match), z pT bin (0.5-1, 1-2, 2-4, > 4)
  TH3D *h21_eff{nullptr};     // sim, truth charged primaries pT > 0.5 in R < 0.4 of the matched truth jet: x truth pT, y distance to nearest truth charged neighbour, z 0 all, 1+v one-to-one matched track kept by Tv
  TH3D *h21_truthRL{nullptr}; // sim, truth pairs as h21_eff: x truth R_L, y 0 all, 1+v both matched and kept by Tv, z weighted
  TH3D *h21_resp{nullptr};    // sim, kept in-cone tracks with a primary match: x reco pT / truth pT, y variant, z grp21 (0, 1, 2)
  TH3D *h21_resSec{nullptr};  // crossing-0 all-cut tracks pT > 0.5 with both seeds: x residual, y TPC side * 12 + sector, z quantity (0 q dphi, 1 deta) * 2 + in good-jet cone
  TH3D *h21_resZ{nullptr};    // same: x residual, y z0, z quantity * 2 + cone
  TH3D *h21_resPt{nullptr};   // same: x residual, y pT bin (0.5-1, 1-2, 2-4, > 4), z quantity * 2 + cone
  TH3D *h21_resEta{nullptr};  // same: x residual, y eta, z quantity * 2 + cone
  TH2D *h21_run{nullptr};     // per run sums (all-cut crossing-0 tracks pT > 0.5 with both seeds): y 0 n, 1 sum q dphi, 2 sum (q dphi)^2, 3 sum deta, 4 sum deta^2, 5 n |q dphi| > 0.02, 6 n |deta| > 0.02 (|residual| < 0.1 only); 7 n all-cut tracks with a TPC seed, 8 of those with layLo >= 20
  TH3D *h21_layLo{nullptr};   // all-cut tracks pT > 0.5 with a TPC seed: x first TPC layer, y TPC side * 12 + sector, z in good-jet cone
  TH2D *h21_layZ{nullptr};    // same: x z0, y first TPC layer
  TH3D *h21_layRes{nullptr};  // same with both seeds: x residual, y layLo >= 20, z quantity * 3 + grp21
  long m_v21Rm[kNVar21] = {0, 0, 0, 0, 0, 0};
  struct SiP17  // the crossing-0 Si partner of a TPC seed (first crossing-0 pair)
  {
    bool has{false};
    short int ownX{SHRT_MAX};
    int nIntt{0};
    int nMvtx{0};
    float pt{NAN};
    float eta{NAN};
    float phi{NAN};
  };
  struct TrueV17  // visible primary for the truth cone content: type 0 charged, 1 photon, 2 neutral hadron
  {
    float pt;
    float eta;
    float phi;
    int type;
    int pid{0};  // v18
  };
  // A: per in-cone (z = c17 * 2 + region, region 0 cone / 1 perp) vertex TPC seed with a crossing-0 Si partner
  TH3D *h17_spXing{nullptr};   // x own-crossing class (0 zero, 1 non-zero, 2 unset) * 6 + min(n INTT, 5), y min(n MVTX, 5)
  TH3D *h17_spPt{nullptr};     // x Si pT / TPC pT, y Si pT
  TH3D *h17_spDir{nullptr};    // x Si eta - TPC eta, y Si phi - TPC phi
  TH2D *h17_spFail{nullptr};   // x failed jet-test conditions (bit 0 own crossing != 0, bit 1 Si pT <= 0.5, bit 2 Si direction outside the cone), y z
  TH2D *h17_spDR{nullptr};     // x dR(Si partner direction, jet axis) (cone: jet; perp: perp axis), y z
  TH2D *h17_siDef{nullptr};    // selected jets: x raw pT, y definition pattern (bits d1..d4)
  // B1: charged content from vertex TPC seeds, z = c17
  TH3D *h17_fch{nullptr};      // x (sum pT cone - sum pT perp) / raw pT, y sum pT perp / raw pT
  TH3D *h17_leadSeed{nullptr}; // x leading vertex TPC seed pT in the cone, y n vertex TPC seeds cone - perp (offset 10)
  TH3D *h17_chAxis{nullptr};   // x dR(calo axis, pT-weighted axis of the vertex TPC seeds in the cone), y their sum pT / raw pT
  TH3D *h17_fchTruth{nullptr}; // sim: x truth charged pT (> 0.5) in the cone / raw pT, y reco f_ch (as h17_fch x)
  TH3D *h17_tCont{nullptr};    // sim: x truth photon pT fraction, y truth neutral-hadron pT fraction (of visible truth pT > 0.2 in the cone)
  // B2: balance, z = c17
  TH3D *h17_xj{nullptr};       // x raw pT_partner / raw pT (back-to-back raw jet > 5 GeV, |dphi| > 2.7, highest pT one; -0.05 none), y partner has d1
  TH3D *h17_recoil{nullptr};   // x -(sum over vertex TPC seeds outside the cone of pT cos dphi) / raw pT, y n those seeds (0-100)
  // B3: trigger emulation, z = c17
  TH3D *h17_trg{nullptr};      // x own patch E_T (scaled), y own patch / event max patch
  // B4: calo quantities, z = c17
  TH3D *h17_clN{nullptr};      // EMCal clusters E > 0.5 in the cone (eta from the vertex): x count, y leading-cluster E / raw jet E
  TH3D *h17_clLead{nullptr};   // leading cluster: x prob, y log10 chi2
  TH3D *h17_deep{nullptr};     // x E of OHCal towers > 0.3 GeV with < 0.2 GeV EM + IH in front (3x3) / raw E, y IH / OH energy in the 3x3 around the hottest OHCal tower
  TH3D *h17_tRms{nullptr};     // x E-weighted tower time RMS (towers > 0.3 GeV, >= 2) [samples], y calo
  TH3D *h17_tLead{nullptr};    // x lead tower time - E-weighted mean time of the other towers > 0.3 GeV, y lead calo
  TH3D *h17_flag{nullptr};     // x share of the jet's constituent E in towers with a status bit, y bit (0 any, 1 hot, 2 bad chi2, 3 not instr, 4 no calib, 5 ZS, 6 recovered, 7 saturated)
  TH3D *h17_nTwr{nullptr};     // x constituent towers above threshold, y calo * 3 + threshold (0.1, 0.5, 1 GeV)
  TH3D *h17_top{nullptr};      // x E1 / raw E, y (E1 + E2) / raw E
  // B6: spectra (pT axes 0-80 GeV, 0.5 GeV bins)
  TH2D *h17_truthSpec{nullptr}; // sim: truth jets |eta| < jet eta max: x truth pT, y 0 every event passing the sample cuts, 1 selected events
  TH3D *h17_recoSpec{nullptr};  // selected jets: x pT, y 0 raw, 1 calibrated (sim: data JES node), z 0 all, 1-4 jets having d1..d4
  TH3D *h17_matchSpec{nullptr}; // sim, selected jets matched to a truth jet (dR < 0.3): x truth pT, y 0 all, 1-4 having d1..d4, z 0 raw-selected, 1 also cal
  // B5: one entry per selected jet
  TTree *m_t17{nullptr};
  struct Tree17
  {
    int run{0}, evt{0}, bunch{-1}, siDef{0}, nJ{0}, lead{0};
    float w{1}, rate{-1}, zMbd{NAN}, zVtx{NAN}, mbdQS{NAN}, mbdQN{NAN}, vtxNtrk{0};
    float rawPt{0}, calPt{0}, eta{0}, phi{0}, emF{NAN}, ihF{NAN}, ohF{NAN}, jetT{NAN};
    int leadCal{-1}, leadIe{-1}, leadIp{-1}, nTwr03[3]{0, 0, 0}, nCl{0};
    float leadFrac{NAN}, leadT{NAN}, leadChi2{NAN}, lead3x3{NAN}, front{NAN}, top2{NAN}, etaRms{NAN}, phiRms{NAN}, width{NAN};
    float tRms[3]{NAN, NAN, NAN}, tLead{NAN}, deep{NAN}, ihoh{NAN}, flagShare{0};
    float clLead{0}, clProb{NAN}, clChi2{NAN}, clSum{0};
    float trgOwn{-1}, trgOther{-1}, trgMax{-1};
    int nSt[3]{0, 0, 0}, nStP[3]{0, 0, 0}, nTrk{0};
    float fch{NAN}, sumPerp{0}, leadSeed{0}, chAxis{NAN}, sumTrk{0}, xj{-1}, recoil{NAN};
    float spOwnX0{0}, spLowPt{0}, spOut{0};  // vertex status-2 seeds in the cone whose Si partner fails by own crossing / pT / direction
    float tPt{-1}, tCh{NAN}, tPh{NAN}, tNh{NAN};
    // v18: tracks pT > 0.5 in the cone (perp: P) at each cumulative cut level, N-1 counts, in-cone crossing-0 tracks with n_INTT = 0 / Si crossing != 0
    int nLvl[8]{}, nLvlP[8]{}, nNm1[6]{}, nNm1P[6]{}, nI0{0}, nSiX{0};
    // v18: sim hard process (x1, x2, PDF scale Q, event scale, process id) and the outgoing hard parton nearest the jet
    // (PDG id, pT, dR); leading visible truth particle in the cone (pT, PDG id); dijet partner raw pT and eta (data and sim)
    float x1{NAN}, x2{NAN}, qPdf{NAN}, qEvt{NAN};
    int proc{-1}, pFl{0};
    float pPt{-1}, pDR{NAN}, tLeadPt{-1};
    int tLeadPid{0};
    float partPt{-1}, partEta{NAN};
  } m_v17;
};

#endif
