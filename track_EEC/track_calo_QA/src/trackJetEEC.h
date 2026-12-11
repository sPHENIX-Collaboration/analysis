// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef TRACKJETEEC_H
#define TRACKJETEEC_H

// v22 (macros/v22_eec_plan.md): in-jet track EEC of calorimeter jets with the trackCaloQA v12-v21 selection.
//
// Reco (data and sim): crossing-0 MBD vertex |z| < 10, crossing-0 track vertex chosen by setVertexChoice, tracks in
// its SvtxVertex track list with |DCA_xy| < 0.5, |DCA_z| < 0.2, n_INTT >= 1, n_MVTX >= 2, n_TPC >= 25, quality < 10,
// pT > 0.5 (the v21 C0 set), then the T1 cleanup over the whole event: tracks whose Si seeds share >= 2 Si clusters
// (the same Si seed counts as sharing all) form union-find groups, and only the lowest-quality (chi2/ndf) member of
// each group is kept. Calo jets (anti-kT R = 0.4 towers) with |eta| < 0.7, raw pT >= rawMin or calibrated pT >= calMin,
// and the TimingCut-style calo-fraction cuts; in data the TimingCut decision is applied.
// Tracks are in a jet when their detector eta (from z0, the vertex and the jet's calo-weighted radius, as in v20/v21)
// is within R = 0.4 of the jet axis. Pairs i < j in the cone are filled at R_L (track eta, phi) with weight
// pT,i pT,j (no jet-pT denominator).
// Jet requirement r: 0 none, 1 (nominal) >= 1 T1-kept track in the cone, 2 the v21 "good" jet (d1 crossing-0 Si seed
// pT > 0.5 in the cone, or d2 vertex TPC seed with a crossing-0 Si partner), kept for the closure with v21.
// Track variant v: 0 T0 (no cleanup), 1 T1. The jet set of r = 1 is defined after T1 for both v.
//
// Truth (sim): anti-kT R = 0.4 jets from all visible primaries (charged and neutral, |eta| < 1.1), the EEC from the
// charged primaries pT > 0.5, |eta| < 1.1 within R < 0.4 of the truth jet axis, weight pT,i pT,j.

#include <fun4all/SubsysReco.h>

#include <cstdint>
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

class trackJetEEC : public SubsysReco
{
 public:
  trackJetEEC(const std::string &name = "trackJetEEC");
  ~trackJetEEC() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetOutfileName(const std::string &name) { m_outfileName = name; }
  // selection node (calibrated jets, id = raw-jet index), raw-jet node, and the node giving the calibrated pT
  // (sim: AntiKt_Tower_r04_calibData = data JES); empty calJetNode = the selection node
  void setJetNodeName(const std::string &name) { m_jetNode = name; }
  void setRawJetNodeName(const std::string &name) { m_rawJetNode = name; }
  void setCalJetNodeName(const std::string &name) { m_calJetNode = name; }
  // a jet is selected when raw pT >= rawMin OR calibrated pT >= calMin
  void setJetPtMin(float rawMin, float calMin)
  {
    m_rawMin = rawMin;
    m_calMin = calMin;
  }
  void setJetEtaMax(float e) { m_jetEtaMax = e; }
  // fractions from the raw jet's constituent towers / raw jet E (TimingCut method); a value < 0 switches that bound off
  void setJetFracCuts(float ohMin, float ohMax, float ihMax, float emMin, float emMax)
  {
    m_ohMin = ohMin;
    m_ohMax = ohMax;
    m_ihMax = ihMax;
    m_emMin = emMin;
    m_emMax = emMax;
  }
  enum TimingCutMode
  {
    kTcAny = 0,
    kTcLeadMbd = 1
  };
  void setApplyTimingCut(bool b, int mode = kTcLeadMbd)
  {
    m_applyTimingCut = b;
    m_timingCutMode = mode;
  }
  void setTimingCutNodeName(const std::string &name) { m_timingCutNode = name; }

  enum VtxChoice
  {
    kVtxMbdMatch = 0,
    kVtxMostTracks,
    kVtxBusiestNearMbd
  };
  void setVertexChoice(int c) { m_vtxChoice = c; }
  void setVertexCut(float z) { m_vtxZCut = z; }
  void setMbdVertexCut(float z) { m_mbdZCut = z; }
  void setVertexMbdMatchDz(float dz) { m_vtxMbdMatchDz = dz; }
  void setDCACuts(float xy, float z)
  {
    m_dcaXYCut = xy;
    m_dcaZCut = z;
  }
  void setMinInttHits(int n) { m_minIntt = n; }
  void setMinMvtxHits(int n) { m_minMvtx = n; }
  void setMinTPCHits(int n) { m_minTpc = n; }
  void setQualityCut(float q) { m_qualityCut = q; }
  void setTrackPtMin(float pt) { m_trkPtMin = pt; }
  void setSiShareMin(int n) { m_siShareMin = n; }  // T1 link threshold (shared Si clusters)
  // T1-order test: v = 2, 3 filled and trkKeepAlt written only when on (when off, v2 and v3 stay empty)
  void setT1OrderTest(bool b) { m_t1OrderTest = b; }

  // sim
  void setDoTruth(bool b) { m_doTruth = b; }
  void setTruthJetNodeName(const std::string &name) { m_truthJetNode = name; }
  void setLeadTruthJetWindow(float lo, float hi)
  {
    m_leadTruthLo = lo;
    m_leadTruthHi = hi;
  }
  void setLeadRecoJetMax(float m) { m_leadRecoMax = m; }
  void setCrossSection(double pb) { m_xsec = pb; }
  void addPrefilteredEvents(long nRejected, long nSeen);

  // per-jet tree jet22 (jets with calibrated pT >= treeCalMin)
  void setWriteTree(bool b, float treeCalMin = 0)
  {
    m_writeTree = b;
    m_treeCalMin = treeCalMin;
  }

  static constexpr int kNReq = 3;
  static constexpr int kNVar = 4;  // v: 0 T0, 1 T1 (nominal), 2 T1 before C0, 3 T1 before C0 with C0-passing ranked first

 private:
  struct Part
  {
    float pt{0}, eta{0}, phi{0};
  };
  struct TJet
  {
    float pt{0}, eta{0}, phi{0};
  };
  static double dphi(double a, double b);
  int pdgCharge(int pid);
  static int binOf(float x, const std::vector<double> &edges);
  // pairs of parts: x R_L, y yBase (+1 weighted with pT,i pT,j), z = zbin
  void fillPairs(const std::vector<Part> &p, TH3D *h, int yBase, int zbin);
  TH1D *H1(const std::string &n, const std::string &t, int nx, double lo, double hi);
  TH2D *H2(const std::string &n, const std::string &t, int nx, double xlo, double xhi, int ny, double ylo, double yhi);
  TH3D *H3(const std::string &n, const std::string &t, int nx, const double *xb, int ny, const double *yb, int nz, const double *zb);

  std::string m_outfileName{"trackJetEEC.root"};
  std::string m_jetNode{"AntiKt_Tower_r04_calib"};
  std::string m_rawJetNode{"AntiKt_Tower_r04"};
  std::string m_calJetNode{""};
  std::string m_timingCutNode{"TimingCutParams"};
  std::string m_truthJetNode{"AntiKt_Truth_r04"};
  float m_rawMin{10}, m_calMin{10}, m_jetEtaMax{0.7};
  float m_ohMin{0.1}, m_ohMax{0.9}, m_ihMax{0.5}, m_emMin{0.1}, m_emMax{0.9};
  bool m_applyTimingCut{false};
  int m_timingCutMode{kTcLeadMbd};
  int m_vtxChoice{kVtxBusiestNearMbd};
  float m_vtxZCut{10}, m_mbdZCut{10}, m_vtxMbdMatchDz{6};
  float m_dcaXYCut{0.5}, m_dcaZCut{0.2};
  int m_minIntt{1}, m_minMvtx{2}, m_minTpc{25};
  float m_qualityCut{10}, m_trkPtMin{0.5};
  int m_siShareMin{2};
  bool m_t1OrderTest{false};
  float m_coneR{0.4}, m_partEtaMax{1.1};
  bool m_doTruth{true};
  float m_leadTruthLo{-1}, m_leadTruthHi{-1}, m_leadRecoMax{-1};
  double m_xsec{0}, m_w{1};
  bool m_writeTree{false};
  float m_treeCalMin{0};

  std::map<int, int> m_chargeCache;
  bool m_warnSeeds{false}, m_warnCal{false}, m_warnNodes{false};
  long m_nC0{0}, m_nT1Rm{0}, m_nJet[kNReq]{0, 0, 0};

  TFile *outfile{nullptr};
  std::vector<TH1 *> m_hists;
  std::vector<double> m_rlB, m_rawEdges, m_calEdges;

  TH1D *h_sampleNorm{nullptr};       // as trackCaloQA: 1 events, 2 xsec x events, 3 pass sample cuts, 4 truth window, 5 reco max
  TH1D *h22_evtCutflow{nullptr};     // 0 sample cuts passed, 1 MBD, 2 track vertex, 3 |z_vtx|, 4 >= 1 jet, 5 timing
  TH1D *h22_trkCutflow{nullptr};     // 0 all, 1 crossing 0, 2 vertex list, 3 DCA, 4 INTT, 5 MVTX, 6 TPC, 7 quality, 8 pT (= C0), 9 kept by T1
  TH3D *h22_jetFrac{nullptr};        // jets before the fraction cuts: x OHCal, y EMCal, z pass
  TH3D *h22_jetSpec{nullptr};        // selected jets: x raw pT, y calibrated pT, z requirement r
  TH2D *h22_nJetRaw{nullptr};        // x raw bin, y r
  TH2D *h22_nJetCal{nullptr};        // x calibrated bin, y r
  TH3D *h22_eecRaw{nullptr};         // x R_L, y (v * kNReq + r) * 2 + weighted, z raw bin
  TH3D *h22_eecCal{nullptr};         // same, z calibrated bin
  TH3D *h22_nTrkRaw{nullptr};        // x tracks in the cone, y v * kNReq + r, z raw bin
  TH3D *h22_nTrkCal{nullptr};        // same, z calibrated bin
  TH1D *h22_t1Order{nullptr};
  TH1D *h22_t1WinFail{nullptr};
  TH3D *h22_trkPtCal{nullptr};       // x track pT, y v * kNReq + r, z calibrated bin
  // sim
  TH1D *h22_truthJetPt{nullptr};     // truth jets |eta| < 0.7, |z_truth| < 10
  TH1D *h22_nJetTruth{nullptr};      // x truth bin
  TH3D *h22_eecTruth{nullptr};       // x R_L, y weighted, z truth bin
  TH3D *h22_jetResp{nullptr};        // matched (dR < 0.3) reco jets: x truth pT, y reco pT, z r * 2 + (0 calibrated, 1 raw)
  TH2D *h22_nJetMatched{nullptr};    // x truth bin, y r
  TH3D *h22_eecMatched{nullptr};     // reco EEC of matched jets: x R_L, y (v * kNReq + r) * 2 + weighted, z truth bin
  TH3D *h22_eecTruthMatched{nullptr};  // truth EEC of the matched truth jet: x R_L, y r * 2 + weighted, z truth bin

  TTree *m_tree{nullptr};
  struct J22
  {
    int run{0}, evt{0}, req{0}, nTrk{0};
    float w{0}, zv{0}, rawPt{0}, calPt{0}, eta{0}, phi{0}, oh{0}, em{0}, ih{0};
    float tPt{-1}, tEta{0}, tPhi{0}, tDR{-1};
    std::vector<float> trkPt, trkEta, trkPhi, trkDR;
    std::vector<int> trkQ, trkKeep, trkKeepAlt;
    std::vector<float> tchPt, tchEta, tchPhi;
  } m_j;
};

#endif  // TRACKJETEEC_H
