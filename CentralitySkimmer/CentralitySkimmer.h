#ifndef CENTRALITYSKIMMER_H
#define CENTRALITYSKIMMER_H

// Writes one small tree row per trigger with the event keys and the MBD, sEPD and ZDC quantities needed for
// centrality in A+A. The rows can be joined to any other tree of the same run that stores the GL1 BCO.
// It only reads nodes: MbdReco, EpdReco, ZdcReco, GlobalVertexReco, MinimumBiasClassifier and CentralityReco
// must be registered before it (see macros/Fun4All_CentralitySkimmer.C).

#include <fun4all/SubsysReco.h>

#include <RtypesCore.h>

#include <cstdint>
#include <string>

class PHCompositeNode;
class TFile;
class TTree;

class CentralitySkimmer : public SubsysReco
{
 public:
  explicit CentralitySkimmer(const std::string &outfile, const std::string &name = "CentralitySkimmer");
  ~CentralitySkimmer() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // file segment of the input DST, stored in every row
  void set_segment(int segment) { m_segment = segment; }
  // only sEPD tiles above this (in nMIP) are counted and summed
  void set_epd_threshold(float nmip) { m_epdThreshold = nmip; }
  // sEPD tile signal cap (in nMIP) for the sums and Q vectors; default as in EventPlaneReco
  void set_epd_cap(float nmip) { m_epdCap = nmip; }
  // lower cap for the truncated sums, which limit Landau tails
  void set_epd_trunc_cap(float nmip) { m_epdTruncCap = nmip; }
  // write only events that pass the MinimumBiasClassifier
  void set_minbias_only(bool b) { m_minBiasOnly = b; }

  static constexpr int NMBD = 128;  // tubes 0-63 south, 64-127 north
  static constexpr int NRING = 16;  // sEPD rings, 0 = innermost
  static constexpr int NHARM = 4;   // Q vector harmonics n = 1-4
  static constexpr int NZDC = 3;    // ZDC modules per side

 private:
  void ClearRow();

  std::string m_outfile;
  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};
  int m_segment{-1};
  float m_epdThreshold{0.5};
  float m_epdCap{50.};
  float m_epdTruncCap{3.};
  bool m_minBiasOnly{false};
  uint64_t m_nEvents{0};
  uint64_t m_nWritten{0};
  uint64_t m_nMinBias{0};
  uint64_t m_nMissing{0};

  // event keys
  int b_run{0};
  int b_segment{0};
  int b_evt{0};
  ULong64_t b_bco{0};
  ULong64_t b_trigLive{0};
  ULong64_t b_trigScaled{0};
  // collaboration minimum bias and centrality
  bool b_isMB{false};
  int b_centBin{-1};
  float b_centCharge{0};
  // MBD; side 0 = south, 1 = north
  float b_mbdZ{0};
  float b_mbdZerr{0};
  float b_mbdT0{0};
  short b_mbdN[2]{};
  float b_mbdQ[2]{};
  float b_mbdT[2]{};
  float b_mbdPmtQ[NMBD]{};
  float b_mbdPmtT[NMBD]{};
  // sEPD, per side and ring
  float b_epdE[2][NRING]{};
  float b_epdEtrunc[2][NRING]{};
  short b_epdN[2][NRING]{};
  float b_epdQx[NHARM][2][NRING]{};
  float b_epdQy[NHARM][2][NRING]{};
  // ZDC
  float b_zdcE[2]{};
  float b_zdcAdc[2][NZDC]{};
};

#endif
