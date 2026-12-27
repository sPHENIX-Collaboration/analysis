// NSiSeedTable - nsiseeds study: event/vertex-level silicon-seed multiplicity table (+ MC truth charged multiplicity)
#ifndef NSISEEDS_NSISEEDTABLE_H
#define NSISEEDS_NSISEEDTABLE_H

#include <fun4all/SubsysReco.h>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TTree;
class TH1F;
class TH2F;

class NSiSeedTable : public SubsysReco
{
 public:
  NSiSeedTable(const std::string& name = "NSiSeedTable");
  ~NSiSeedTable() override {}
  int InitRun(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* topNode) override;

  void setOutputFilename(const std::string& n) { m_outfile_name = n; }
  void setIsMC(bool b) { m_isMC = b; }
  void setSegment(int s) { m_segment = s; }

 private:
  std::string m_outfile_name = "nsiseeds.root";
  bool m_isMC = false;
  int m_segment = -1;
  int m_counter = 0;

  TFile* m_file = nullptr;
  TTree* m_tv = nullptr;  // one entry per reconstructed vertex
  TTree* m_te = nullptr;  // one entry per event
  TH1F* h_dxy[2] = {nullptr, nullptr};  // [0] single-vertex crossings, [1] all
  TH1F* h_dz[2] = {nullptr, nullptr};
  TH2F* h_dxy_dz = nullptr;
  TH2F* h_dz_vs_eta = nullptr;

  // vertex tree
  int v_run, v_seg, v_evt, v_cnt, v_vid, v_cross, v_ntrk, v_nvtxx, v_nv1, v_nv1pt, v_na_t, v_na_m, v_na_l, v_na_m3, v_na_mx, v_best;
  float v_x, v_y, v_z;
  std::vector<int> v_atrk;  // SvtxTrack ids whose silicon seed is a nominal V2 seed of this vertex
  int v_na_dd;  // [nsiseeds2] duplicate-grouped nominal count
  std::vector<int> v_atrk_t, v_atrk_l, v_agrp;
  int v_na_ddt = -1, v_na_ddl = -1; std::vector<int> v_agrp_t, v_agrp_l;  // [nsiseeds3]
  // event tree
  int e_run, e_seg, e_evt, e_cnt, e_nseeds, e_nseedsx, e_nvtx, e_nv1_0, e_nv1_0pt;
  int e_bvid, e_bntrk, e_bcross, e_bna_t, e_bna_m, e_bna_l, e_bna_m3;
  float e_bz;
  // MC truth
  float t_x, t_y, t_z, t_t;
  int t_na_t, t_na_m, t_na_l, t_na_m3;  // V2 counts w.r.t. the TRUTH primary vertex, crossing 0
  std::vector<int> t_atrk;
  int t_na_dd;
  std::vector<int> t_atrk_t, t_atrk_l, t_agrp;
  int t_na_ddt = -1, t_na_ddl = -1; std::vector<int> t_agrp_t, t_agrp_l;  // [nsiseeds3]
  int t_nch11, t_nch10, t_nch05, t_nchall10, t_nch10_pt, t_inel0, t_nprim, t_sphenixmap;
};

#endif
