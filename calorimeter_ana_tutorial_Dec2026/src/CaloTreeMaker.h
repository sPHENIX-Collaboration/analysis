// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef CALOTREEMAKER_H
#define CALOTREEMAKER_H

#include <fun4all/SubsysReco.h>

#include <Rtypes.h>  // ULong64_t

#include <array>
#include <cstdint>
#include <string>
#include <vector>

class PHCompositeNode;
class RawTowerGeomContainer;
class TowerInfoContainer;
class TriggerAnalyzer;
class TTree;

// CaloTreeMaker: a flat TTree ("T") of calorimeter-level information, one entry per event.
//
// Every group of branches is OFF by default and is only booked/filled after its save function:
//   saveTowers(true)        EMCal, IHCal, OHCal towers (TOWERINFO_CALIB_*)
//   saveJets(true)          anti-kt R = 0.4 tower jets (AntiKt_TowerInfo_r04), with per-layer energy
//   saveClusters(true)      EMCal clusters (CLUSTERINFO_CEMC)
//   saveTopoClusters(true)  topoclusters over EMCal + IHCal + OHCal (TOPOCLUSTER_ALLCALO), with per-layer energy
//   saveMBD(true)           MBD summary (MbdOut) and per-PMT charge/time (MbdPmtContainer)
//   saveSEPD(true)          sEPD tiles (TOWERINFO_CALIB_SEPD, in MIPs)
//   saveZDC(true)           ZDC summary (Zdcinfo) and raw ZDC/SMD channels (TOWERS_ZDC)
//   saveTrigger(true)       GL1 trigger vectors, and whether each trigger in setTriggers() fired
// The event header (run, event, vertex) is always saved.
//
// The output file is opened through PHTFileServer, so MetaDataTreeWriter (or any other module) can add
// to the same file by using the same file name.
class CaloTreeMaker : public SubsysReco
{
 public:
  explicit CaloTreeMaker(const std::string &name = "CaloTreeMaker", const std::string &outfile = "calotree.root");
  ~CaloTreeMaker() override;

  int Init(PHCompositeNode *topNode) override;          // open the file, book the branches
  int InitRun(PHCompositeNode *topNode) override;       // tower geometry (run node)
  int process_event(PHCompositeNode *topNode) override; // fill one entry
  int End(PHCompositeNode *topNode) override;           // hand the file back to PHTFileServer

  // --- what to save (all off by default) ---
  void saveTowers(bool b) { m_saveTowers = b; }
  void saveJets(bool b) { m_saveJets = b; }
  void saveClusters(bool b) { m_saveClusters = b; }
  void saveTopoClusters(bool b) { m_saveTopo = b; }
  void saveMBD(bool b) { m_saveMBD = b; }
  void saveSEPD(bool b) { m_saveSEPD = b; }
  void saveZDC(bool b) { m_saveZDC = b; }
  void saveTrigger(bool b) { m_saveTrigger = b; }

  // --- options ---
  void setIsSim(bool b) { m_isSim = b; }  // sim: triggers come from the trigger emulator, no GL1 packet
  // Triggers to record, by their name in the TriggerRunInfo node. trig_fired[i] etc. follow this order, which is
  // also saved in the file as "trigger_names". Replaces the default list.
  void setTriggers(const std::vector<std::string> &names) { m_triggerNames = names; }
  void addTrigger(const std::string &name) { m_triggerNames.push_back(name); }
  void requireTrigger(bool b) { m_requireTrigger = b; }  // skip events where none of the triggers fired

  void setTowerPrefix(const std::string &s) { m_towerPrefix = s; }    // default TOWERINFO_CALIB
  void setJetNode(const std::string &s) { m_jetNode = s; }            // default AntiKt_TowerInfo_r04
  void setClusterNode(const std::string &s) { m_clusterNode = s; }    // default CLUSTERINFO_CEMC
  void setTopoClusterNode(const std::string &s) { m_topoNode = s; }   // default TOPOCLUSTER_ALLCALO
  void setSEPDNode(const std::string &s) { m_sepdNode = s; }          // default TOWERINFO_CALIB_SEPD

  // thresholds to keep the file small (defaults keep everything)
  void setTowerMinE(float e) { m_towerMinE = e; }
  void setJetMinPt(float pt) { m_jetMinPt = pt; }
  void setClusterMinE(float e) { m_clusterMinE = e; }

 private:
  // one calorimeter layer's tower branches
  struct TowerBranches
  {
    std::vector<float> e, t, eta, phi;
    std::vector<int> ieta, iphi;
    std::vector<bool> good;
    void clear();
  };

  void bookBranches();
  void resetBranches();
  void fillEvent(PHCompositeNode *topNode);
  void fillTrigger(PHCompositeNode *topNode);
  void fillTowers(PHCompositeNode *topNode);
  void fillTowerLayer(TowerInfoContainer *towers, RawTowerGeomContainer *geom, int caloId, TowerBranches &out);
  void fillJets(PHCompositeNode *topNode);
  void fillClusters(PHCompositeNode *topNode);
  void fillTopoClusters(PHCompositeNode *topNode);
  void fillMBD(PHCompositeNode *topNode);
  void fillSEPD(PHCompositeNode *topNode);
  void fillZDC(PHCompositeNode *topNode);
  void missingNode(const std::string &node);  // warn once per missing node

  // configuration
  std::string m_outfile;
  bool m_saveTowers{false}, m_saveJets{false}, m_saveClusters{false}, m_saveTopo{false};
  bool m_saveMBD{false}, m_saveSEPD{false}, m_saveZDC{false}, m_saveTrigger{false};
  bool m_isSim{false};
  bool m_requireTrigger{false};
  std::vector<std::string> m_triggerNames{"Jet 10 GeV", "Jet 10 GeV + MBD NS >= 1",
                                          "Photon 4 GeV", "Photon 4 GeV + MBD NS >= 1"};
  std::string m_towerPrefix{"TOWERINFO_CALIB"};
  std::string m_jetNode{"AntiKt_TowerInfo_r04"};
  std::string m_clusterNode{"CLUSTERINFO_CEMC"};
  std::string m_topoNode{"TOPOCLUSTER_ALLCALO"};
  std::string m_sepdNode{"TOWERINFO_CALIB_SEPD"};
  float m_towerMinE{-1e9};
  float m_jetMinPt{0};
  float m_clusterMinE{0};

  TTree *m_tree{nullptr};
  TriggerAnalyzer *m_trigAna{nullptr};
  bool m_trigChecked{false};       // names looked up in TriggerRunInfo for this run
  std::vector<bool> m_trigInRun;   // per name: exists in this run (unknown names are skipped, not bit 0)
  std::array<RawTowerGeomContainer *, 3> m_geom{};  // EMCal, IHCal, OHCal
  std::vector<std::string> m_warned;
  long m_nevents{0};

  // ---- event ----
  int b_run{0}, b_event{0};
  float b_vtx_z{0};
  bool b_has_vtx{false};

  // ---- trigger ----
  ULong64_t b_gl1_scaled{0}, b_gl1_live{0}, b_gl1_bco{0};
  std::vector<bool> b_trig_fired;   // per trigger name: fired and kept after prescale (scaled)
  std::vector<bool> b_trig_live;    // per trigger name: fired before prescale (live)
  std::vector<int> b_trig_prescale; // per trigger name: prescale from TriggerRunInfo

  // ---- towers ----
  TowerBranches b_emcal, b_ihcal, b_ohcal;

  // ---- jets (R = 0.4) ----
  std::vector<float> b_jet_pt, b_jet_pt_calib, b_jet_e, b_jet_eta, b_jet_phi;
  std::vector<float> b_jet_e_emcal, b_jet_e_ihcal, b_jet_e_ohcal;
  std::vector<int> b_jet_ncomp;

  // ---- EMCal clusters ----
  std::vector<float> b_clus_e, b_clus_ecore, b_clus_pt, b_clus_eta, b_clus_phi, b_clus_chi2, b_clus_prob;
  std::vector<int> b_clus_ntower;

  // ---- topoclusters ----
  std::vector<float> b_topo_e, b_topo_pt, b_topo_eta, b_topo_phi;
  std::vector<float> b_topo_e_emcal, b_topo_e_ihcal, b_topo_e_ohcal;
  std::vector<int> b_topo_ntower;

  // ---- MBD (index 0 = south, 1 = north) ----
  float b_mbd_q[2]{}, b_mbd_time[2]{};
  int b_mbd_npmt[2]{};
  float b_mbd_zvtx{0}, b_mbd_t0{0};
  float b_mbd_pmt_q[128]{}, b_mbd_pmt_t[128]{};

  // ---- sEPD ----
  std::vector<float> b_sepd_e, b_sepd_t;
  std::vector<int> b_sepd_arm, b_sepd_rbin, b_sepd_phibin;
  float b_sepd_sum[2]{};

  // ---- ZDC (index 0 = south, 1 = north) ----
  float b_zdc_e[2]{}, b_zdc_r[2]{};
  float b_zdc_zvtx{0};
  float b_zdc_ch_e[16]{}, b_zdc_ch_t[16]{};  // ZDC channels (raw ADC)
  float b_smd_ch_e[32]{}, b_smd_ch_t[32]{};  // SMD strips (raw ADC)
};

#endif  // CALOTREEMAKER_H
