#include "CaloTreeMaker.h"

#include <calobase/RawCluster.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>
#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>

#include <calotrigger/TriggerAnalyzer.h>

#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>

#include <zdcinfo/Zdcinfo.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/getClass.h>

#include <CLHEP/Vector/ThreeVector.h>

#include <TDirectory.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

CaloTreeMaker::CaloTreeMaker(const std::string &name, const std::string &outfile)
  : SubsysReco(name)
  , m_outfile(outfile)
{
}

CaloTreeMaker::~CaloTreeMaker()
{
  delete m_trigAna;
}

void CaloTreeMaker::TowerBranches::clear()
{
  e.clear();
  t.clear();
  eta.clear();
  phi.clear();
  ieta.clear();
  iphi.clear();
  good.clear();
}

//____________________________________________________________________________
int CaloTreeMaker::Init(PHCompositeNode * /*topNode*/)
{
  // PHTFileServer owns the file; other modules (MetaDataTreeWriter) can join it with the same name.
  TDirectory::TContext ctx;  // restore gDirectory when done
  PHTFileServer::open(m_outfile, "RECREATE");
  PHTFileServer::cd(m_outfile);

  m_tree = new TTree("T", "calorimeter tutorial tree");
  bookBranches();

  if (m_saveTrigger)
  {
    m_trigAna = new TriggerAnalyzer();
    m_trigAna->UseEmulator(m_isSim);  // sim: LL1 emulator decisions instead of the GL1 packet
    // the names that trig_fired[i], trig_live[i], trig_prescale[i] refer to
    gDirectory->WriteObject(&m_triggerNames, "trigger_names");
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________
int CaloTreeMaker::InitRun(PHCompositeNode *topNode)
{
  // tower geometry lives on the run node (DST_GEO from the CDB, loaded in the macro)
  m_geom[0] = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  m_geom[1] = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  m_geom[2] = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (m_saveTowers && (!m_geom[0] || !m_geom[1] || !m_geom[2]))
  {
    std::cout << Name() << ": tower geometry missing, tower eta/phi will be NaN" << std::endl;
  }
  m_trigChecked = false;  // trigger names can change from run to run: look them up again
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________
void CaloTreeMaker::bookBranches()
{
  TTree *t = m_tree;
  t->Branch("run", &b_run);
  t->Branch("event", &b_event);
  t->Branch("vtx_z", &b_vtx_z);  // MBD vertex [cm]
  t->Branch("has_vtx", &b_has_vtx);

  if (m_saveTrigger)
  {
    t->Branch("gl1_scaled", &b_gl1_scaled);  // bit i = trigger i fired after prescale
    t->Branch("gl1_live", &b_gl1_live);      // bit i = trigger i fired before prescale (data only)
    t->Branch("gl1_bco", &b_gl1_bco);        // data only
    t->Branch("trig_fired", &b_trig_fired);  // [i] = trigger_names[i]
    t->Branch("trig_live", &b_trig_live);
    t->Branch("trig_prescale", &b_trig_prescale);
  }

  if (m_saveTowers)
  {
    auto book = [t](const std::string &p, TowerBranches &b)
    {
      t->Branch((p + "_e").c_str(), &b.e);  // [GeV]
      t->Branch((p + "_t").c_str(), &b.t);  // [samples]
      t->Branch((p + "_eta").c_str(), &b.eta);
      t->Branch((p + "_phi").c_str(), &b.phi);
      t->Branch((p + "_ieta").c_str(), &b.ieta);
      t->Branch((p + "_iphi").c_str(), &b.iphi);
      t->Branch((p + "_good").c_str(), &b.good);  // tower status (not hot/dead/bad chi2)
    };
    book("emcal", b_emcal);
    book("ihcal", b_ihcal);
    book("ohcal", b_ohcal);
  }

  if (m_saveJets)
  {
    t->Branch("jet_pt", &b_jet_pt);              // raw pT [GeV]
    t->Branch("jet_pt_calib", &b_jet_pt_calib);  // JES calibrated pT (NaN if JetCalib did not run)
    t->Branch("jet_e", &b_jet_e);
    t->Branch("jet_eta", &b_jet_eta);
    t->Branch("jet_phi", &b_jet_phi);
    t->Branch("jet_e_emcal", &b_jet_e_emcal);  // energy in each layer from the jet's towers
    t->Branch("jet_e_ihcal", &b_jet_e_ihcal);
    t->Branch("jet_e_ohcal", &b_jet_e_ohcal);
    t->Branch("jet_ncomp", &b_jet_ncomp);
  }

  if (m_saveClusters)
  {
    t->Branch("clus_e", &b_clus_e);
    t->Branch("clus_ecore", &b_clus_ecore);
    t->Branch("clus_pt", &b_clus_pt);  // ecore pT w.r.t. the vertex
    t->Branch("clus_eta", &b_clus_eta);
    t->Branch("clus_phi", &b_clus_phi);
    t->Branch("clus_chi2", &b_clus_chi2);  // shower-shape chi2 / probability
    t->Branch("clus_prob", &b_clus_prob);
    t->Branch("clus_ntower", &b_clus_ntower);
  }

  if (m_saveTopo)
  {
    t->Branch("topo_e", &b_topo_e);
    t->Branch("topo_pt", &b_topo_pt);
    t->Branch("topo_eta", &b_topo_eta);
    t->Branch("topo_phi", &b_topo_phi);
    t->Branch("topo_e_emcal", &b_topo_e_emcal);
    t->Branch("topo_e_ihcal", &b_topo_e_ihcal);
    t->Branch("topo_e_ohcal", &b_topo_e_ohcal);
    t->Branch("topo_ntower", &b_topo_ntower);
  }

  if (m_saveMBD)
  {
    t->Branch("mbd_q", b_mbd_q, "mbd_q[2]/F");  // charge sum per arm
    t->Branch("mbd_time", b_mbd_time, "mbd_time[2]/F");
    t->Branch("mbd_npmt", b_mbd_npmt, "mbd_npmt[2]/I");
    t->Branch("mbd_zvtx", &b_mbd_zvtx);
    t->Branch("mbd_t0", &b_mbd_t0);
    t->Branch("mbd_pmt_q", b_mbd_pmt_q, "mbd_pmt_q[128]/F");  // PMT 0-63 south, 64-127 north
    t->Branch("mbd_pmt_t", b_mbd_pmt_t, "mbd_pmt_t[128]/F");
  }

  if (m_saveSEPD)
  {
    t->Branch("sepd_e", &b_sepd_e);  // [MIP]
    t->Branch("sepd_t", &b_sepd_t);
    t->Branch("sepd_arm", &b_sepd_arm);  // 0 = south, 1 = north
    t->Branch("sepd_rbin", &b_sepd_rbin);
    t->Branch("sepd_phibin", &b_sepd_phibin);
    t->Branch("sepd_sum", b_sepd_sum, "sepd_sum[2]/F");
  }

  if (m_saveZDC)
  {
    t->Branch("zdc_e", b_zdc_e, "zdc_e[2]/F");  // ZdcReco energy per arm
    t->Branch("zdc_r", b_zdc_r, "zdc_r[2]/F");  // SMD radius per arm
    t->Branch("zdc_zvtx", &b_zdc_zvtx);
    t->Branch("zdc_ch_e", b_zdc_ch_e, "zdc_ch_e[16]/F");
    t->Branch("zdc_ch_t", b_zdc_ch_t, "zdc_ch_t[16]/F");
    t->Branch("smd_ch_e", b_smd_ch_e, "smd_ch_e[32]/F");
    t->Branch("smd_ch_t", b_smd_ch_t, "smd_ch_t[32]/F");
  }
}

//____________________________________________________________________________
void CaloTreeMaker::resetBranches()
{
  const float nan = std::numeric_limits<float>::quiet_NaN();
  b_run = b_event = 0;
  b_vtx_z = nan;
  b_has_vtx = false;
  b_gl1_scaled = b_gl1_live = b_gl1_bco = 0;
  b_trig_fired.assign(m_triggerNames.size(), false);
  b_trig_live.assign(m_triggerNames.size(), false);
  b_trig_prescale.assign(m_triggerNames.size(), 0);

  b_emcal.clear();
  b_ihcal.clear();
  b_ohcal.clear();

  for (auto *v : {&b_jet_pt, &b_jet_pt_calib, &b_jet_e, &b_jet_eta, &b_jet_phi, &b_jet_e_emcal, &b_jet_e_ihcal, &b_jet_e_ohcal,
                  &b_clus_e, &b_clus_ecore, &b_clus_pt, &b_clus_eta, &b_clus_phi, &b_clus_chi2, &b_clus_prob,
                  &b_topo_e, &b_topo_pt, &b_topo_eta, &b_topo_phi, &b_topo_e_emcal, &b_topo_e_ihcal, &b_topo_e_ohcal,
                  &b_sepd_e, &b_sepd_t})
  {
    v->clear();
  }
  for (auto *v : {&b_jet_ncomp, &b_clus_ntower, &b_topo_ntower, &b_sepd_arm, &b_sepd_rbin, &b_sepd_phibin})
  {
    v->clear();
  }

  std::fill(std::begin(b_mbd_q), std::end(b_mbd_q), nan);
  std::fill(std::begin(b_mbd_time), std::end(b_mbd_time), nan);
  std::fill(std::begin(b_mbd_npmt), std::end(b_mbd_npmt), 0);
  b_mbd_zvtx = b_mbd_t0 = nan;
  std::fill(std::begin(b_mbd_pmt_q), std::end(b_mbd_pmt_q), nan);
  std::fill(std::begin(b_mbd_pmt_t), std::end(b_mbd_pmt_t), nan);

  std::fill(std::begin(b_sepd_sum), std::end(b_sepd_sum), 0);

  std::fill(std::begin(b_zdc_e), std::end(b_zdc_e), nan);
  std::fill(std::begin(b_zdc_r), std::end(b_zdc_r), nan);
  b_zdc_zvtx = nan;
  std::fill(std::begin(b_zdc_ch_e), std::end(b_zdc_ch_e), nan);
  std::fill(std::begin(b_zdc_ch_t), std::end(b_zdc_ch_t), nan);
  std::fill(std::begin(b_smd_ch_e), std::end(b_smd_ch_e), nan);
  std::fill(std::begin(b_smd_ch_t), std::end(b_smd_ch_t), nan);
}

//____________________________________________________________________________
int CaloTreeMaker::process_event(PHCompositeNode *topNode)
{
  resetBranches();
  fillEvent(topNode);

  if (m_saveTrigger || m_requireTrigger)
  {
    fillTrigger(topNode);
    if (m_requireTrigger && std::find(b_trig_fired.begin(), b_trig_fired.end(), true) == b_trig_fired.end())
    {
      return Fun4AllReturnCodes::EVENT_OK;  // not saved, but later modules still run
    }
  }
  if (m_saveTowers) fillTowers(topNode);
  if (m_saveJets) fillJets(topNode);
  if (m_saveClusters) fillClusters(topNode);
  if (m_saveTopo) fillTopoClusters(topNode);
  if (m_saveMBD) fillMBD(topNode);
  if (m_saveSEPD) fillSEPD(topNode);
  if (m_saveZDC) fillZDC(topNode);

  m_tree->Fill();
  m_nevents++;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________
void CaloTreeMaker::fillEvent(PHCompositeNode *topNode)
{
  if (auto *eh = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    b_run = eh->get_RunNumber();
    b_event = eh->get_EvtSequence();
  }
  // GlobalVertexReco puts the MBD vertex here (data and sim)
  auto *vtxmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (vtxmap && !vtxmap->empty())
  {
    GlobalVertex *vtx = vtxmap->begin()->second;
    if (vtx && std::isfinite(vtx->get_z()))
    {
      b_vtx_z = vtx->get_z();
      b_has_vtx = true;
    }
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillTrigger(PHCompositeNode *topNode)
{
  if (!m_trigAna)
  {
    m_trigAna = new TriggerAnalyzer();
    m_trigAna->UseEmulator(m_isSim);
  }
  // reads TriggerRunInfo (names, prescales) and the GL1 packet (data) or the LL1 emulator (sim)
  if (m_trigAna->decodeTriggers(topNode) != 0)
  {
    missingNode("TriggerRunInfo / GL1 packet / LL1 emulator");
    return;
  }
  // Once per run: which names exist in TriggerRunInfo. TriggerAnalyzer maps an unknown name to bit 0
  // (and complains every event), so unknown names are skipped and the run's names are printed instead.
  if (!m_trigChecked)
  {
    m_trigChecked = true;
    m_trigInRun.assign(m_triggerNames.size(), false);
    bool anyMissing = false;
    for (size_t i = 0; i < m_triggerNames.size(); i++)
    {
      for (int bit = 0; bit < 64; bit++)
      {
        if (m_trigAna->getTriggerName(bit) == m_triggerNames[i]) m_trigInRun[i] = true;
      }
      if (!m_trigInRun[i])
      {
        std::cout << Name() << ": trigger \"" << m_triggerNames[i] << "\" not in this run, its trig_fired stays false" << std::endl;
        anyMissing = true;
      }
    }
    if (anyMissing)
    {
      std::cout << Name() << ": trigger names in this run:" << std::endl;
      for (int bit = 0; bit < 64; bit++)
      {
        const std::string n = m_trigAna->getTriggerName(bit);
        if (n.rfind("unknown", 0) != 0) std::cout << "  bit " << bit << ": \"" << n << "\"" << std::endl;
      }
    }
  }
  // the decision for each trigger, by name
  for (size_t i = 0; i < m_triggerNames.size(); i++)
  {
    const std::string &name = m_triggerNames[i];
    const bool known = m_trigInRun[i];
    b_trig_fired[i] = known && m_trigAna->didTriggerFire(name);              // scaled: fired and kept after prescale
    b_trig_live[i] = known && m_trigAna->checkRawTrigger(name);              // live: fired before prescale (data)
    b_trig_prescale[i] = known ? m_trigAna->getTriggerPrescale(name) : 0;    // as stored in TriggerRunInfo
  }
  // full GL1 words (data); in sim only the emulated scaled bits exist
  if (auto *gl1 = findNode::getClass<Gl1Packet>(topNode, 14001))
  {
    b_gl1_scaled = gl1->getScaledVector();
    b_gl1_live = gl1->getLiveVector();
    b_gl1_bco = gl1->getBCO();
  }
  else
  {
    for (int bit = 0; bit < 64; bit++)
    {
      if (m_trigAna->didTriggerFire(bit)) b_gl1_scaled |= (1ULL << bit);
    }
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillTowers(PHCompositeNode *topNode)
{
  fillTowerLayer(findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_CEMC"), m_geom[0], RawTowerDefs::CEMC, b_emcal);
  fillTowerLayer(findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALIN"), m_geom[1], RawTowerDefs::HCALIN, b_ihcal);
  fillTowerLayer(findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALOUT"), m_geom[2], RawTowerDefs::HCALOUT, b_ohcal);
}

void CaloTreeMaker::fillTowerLayer(TowerInfoContainer *towers, RawTowerGeomContainer *geom, int caloId, TowerBranches &out)
{
  if (!towers)
  {
    missingNode(m_towerPrefix + " tower container (calo id " + std::to_string(caloId) + ")");
    return;
  }
  const float nan = std::numeric_limits<float>::quiet_NaN();
  for (unsigned int ch = 0; ch < towers->size(); ch++)
  {
    TowerInfo *tower = towers->get_tower_at_channel(ch);
    if (tower->get_energy() < m_towerMinE) continue;
    // channel -> key -> (ieta, iphi) bin
    const unsigned int key = towers->encode_key(ch);
    const int ieta = TowerInfoDefs::getCaloTowerEtaBin(key);
    const int iphi = TowerInfoDefs::getCaloTowerPhiBin(key);
    float eta = nan, phi = nan;
    if (geom)  // tower center, seen from z = 0
    {
      const auto geokey = RawTowerDefs::encode_towerid(static_cast<RawTowerDefs::CalorimeterId>(caloId), ieta, iphi);
      if (RawTowerGeom *tg = geom->get_tower_geometry(geokey))
      {
        eta = tg->get_eta();
        phi = tg->get_phi();
      }
    }
    out.e.push_back(tower->get_energy());
    out.t.push_back(tower->get_time());
    out.eta.push_back(eta);
    out.phi.push_back(phi);
    out.ieta.push_back(ieta);
    out.iphi.push_back(iphi);
    out.good.push_back(tower->get_isGood());
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillJets(PHCompositeNode *topNode)
{
  auto *jets = findNode::getClass<JetContainer>(topNode, m_jetNode);
  if (!jets)
  {
    missingNode(m_jetNode);
    return;
  }
  // towers the jets were built from (EMCal retowered to the HCal granularity)
  auto *emcalRe = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_CEMC_RETOWER");
  auto *ihcal = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALIN");
  auto *ohcal = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALOUT");

  for (auto *jet : *jets)
  {
    if (jet->get_pt() < m_jetMinPt) continue;
    float e_em = 0, e_ih = 0, e_oh = 0;
    for (const auto &comp : jet->get_comp_vec())  // (source, channel) of each constituent tower
    {
      TowerInfo *tw = nullptr;
      float *sum = nullptr;
      if (comp.first == Jet::CEMC_TOWERINFO_RETOWER && emcalRe) { tw = emcalRe->get_tower_at_channel(comp.second); sum = &e_em; }
      else if (comp.first == Jet::HCALIN_TOWERINFO && ihcal) { tw = ihcal->get_tower_at_channel(comp.second); sum = &e_ih; }
      else if (comp.first == Jet::HCALOUT_TOWERINFO && ohcal) { tw = ohcal->get_tower_at_channel(comp.second); sum = &e_oh; }
      if (tw) *sum += tw->get_energy();
    }
    b_jet_pt.push_back(jet->get_pt());
    b_jet_pt_calib.push_back(jet->get_pt_calib());
    b_jet_e.push_back(jet->get_e());
    b_jet_eta.push_back(jet->get_eta());
    b_jet_phi.push_back(jet->get_phi());
    b_jet_e_emcal.push_back(e_em);
    b_jet_e_ihcal.push_back(e_ih);
    b_jet_e_ohcal.push_back(e_oh);
    b_jet_ncomp.push_back(jet->get_comp_vec().size());
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillClusters(PHCompositeNode *topNode)
{
  auto *clusters = findNode::getClass<RawClusterContainer>(topNode, m_clusterNode);
  if (!clusters)
  {
    missingNode(m_clusterNode);
    return;
  }
  const CLHEP::Hep3Vector vertex(0, 0, b_has_vtx ? b_vtx_z : 0);
  for (const auto &[key, cluster] : clusters->getClustersMap())
  {
    if (cluster->get_energy() < m_clusterMinE) continue;
    // kinematics from the cluster position as seen from the event vertex
    const CLHEP::Hep3Vector p = RawClusterUtility::GetECoreVec(*cluster, vertex);
    b_clus_e.push_back(cluster->get_energy());
    b_clus_ecore.push_back(cluster->get_ecore());
    b_clus_pt.push_back(p.perp());
    b_clus_eta.push_back(p.mag() > 0 ? p.pseudoRapidity() : 0);
    b_clus_phi.push_back(p.phi());
    b_clus_chi2.push_back(cluster->get_chi2());
    b_clus_prob.push_back(cluster->get_prob());
    b_clus_ntower.push_back(cluster->getNTowers());
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillTopoClusters(PHCompositeNode *topNode)
{
  auto *clusters = findNode::getClass<RawClusterContainer>(topNode, m_topoNode);
  if (!clusters)
  {
    missingNode(m_topoNode);
    return;
  }
  const CLHEP::Hep3Vector vertex(0, 0, b_has_vtx ? b_vtx_z : 0);
  for (const auto &[key, cluster] : clusters->getClustersMap())
  {
    if (cluster->get_energy() < m_clusterMinE) continue;
    // a topocluster can span all three layers: split its energy by the calorimeter of each tower
    float e_em = 0, e_ih = 0, e_oh = 0;
    for (const auto &[towerkey, e] : cluster->get_towermap())
    {
      switch (RawTowerDefs::decode_caloid(towerkey))
      {
      case RawTowerDefs::CEMC: e_em += e; break;
      case RawTowerDefs::HCALIN: e_ih += e; break;
      case RawTowerDefs::HCALOUT: e_oh += e; break;
      default: break;
      }
    }
    const CLHEP::Hep3Vector p = RawClusterUtility::GetEVec(*cluster, vertex);
    b_topo_e.push_back(cluster->get_energy());
    b_topo_pt.push_back(p.perp());
    b_topo_eta.push_back(p.mag() > 0 ? p.pseudoRapidity() : 0);
    b_topo_phi.push_back(p.phi());
    b_topo_e_emcal.push_back(e_em);
    b_topo_e_ihcal.push_back(e_ih);
    b_topo_e_ohcal.push_back(e_oh);
    b_topo_ntower.push_back(cluster->getNTowers());
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillMBD(PHCompositeNode *topNode)
{
  // MbdReco output: per-arm summary ...
  if (auto *mbdout = findNode::getClass<MbdOut>(topNode, "MbdOut"))
  {
    for (int arm = 0; arm < 2; arm++)
    {
      b_mbd_q[arm] = mbdout->get_q(arm);
      b_mbd_time[arm] = mbdout->get_time(arm);
      b_mbd_npmt[arm] = mbdout->get_npmt(arm);
    }
    b_mbd_zvtx = mbdout->get_zvtx();
    b_mbd_t0 = mbdout->get_t0();
  }
  else
  {
    missingNode("MbdOut");
  }
  // ... and per-PMT charge and time
  if (auto *pmts = findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer"))
  {
    const int npmt = std::min<int>(pmts->get_npmt(), 128);
    for (int i = 0; i < npmt; i++)
    {
      MbdPmtHit *pmt = pmts->get_pmt(i);
      b_mbd_pmt_q[i] = pmt->get_q();
      b_mbd_pmt_t[i] = pmt->get_time();
    }
  }
  else
  {
    missingNode("MbdPmtContainer");
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillSEPD(PHCompositeNode *topNode)
{
  auto *sepd = findNode::getClass<TowerInfoContainer>(topNode, m_sepdNode);
  if (!sepd)
  {
    missingNode(m_sepdNode);
    return;
  }
  for (unsigned int ch = 0; ch < sepd->size(); ch++)
  {
    TowerInfo *tile = sepd->get_tower_at_channel(ch);
    const unsigned int key = sepd->encode_key(ch);
    const int arm = TowerInfoDefs::get_epd_arm(key);
    b_sepd_e.push_back(tile->get_energy());
    b_sepd_t.push_back(tile->get_time());
    b_sepd_arm.push_back(arm);
    b_sepd_rbin.push_back(TowerInfoDefs::get_epd_rbin(key));
    b_sepd_phibin.push_back(TowerInfoDefs::get_epd_phibin(key));
    if (arm == 0 || arm == 1) b_sepd_sum[arm] += tile->get_energy();
  }
}

//____________________________________________________________________________
void CaloTreeMaker::fillZDC(PHCompositeNode *topNode)
{
  // ZdcReco summary (energy and SMD position per arm, ZDC vertex)
  if (auto *zdc = findNode::getClass<Zdcinfo>(topNode, "Zdcinfo"))
  {
    for (int arm = 0; arm < 2; arm++)
    {
      b_zdc_e[arm] = zdc->get_zdc_energy(arm);
      b_zdc_r[arm] = zdc->get_radius(arm);
    }
    b_zdc_zvtx = zdc->get_zvertex();
  }
  else
  {
    missingNode("Zdcinfo");
  }
  // raw channels: 16 ZDC (+ veto, skipped) and 32 SMD strips
  auto *towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERS_ZDC");
  if (!towers)
  {
    missingNode("TOWERS_ZDC");
    return;
  }
  int izdc = 0, ismd = 0;
  for (unsigned int ch = 0; ch < towers->size(); ch++)
  {
    TowerInfo *tw = towers->get_tower_at_channel(ch);
    if (TowerInfoDefs::isZDC(ch) && izdc < 16)
    {
      b_zdc_ch_e[izdc] = tw->get_energy();
      b_zdc_ch_t[izdc++] = tw->get_time();
    }
    else if (TowerInfoDefs::isSMD(ch) && ismd < 32)
    {
      b_smd_ch_e[ismd] = tw->get_energy();
      b_smd_ch_t[ismd++] = tw->get_time();
    }
  }
}

//____________________________________________________________________________
void CaloTreeMaker::missingNode(const std::string &node)
{
  if (std::find(m_warned.begin(), m_warned.end(), node) != m_warned.end()) return;
  m_warned.push_back(node);
  std::cout << Name() << ": " << node << " not found, its branches stay empty/NaN (warned once)" << std::endl;
}

//____________________________________________________________________________
int CaloTreeMaker::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << ": " << m_nevents << " events written to " << m_outfile << std::endl;
  // writes and closes the file once every module that opened it (e.g. MetaDataTreeWriter) is done
  PHTFileServer::write(m_outfile);
  return Fun4AllReturnCodes::EVENT_OK;
}
