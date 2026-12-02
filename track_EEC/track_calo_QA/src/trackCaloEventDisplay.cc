#include "trackCaloEventDisplay.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeedHelper.h>

#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

namespace
{
  double dphi(double a, double b) { return std::remainder(a - b, 2 * M_PI); }

  int detOf(TrkrDefs::cluskey k)
  {
    switch (TrkrDefs::getTrkrId(k))
    {
    case TrkrDefs::mvtxId: return 0;
    case TrkrDefs::inttId: return 1;
    case TrkrDefs::tpcId: return 2;
    case TrkrDefs::micromegasId: return 3;
    default: return -1;
    }
  }

  // JSON number: NaN / inf are not valid JSON
  std::string num(double v)
  {
    if (!std::isfinite(v)) return "0";
    std::ostringstream s;
    s.precision(5);
    s << v;
    return s.str();
  }
}  // namespace

trackCaloEventDisplay::trackCaloEventDisplay(const std::string &name)
  : SubsysReco(name)
{
}

int trackCaloEventDisplay::Init(PHCompositeNode * /*topNode*/)
{
  const std::string fname = m_outDir + "/" + m_outFile + ".root";
  m_file = TFile::Open(fname.c_str(), "RECREATE");
  if (!m_file || m_file->IsZombie())
  {
    std::cout << "trackCaloEventDisplay: cannot open " << fname << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_tree = new TTree("evd", "event display: tracks, seeds, clusters, towers, jets");
  m_tree->Branch("run", &b_run);
  m_tree->Branch("evt", &b_evt);
  m_tree->Branch("mbdZ", &b_mbdZ);
  m_tree->Branch("vdrift", &b_vdrift);
  auto vf = [&](const char *n, std::vector<float> &v) { m_tree->Branch(n, &v); };
  auto vi = [&](const char *n, std::vector<int> &v) { m_tree->Branch(n, &v); };
  vf("v_x", v_x), vf("v_y", v_y), vf("v_z", v_z);
  vi("v_id", v_id), vi("v_xing", v_xing), vi("v_ntrk", v_ntrk);
  vf("j_pt", j_pt), vf("j_eta", j_eta), vf("j_phi", j_phi), vf("j_e", j_e);
  vi("t_calo", t_calo);
  vf("t_eta", t_eta), vf("t_etaV", t_etaV), vf("t_phi", t_phi), vf("t_e", t_e);
  vf("c_x", c_x), vf("c_y", c_y), vf("c_z0", c_z0), vf("c_dzdx", c_dzdx), vf("c_adc", c_adc);
  vi("c_layer", c_layer), vi("c_det", c_det), vi("c_dispXing", c_dispXing);
  vi("k_id", k_id), vi("k_q", k_q), vi("k_xing", k_xing), vi("k_nmvtx", k_nmvtx), vi("k_nintt", k_nintt);
  vi("k_ntpc", k_ntpc), vi("k_ntpot", k_ntpot), vi("k_vtxid", k_vtxid), vi("k_siIdx", k_siIdx), vi("k_tpcIdx", k_tpcIdx);
  vi("k_first", k_first), vi("k_n", k_n);
  vf("k_pt", k_pt), vf("k_eta", k_eta), vf("k_phi", k_phi), vf("k_quality", k_quality), vf("k_dcaxy", k_dcaxy);
  vf("k_dcaz", k_dcaz), vf("k_dRjet", k_dRjet), vf("k_pcax", k_pcax), vf("k_pcay", k_pcay), vf("k_pcaz", k_pcaz);
  vi("trkClu", trkClu);
  vi("s_idx", s_idx), vi("s_xing", s_xing), vi("s_first", s_first), vi("s_n", s_n);
  vf("s_pt", s_pt), vf("s_eta", s_eta), vf("s_phi", s_phi), vf("s_z", s_z);
  vi("siClu", siClu);
  vi("p_idx", p_idx), vi("p_q", p_q), vi("p_xing", p_xing), vi("p_first", p_first), vi("p_n", p_n);
  vf("p_pt", p_pt), vf("p_eta", p_eta), vf("p_phi", p_phi), vf("p_z", p_z);
  vi("tpcClu", tpcClu);
  vi("m_tpcIdx", m_tpcIdx), vi("m_siIdx", m_siIdx), vi("m_xing", m_xing), vi("m_est", m_est), vi("m_cat", m_cat);
  return Fun4AllReturnCodes::EVENT_OK;
}

int trackCaloEventDisplay::InitRun(PHCompositeNode *topNode)
{
  // cluster positions: geometry and crossing only, unless asked for the distortion corrections
  m_globalPos.set_enable_module_edge_corr(m_applyDistortion);
  m_globalPos.set_enable_static_corr(m_applyDistortion);
  m_globalPos.set_enable_average_corr(m_applyDistortion);
  m_globalPos.set_enable_fluctuation_corr(m_applyDistortion);
  m_globalPos.loadNodes(topNode);
  std::cout << "trackCaloEventDisplay: TPC distortion corrections " << (m_applyDistortion ? "applied" : "not applied") << std::endl;
  if (!findNode::getClass<ActsGeometry>(topNode, "ActsGeometry"))
  {
    std::cout << "trackCaloEventDisplay: no ActsGeometry node (run TrackingInit). Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void trackCaloEventDisplay::resetBranches()
{
  for (auto *v : {&v_x, &v_y, &v_z, &j_pt, &j_eta, &j_phi, &j_e, &t_eta, &t_etaV, &t_phi, &t_e, &c_x, &c_y, &c_z0, &c_dzdx,
                  &c_adc, &k_pt, &k_eta, &k_phi, &k_quality, &k_dcaxy, &k_dcaz, &k_dRjet, &k_pcax, &k_pcay, &k_pcaz, &s_pt,
                  &s_eta, &s_phi, &s_z, &p_pt, &p_eta, &p_phi, &p_z})
  {
    v->clear();
  }
  for (auto *v : {&v_id, &v_xing, &v_ntrk, &t_calo, &c_layer, &c_det, &c_dispXing, &k_id, &k_q, &k_xing, &k_nmvtx, &k_nintt,
                  &k_ntpc, &k_ntpot, &k_vtxid, &k_siIdx, &k_tpcIdx, &k_first, &k_n, &trkClu, &s_idx, &s_xing, &s_first, &s_n,
                  &siClu, &p_idx, &p_q, &p_xing, &p_first, &p_n, &tpcClu, &m_tpcIdx, &m_siIdx, &m_xing, &m_est, &m_cat})
  {
    v->clear();
  }
}

int trackCaloEventDisplay::process_event(PHCompositeNode *topNode)
{
  ++m_nSeen;
  // enough displays (or every listed event found): stop reading the input
  if (m_nWritten >= m_maxEvents || (!m_eventList.empty() && m_nWritten >= (int) m_eventList.size())) return Fun4AllReturnCodes::ABORTRUN;

  auto *evtHeader = findNode::getClass<EventHeader>(topNode, "EventHeader");
  const int run = evtHeader ? evtHeader->get_RunNumber() : -1;
  const int evt = evtHeader ? evtHeader->get_EvtSequence() : static_cast<int>(m_nSeen);
  const bool listMode = !m_eventList.empty();
  if (listMode && !m_eventList.count({run, evt})) return Fun4AllReturnCodes::EVENT_OK;

  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  auto *vertexmap = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto *mbdVtxMap = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  auto *jets = findNode::getClass<JetContainer>(topNode, m_jetNode);
  auto *clusters = findNode::getClass<TrkrClusterContainer>(topNode, m_clusNode);
  auto *geom = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!trackmap || !jets || !clusters || !geom)
  {
    if (Verbosity()) std::cout << "trackCaloEventDisplay: missing track map, jets, " << m_clusNode << " or geometry" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  auto *tpcSeeds = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  auto *siSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  auto *svtxSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SvtxTrackSeedContainer");

  // ---------------- selection
  float mbdZ = NAN;
  if (mbdVtxMap)
  {
    for (const auto &[k, mv] : *mbdVtxMap)
    {
      if (mv && mv->get_beam_crossing() == 0 && std::isfinite(mv->get_z()))
      {
        mbdZ = mv->get_z();
        break;
      }
    }
  }
  struct J
  {
    float pt, eta, phi;
  };
  std::vector<J> selJets;
  for (auto *jet : *jets)
  {
    if (jet && jet->get_pt() >= m_jetPtMin && std::abs(jet->get_eta()) <= m_jetEtaMax) selJets.push_back({jet->get_pt(), jet->get_eta(), jet->get_phi()});
  }
  auto dRjet = [&](float eta, float phi)
  {
    float best = 99;
    for (const auto &j : selJets) best = std::min<float>(best, std::hypot(eta - j.eta, dphi(phi, j.phi)));
    return best;
  };
  if (!listMode)
  {
    if (!std::isfinite(mbdZ) || std::abs(mbdZ) > m_mbdZCut || selJets.empty()) return Fun4AllReturnCodes::EVENT_OK;
    int nBad = 0;
    for (const auto &[key, track] : *trackmap)
    {
      if (!track) continue;
      const double pt = track->get_pt();
      if (!(pt > m_trkPtMin)) continue;
      if (dRjet(track->get_eta(), track->get_phi()) < 0.4 && track->get_crossing() != 0) nBad++;
    }
    if (nBad < m_minBadJetTracks) return Fun4AllReturnCodes::EVENT_OK;
  }

  // ---------------- fill
  resetBranches();
  b_run = run;
  b_evt = evt;
  b_mbdZ = mbdZ;
  b_vdrift = geom->get_drift_velocity();

  if (vertexmap)
  {
    for (const auto &[k, v] : *vertexmap)
    {
      if (!v) continue;
      v_x.push_back(v->get_x());
      v_y.push_back(v->get_y());
      v_z.push_back(v->get_z());
      v_id.push_back(v->get_id());
      v_xing.push_back(v->get_beam_crossing());
      v_ntrk.push_back(v->size_tracks());
    }
  }
  for (auto *jet : *jets)
  {
    if (!jet || jet->get_pt() < 5) continue;
    j_pt.push_back(jet->get_pt());
    j_eta.push_back(jet->get_eta());
    j_phi.push_back(jet->get_phi());
    const float je = jet->get_e();
    j_e.push_back(je > 0 ? je : jet->get_pt() * std::cosh(jet->get_eta()));  // calibrated jets have e = 0
  }

  // towers
  const char *towerNode[3] = {"TOWERINFO_CALIB_CEMC", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT"};
  const char *geomNode[3] = {"TOWERGEOM_CEMC", "TOWERGEOM_HCALIN", "TOWERGEOM_HCALOUT"};
  const RawTowerDefs::CalorimeterId caloId[3] = {RawTowerDefs::CEMC, RawTowerDefs::HCALIN, RawTowerDefs::HCALOUT};
  for (int c = 0; c < 3; c++)
  {
    auto *towers = findNode::getClass<TowerInfoContainer>(topNode, towerNode[c]);
    auto *tgeo = findNode::getClass<RawTowerGeomContainer>(topNode, geomNode[c]);
    if (!tgeo && c == 0) tgeo = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC_DETAILED");
    if (!towers || !tgeo)
    {
      if (Verbosity()) std::cout << "trackCaloEventDisplay: no " << towerNode[c] << " or " << geomNode[c] << std::endl;
      continue;
    }
    for (unsigned int ch = 0; ch < towers->size(); ch++)
    {
      auto *tw = towers->get_tower_at_channel(ch);
      if (!tw || !tw->get_isGood()) continue;
      const float e = tw->get_energy();
      if (!(e > m_towerEMin)) continue;
      const unsigned int key = towers->encode_key(ch);
      const auto gkey = RawTowerDefs::encode_towerid(caloId[c], towers->getTowerEtaBin(key), towers->getTowerPhiBin(key));
      const RawTowerGeom *g = tgeo->get_tower_geometry(gkey);
      if (!g) continue;
      const double r = std::hypot(g->get_center_x(), g->get_center_y());
      t_calo.push_back(c);
      t_eta.push_back(std::asinh(g->get_center_z() / r));
      t_etaV.push_back(std::asinh((g->get_center_z() - (std::isfinite(mbdZ) ? mbdZ : 0)) / r));
      t_phi.push_back(std::atan2(g->get_center_y(), g->get_center_x()));
      t_e.push_back(e);
    }
  }

  // clusters: every cluster of the container, z for crossing 0 and dz per crossing
  std::map<TrkrDefs::cluskey, int> clIdx;
  for (const auto &hsk : clusters->getHitSetKeys())
  {
    const auto range = clusters->getClusters(hsk);
    for (auto it = range.first; it != range.second; ++it)
    {
      const TrkrDefs::cluskey ck = it->first;
      TrkrCluster *cl = it->second;
      if (!cl) continue;
      const int det = detOf(ck);
      const Acts::Vector3 p0 = m_globalPos.getGlobalPositionDistortionCorrected(ck, cl, 0);
      float dzdx = 0;
      if (det == 2)
      {
        const Acts::Vector3 p1 = m_globalPos.getGlobalPositionDistortionCorrected(ck, cl, 1);
        dzdx = p1.z() - p0.z();
      }
      clIdx[ck] = c_x.size();
      c_x.push_back(p0.x());
      c_y.push_back(p0.y());
      c_z0.push_back(p0.z());
      c_dzdx.push_back(dzdx);
      c_adc.push_back(cl->getAdc());
      c_layer.push_back(TrkrDefs::getLayer(ck));
      c_det.push_back(det);
      c_dispXing.push_back(INT_MIN);  // set below
    }
  }
  auto addClusters = [&](const TrackSeed *seed, std::vector<int> &out, int xing, bool setDisp)
  {
    if (!seed) return;
    for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
    {
      const auto f = clIdx.find(*it);
      if (f == clIdx.end()) continue;
      out.push_back(f->second);
      if (setDisp && c_dispXing[f->second] == INT_MIN) c_dispXing[f->second] = xing;
    }
  };
  auto seedIndex = [](TrackSeedContainer *cont, const TrackSeed *s, unsigned short id) -> int
  {
    if (id != USHRT_MAX) return id;
    if (!cont || !s) return -1;
    for (unsigned int i = 0; i < cont->size(); i++)
    {
      if (cont->get(i) == s) return i;
    }
    return -1;
  };

  // track -> vertex from the vertices' own track lists. SvtxTrack::get_vertex_id() cannot be used here:
  // GlobalVertexReco with setVertexType(MBD) re-associates every track to the MBD global vertex (id 0)
  std::map<unsigned int, SvtxVertex *> trkVtx;
  if (vertexmap)
  {
    for (const auto &[vk, v] : *vertexmap)
    {
      if (!v) continue;
      for (auto it = v->begin_tracks(); it != v->end_tracks(); ++it) trkVtx[*it] = v;
    }
  }

  // tracks first, so their clusters get the track crossing for the display
  for (const auto &[key, track] : *trackmap)
  {
    if (!track) continue;
    const double pt = track->get_pt();
    if (!std::isfinite(pt) || pt <= 0) continue;
    const int xing = track->get_crossing();
    k_id.push_back(key);
    k_pt.push_back(pt);
    k_eta.push_back(track->get_eta());
    k_phi.push_back(track->get_phi());
    k_q.push_back(track->get_charge());
    k_xing.push_back(xing);
    int nm = 0, ni = 0, nt = 0, np = 0;
    if (auto *v5 = dynamic_cast<SvtxTrack_v5 *>(track))
    {
      nm = v5->get_nmvtx_clusters();
      ni = v5->get_nintt_clusters();
      nt = v5->get_ntpc_clusters();
      np = v5->get_ntpot_clusters();
    }
    k_nmvtx.push_back(nm);
    k_nintt.push_back(ni);
    k_ntpc.push_back(nt);
    k_ntpot.push_back(np);
    k_quality.push_back(track->get_quality());
    // vertex id from the track lists, -1 if the track is in no vertex; DCA to that vertex, else to the MBD z
    Acts::Vector3 vref(0, 0, std::isfinite(mbdZ) ? mbdZ : 0);
    const auto itv = trkVtx.find(key);
    if (itv != trkVtx.end())
    {
      SvtxVertex *v = itv->second;
      k_vtxid.push_back(v->get_id());
      vref = Acts::Vector3(v->get_x(), v->get_y(), v->get_z());
    }
    else
    {
      k_vtxid.push_back(-1);
    }
    const auto dca = TrackAnalysisUtils::get_dca(track, vref);
    k_dcaxy.push_back(dca.first.first);
    k_dcaz.push_back(dca.second.first);
    k_dRjet.push_back(dRjet(track->get_eta(), track->get_phi()));
    k_pcax.push_back(track->get_x());
    k_pcay.push_back(track->get_y());
    k_pcaz.push_back(track->get_z());

    TrackSeed *si = track->get_silicon_seed();
    TrackSeed *tpc = track->get_tpc_seed();
    const int siIdx = seedIndex(siSeeds, si, track->get_silicon_seed_id());
    const int tpcIdx = seedIndex(tpcSeeds, tpc, track->get_tpc_seed_id());
    if (!si && siSeeds && siIdx >= 0 && siIdx < (int) siSeeds->size()) si = siSeeds->get(siIdx);
    if (!tpc && tpcSeeds && tpcIdx >= 0 && tpcIdx < (int) tpcSeeds->size()) tpc = tpcSeeds->get(tpcIdx);
    k_siIdx.push_back(siIdx);
    k_tpcIdx.push_back(tpcIdx);
    k_first.push_back(trkClu.size());
    const int dx = xing == SHRT_MAX ? 0 : xing;
    addClusters(si, trkClu, dx, true);
    addClusters(tpc, trkClu, dx, true);
    k_n.push_back(trkClu.size() - k_first.back());
  }
  if (siSeeds)
  {
    for (unsigned int i = 0; i < siSeeds->size(); i++)
    {
      const auto *s = siSeeds->get(i);
      if (!s) continue;
      s_idx.push_back(i);
      s_xing.push_back(s->get_crossing());
      s_pt.push_back(s->get_pt());
      s_eta.push_back(s->get_eta());
      s_phi.push_back(s->get_phi());
      s_z.push_back(TrackSeedHelper::get_z(s));
      s_first.push_back(siClu.size());
      addClusters(s, siClu, 0, true);
      s_n.push_back(siClu.size() - s_first.back());
    }
  }
  if (tpcSeeds)
  {
    for (unsigned int i = 0; i < tpcSeeds->size(); i++)
    {
      const auto *s = tpcSeeds->get(i);
      if (!s) continue;
      const int x = s->get_crossing();
      p_idx.push_back(i);
      p_q.push_back(s->get_charge());
      p_xing.push_back(x);
      p_pt.push_back(s->get_pt());
      p_eta.push_back(s->get_eta());
      p_phi.push_back(s->get_phi());
      p_z.push_back(TrackSeedHelper::get_z(s));
      p_first.push_back(tpcClu.size());
      addClusters(s, tpcClu, x == SHRT_MAX ? 0 : x, true);
      p_n.push_back(tpcClu.size() - p_first.back());
    }
  }
  for (auto &d : c_dispXing)
  {
    if (d == INT_MIN) d = 0;
  }
  if (svtxSeeds && siSeeds && tpcSeeds)
  {
    for (const auto *seed : *svtxSeeds)
    {
      if (!seed) continue;
      const unsigned int siIdx = seed->get_silicon_seed_index();
      const unsigned int tpcIdx = seed->get_tpc_seed_index();
      if (siIdx == UINT_MAX || tpcIdx == UINT_MAX) continue;
      const short int px = seed->get_crossing();
      const auto *si = siSeeds->get(siIdx);
      const auto *tpc = tpcSeeds->get(tpcIdx);
      const short int siX = si ? si->get_crossing() : SHRT_MAX;
      const short int tpcX = tpc ? tpc->get_crossing() : SHRT_MAX;
      int cat = 4;
      if (px == SHRT_MAX)
        cat = 3;
      else if (px == siX && siX == tpcX)
        cat = 0;
      else if (px == siX)
        cat = 1;
      else if (px == tpcX)
        cat = 2;
      m_tpcIdx.push_back(tpcIdx);
      m_siIdx.push_back(siIdx);
      m_xing.push_back(px);
      m_est.push_back(seed->get_crossing_estimate());
      m_cat.push_back(cat);
    }
  }

  m_tree->Fill();
  const std::string base = m_outDir + "/event_" + std::to_string(run) + "_" + std::to_string(evt);
  if (m_writeJson) writeJson(base + ".json", false);
  if (m_writeXing0Json) writeJson(base + "_xing0.json", true);
  ++m_nWritten;
  std::cout << "trackCaloEventDisplay: wrote run " << run << " event " << evt << " (" << k_id.size() << " tracks, "
            << c_x.size() << " clusters, " << t_e.size() << " towers)" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

void trackCaloEventDisplay::writeJson(const std::string &fname, bool xing0Only) const
{
  // Layout of the sPHENIXDisplayEventCache files with calorimeters and tracks
  // (e.g. EvtDisplay_AuAu_to_K_S0_withCaloAndTracks.json):
  //  - tracks as helices (start point xyz = point of closest approach, momentum pxyz, charge q,
  //    path length l, nh steps) that the viewer propagates in EVENT.B; B > 0 bends positive
  //    tracks clockwise seen from +z, as sPHENIX tracks do
  //  - clusters as 3D hits, calorimeter towers as PROJECTIVE hits, jets as JET cones
  //  - every HITS collection needs a META.HITS descriptor, and none may be empty (the viewer's
  //    energy scaling reads hits[0].e and an exception stops the whole event from drawing)
  std::ofstream o(fname);
  if (!o)
  {
    std::cout << "trackCaloEventDisplay: cannot write " << fname << std::endl;
    return;
  }
  const double bField = 1.4;  // T
  const float pvz = std::isfinite(b_mbdZ) ? b_mbdZ : 0;
  const char *caloName[3] = {"CEMC", "HCALIN", "HCALOUT"};
  // reference options: radii [cm], colours, transparency
  const char *caloOpt[3] = {"\"rmin\": 90, \"rmax\": 136.1, \"deta\": 0.025, \"dphi\": 0.025, \"color\": 16766464, \"transparent\": 0.6",
                            "\"rmin\": 147.27, \"rmax\": 175.0, \"deta\": 0.025, \"dphi\": 0.025, \"color\": 4290445312, \"transparent\": 0.6",
                            "\"rmin\": 183.3, \"rmax\": 348.634, \"deta\": 0.025, \"dphi\": 0.025, \"color\": 24773, \"transparent\": 0.6"};
  int nCalo[3] = {0, 0, 0};
  float eMax[3] = {0, 0, 0};
  for (size_t i = 0; i < t_e.size(); i++)
  {
    nCalo[t_calo[i]]++;
    eMax[t_calo[i]] = std::max(eMax[t_calo[i]], t_e[i]);
  }
  auto colorOf = [](int x) { return x == 0 ? 3381759 : (x == SHRT_MAX ? 16750848 : 14492194); };  // blue, orange, red
  // xing0Only: keep only crossing-0 tracks and the clusters on them
  auto keepTrack = [&](size_t t) { return !xing0Only || k_xing[t] == 0; };
  std::vector<char> keepClu(c_x.size(), xing0Only ? 0 : 1);
  if (xing0Only)
  {
    for (size_t t = 0; t < k_id.size(); t++)
    {
      if (!keepTrack(t)) continue;
      for (int i = k_first[t]; i < k_first[t] + k_n[t]; i++) keepClu[trkClu[i]] = 1;
    }
  }

  // ---------------- EVENT
  o << "{\n\"EVENT\": {\"runid\": " << b_run << ", \"evtid\": " << b_evt << ", \"time\": 0, \"type\": \"Collision\", \"s_nn\": 200, \"B\": " << bField
    << ", \"pv\": [0, 0, " << num(pvz) << "], \"runstats\": [\"sPHENIX Experiment at RHIC\", \"Run / Event: " << b_run << " / " << b_evt
    << "\", \"Collisions: p + p @ \\u221as = 200 GeV\", \""
    << (xing0Only ? "Crossing-0 tracks and their clusters only" : "Tracks by crossing: blue = 0, red = other, orange = unset") << "\"]},\n";

  // ---------------- META
  o << "\"META\": {\"HITS\": {\n"
    << "  \"ALL\": {\"type\": \"3D\", \"options\": {\"color\": 16446450, \"size\": 1}}";
  for (int c = 0; c < 3; c++)
  {
    if (!nCalo[c]) continue;
    o << ",\n  \"" << caloName[c] << "\": {\"type\": \"PROJECTIVE\", \"options\": {" << caloOpt[c] << ", \"scaleminmax\": {\"min\": " << num(m_towerEMin)
      << ", \"max\": " << num(eMax[c]) << "}}}";
  }
  if (!j_pt.empty()) o << ",\n  \"JETS\": {\"type\": \"JET\", \"options\": {\"rmin\": 0, \"rmax\": 78, \"emin\": 0, \"emax\": 30, \"color\": 16777215, \"transparent\": 0.5}}";
  o << "\n}, \"TRACKS\": {\"JET\": {\"width\": 0.3}}},\n";

  // ---------------- HITS
  o << "\"HITS\": {\n  \"ALL\": [";
  bool firstClu = true;
  for (size_t i = 0; i < c_x.size(); i++)
  {
    if (!keepClu[i]) continue;
    const float z = c_z0[i] + c_dispXing[i] * c_dzdx[i];  // TPC clusters at their track's (else seed's) crossing
    o << (firstClu ? "" : ",") << "\n    {\"e\": 0, \"x\": " << num(c_x[i]) << ", \"y\": " << num(c_y[i]) << ", \"z\": " << num(z) << "}";
    firstClu = false;
  }
  o << "]";
  for (int c = 0; c < 3; c++)
  {
    if (!nCalo[c]) continue;
    o << ",\n  \"" << caloName[c] << "\": [";
    bool first = true;
    for (size_t i = 0; i < t_e.size(); i++)
    {
      if (t_calo[i] != c) continue;
      const double phi = t_phi[i] < 0 ? t_phi[i] + 2 * M_PI : t_phi[i];
      o << (first ? "" : ",") << "\n    {\"eta\": " << num(t_eta[i]) << ", \"phi\": " << num(phi) << ", \"e\": " << num(t_e[i]) << ", \"event\": " << b_evt << "}";
      first = false;
    }
    o << "]";
  }
  if (!j_pt.empty())
  {
    o << ",\n  \"JETS\": [";
    for (size_t i = 0; i < j_pt.size(); i++)
    {
      const double phi = j_phi[i] < 0 ? j_phi[i] + 2 * M_PI : j_phi[i];
      o << (i ? "," : "") << "\n    {\"eta\": " << num(j_eta[i]) << ", \"phi\": " << num(phi) << ", \"e\": " << num(j_e[i]) << ", \"pt\": " << num(j_pt[i])
        << ", \"R\": 0.4, \"x0\": 0, \"y0\": 0, \"z0\": " << num(pvz) << "}";
    }
    o << "]";
  }
  o << "\n},\n";

  // ---------------- TRACKS: jet tracks (dR < 0.4 to a selected jet) and all others
  o << "\"TRACKS\": {";
  for (int coll = 0; coll < 2; coll++)
  {
    o << (coll ? ",\n" : "\n") << "  \"" << (coll == 0 ? "ALL" : "JET") << "\": [";
    bool first = true;
    for (size_t t = 0; t < k_id.size(); t++)
    {
      if ((k_dRjet[t] < 0.4) != (coll == 1) || !keepTrack(t)) continue;
      const double pt = k_pt[t];
      const double pz = pt * std::sinh(k_eta[t]);
      // path length: helix from the point of closest approach out to m_trkDrawR (OHCal front face).
      // Tracks too soft to reach it (2R < m_trkDrawR, pT < 0.38 GeV for 183 cm) stop at their
      // outermost cluster instead of drawing a big half-turn. Beyond the solenoid coil (r ~ 1.4 m)
      // the viewer keeps the full field, so the outer part bends somewhat too much
      const double R = 100. * pt / (0.3 * bField);  // cm
      double rLast = m_trkDrawR;
      if (rLast <= 0 || rLast >= 2 * R)
      {
        rLast = 0;
        for (int i = k_first[t]; i < k_first[t] + k_n[t]; i++) rLast = std::max<double>(rLast, std::hypot(c_x[trkClu[i]], c_y[trkClu[i]]));
        if (rLast <= 0) rLast = 78;
      }
      const double sT = rLast < 2 * R ? 2 * R * std::asin(rLast / (2 * R)) : M_PI * R;
      const double l = sT * std::hypot(pt, pz) / pt;
      o << (first ? "" : ",") << "\n    {\"l\": " << num(l) << ", \"nh\": 60, \"pxyz\": [" << num(pt * std::cos(k_phi[t])) << ", " << num(pt * std::sin(k_phi[t])) << ", "
        << num(pz) << "], \"q\": " << k_q[t] << ", \"trk_color\": " << colorOf(k_xing[t]) << ", \"xyz\": [" << num(k_pcax[t]) << ", " << num(k_pcay[t]) << ", "
        << num(k_pcaz[t]) << "], \"pt\": " << num(pt) << ", \"xing\": " << (k_xing[t] == SHRT_MAX ? -999 : k_xing[t]) << ", \"nmvtx\": " << k_nmvtx[t]
        << ", \"nintt\": " << k_nintt[t] << ", \"ntpc\": " << k_ntpc[t] << ", \"quality\": " << num(k_quality[t]) << "}";
      first = false;
    }
    o << "]";
  }
  o << "\n}\n}\n";
}

int trackCaloEventDisplay::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "trackCaloEventDisplay: wrote " << m_nWritten << " of " << m_nSeen << " events to " << m_outDir << std::endl;
  if (m_file)
  {
    m_file->cd();
    m_tree->Write();
    m_file->Close();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
