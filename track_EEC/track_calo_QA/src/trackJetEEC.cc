#include "trackJetEEC.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>

#include <pdbcalbase/PdbParameterMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeedHelper.h>

#include <ffaobjects/EventHeader.h>
#include <metadata/MetaDataTree.h>

#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <fastjet/ClusterSequence.hh>
#include <fastjet/PseudoJet.hh>

#include <Acts/Definitions/Algebra.hpp>

#include <TDatabasePDG.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TParticlePDG.h>
#include <TTree.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <set>

namespace
{
  bool isNeutrino(int pid)
  {
    const int a = std::abs(pid);
    return a == 12 || a == 14 || a == 16;
  }
  // as trackCaloQA: SvtxTrack_v5 stores the counts, older versions carry the seeds
  void countClusters(SvtxTrack *track, int &nMvtx, int &nIntt, int &nTpc)
  {
    nMvtx = nIntt = nTpc = 0;
    if (auto *v5 = dynamic_cast<SvtxTrack_v5 *>(track))
    {
      nMvtx = v5->get_nmvtx_clusters();
      nIntt = v5->get_nintt_clusters();
      nTpc = v5->get_ntpc_clusters();
      return;
    }
    for (TrackSeed *seed : {track->get_silicon_seed(), track->get_tpc_seed()})
    {
      if (!seed) continue;
      for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
      {
        switch (TrkrDefs::getTrkrId(*it))
        {
        case TrkrDefs::mvtxId: nMvtx++; break;
        case TrkrDefs::inttId: nIntt++; break;
        case TrkrDefs::tpcId: nTpc++; break;
        default: break;
        }
      }
    }
  }
  int nSharedSorted(const std::vector<uint64_t> &a, const std::vector<uint64_t> &b)
  {
    int c = 0;
    size_t i = 0, k = 0;
    while (i < a.size() && k < b.size())
    {
      if (a[i] < b[k])
        i++;
      else if (b[k] < a[i])
        k++;
      else
      {
        c++;
        i++;
        k++;
      }
    }
    return c;
  }
}  // namespace

trackJetEEC::trackJetEEC(const std::string &name)
  : SubsysReco(name)
{
}

double trackJetEEC::dphi(double a, double b) { return std::remainder(a - b, 2 * M_PI); }

int trackJetEEC::pdgCharge(int pid)
{
  if (auto it = m_chargeCache.find(pid); it != m_chargeCache.end()) return it->second;
  const TParticlePDG *p = TDatabasePDG::Instance()->GetParticle(pid);
  const int q = p ? (int) std::lround(p->Charge() / 3.0) : 0;
  m_chargeCache[pid] = q;
  return q;
}

int trackJetEEC::binOf(float x, const std::vector<double> &e)
{
  if (!std::isfinite(x) || x < e.front() || x >= e.back()) return -1;
  return std::upper_bound(e.begin(), e.end(), x) - e.begin() - 1;
}

TH1D *trackJetEEC::H1(const std::string &n, const std::string &t, int nx, double lo, double hi)
{
  auto *h = new TH1D(n.c_str(), t.c_str(), nx, lo, hi);
  m_hists.push_back(h);
  return h;
}
TH2D *trackJetEEC::H2(const std::string &n, const std::string &t, int nx, double xlo, double xhi, int ny, double ylo, double yhi)
{
  auto *h = new TH2D(n.c_str(), t.c_str(), nx, xlo, xhi, ny, ylo, yhi);
  m_hists.push_back(h);
  return h;
}
TH3D *trackJetEEC::H3(const std::string &n, const std::string &t, int nx, const double *xb, int ny, const double *yb, int nz, const double *zb)
{
  auto *h = new TH3D(n.c_str(), t.c_str(), nx, xb, ny, yb, nz, zb);
  m_hists.push_back(h);
  return h;
}

void trackJetEEC::addPrefilteredEvents(long nRejected, long nSeen)
{
  // events dropped by a filter before this module: they count as processed (bin 1, and xsec x events in bin 2)
  if (!h_sampleNorm) return;
  h_sampleNorm->Fill(1, nRejected);
  h_sampleNorm->Fill(2, m_xsec * nRejected);
  std::cout << Name() << ": " << nRejected << " of " << nSeen << " events pre-filtered, added to h_sampleNorm" << std::endl;
}

int trackJetEEC::Init(PHCompositeNode * /*topNode*/)
{
  outfile = new TFile(m_outfileName.c_str(), "RECREATE");
  TH1::SetDefaultSumw2(true);

  m_rlB.resize(31);
  for (int i = 0; i <= 30; i++) m_rlB[i] = 0.01 * std::pow(80.0, i / 30.0);  // as h21_eecRL
  m_rawEdges = {5, 10, 15, 20, 25, 30, 40, 60, 200};
  m_calEdges = {5, 10, 15, 20, 30, 40, 60, 200};
  auto lin = [](int n, double lo, double hi)
  {
    std::vector<double> b(n + 1);
    for (int i = 0; i <= n; i++) b[i] = lo + (hi - lo) * i / n;
    return b;
  };
  const int nRaw = m_rawEdges.size() - 1, nCal = m_calEdges.size() - 1;
  const int nY = kNVar * kNReq * 2;
  const auto yB = lin(nY, -0.5, nY - 0.5), yV = lin(kNVar * kNReq, -0.5, kNVar * kNReq - 0.5), y2 = lin(2, -0.5, 1.5);
  const auto yR2 = lin(kNReq * 2, -0.5, kNReq * 2 - 0.5), rB = lin(kNReq, -0.5, kNReq - 0.5);
  const auto nTB = lin(41, -0.5, 40.5), ptB = lin(60, 0, 30), jB = lin(100, 0, 100), fB = lin(22, -0.05, 1.05), pB = lin(2, -0.5, 1.5);
  const std::string yT = "(v * 3 + r) * 2 + weighted (v: 0 T0, 1 T1, 2 T1 before C0, 3 T1 before C0 ranked by C0; r: 0 none, 1 #geq 1 T1 track, 2 v21 good)";

  h_sampleNorm = H1("h_sampleNorm", "sample normalisation;1 events, 2 #sigma x events, 3 pass, 4 truth window, 5 reco max;", 6, -0.5, 5.5);
  h22_evtCutflow = H1("h22_evtCutflow", "events;0 sample cuts, 1 MBD, 2 track vertex, 3 |z_{vtx}|, 4 #geq 1 jet, 5 timing;", 6, -0.5, 5.5);
  h22_trkCutflow = H1("h22_trkCutflow", "tracks in selected events;0 all, 1 crossing 0, 2 vertex list, 3 DCA, 4 INTT, 5 MVTX, 6 TPC, 7 quality, 8 p_{T} (C0), 9 kept by T1;", 10, -0.5, 9.5);
  h22_jetFrac = H3("h22_jetFrac", "jets before the fraction cuts;E_{OH}/E;E_{EM}/E;pass", 22, fB.data(), 22, fB.data(), 2, pB.data());
  h22_jetSpec = H3("h22_jetSpec", "selected jets;raw p_{T} [GeV];calibrated p_{T} [GeV];requirement r", 100, jB.data(), 100, jB.data(), kNReq, rB.data());
  h22_nJetRaw = H2("h22_nJetRaw", "selected jets;raw bin;r", nRaw, -0.5, nRaw - 0.5, kNReq, -0.5, kNReq - 0.5);
  h22_nJetCal = H2("h22_nJetCal", "selected jets;calibrated bin;r", nCal, -0.5, nCal - 0.5, kNReq, -0.5, kNReq - 0.5);
  h22_eecRaw = H3("h22_eecRaw", ("in-jet track pairs, weight p_{T,i}p_{T,j};R_{L};" + yT + ";raw p_{T} bin").c_str(), 30, m_rlB.data(), nY, yB.data(), nRaw, m_rawEdges.data());
  h22_eecCal = H3("h22_eecCal", ("in-jet track pairs, weight p_{T,i}p_{T,j};R_{L};" + yT + ";calibrated p_{T} bin").c_str(), 30, m_rlB.data(), nY, yB.data(), nCal, m_calEdges.data());
  h22_nTrkRaw = H3("h22_nTrkRaw", "tracks in the cone;n;v * 3 + r;raw p_{T}", 41, nTB.data(), kNVar * kNReq, yV.data(), nRaw, m_rawEdges.data());
  h22_nTrkCal = H3("h22_nTrkCal", "tracks in the cone;n;v * 3 + r;calibrated p_{T}", 41, nTB.data(), kNVar * kNReq, yV.data(), nCal, m_calEdges.data());
  h22_t1Order = H1("h22_t1Order", "T1 order test (unweighted);0 C0, 1-3 removed v1/v2/v3, 4 v1 kept v2 rm, 5 v1 rm v2 kept, 6 v1 kept v3 rm, 7 v1 rm v3 kept, 8-9 = 4,6 with p_{T} > 5, 10 groups, 11 with crossing #neq 0, 12 bridges;", 13, -0.5, 12.5);
  h22_t1WinFail = H1("h22_t1WinFail", "T1-first winner failing C0;first failed cut (1 crossing, 2 vertex list, 3 DCA, 4 INTT, 5 MVTX, 6 TPC, 7 quality, 8 p_{T});", 9, -0.5, 8.5);
  h22_trkPtCal = H3("h22_trkPtCal", "tracks in the cone;p_{T} [GeV];v * 3 + r;calibrated p_{T}", 60, ptB.data(), kNVar * kNReq, yV.data(), nCal, m_calEdges.data());
  if (m_doTruth)
  {
    h22_truthJetPt = H1("h22_truthJetPt", "truth jets |#eta| < 0.7, |z_{truth}| < 10;p_{T} [GeV];", 200, 0, 100);
    h22_nJetTruth = H1("h22_nJetTruth", "truth jets;truth bin;", nCal, -0.5, nCal - 0.5);
    h22_eecTruth = H3("h22_eecTruth", "truth charged pairs p_{T} > 0.5 in truth jets;R_{L};weighted;truth p_{T}", 30, m_rlB.data(), 2, y2.data(), nCal, m_calEdges.data());
    h22_jetResp = H3("h22_jetResp", "matched reco jets;truth p_{T};reco p_{T};r * 2 + (0 calibrated, 1 raw)", 100, jB.data(), 100, jB.data(), kNReq * 2, yR2.data());
    h22_nJetMatched = H2("h22_nJetMatched", "matched reco jets;truth bin;r", nCal, -0.5, nCal - 0.5, kNReq, -0.5, kNReq - 0.5);
    h22_eecMatched = H3("h22_eecMatched", ("reco pairs of matched jets;R_{L};" + yT + ";truth p_{T}").c_str(), 30, m_rlB.data(), nY, yB.data(), nCal, m_calEdges.data());
    h22_eecTruthMatched = H3("h22_eecTruthMatched", "truth pairs of the matched truth jet;R_{L};r * 2 + weighted;truth p_{T}", 30, m_rlB.data(), kNReq * 2, yR2.data(), nCal, m_calEdges.data());
  }
  if (m_writeTree)
  {
    m_tree = new TTree("jet22", "v22 selected jets (req bits: 1 >= 1 T1 track, 2 d1, 4 d2)");
    m_tree->Branch("run", &m_j.run);
    m_tree->Branch("evt", &m_j.evt);
    m_tree->Branch("req", &m_j.req);
    m_tree->Branch("nTrk", &m_j.nTrk);
    m_tree->Branch("w", &m_j.w);
    m_tree->Branch("zv", &m_j.zv);
    m_tree->Branch("rawPt", &m_j.rawPt);
    m_tree->Branch("calPt", &m_j.calPt);
    m_tree->Branch("eta", &m_j.eta);
    m_tree->Branch("phi", &m_j.phi);
    m_tree->Branch("oh", &m_j.oh);
    m_tree->Branch("em", &m_j.em);
    m_tree->Branch("ih", &m_j.ih);
    m_tree->Branch("trkPt", &m_j.trkPt);
    m_tree->Branch("trkEta", &m_j.trkEta);
    m_tree->Branch("trkPhi", &m_j.trkPhi);
    m_tree->Branch("trkDR", &m_j.trkDR);
    m_tree->Branch("trkQ", &m_j.trkQ);
    m_tree->Branch("trkKeep", &m_j.trkKeep);
    if (m_t1OrderTest) m_tree->Branch("trkKeepAlt", &m_j.trkKeepAlt);
    if (m_doTruth)
    {
      m_tree->Branch("tPt", &m_j.tPt);
      m_tree->Branch("tEta", &m_j.tEta);
      m_tree->Branch("tPhi", &m_j.tPhi);
      m_tree->Branch("tDR", &m_j.tDR);
      m_tree->Branch("tchPt", &m_j.tchPt);
      m_tree->Branch("tchEta", &m_j.tchEta);
      m_tree->Branch("tchPhi", &m_j.tchPhi);
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void trackJetEEC::fillPairs(const std::vector<Part> &p, TH3D *h, int yBase, int zbin)
{
  if (!h || zbin < 0) return;
  const double z = h->GetZaxis()->GetBinCenter(zbin + 1);
  for (size_t i = 0; i < p.size(); i++)
    for (size_t k = i + 1; k < p.size(); k++)
    {
      const double rl = std::clamp(std::hypot(dphi(p[i].phi, p[k].phi), (double) p[i].eta - p[k].eta), 0.01001, 0.7999);
      h->Fill(rl, yBase, z, m_w);
      h->Fill(rl, yBase + 1, z, m_w * p[i].pt * p[k].pt);
    }
}

int trackJetEEC::process_event(PHCompositeNode *topNode)
{
  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  auto *vertexmap = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto *mbdVtxMap = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  auto *jets = findNode::getClass<JetContainer>(topNode, m_jetNode);
  auto *rawJets = findNode::getClass<JetContainer>(topNode, m_rawJetNode);
  if (!trackmap || !vertexmap || !mbdVtxMap || !jets || !rawJets)
  {
    if (!m_warnNodes) std::cout << Name() << ": missing track, vertex, MBD vertex or jet node, event skipped" << std::endl;
    m_warnNodes = true;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  m_w = m_xsec > 0 ? m_xsec : 1.0;

  // ---------------- jet-sample stitching, identical to trackCaloQA
  h_sampleNorm->Fill(1);
  h_sampleNorm->Fill(2, m_xsec);
  {
    float leadTruth = -1;
    if (m_leadTruthLo > 0 || m_leadTruthHi > 0)
    {
      auto *tj = findNode::getClass<JetContainer>(topNode, m_truthJetNode);
      if (!tj)
      {
        std::cout << Name() << ": truth-jet window set but no " << m_truthJetNode << " node. Aborting" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      for (auto *j : *tj)
        if (j) leadTruth = std::max(leadTruth, j->get_pt());
      if ((m_leadTruthLo > 0 && leadTruth < m_leadTruthLo) || (m_leadTruthHi > 0 && leadTruth >= m_leadTruthHi))
      {
        h_sampleNorm->Fill(4);
        return Fun4AllReturnCodes::EVENT_OK;
      }
    }
    float leadRaw = -1;
    for (auto *j : *rawJets)
      if (j) leadRaw = std::max(leadRaw, j->get_pt());
    if (m_leadRecoMax > 0 && leadRaw > m_leadRecoMax)
    {
      h_sampleNorm->Fill(5);
      return Fun4AllReturnCodes::EVENT_OK;
    }
    h_sampleNorm->Fill(3);
  }
  const int run = recoConsts::instance()->get_IntFlag("RUNNUMBER");
  auto *eh = findNode::getClass<EventHeader>(topNode, "EventHeader");
  const int evt = eh ? eh->get_EvtSequence() : -1;

  // ---------------- truth: jets from all visible primaries, charged primaries for the EEC
  PHG4TruthInfoContainer *truthinfo = m_doTruth ? findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo") : nullptr;
  std::vector<TJet> tJets;  // pT > 3, |eta| < 1.1, for matching
  std::vector<Part> tCh;    // charged primaries pT > 0.5, |eta| < 1.1
  auto truthCone = [&](const TJet &tj)
  {
    std::vector<Part> v;
    for (const auto &p : tCh)
      if (std::hypot(p.eta - tj.eta, dphi(p.phi, tj.phi)) < m_coneR) v.push_back(p);
    return v;
  };
  if (truthinfo)
  {
    float tVtxZ = NAN;
    if (PHG4VtxPoint *pv = truthinfo->GetPrimaryVtx(truthinfo->GetPrimaryVertexIndex())) tVtxZ = pv->get_z();
    std::vector<fastjet::PseudoJet> inputs;
    const auto range = truthinfo->GetPrimaryParticleRange();
    for (auto it = range.first; it != range.second; ++it)
    {
      const PHG4Particle *p = it->second;
      if (!p || isNeutrino(p->get_pid())) continue;
      const double px = p->get_px(), py = p->get_py(), pz = p->get_pz();
      const double ppt = std::hypot(px, py);
      if (!(ppt > 0)) continue;
      const double peta = std::asinh(pz / ppt);
      if (std::abs(peta) > m_partEtaMax) continue;
      inputs.emplace_back(px, py, pz, p->get_e());
      if (ppt > m_trkPtMin && pdgCharge(p->get_pid()) != 0) tCh.push_back({(float) ppt, (float) peta, (float) std::atan2(py, px)});
    }
    fastjet::ClusterSequence cs(inputs, fastjet::JetDefinition(fastjet::antikt_algorithm, 0.4));
    for (const auto &j : fastjet::sorted_by_pt(cs.inclusive_jets(3.0)))
      if (std::abs(j.eta()) <= m_partEtaMax) tJets.push_back({(float) j.perp(), (float) j.eta(), (float) j.phi_std()});
    if (std::isfinite(tVtxZ) && std::abs(tVtxZ) < m_vtxZCut)
    {
      for (const auto &tj : tJets)
      {
        if (std::abs(tj.eta) > m_jetEtaMax) continue;
        h22_truthJetPt->Fill(tj.pt, m_w);
        const int tb = binOf(tj.pt, m_calEdges);
        if (tb < 0) continue;
        h22_nJetTruth->Fill(tb, m_w);
        fillPairs(truthCone(tj), h22_eecTruth, 0, tb);
      }
    }
  }

  // ---------------- reco event selection (trackCaloQA v12-v21, no vertex merging)
  h22_evtCutflow->Fill(0., m_w);
  const MbdVertex *mbdvtx = nullptr;
  for (const auto &[mkey, mvtx] : *mbdVtxMap)
    if (mvtx && mvtx->get_beam_crossing() == 0 && std::isfinite(mvtx->get_z()))
    {
      mbdvtx = mvtx;
      break;
    }
  if (!mbdvtx || std::abs(mbdvtx->get_z()) > m_mbdZCut) return Fun4AllReturnCodes::EVENT_OK;
  h22_evtCutflow->Fill(1., m_w);
  const double zMbd = mbdvtx->get_z();
  std::vector<const SvtxVertex *> vx0;
  for (const auto &[vkey, vtx] : *vertexmap)
    if (vtx && vtx->get_beam_crossing() == 0 && std::isfinite(vtx->get_z())) vx0.push_back(vtx);
  std::sort(vx0.begin(), vx0.end(), [](const SvtxVertex *a, const SvtxVertex *b) { return a->get_z() < b->get_z(); });
  int iClosest = -1, iMost = -1;
  for (int i = 0; i < (int) vx0.size(); i++)
  {
    if (iClosest < 0 || std::abs(vx0[i]->get_z() - zMbd) < std::abs(vx0[iClosest]->get_z() - zMbd)) iClosest = i;
    if (iMost < 0 || vx0[i]->size_tracks() > vx0[iMost]->size_tracks()) iMost = i;
  }
  int iSel = m_vtxChoice == kVtxMostTracks ? iMost : iClosest;
  if (m_vtxChoice == kVtxBusiestNearMbd)
    for (int i = 0; i < (int) vx0.size(); i++)
      if (std::abs(vx0[i]->get_z() - zMbd) <= m_vtxMbdMatchDz && vx0[i]->size_tracks() > vx0[iSel]->size_tracks()) iSel = i;
  if (iSel < 0 || vx0[iSel]->size_tracks() == 0) return Fun4AllReturnCodes::EVENT_OK;
  const SvtxVertex *pv = vx0[iSel];
  if ((m_vtxChoice == kVtxMbdMatch || m_vtxChoice == kVtxBusiestNearMbd) && std::abs(pv->get_z() - zMbd) > m_vtxMbdMatchDz) return Fun4AllReturnCodes::EVENT_OK;
  h22_evtCutflow->Fill(2., m_w);
  const float zv = pv->get_z();
  if (!std::isfinite(zv) || std::abs(zv) > m_vtxZCut) return Fun4AllReturnCodes::EVENT_OK;
  h22_evtCutflow->Fill(3., m_w);
  Acts::Vector3 vpos(pv->get_x(), pv->get_y(), pv->get_z());
  std::set<unsigned int> inVtx;
  for (auto it = pv->begin_tracks(); it != pv->end_tracks(); ++it) inVtx.insert(*it);

  // ---------------- C0 tracks and the T1 cleanup
  auto *tpcSeeds = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  auto *siSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  auto *svtxSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SvtxTrackSeedContainer");
  const bool haveSeeds = tpcSeeds && siSeeds && svtxSeeds;
  if (!haveSeeds && !m_warnSeeds)
  {
    std::cout << Name() << ": seed containers missing: T1 sees no Si clusters and r = 2 (v21 good) is never set" << std::endl;
    m_warnSeeds = true;
  }
  struct T
  {
    float pt{0}, eta{0}, phi{0}, z0{0}, quality{0};
    int q{0};
    unsigned int siId{UINT_MAX};
    std::vector<uint64_t> kSi;
    bool keep{true};               // v1: T1 among the C0 tracks (nominal)
    bool keepA{true}, keepB{true};  // v2: T1 over all tracks, then C0; v3: the same, winner ranked by (passes C0, chi2/ndf)
  };
  std::vector<T> c0;
  // T1-order test: every track with its Si cluster keys and the first C0 cut it fails (0 = passes C0)
  struct P
  {
    unsigned int siId{UINT_MAX};
    std::vector<uint64_t> kSi;
    float quality{0};
    int fail{0}, c0idx{-1};
  };
  std::vector<P> pool;
  auto siKeysOf = [&](unsigned int id, std::vector<uint64_t> &out)
  {
    if (const TrackSeed *ss = siSeeds && id < siSeeds->size() ? siSeeds->get(id) : nullptr)
    {
      for (auto ck = ss->begin_cluster_keys(); ck != ss->end_cluster_keys(); ++ck) out.push_back(*ck);
      std::sort(out.begin(), out.end());
    }
  };
  for (const auto &[key, track] : *trackmap)
  {
    if (!track) continue;
    const double px = track->get_px(), py = track->get_py(), pz = track->get_pz();
    const double tpt = std::hypot(px, py);
    if (!std::isfinite(tpt) || tpt <= 0) continue;
    const float quality = track->get_quality();
    auto addPool = [&](int fail, int idx)
    {
      if (!m_t1OrderTest) return;
      P p;
      p.siId = track->get_silicon_seed_id();
      siKeysOf(p.siId, p.kSi);
      p.quality = std::isfinite(quality) ? quality : 1e9;
      p.fail = fail;
      p.c0idx = idx;
      pool.push_back(std::move(p));
    };
    h22_trkCutflow->Fill(0., m_w);
    if (track->get_crossing() != 0) { addPool(1, -1); continue; }
    h22_trkCutflow->Fill(1., m_w);
    if (!inVtx.count(key)) { addPool(2, -1); continue; }
    h22_trkCutflow->Fill(2., m_w);
    const auto dca = TrackAnalysisUtils::get_dca(track, vpos);
    if (std::abs(dca.first.first) > m_dcaXYCut || std::abs(dca.second.first) > m_dcaZCut) { addPool(3, -1); continue; }
    h22_trkCutflow->Fill(3., m_w);
    int nMv = 0, nIn = 0, nTp = 0;
    countClusters(track, nMv, nIn, nTp);
    if (nIn < m_minIntt) { addPool(4, -1); continue; }
    h22_trkCutflow->Fill(4., m_w);
    if (nMv < m_minMvtx) { addPool(5, -1); continue; }
    h22_trkCutflow->Fill(5., m_w);
    if (nTp < m_minTpc) { addPool(6, -1); continue; }
    h22_trkCutflow->Fill(6., m_w);
    if (!(quality < m_qualityCut)) { addPool(7, -1); continue; }
    h22_trkCutflow->Fill(7., m_w);
    if (!(tpt > m_trkPtMin)) { addPool(8, -1); continue; }
    h22_trkCutflow->Fill(8., m_w);
    T t;
    t.pt = tpt;
    t.eta = std::asinh(pz / tpt);
    t.phi = std::atan2(py, px);
    t.z0 = track->get_z();
    t.quality = quality;
    t.q = track->get_charge();
    t.siId = track->get_silicon_seed_id();
    // Si seed by its stored index only, as v21 (the seed pointers are not restored from the DST)
    siKeysOf(t.siId, t.kSi);
    addPool(0, c0.size());
    c0.push_back(std::move(t));
  }
  // union-find over a list of (siId, sorted Si keys): link when the same Si seed or >= m_siShareMin shared Si clusters
  auto groupsOf = [&](int n, auto siIdOf, auto keysOf)
  {
    std::vector<int> par(n);
    for (int k = 0; k < n; k++) par[k] = k;
    std::function<int(int)> root = [&](int x) { return par[x] == x ? x : (par[x] = root(par[x])); };
    for (int i = 0; i < n; i++)
      for (int k = i + 1; k < n; k++)
      {
        int ns;
        if (siIdOf(i) != UINT_MAX && siIdOf(i) == siIdOf(k))
          ns = 99;
        else
        {
          if (keysOf(i).empty() || keysOf(k).empty()) continue;
          ns = nSharedSorted(keysOf(i), keysOf(k));
        }
        if (ns >= m_siShareMin) par[root(i)] = root(k);
      }
    std::map<int, std::vector<int>> grp;
    for (int k = 0; k < n; k++) grp[root(k)].push_back(k);
    return grp;
  };
  std::vector<int> c0Root(c0.size());
  {
    const int n = c0.size();
    const auto grp = groupsOf(n, [&](int i) { return c0[i].siId; }, [&](int i) -> const std::vector<uint64_t> & { return c0[i].kSi; });
    for (const auto &[r, v] : grp)
    {
      for (int k : v) c0Root[k] = r;
      if (v.size() < 2) continue;
      int b = v[0];
      for (int k : v)
        if (c0[k].quality < c0[b].quality) b = k;
      for (int k : v)
        if (k != b) c0[k].keep = false;
    }
    m_nC0 += n;
    for (const auto &t : c0)
    {
      if (t.keep)
        h22_trkCutflow->Fill(9., m_w);
      else
        m_nT1Rm++;
    }
  }
  if (m_t1OrderTest)
  {
    const auto grp = groupsOf(pool.size(), [&](int i) { return pool[i].siId; }, [&](int i) -> const std::vector<uint64_t> & { return pool[i].kSi; });
    for (const auto &[r, v] : grp)
    {
      if (v.size() < 2) continue;
      int a = v[0], b = v[0];
      for (int k : v)
      {
        if (pool[k].quality < pool[a].quality) a = k;
        const bool kc = pool[k].fail == 0, bc = pool[b].fail == 0;
        if ((kc && !bc) || (kc == bc && pool[k].quality < pool[b].quality)) b = k;
      }
      std::set<int> roots, fails;
      int nC0 = 0;
      for (int k : v)
      {
        fails.insert(pool[k].fail);
        if (pool[k].c0idx < 0) continue;
        nC0++;
        roots.insert(c0Root[pool[k].c0idx]);
        if (k != a) c0[pool[k].c0idx].keepA = false;
        if (k != b) c0[pool[k].c0idx].keepB = false;
      }
      if (nC0 == 0) continue;
      h22_t1Order->Fill(10);                               // pool groups (>= 2 tracks) with a C0 member
      if (fails.count(1)) h22_t1Order->Fill(11);           // ... that contain a crossing != 0 track
      if (roots.size() > 1) h22_t1Order->Fill(12);         // ... that join >= 2 C0-only groups (bridge)
      if (pool[a].fail != 0) h22_t1WinFail->Fill(pool[a].fail);  // T1-first winner fails C0 (stage)
    }
    for (const auto &t : c0)
    {
      h22_t1Order->Fill(0);
      if (!t.keep) h22_t1Order->Fill(1);
      if (!t.keepA) h22_t1Order->Fill(2);
      if (!t.keepB) h22_t1Order->Fill(3);
      if (t.keep && !t.keepA) h22_t1Order->Fill(4);
      if (!t.keep && t.keepA) h22_t1Order->Fill(5);
      if (t.keep && !t.keepB) h22_t1Order->Fill(6);
      if (!t.keep && t.keepB) h22_t1Order->Fill(7);
      if (t.keep && !t.keepA && t.pt > 5) h22_t1Order->Fill(8);
      if (t.keep && !t.keepB && t.pt > 5) h22_t1Order->Fill(9);
    }
  }

  // ---------------- seeds for the v21 good-jet class (d1, d2)
  std::vector<Part> d1Si;  // crossing-0 Si seeds pT > 0.5
  struct D2
  {
    float eta, phi, z0;
  };
  std::vector<D2> d2Tpc;  // TPC seeds pT > 0.5, |z0 - z_vtx| < 10, with a crossing-0 Si partner
  if (haveSeeds)
  {
    for (unsigned int i = 0; i < siSeeds->size(); i++)
    {
      const auto *s = siSeeds->get(i);
      if (!s || s->get_crossing() != 0) continue;
      const float pt = s->get_pt(), eta = s->get_eta(), phi = s->get_phi();
      if (!std::isfinite(pt) || !std::isfinite(eta) || !std::isfinite(phi) || !(pt > 0.5)) continue;
      d1Si.push_back({pt, eta, phi});
    }
    std::set<unsigned int> tpcX0;  // TPC seeds with a crossing-0 pair whose Si seed exists
    for (const auto *s : *svtxSeeds)
    {
      if (!s) continue;
      const unsigned int si = s->get_silicon_seed_index();
      if (si == UINT_MAX || s->get_crossing() != 0 || !siSeeds->get(si)) continue;
      tpcX0.insert(s->get_tpc_seed_index());
    }
    for (unsigned int i = 0; i < tpcSeeds->size(); i++)
    {
      const auto *s = tpcSeeds->get(i);
      if (!s || !tpcX0.count(i)) continue;
      const float pt = s->get_pt(), eta = s->get_eta(), phi = s->get_phi();
      if (!std::isfinite(pt) || !std::isfinite(eta) || !std::isfinite(phi) || !(pt > 0.5)) continue;
      const float z0 = TrackSeedHelper::get_z(s);
      if (!std::isfinite(z0) || std::abs(z0 - zv) >= 10) continue;
      d2Tpc.push_back({eta, phi, z0});
    }
  }

  // ---------------- calo jets
  auto *towOH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
  auto *towIH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
  auto *towEM = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER");
  if (!towOH || !towIH || !towEM)
  {
    std::cout << Name() << ": needs TOWERINFO_CALIB_HCALOUT / _HCALIN / _CEMC_RETOWER for the jet fractions. Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  std::map<unsigned int, float> calPtOf;
  if (!m_calJetNode.empty())
  {
    if (auto *cj = findNode::getClass<JetContainer>(topNode, m_calJetNode))
    {
      for (auto *j : *cj)
        if (j) calPtOf[j->get_id()] = j->get_pt();
    }
    else if (!m_warnCal)
    {
      std::cout << Name() << ": no " << m_calJetNode << " node, calibrated pT from " << m_jetNode << std::endl;
      m_warnCal = true;
    }
  }
  struct CJ
  {
    float rawPt, calPt, eta, phi, oh, em, ih;
  };
  std::vector<CJ> cj;
  for (auto *jet : *jets)
  {
    if (!jet) continue;
    Jet *raw = jet->get_id() < rawJets->size() ? rawJets->get_jet(jet->get_id()) : nullptr;
    if (!raw) continue;
    CJ c{raw->get_pt(), jet->get_pt(), jet->get_eta(), jet->get_phi(), NAN, NAN, NAN};
    if (const auto f = calPtOf.find(jet->get_id()); f != calPtOf.end()) c.calPt = f->second;
    if (!(c.rawPt >= m_rawMin || c.calPt >= m_calMin) || !(std::abs(c.eta) <= m_jetEtaMax)) continue;
    double eOH = 0, eIH = 0, eEM = 0;
    for (const auto &comp : raw->get_comp_vec())
    {
      if (comp.first == Jet::HCALOUT_TOWER || comp.first == Jet::HCALOUT_TOWERINFO)
      {
        if (auto *tw = towOH->get_tower_at_channel(comp.second)) eOH += tw->get_energy();
      }
      else if (comp.first == Jet::HCALIN_TOWERINFO)
      {
        if (auto *tw = towIH->get_tower_at_channel(comp.second)) eIH += tw->get_energy();
      }
      else if (comp.first == Jet::CEMC_TOWERINFO_RETOWER)
      {
        if (auto *tw = towEM->get_tower_at_channel(comp.second)) eEM += tw->get_energy();
      }
    }
    if (raw->get_e() != 0)
    {
      c.oh = eOH / raw->get_e();
      c.ih = eIH / raw->get_e();
      c.em = eEM / raw->get_e();
    }
    bool pass = std::isfinite(c.oh) && std::isfinite(c.em) && std::isfinite(c.ih);
    if (pass && m_ohMin >= 0 && !(c.oh > m_ohMin)) pass = false;
    if (pass && m_ohMax >= 0 && !(c.oh < m_ohMax)) pass = false;
    if (pass && m_ihMax >= 0 && !(c.ih < m_ihMax)) pass = false;
    if (pass && m_emMin >= 0 && !(c.em > m_emMin)) pass = false;
    if (pass && m_emMax >= 0 && !(c.em < m_emMax)) pass = false;
    if (std::isfinite(c.oh) && std::isfinite(c.em)) h22_jetFrac->Fill(std::clamp(c.oh, -0.049f, 1.049f), std::clamp(c.em, -0.049f, 1.049f), pass ? 1 : 0, m_w);
    if (pass) cj.push_back(c);
  }
  if (cj.empty()) return Fun4AllReturnCodes::EVENT_OK;
  h22_evtCutflow->Fill(4., m_w);
  // raw-pT order, as trackCaloQA's cJets (d1 assigns a seed to the first jet whose cone holds it)
  std::stable_sort(cj.begin(), cj.end(), [](const CJ &a, const CJ &b) { return a.rawPt > b.rawPt; });

  if (auto *tcp = findNode::getClass<PdbParameterMap>(topNode, m_timingCutNode))
  {
    std::map<std::string, int> ip;
    for (auto it = tcp->get_iparam_iters().first; it != tcp->get_iparam_iters().second; ++it) ip[it->first] = it->second;
    const bool fail = m_timingCutMode == kTcLeadMbd ? !(ip["passLeadtCut"] && ip["passMbdDtCut"]) : ip["failAnyTimeCut"] != 0;
    if (m_applyTimingCut && fail) return Fun4AllReturnCodes::EVENT_OK;
  }
  else if (m_applyTimingCut)
  {
    std::cout << Name() << ": TimingCut requested but no " << m_timingCutNode << " node. Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  h22_evtCutflow->Fill(5., m_w);

  // d1: each Si seed counts only for the first (highest raw pT) jet whose plain cone holds it
  std::vector<int> d1(cj.size(), 0);
  for (const auto &s : d1Si)
    for (size_t ij = 0; ij < cj.size(); ij++)
      if (dphi(s.phi, cj[ij].phi) * dphi(s.phi, cj[ij].phi) + (s.eta - cj[ij].eta) * (s.eta - cj[ij].eta) < m_coneR * m_coneR)
      {
        d1[ij] = 1;
        break;
      }

  for (size_t ij = 0; ij < cj.size(); ij++)
  {
    const CJ &j = cj[ij];
    const double fe = std::isfinite(j.em) ? j.em : 0.5, fo = std::isfinite(j.oh) ? j.oh : 0.5;
    const double fi = std::isfinite(j.ih) ? j.ih : std::max(0.0, 1 - fe - fo);
    const double fs = fe + fi + fo > 0 ? fe + fi + fo : 1;
    const double Rj = (fe * 1.0 + fi * 1.27 + fo * 2.25) / fs;
    auto etaDet = [&](double z0cm, double eta) { return std::asinh((z0cm / 100.0 + Rj * std::sinh(eta) - zv / 100.0) / Rj); };
    std::vector<int> cone;
    std::vector<float> dax;
    bool hasTrk = false;
    for (int k = 0; k < (int) c0.size(); k++)
    {
      const double d = std::hypot(etaDet(c0[k].z0, c0[k].eta) - j.eta, dphi(c0[k].phi, j.phi));
      if (d < m_coneR)
      {
        cone.push_back(k);
        dax.push_back(d);
        if (c0[k].keep) hasTrk = true;
      }
    }
    int d2 = 0;
    for (const auto &s : d2Tpc)
      if (std::hypot(etaDet(s.z0, s.eta) - j.eta, dphi(s.phi, j.phi)) < m_coneR)
      {
        d2 = 1;
        break;
      }
    const bool req[kNReq] = {true, hasTrk, d1[ij] || d2};
    const int rb = binOf(j.rawPt, m_rawEdges), cb = binOf(j.calPt, m_calEdges);
    std::vector<Part> pv2[kNVar];
    for (int k : cone)
    {
      const Part p{c0[k].pt, c0[k].eta, c0[k].phi};
      pv2[0].push_back(p);
      if (c0[k].keep) pv2[1].push_back(p);
      if (m_t1OrderTest && c0[k].keepA) pv2[2].push_back(p);
      if (m_t1OrderTest && c0[k].keepB) pv2[3].push_back(p);
    }
    // matched truth jet
    const TJet *tm = nullptr;
    if (truthinfo)
    {
      double best = 0.3;
      for (const auto &t : tJets)
      {
        const double d = std::hypot(t.eta - j.eta, dphi(t.phi, j.phi));
        if (d < best)
        {
          best = d;
          tm = &t;
        }
      }
    }
    const int tb = tm ? binOf(tm->pt, m_calEdges) : -1;
    std::vector<Part> tcone;
    if (tm) tcone = truthCone(*tm);
    for (int r = 0; r < kNReq; r++)
    {
      if (!req[r]) continue;
      m_nJet[r]++;
      h22_jetSpec->Fill(std::min(j.rawPt, 99.9f), std::min(j.calPt, 99.9f), r, m_w);
      if (rb >= 0) h22_nJetRaw->Fill(rb, r, m_w);
      if (cb >= 0) h22_nJetCal->Fill(cb, r, m_w);
      for (int v = 0; v < kNVar; v++)
      {
        const int y = (v * kNReq + r) * 2;
        fillPairs(pv2[v], h22_eecRaw, y, rb);
        fillPairs(pv2[v], h22_eecCal, y, cb);
        const int yv = v * kNReq + r;
        if (rb >= 0) h22_nTrkRaw->Fill(std::min<int>(pv2[v].size(), 40), yv, h22_nTrkRaw->GetZaxis()->GetBinCenter(rb + 1), m_w);
        if (cb >= 0)
        {
          const double zc = h22_nTrkCal->GetZaxis()->GetBinCenter(cb + 1);
          h22_nTrkCal->Fill(std::min<int>(pv2[v].size(), 40), yv, zc, m_w);
          for (const auto &p : pv2[v]) h22_trkPtCal->Fill(std::min(p.pt, 29.9f), yv, zc, m_w);
        }
        if (tb >= 0) fillPairs(pv2[v], h22_eecMatched, y, tb);
      }
      if (tm)
      {
        h22_jetResp->Fill(std::min(tm->pt, 99.9f), std::min(j.calPt, 99.9f), r * 2, m_w);
        h22_jetResp->Fill(std::min(tm->pt, 99.9f), std::min(j.rawPt, 99.9f), r * 2 + 1, m_w);
        if (tb >= 0)
        {
          h22_nJetMatched->Fill(tb, r, m_w);
          fillPairs(tcone, h22_eecTruthMatched, r * 2, tb);
        }
      }
    }
    if (m_tree && j.calPt >= m_treeCalMin)
    {
      m_j.run = run;
      m_j.evt = evt;
      m_j.req = (hasTrk ? 1 : 0) | (d1[ij] ? 2 : 0) | (d2 ? 4 : 0);
      m_j.nTrk = cone.size();
      m_j.w = m_w;
      m_j.zv = zv;
      m_j.rawPt = j.rawPt;
      m_j.calPt = j.calPt;
      m_j.eta = j.eta;
      m_j.phi = j.phi;
      m_j.oh = j.oh;
      m_j.em = j.em;
      m_j.ih = j.ih;
      m_j.trkPt.clear();
      m_j.trkEta.clear();
      m_j.trkPhi.clear();
      m_j.trkDR.clear();
      m_j.trkQ.clear();
      m_j.trkKeep.clear();
      m_j.trkKeepAlt.clear();
      for (size_t i = 0; i < cone.size(); i++)
      {
        const T &t = c0[cone[i]];
        m_j.trkPt.push_back(t.pt);
        m_j.trkEta.push_back(t.eta);
        m_j.trkPhi.push_back(t.phi);
        m_j.trkDR.push_back(dax[i]);
        m_j.trkQ.push_back(t.q);
        m_j.trkKeep.push_back(t.keep ? 1 : 0);
        m_j.trkKeepAlt.push_back((t.keepA ? 1 : 0) | (t.keepB ? 2 : 0));
      }
      m_j.tPt = tm ? tm->pt : -1;
      m_j.tEta = tm ? tm->eta : 0;
      m_j.tPhi = tm ? tm->phi : 0;
      m_j.tDR = tm ? std::hypot(tm->eta - j.eta, dphi(tm->phi, j.phi)) : -1;
      m_j.tchPt.clear();
      m_j.tchEta.clear();
      m_j.tchPhi.clear();
      for (const auto &p : tcone)
      {
        m_j.tchPt.push_back(p.pt);
        m_j.tchEta.push_back(p.eta);
        m_j.tchPhi.push_back(p.phi);
      }
      m_tree->Fill();
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int trackJetEEC::End(PHCompositeNode * /*topNode*/)
{
  outfile->cd();
  for (TH1 *h : m_hists) h->Write();
  if (m_tree) m_tree->Write();
  std::cout << Name() << ": C0 tracks " << m_nC0 << ", removed by T1 " << m_nT1Rm << "; jets r0/r1/r2 " << m_nJet[0] << " / " << m_nJet[1] << " / " << m_nJet[2] << std::endl;
  if (TTree *prov = MetaDataTree::Make())
    prov->Write();
  else
    std::cout << Name() << ": MetaDataTree::Make() failed, no provenance tree" << std::endl;
  outfile->Close();
  delete outfile;
  outfile = nullptr;
  return Fun4AllReturnCodes::EVENT_OK;
}
