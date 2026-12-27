// [emb-x0mask] static dead-channel mask for pure simulation (crossing-0 vertex/bit-12 efficiency): after the *_Cells digitisation,
// remove from TRKR_HITSET all TPC hits on the pads of SIMTPCDEAD ("layer side sector pad", mask/tpcdead_<run>.txt) and all hits of the
// INTT half-ladders of SIMINTTDEAD ("layer z phi"). MVTX not masked (no dead chips in data). No time-dependent INTT masking (no data events).
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/InttDefs.h>
#include <trackbase/TpcDefs.h>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
class MaskSim : public SubsysReco {
 public:
  MaskSim() : SubsysReco("MaskSim") {}
  static uint64_t tkey(int l, int sd, int sc, int p) { return ((uint64_t) l << 32) | ((uint64_t) sd << 24) | ((uint64_t) sc << 16) | (uint64_t) p; }
  static uint32_t ikey(int l, int z, int p) { return (l << 16) | (z << 8) | p; }
  int Init(PHCompositeNode*) override {
    if (getenv("SIMTPCDEAD")) { std::ifstream in(getenv("SIMTPCDEAD")); int l, sd, sc, p; while (in >> l >> sd >> sc >> p) m_tpc.insert(tkey(l, sd, sc, p)); }
    if (getenv("SIMINTTDEAD")) { std::ifstream in(getenv("SIMINTTDEAD")); int l, z, p; while (in >> l >> z >> p) m_intt.insert(ikey(l, z, p)); }
    std::cout << "MASKSIM TPC dead pads " << m_tpc.size() << " INTT dead half-ladders " << m_intt.size() << std::endl; return 0; }
  int process_event(PHCompositeNode* top) override {
    auto* hc = findNode::getClass<TrkrHitSetContainer>(top, "TRKR_HITSET"); if (!hc) { if (m_n++ < 3) std::cout << "MASKSIM no TRKR_HITSET" << std::endl; return 0; }
    m_n++; long nt = 0, ni = 0, tt = 0, ti = 0;
    for (auto r = hc->getHitSets(); r.first != r.second; ++r.first) {
      auto k = r.first->first; auto* hs = r.first->second; int id = TrkrDefs::getTrkrId(k), l = TrkrDefs::getLayer(k); std::vector<TrkrDefs::hitkey> rm;
      if (id == TrkrDefs::tpcId) { int sd = TpcDefs::getSide(k), sc = TpcDefs::getSectorId(k);
        for (auto h = hs->getHits(); h.first != h.second; ++h.first) { tt++; if (m_tpc.count(tkey(l, sd, sc, TpcDefs::getPad(h.first->first)))) rm.push_back(h.first->first); } nt += rm.size(); }
      else if (id == TrkrDefs::inttId) { ti += hs->size(); if (m_intt.count(ikey(l, InttDefs::getLadderZId(k), InttDefs::getLadderPhiId(k)))) for (auto h = hs->getHits(); h.first != h.second; ++h.first) rm.push_back(h.first->first); ni += (id == TrkrDefs::inttId) ? rm.size() : 0; }
      for (auto hk : rm) hs->removeHit(hk); }
    m_nt += nt; m_ni += ni; m_tt += tt; m_ti += ti;
    if (m_n <= 3 || m_n % 200 == 0) std::cout << "MASKSIM ev " << m_n << " TPC hits removed " << nt << "/" << tt << " INTT " << ni << "/" << ti << std::endl;
    return Fun4AllReturnCodes::EVENT_OK; }
  int End(PHCompositeNode*) override { std::cout << "MASKSIM END events " << m_n << " removed TPC " << m_nt << "/" << m_tt << " INTT " << m_ni << "/" << m_ti << std::endl; return 0; }
 private:
  std::set<uint64_t> m_tpc; std::set<uint32_t> m_intt; long m_n = 0, m_nt = 0, m_ni = 0, m_tt = 0, m_ti = 0;
};
