// [emb-truthB] Truth nodes of the embedded particles on the node tree of the data event, for the official truth-reco table
// (SvtxTruthRecoTableEval, g4eval) in the fit stage. Runs at the END of the seeding stage (no other module sees the nodes
// filled). Made from the record EmbMerge3 keeps of every embedded hit that reaches TRKR_HITSET and from the truth nodes of
// the two simulation inputs (TOPSIM = crossing 0 -> input 0, TOPSIM2 = crossing 1..359 -> input 1):
//   G4TruthInfo          particles and vertices of both inputs; ids of input 1 are moved by +-OFF (both inputs start at 1)
//   G4HIT_MVTX/INTT/TPC  the G4 hits behind the embedded hits that were kept, with the new track ids; hit ids of input 1
//                        get bit 30 set
//   TRKR_HITTRUTHASSOC   merged hitset key, merged hit key -> G4 hit id
#include <cstdlib>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Hitv1.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/TrkrHitTruthAssoc.h>
#include <trackbase/TrkrHitTruthAssocv1.h>
class EmbTruthNodes : public SubsysReco
{
 public:
  EmbTruthNodes()
    : SubsysReco("EmbTruthNodes")
  {
  }
  static constexpr int OFF = 1000000;
  static int mapid(int id, int s) { return id == 0 || s == 0 ? id : (id > 0 ? id + OFF : id - OFF); }
  int process_event(PHCompositeNode* top) override
  {
    m_nev++;
    const char* gn[3] = {"G4HIT_MVTX", "G4HIT_INTT", "G4HIT_TPC"};
    if (!m_made)
    {
      PHNodeIterator it(top);
      auto* dst = dynamic_cast<PHCompositeNode*>(it.findFirst("PHCompositeNode", "DST"));
      if (!dst)
      {
        std::cout << "EMBTRUTHNODES no DST node" << std::endl;
        return 0;
      }
      int had = 0;
      m_ti = findNode::getClass<PHG4TruthInfoContainer>(top, "G4TruthInfo");
      if (m_ti)
        had++;
      else
        dst->addNode(new PHIODataNode<PHObject>(m_ti = new PHG4TruthInfoContainer(), "G4TruthInfo", "PHObject"));
      for (int d = 0; d < 3; d++)
      {
        m_g4[d] = findNode::getClass<PHG4HitContainer>(top, gn[d]);
        if (m_g4[d])
          had++;
        else
          dst->addNode(new PHIODataNode<PHObject>(m_g4[d] = new PHG4HitContainer(gn[d]), gn[d], "PHObject"));
      }
      m_hta = findNode::getClass<TrkrHitTruthAssoc>(top, "TRKR_HITTRUTHASSOC");
      if (m_hta)
        had++;
      else
        dst->addNode(new PHIODataNode<PHObject>(m_hta = new TrkrHitTruthAssocv1(), "TRKR_HITTRUTHASSOC", "PHObject"));
      std::cout << "EMBTRUTHNODES nodes made, " << had << " of 5 existed before" << std::endl;
      m_made = true;
    }
    auto* se = Fun4AllServer::instance();
    const char* tn[2] = {"TOPSIM", "TOPSIM2"};
    TrkrHitTruthAssoc* hta[2] = {nullptr, nullptr};
    PHG4HitContainer* g4[2][3] = {{nullptr}};
    PHG4TruthInfoContainer* ti[2] = {nullptr, nullptr};
    for (int s = 0; s < 2; s++)
    {
      auto* st = se->topNode(tn[s]);
      if (!st) continue;
      hta[s] = findNode::getClass<TrkrHitTruthAssoc>(st, "TRKR_HITTRUTHASSOC");
      ti[s] = findNode::getClass<PHG4TruthInfoContainer>(st, "G4TruthInfo");
      for (int d = 0; d < 3; d++) g4[s][d] = findNode::getClass<PHG4HitContainer>(st, gn[d]);
    }
    bool merged[2] = {false, false};
    for (auto& [key, recs] : g_embtruth)
      for (auto& r : recs)
      {
        merged[r.src] = true;
        const auto id = TrkrDefs::getTrkrId(r.shk);
        const int d = id == TrkrDefs::mvtxId ? 0 : id == TrkrDefs::inttId ? 1 : id == TrkrDefs::tpcId ? 2 : 3;
        if (!hta[r.src] || d > 2 || !g4[r.src][d]) continue;
        TrkrHitTruthAssoc::MMap tmp;
        hta[r.src]->getG4Hits(r.shk, r.sk, tmp);
        for (auto& [hsk, pr] : tmp)
        {
          PHG4Hit* g = g4[r.src][d]->findHit(pr.second);
          if (!g) continue;
          const PHG4HitDefs::keytype nk = pr.second | (r.src ? (1ULL << 30) : 0ULL);
          if ((pr.second >> 30) & 1ULL) m_nbit++;
          if (!m_g4[d]->findHit(nk))
          {
            auto* h = new PHG4Hitv1(g);
            h->set_hit_id(nk);
            h->set_trkid(mapid(g->get_trkid(), r.src));
            m_g4[d]->AddHit(h);
            m_ng4++;
          }
          m_hta->addAssoc(key.first, key.second, nk);
          m_nassoc++;
        }
      }
    for (int s = 0; s < 2; s++)
    {
      if (!merged[s] || !ti[s]) continue;
      for (auto r = ti[s]->GetParticleRange(); r.first != r.second; ++r.first)
      {
        auto* p = dynamic_cast<PHG4Particle*>(r.first->second->CloneMe());
        if (!p) continue;
        const int id = mapid(r.first->first, s);
        if (std::abs(r.first->first) >= OFF) m_nbig++;  // [emb-truthP] the ids of the two inputs could overlap (large HIJING events)
        p->set_track_id(id);
        p->set_vtx_id(mapid(p->get_vtx_id(), s));
        p->set_parent_id(mapid(p->get_parent_id(), s));
        p->set_primary_id(mapid(p->get_primary_id(), s));
        m_ti->AddParticle(id, p);
        if (id > 0) m_ti->AddEmbededTrkId(id, s + 1);
        m_np++;
        if (id > 0) m_nprim++;
      }
      for (auto r = ti[s]->GetVtxRange(); r.first != r.second; ++r.first)
      {
        auto* v = dynamic_cast<PHG4VtxPoint*>(r.first->second->CloneMe());
        if (!v) continue;
        const int id = mapid(r.first->first, s);
        if (std::abs(r.first->first) >= OFF) m_nbig++;
        m_ti->AddVertex(id, v);
        if (id > 0) m_ti->AddEmbededVtxId(id, s + 1);
        m_nv++;
      }
    }
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "EMBTRUTHNODES events " << m_nev << " | particles " << m_np << " (primaries " << m_nprim
              << "), vertices " << m_nv << " | G4 hits " << m_ng4 << " | hit-truth associations " << m_nassoc
              << " | G4 hit ids of the inputs with bit 30 already set " << m_nbit
              << " | particle or vertex ids of the inputs with |id| >= " << OFF << " " << m_nbig << std::endl;
    return 0;
  }

 private:
  bool m_made = false;
  PHG4TruthInfoContainer* m_ti = nullptr;
  PHG4HitContainer* m_g4[3] = {nullptr, nullptr, nullptr};
  TrkrHitTruthAssoc* m_hta = nullptr;
  long m_nev = 0, m_np = 0, m_nprim = 0, m_nv = 0, m_ng4 = 0, m_nassoc = 0, m_nbit = 0, m_nbig = 0;
};
