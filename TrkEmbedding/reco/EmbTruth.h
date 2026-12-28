// [emb-truth] Truth association of embedded particles by clusters (optional, EMBTRUTH=1), as in the official chain
// SvtxTrack -> TrackSeed -> cluster -> TrkrHit -> G4 hit -> PHG4Particle (SvtxTruthRecoTableEval / SvtxClusterEval), but
// written as a compact table: only the clusters that contain a hit of an embedded particle.
// Inputs: the record EmbMerge3 keeps of every embedded hit that reaches TRKR_HITSET (merged keys -> simulation input and
// simulation keys; the merge changes hitset keys (MVTX strobe, INTT time bucket) and TPC hit keys (time bin), drops masked
// hits and adds to existing data hits), TRKR_HITTRUTHASSOC + G4HIT_MVTX / G4HIT_INTT / G4HIT_TPC + G4TruthInfo of the two
// simulation inputs (TOPSIM = crossing 0 -> src 0, TOPSIM2 = crossing 1..359 -> src 1), TRKR_CLUSTERHITASSOC of pass 2.
// Output file (EMBTRUTHFILE), two trees:
//   ctruth: one entry per (cluster, particle): seq (data event), src, trkid (G4 track id; > 0 primary, < 0 secondary),
//           ckey (cluster key, the key the track seeds carry), det (0 MVTX, 1 INTT, 2 TPC)
//   ptruth: one entry per primary of a merged input: seq, src, trkid, pid, px, py, pz, hits kept by the merge and traced
//           to it (hm, hi, ht) and clusters with one of its hits (nm, ni, nt), per detector
// The weight of the official truth-reco table = number of clusters of a track that appear in ctruth for the particle.
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllServer.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <ffaobjects/EventHeader.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrClusterHitAssoc.h>
#include <trackbase/TrkrHitTruthAssoc.h>
#include <trackbase/TrkrDefs.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <TFile.h>
#include <TTree.h>
#include <array>
#include <map>
#include <set>
class EmbTruth : public SubsysReco
{
 public:
  EmbTruth(const std::string& file)
    : SubsysReco("EmbTruth")
    , m_file(file)
  {
  }
  int Init(PHCompositeNode*) override
  {
    m_f = new TFile(m_file.c_str(), "RECREATE");
    m_c = new TTree("ctruth", "clusters with a hit of an embedded particle");
    m_c->Branch("seq", &m_seq);
    m_c->Branch("src", &m_src);
    m_c->Branch("trkid", &m_trkid);
    m_c->Branch("ckey", &m_ckey);
    m_c->Branch("det", &m_det);
    m_p = new TTree("ptruth", "primaries of the merged simulation inputs");
    m_p->Branch("seq", &m_seq);
    m_p->Branch("src", &m_src);
    m_p->Branch("trkid", &m_trkid);
    m_p->Branch("pid", &m_pid);
    m_p->Branch("px", &m_px);
    m_p->Branch("py", &m_py);
    m_p->Branch("pz", &m_pz);
    m_p->Branch("hm", &m_h[0]);
    m_p->Branch("hi", &m_h[1]);
    m_p->Branch("ht", &m_h[2]);
    m_p->Branch("nm", &m_n[0]);
    m_p->Branch("ni", &m_n[1]);
    m_p->Branch("nt", &m_n[2]);
    return 0;
  }
  static int det(TrkrDefs::hitsetkey k)
  {
    auto id = TrkrDefs::getTrkrId(k);
    return id == TrkrDefs::mvtxId ? 0 : id == TrkrDefs::inttId ? 1 : id == TrkrDefs::tpcId ? 2 : 3;
  }
  typedef std::pair<int, int> Tid;  // (simulation input, G4 track id)
  int process_event(PHCompositeNode* top) override
  {
    m_nev++;
    auto* eh = findNode::getClass<EventHeader>(top, "EventHeader");
    m_seq = eh ? eh->get_EvtSequence() : -1;
    auto* cl = findNode::getClass<TrkrClusterContainer>(top, "TRKR_CLUSTER");
    auto* cha = findNode::getClass<TrkrClusterHitAssoc>(top, "TRKR_CLUSTERHITASSOC");
    auto* se = Fun4AllServer::instance();
    const char* tn[2] = {"TOPSIM", "TOPSIM2"};
    const char* gn[3] = {"G4HIT_MVTX", "G4HIT_INTT", "G4HIT_TPC"};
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
    if (!cl || !cha) m_nonode++;
    // merged hit -> particles
    std::map<std::pair<TrkrDefs::hitsetkey, TrkrDefs::hitkey>, std::set<Tid>> ht;
    std::map<Tid, std::array<int, 3>> ph, pn;
    bool merged[2] = {false, false};
    for (auto& [key, recs] : g_embtruth)
      for (auto& r : recs)
      {
        merged[r.src] = true;
        const int d = det(r.shk);
        m_nhit++;
        if (!hta[r.src] || d > 2 || !g4[r.src][d])
        {
          m_nlost++;
          continue;
        }
        TrkrHitTruthAssoc::MMap tmp;
        hta[r.src]->getG4Hits(r.shk, r.sk, tmp);
        std::set<Tid> s;
        for (auto& [hsk, pr] : tmp)
          if (PHG4Hit* g = g4[r.src][d]->findHit(pr.second)) s.insert({r.src, g->get_trkid()});
        if (s.empty()) m_nlost++;
        for (auto& t : s) ph[t][d]++;
        ht[key].insert(s.begin(), s.end());
      }
    // cluster -> particles
    if (cl && cha)
      for (auto hsk : cl->getHitSetKeys())
      {
        const int d = det(hsk);
        if (d > 2) continue;
        for (auto r = cl->getClusters(hsk); r.first != r.second; ++r.first)
        {
          std::set<Tid> s;
          auto hr = cha->getHits(r.first->first);
          for (auto it = hr.first; it != hr.second; ++it)
          {
            auto f = ht.find({hsk, it->second});
            if (f != ht.end()) s.insert(f->second.begin(), f->second.end());
          }
          for (auto& t : s)
          {
            pn[t][d]++;
            m_src = t.first;
            m_trkid = t.second;
            m_ckey = r.first->first;
            m_det = d;
            m_c->Fill();
            m_ncl++;
          }
        }
      }
    for (int s = 0; s < 2; s++)
    {
      if (!merged[s] || !ti[s]) continue;
      for (auto r = ti[s]->GetPrimaryParticleRange(); r.first != r.second; ++r.first)
      {
        PHG4Particle* p = r.first->second;
        m_src = s;
        m_trkid = p->get_track_id();
        m_pid = p->get_pid();
        m_px = p->get_px();
        m_py = p->get_py();
        m_pz = p->get_pz();
        const Tid t{s, m_trkid};
        for (int d = 0; d < 3; d++)
        {
          m_h[d] = ph.count(t) ? ph[t][d] : 0;
          m_n[d] = pn.count(t) ? pn[t][d] : 0;
        }
        m_p->Fill();
        m_npart++;
      }
    }
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "EMBTRUTH events " << m_nev << " | embedded hits kept by the merge " << m_nhit
              << ", not traced to a G4 hit " << m_nlost << " | cluster-particle entries " << m_ncl << " | primaries "
              << m_npart << " | events without cluster or association node " << m_nonode << std::endl;
    m_f->cd();
    m_c->Write();
    m_p->Write();
    m_f->Close();
    return 0;
  }

 private:
  std::string m_file;
  TFile* m_f = nullptr;
  TTree *m_c = nullptr, *m_p = nullptr;
  int m_seq = 0, m_src = 0, m_trkid = 0, m_pid = 0, m_det = 0, m_h[3] = {0}, m_n[3] = {0};
  float m_px = 0, m_py = 0, m_pz = 0;
  ULong64_t m_ckey = 0;
  long m_nev = 0, m_nhit = 0, m_nlost = 0, m_ncl = 0, m_npart = 0, m_nonode = 0;
};
