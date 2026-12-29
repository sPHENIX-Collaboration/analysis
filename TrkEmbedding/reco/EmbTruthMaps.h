// [emb-truthB] Fit-stage helpers of EMBTRUTH=2 and 3 (official truth-reco table, SvtxTruthRecoTableEval of g4eval):
//   EmbClusNode(true / false): puts an empty TRKR_CLUSTER node on the tree just before the table module and takes it off
//     again after it. SvtxClusterEval needs a cluster container node of that name to work at all (the fit stage has
//     TRKR_CLUSTER_SEED); it does not read it for the cluster -> particle association.
//   EmbSlim: after the table is made from the full tracks (the table module follows the seed pointers of a track),
//     replaces every fitted track by its slim copy, made as PHActsTrkFitter::insertTrack makes it with
//     setUseSlimTracks(true): SvtxTrack_v5(track) + the two seed ids. The DST then holds the tracks of a standard job.
//     EmbSlim(false) (EMBTRUTH=3) keeps the full tracks and only counts. Both print an EMBTRUTHMAPS summary line.
#include <fun4all/SubsysReco.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrClusterContainerv4.h>
#include <trackbase_historic/PHG4ParticleSvtxMap.h>
#include <trackbase_historic/SvtxPHG4ParticleMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <iostream>
#include <utility>
#include <vector>
inline PHIODataNode<PHObject>* g_embclusnode = nullptr;
// PHCompositeNode::forgetMe (takes a child off the list without deleting it) is protected: reach it through a derived class
struct EmbNodeOff : public PHCompositeNode
{
  static void off(PHCompositeNode* parent, PHNode* child) { (parent->*&EmbNodeOff::forgetMe)(child); }
};
class EmbClusNode : public SubsysReco
{
 public:
  EmbClusNode(bool add)
    : SubsysReco(add ? "EmbClusNodeOn" : "EmbClusNodeOff")
    , m_add(add)
  {
  }
  int process_event(PHCompositeNode* top) override
  {
    PHNodeIterator it(top);
    auto* dst = dynamic_cast<PHCompositeNode*>(it.findFirst("PHCompositeNode", "DST"));
    if (!dst) return 0;
    if (m_add)
    {
      if (findNode::getClass<TrkrClusterContainer>(top, "TRKR_CLUSTER") ||
          findNode::getClass<TrkrClusterContainer>(top, "CORRECTED_TRKR_CLUSTER"))
      {
        if (!m_said) std::cout << "EMBCLUSNODE a TRKR_CLUSTER node exists, nothing added" << std::endl;
        m_said = true;
        return 0;
      }
      if (!g_embclusnode)
        g_embclusnode = new PHIODataNode<PHObject>(new TrkrClusterContainerv4(), "TRKR_CLUSTER", "PHObject");
      dst->addNode(g_embclusnode);
      m_on = true;
    }
    else if (g_embclusnode && findNode::getClass<TrkrClusterContainer>(top, "TRKR_CLUSTER"))
      EmbNodeOff::off(dst, g_embclusnode);
    return 0;
  }

 private:
  bool m_add, m_said = false, m_on = false;
};
class EmbSlim : public SubsysReco
{
 public:
  explicit EmbSlim(bool slim = true)
    : SubsysReco("EmbSlim")
    , m_slim(slim)
  {
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* tm = findNode::getClass<SvtxTrackMap>(top, "SvtxTrackMap");
    auto* si = findNode::getClass<TrackSeedContainer>(top, "SiliconTrackSeedContainer");
    auto* tp = findNode::getClass<TrackSeedContainer>(top, "TpcTrackSeedContainer");
    auto* rm = findNode::getClass<SvtxPHG4ParticleMap>(top, "SvtxPHG4ParticleMap");
    auto* pm = findNode::getClass<PHG4ParticleSvtxMap>(top, "PHG4ParticleSvtxMap");
    m_ev++;
    if (!tm || !si || !tp)
    {
      m_nonode++;
      return 0;
    }
    std::vector<std::pair<unsigned int, SvtxTrack_v5>> v;
    v.reserve(tm->size());
    for (auto it = tm->begin(); it != tm->end(); ++it)
    {
      if (m_slim)
      {
        const SvtxTrack* t = it->second;
        SvtxTrack_v5 s(*t);
        s.set_silicon_seed_id(si->find(t->get_silicon_seed()));
        s.set_tpc_seed_id(tp->find(t->get_tpc_seed()));
        v.emplace_back(it->first, s);
      }
      if (rm && rm->find(it->first) != rm->end() && !rm->find(it->first)->second.empty()) m_ntruth++;
    }
    if (m_slim)
    {
      tm->Reset();
      for (auto& [id, s] : v) tm->insertWithKey(&s, id);
    }
    m_n += tm->size();
    if (pm) m_npart += pm->size();
    return 0;
  }
  int End(PHCompositeNode* /*unused*/) override
  {
    std::cout << "EMBTRUTHMAPS events " << m_ev << " | tracks " << m_n
              << (m_slim ? " (slim copies)" : " (full tracks with states)") << ", with a truth particle " << m_ntruth
              << " | particles with a track " << m_npart << " | events without track or seed node " << m_nonode
              << std::endl;
    return 0;
  }

 private:
  bool m_slim;
  long m_ev = 0, m_n = 0, m_ntruth = 0, m_npart = 0, m_nonode = 0;
};
