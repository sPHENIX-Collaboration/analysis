// [emb-mask] data hit occupancy after unpacking (before embedding/clustering): per TPC pad (layer, side, sector, pad)
// hit count summed over events, and per INTT half-ladder (layer, ladder z, ladder phi) and MVTX chip the number of
// events with >= 1 hit. Writes a text file at End: "TPC layer side sector pad count" / "INTT layer z phi
// nevents_with_hits" / "MVTX layer stave chip nevents_with_hits" / "NEV n".
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/MvtxDefs.h>
#include <trackbase/InttDefs.h>
#include <trackbase/TpcDefs.h>
#include <fstream>
#include <map>
#include <set>
class HitOcc : public SubsysReco
{
 public:
  HitOcc(const std::string& f)
    : SubsysReco("HitOcc")
    , m_out(f)
  {
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* dh = findNode::getClass<TrkrHitSetContainer>(top, "TRKR_HITSET");
    if (!dh) return 0;
    m_nev++;
    std::set<uint32_t> seen;
    for (auto r = dh->getHitSets(); r.first != r.second; ++r.first)
    {
      auto k = r.first->first;
      int id = TrkrDefs::getTrkrId(k), ly = TrkrDefs::getLayer(k);
      auto* hs = r.first->second;
      if (hs->size() == 0) continue;
      if (id == TrkrDefs::tpcId)
      {
        uint32_t b = (ly << 16) | (TpcDefs::getSide(k) << 12) | (TpcDefs::getSectorId(k) << 8);
        for (auto h = hs->getHits(); h.first != h.second; ++h.first)
          m_tpc[((uint64_t) b << 16) | TpcDefs::getPad(h.first->first)]++;
      }
      else if (id == TrkrDefs::inttId)
        seen.insert((1u << 24) | (ly << 16) | (InttDefs::getLadderZId(k) << 8) | InttDefs::getLadderPhiId(k));
      else if (id == TrkrDefs::mvtxId)
        seen.insert((2u << 24) | (ly << 16) | (MvtxDefs::getStaveId(k) << 8) | MvtxDefs::getChipId(k));
    }
    for (auto g : seen) m_grp[g]++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::ofstream o(m_out);
    o << "NEV " << m_nev << "\n";
    for (auto& [k, n] : m_tpc)
    {
      uint32_t b = k >> 16;
      o << "TPC " << (b >> 16) << " " << ((b >> 12) & 1) << " " << ((b >> 8) & 15) << " " << (k & 0xffff) << " " << n
        << "\n";
    }
    for (auto& [g, n] : m_grp)
      o << ((g >> 24) == 1 ? "INTT " : "MVTX ") << ((g >> 16) & 0xff) << " " << ((g >> 8) & 0xff) << " " << (g & 0xff)
        << " " << n << "\n";
    std::cout << "HITOCC events " << m_nev << " TPC pads " << m_tpc.size() << " groups " << m_grp.size() << " -> "
              << m_out << std::endl;
    return 0;
  }

 private:
  std::string m_out;
  long m_nev = 0;
  std::map<uint64_t, long> m_tpc;
  std::map<uint32_t, long> m_grp;
};
