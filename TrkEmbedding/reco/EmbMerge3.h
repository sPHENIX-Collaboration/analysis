// [emb-mask] EmbMerge3 = EmbMerge2 + dead-channel masking of the embedded hits:
// INTT: a half-ladder (layer, ladder z, ladder phi; = one FEE) with no data hits (any time bucket) in this event and in
//   the previous EMBINTTMEM (30) events is dead -> embedded hits there are dropped (follows time-dependent dropouts,
//   e.g. a felix server lost during a run).
// TPC: embedded hits on pads listed in EMBTPCDEAD ("layer side sector pad", from data occupancy, HitOcc.h + mkmask.py)
//   are dropped.
// MVTX: not masked (no dead regions seen; per-event chip occupancy too low for the event-memory method).
// [emb-2v] EmbMerge with two simulated events per data event: TOPSIM -> crossing 0 (triggered collision vertex),
// TOPSIM2 -> crossing c in 1..359 (a random data vertex of that crossing, EMBXINGFILE column 6). Each set of sim hits
// is moved to its own crossing exactly as in EmbMerge.h: TPC +c*106.574/56.8813 time bins, INTT time bucket c (FPHX BCO
// of the data hits in that bucket, or bucket 0 + c), MVTX strobe containing BCO_GL1 + c. pairs tree: one entry per data
// event (seq, isim = index of both sim events, xing = c, mstrobe = MVTX strobe offset of c).
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHit.h>
#include <trackbase/TrkrHitv2.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/MvtxDefs.h>
#include <trackbase/InttDefs.h>
#include <trackbase/TpcDefs.h>
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <ffarawobjects/Gl1RawHit.h>
#include <trackbase/MvtxEventInfo.h>
#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include <map>
#include <set>
// [emb-truth] Every embedded hit that reaches TRKR_HITSET: merged keys -> (simulation input 0 / 1, simulation keys). Filled
// when EMBTRUTHFILE is set, read by EmbTruth.h.
struct EmbTruthRec
{
  int src;
  TrkrDefs::hitsetkey shk;
  TrkrDefs::hitkey sk;
};
inline std::map<std::pair<TrkrDefs::hitsetkey, TrkrDefs::hitkey>, std::vector<EmbTruthRec>> g_embtruth;
class EmbMerge3 : public SubsysReco
{
 public:
  EmbMerge3(const std::string& pairfile)
    : SubsysReco("EmbMerge3")
    , m_file(pairfile)
  {
  }
  int Init(PHCompositeNode*) override
  {
    m_tpcshift = getenv("EMBTPCSHIFT") ? atoi(getenv("EMBTPCSHIFT")) : 10;
    m_truth = getenv("EMBTRUTHFILE") != nullptr;  // [emb-truth]
    m_tpcped = getenv("EMBTPCPED") ? atof(getenv("EMBTPCPED")) : 74.4;
    std::cout << "EMBMERGE2 TPC sim pedestal " << m_tpcped << " ADC, ZS " << m_zs[0] << " " << m_zs[1] << " " << m_zs[2]
              << ", TPC time-bin shift " << m_tpcshift << std::endl;
    m_intmem = getenv("EMBINTTMEM") ? atoi(getenv("EMBINTTMEM")) : 30;
    if (getenv("EMBTPCDEAD"))
    {
      std::ifstream in(getenv("EMBTPCDEAD"));
      int l, sd, sc, p;
      while (in >> l >> sd >> sc >> p) m_tpcdead.insert(tkey(l, sd, sc, p));
    }
    std::cout << "EMBMERGE3 mask: INTT event memory " << m_intmem << ", TPC dead pads " << m_tpcdead.size()
              << std::endl;
    m_f = new TFile(m_file.c_str(), "RECREATE");
    m_t = new TTree("pairs", "pairs");
    m_t->Branch("seq", &m_seq);
    m_t->Branch("isim", &m_isim);
    m_t->Branch("xing", &m_c);
    m_t->Branch("mstrobe", &m_ms);
    if (getenv("EMBX0FILE"))
    {
      std::ifstream in(getenv("EMBX0FILE"));
      int i, s, c, ok;
      double x, y, z;
      while (in >> i >> s >> x >> y >> z >> c >> ok)
        if (ok == 1) m_x0.insert(s);
      m_usex0 = true;
    }  // crossing-0 V0 only for these events (scaled bit 12)
    if (getenv("EMBXINGFILE"))
    {
      std::ifstream in(getenv("EMBXINGFILE"));
      int i, s, c, ok;
      double x, y, z;
      while (in >> i >> s >> x >> y >> z >> c >> ok)
        if (ok == 1) m_xing[s] = c;
    }
    std::cout << "EMBMERGE2 events with a crossing-1..359 target: " << m_xing.size()
              << ", crossing-0 target: " << (m_usex0 ? std::to_string(m_x0.size()) : std::string("all")) << std::endl;
    return 0;
  }
  // move the sim hits of one sim top node into the data hitsets at crossing c (MVTX strobe offset ms)
  void merge(TrkrHitSetContainer* sh, TrkrHitSetContainer* dh, int c, int ms, int* add, int& ovl)
  {
    std::map<int, int> fb;
    std::map<uint64_t, int> bb;  // INTT FPHX BCO / BCO of the data hits in bucket c
    for (auto r = dh->getHitSets(TrkrDefs::inttId); r.first != r.second; ++r.first)
      if (InttDefs::getTimeBucketId(r.first->first) == c)
        for (auto hr = r.first->second->getHits(); hr.first != hr.second; ++hr.first)
        {
          fb[hr.first->second->getFPHXBCO()]++;
          bb[hr.first->second->getBCO()]++;
        }
    int fphx = -1, nfb = 0;
    for (auto& [a, b] : fb)
      if (b > nfb)
      {
        nfb = b;
        fphx = a;
      }
    if (c != 0 && fphx < 0)
    {
      std::map<int, int> f0;
      for (auto r = dh->getHitSets(TrkrDefs::inttId); r.first != r.second; ++r.first)
        if (InttDefs::getTimeBucketId(r.first->first) == 0)
          for (auto hr = r.first->second->getHits(); hr.first != hr.second; ++hr.first)
          {
            f0[hr.first->second->getFPHXBCO()]++;
            bb[hr.first->second->getBCO()]++;
          }
      int n0 = 0;
      for (auto& [a, b] : f0)
        if (b > n0)
        {
          n0 = b;
          fphx = (a + c) % 128;
        }
    }
    uint64_t bco = 0;
    int nbb = 0;
    for (auto& [a, b] : bb)
      if (b > nbb)
      {
        nbb = b;
        bco = a;
      }
    for (auto r = sh->getHitSets(); r.first != r.second; ++r.first)
    {
      auto k = r.first->first;
      auto id = TrkrDefs::getTrkrId(k);
      TrkrDefs::hitsetkey kd = k;
      if (id == TrkrDefs::mvtxId)
        kd = MvtxDefs::genHitSetKey(TrkrDefs::getLayer(k), MvtxDefs::getStaveId(k), MvtxDefs::getChipId(k), ms);
      if (id == TrkrDefs::inttId && c != 0)
        kd = InttDefs::genHitSetKey(TrkrDefs::getLayer(k), InttDefs::getLadderZId(k), InttDefs::getLadderPhiId(k), c);
      if (id == TrkrDefs::inttId &&
          m_inttdead.count(ikey(TrkrDefs::getLayer(k), InttDefs::getLadderZId(k), InttDefs::getLadderPhiId(k))))
      {
        m_nintmask += r.first->second->size();
        continue;
      }
      TrkrHitSet* ds = dh->findOrAddHitSet(kd)->second;
      for (auto hr = r.first->second->getHits(); hr.first != hr.second; ++hr.first)
      {
        TrkrDefs::hitkey hk = hr.first->first;
        unsigned int aval = hr.first->second->getAdc();
        if (id == TrkrDefs::tpcId)
        {
          m_ntpcin++;
          double a = double(aval) - m_tpcped;
          int lay = TrkrDefs::getLayer(r.first->first);
          double thr = lay < 23 ? m_zs[0] : (lay < 39 ? m_zs[1] : m_zs[2]);
          if (m_tpcped > 0 && !(a > thr)) continue;
          if (!m_tpcdead.empty() &&
              m_tpcdead.count(tkey(lay, TpcDefs::getSide(k), TpcDefs::getSectorId(k), TpcDefs::getPad(hk))))
          {
            m_ntpcmask++;
            continue;
          }
          aval = (unsigned int) std::lround(std::max(0.0, a));
          m_ntpcout++;
          int tb = TpcDefs::getTBin(hk) + m_tpcshift + (int) std::lround(c * 106.574 / 56.8813);
          if (tb < 0) continue;
          hk = TpcDefs::genHitKey(TpcDefs::getPad(hk), tb);
        }
        TrkrHit* e = ds->getHit(hk);
        if (e)
        {
          e->setAdc(e->getAdc() + aval);
          ovl++;
        }
        else
        {
          auto* nh = new TrkrHitv2();
          nh->CopyFrom(hr.first->second);
          nh->setAdc(aval);
          if (id == TrkrDefs::inttId && fphx >= 0)
          {
            nh->setFPHXBCO(fphx);
            nh->setBCO(bco);
          }
          ds->addHitSpecificKey(hk, nh);
        }
        if (m_truth) g_embtruth[{kd, hk}].push_back({c != 0 ? 1 : 0, k, hr.first->first});  // [emb-truth]
        add[id == TrkrDefs::mvtxId ? 0 : id == TrkrDefs::inttId ? 1 : id == TrkrDefs::tpcId ? 2 : 3]++;
      }
    }
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* se = Fun4AllServer::instance();
    g_embtruth.clear();  // [emb-truth]
    auto* s0 = se->topNode("TOPSIM");
    auto* s2 = se->topNode("TOPSIM2");
    auto* sh0 = s0 ? findNode::getClass<TrkrHitSetContainer>(s0, "TRKR_HITSET") : nullptr;
    auto* shx = s2 ? findNode::getClass<TrkrHitSetContainer>(s2, "TRKR_HITSET") : nullptr;
    auto* dh = findNode::getClass<TrkrHitSetContainer>(top, "TRKR_HITSET");
    auto* eh = findNode::getClass<EventHeader>(top, "EventHeader");
    m_seq = eh ? eh->get_EvtSequence() : -1;
    m_isim = m_n;
    m_c = 0;
    m_ms = 0;
    {
      auto ix = m_xing.find(m_seq);
      if (ix != m_xing.end()) m_c = ix->second;
    }
    if (m_c != 0)
    {
      uint64_t g = 0;
      if (auto* gl1 = findNode::getClass<Gl1Packet>(top, "GL1RAWHIT"))
        g = gl1->lValue(0, "BCO");
      else if (auto* o = findNode::getClass<Gl1RawHit>(top, "GL1RAWHIT"))
        g = o->get_bco();
      g = (g << 24U) >> 24U;
      auto* mi = findNode::getClass<MvtxEventInfo>(top, "MVTXEVENTHEADER");
      if (mi && g)
      {
        auto sl = mi->get_strobe_BCOs();
        long i0 = std::distance(sl.cbegin(), sl.upper_bound(g)) - 1,
             ic = std::distance(sl.cbegin(), sl.upper_bound(g + m_c)) - 1;
        m_ms = (int) (ic - i0);
        m_nstrobe++;
      }
      else
        m_nnostrobe++;
    }
    m_t->Fill();
    m_n++;
    if (!dh) return 0;
    int a0[4] = {0}, ax[4] = {0}, ovl = 0;
    {
      long nint = 0;
      for (auto r = dh->getHitSets(TrkrDefs::inttId); r.first != r.second; ++r.first)
        if (r.first->second->size() > 0)
        {
          m_last[ikey(TrkrDefs::getLayer(r.first->first), InttDefs::getLadderZId(r.first->first),
                      InttDefs::getLadderPhiId(r.first->first))] = m_n;
          nint++;
        }
      m_inttdead.clear();
      if (nint > 0)
      {
        const int nld[4] = {12, 12, 16, 16};
        for (int l = 3; l < 7; l++)
          for (int z = 0; z < 4; z++)
            for (int p = 0; p < nld[l - 3]; p++)
            {
              auto it = m_last.find(ikey(l, z, p));
              if (it == m_last.end() || it->second < m_n - m_intmem) m_inttdead.insert(ikey(l, z, p));
            }
      }
      m_ndeadsum += m_inttdead.size();
      m_ndeadev++;
      if (m_n <= 3 || m_n % 50 == 0)
        std::cout << "EMBMERGE3 ev " << m_n << " INTT dead half-ladders " << m_inttdead.size() << std::endl;
    }
    if (getenv("EMBNODATA"))
    {  // [emb-ref] simulation-only mode: merge as usual (INTT FPHX/BCO, crossing, strobe and masks from the data), then remove every data hit
      static bool once = false;
      if (!once)
      {
        once = true;
        std::cout << "EMBMERGE3 EMBNODATA: data hits removed after merging" << std::endl;
      }
      std::vector<std::pair<TrkrDefs::hitsetkey, std::vector<TrkrDefs::hitkey>>> dk;
      long nd = 0;
      for (auto r = dh->getHitSets(); r.first != r.second; ++r.first)
      {
        std::vector<TrkrDefs::hitkey> v;
        for (auto hr = r.first->second->getHits(); hr.first != hr.second; ++hr.first) v.push_back(hr.first->first);
        nd += v.size();
        dk.emplace_back(r.first->first, std::move(v));
      }
      if (sh0 && (!m_usex0 || m_x0.count(m_seq))) merge(sh0, dh, 0, 0, a0, ovl);
      if (shx && m_c != 0) merge(shx, dh, m_c, m_ms, ax, ovl);
      for (auto& [k, v] : dk)
      {
        auto* hs = dh->findHitSet(k);
        if (hs)
          for (auto hk : v) hs->removeHit(hk);
      }  // an embedded hit on the same pixel / strip / pad-time bin as a data hit goes with it
      m_nodata += nd;
      m_nodataovl += ovl;
      if (m_n <= 3)
        std::cout << "EMBMERGE2 ev " << m_n << " seq " << m_seq << " | EMBNODATA removed data hits " << nd
                  << " (embedded hits on a data hit, lost: " << ovl << ") | crossing 0 added MVTX " << a0[0] << " INTT "
                  << a0[1] << " TPC " << a0[2] << " | crossing " << m_c << " added MVTX " << ax[0] << " INTT " << ax[1]
                  << " TPC " << ax[2] << std::endl;
      return 0;
    }
    if (sh0 && (!m_usex0 || m_x0.count(m_seq))) merge(sh0, dh, 0, 0, a0, ovl);  // crossing-0 V0
    if (shx && m_c != 0)
      merge(shx, dh, m_c, m_ms, ax, ovl);  // crossing-c V0 (skipped when the event has no crossing-1..359 vertex)
    if (m_n <= 3)
      std::cout << "EMBMERGE2 ev " << m_n << " seq " << m_seq << " | crossing 0 added MVTX " << a0[0] << " INTT "
                << a0[1] << " TPC " << a0[2] << " | crossing " << m_c << " (MVTX strobe " << m_ms << ") added MVTX "
                << ax[0] << " INTT " << ax[1] << " TPC " << ax[2] << " | overlapping " << ovl << std::endl;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_f->cd();
    m_t->Write();
    m_f->Close();
    if (getenv("EMBNODATA"))
      std::cout << "EMBMERGE3 EMBNODATA: removed data hits " << m_nodata << " ; embedded hits lost with them "
                << m_nodataovl << std::endl;
    std::cout << "EMBMERGE3 masked sim hits: INTT " << m_nintmask << " TPC " << m_ntpcmask
              << " ; mean INTT dead half-ladders per event " << (m_ndeadev ? double(m_ndeadsum) / m_ndeadev : 0.)
              << std::endl;
    std::cout << "EMBMERGE2 events " << m_n << " ; MVTX strobe found " << m_nstrobe << " missing " << m_nnostrobe
              << " ; sim TPC hits in " << m_ntpcin << " kept " << m_ntpcout << std::endl;
    return 0;
  }

 private:
  long m_nodata = 0, m_nodataovl = 0;  // [emb-ref]
  static uint32_t ikey(int l, int z, int p) { return (l << 16) | (z << 8) | p; }
  static uint64_t tkey(int l, int sd, int sc, int p)
  {
    return ((uint64_t) l << 32) | ((uint64_t) sd << 24) | ((uint64_t) sc << 16) | (uint64_t) p;
  }
  std::set<uint64_t> m_tpcdead;
  std::set<uint32_t> m_inttdead;
  std::map<uint32_t, int> m_last;
  int m_intmem = 30;
  long m_nintmask = 0, m_ntpcmask = 0, m_ndeadsum = 0, m_ndeadev = 0;
  std::string m_file;
  TFile* m_f = nullptr;
  TTree* m_t = nullptr;
  int m_seq = 0, m_isim = 0, m_n = 0, m_tpcshift = 10;
  bool m_truth = false;  // [emb-truth]
  double m_tpcped = 74.4;
  double m_zs[3] = {10, 20, 20};
  long m_ntpcin = 0, m_ntpcout = 0;
  std::map<int, int> m_xing;
  std::set<int> m_x0;
  bool m_usex0 = false;
  int m_c = 0, m_ms = 0, m_nstrobe = 0, m_nnostrobe = 0;
};
