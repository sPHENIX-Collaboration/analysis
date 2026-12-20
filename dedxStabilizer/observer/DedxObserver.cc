#include "DedxObserver.h"

#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <ffaobjects/EventHeader.h>

#include <phool/getClass.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TH3F.h>
#include <THnSparse.h>
#include <TString.h>
#include <TTree.h>

#include <tpc/TpcClusterZCrossingCorrection.h>
#include <trackbase/TpcDefs.h>

#include <dedxstab/DedxClusterCorr.h>

#include <algorithm>
#include <climits>
#include <limits>
#include <vector>
#include <cmath>
#include <iostream>
#include <unordered_map>


DedxObserver::DedxObserver(const std::string &name)
  : SubsysReco(name)
{
}

DedxObserver::~DedxObserver() = default;

int DedxObserver::InitRun(PHCompositeNode *topNode)
{
  auto *geom = findNode::getClass<PHG4TpcGeomContainer>(topNode, "TPCGEOMCONTAINER");
  if (!geom)
  {
    std::cout << Name() << ": no TPCGEOMCONTAINER" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  // one layer per TPC region, same rule as calc_dedx (and our KFP get_dEdx)
  constexpr std::array<int, 4> layerOfRegion = {7, 8, 27, 50};
  for (size_t i = 0; i < layerOfRegion.size(); ++i)
  {
    PHG4TpcGeom *layer = geom->GetLayerCellGeom(layerOfRegion[i]);
    if (!layer)
    {
      std::cout << Name() << ": no TPC geometry for layer " << layerOfRegion[i] << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_thickness[i] = layer->get_thickness();
  }
  std::cout << Name() << ": thickness per region " << m_thickness[0] << " " << m_thickness[1] << " "
            << m_thickness[2] << " " << m_thickness[3] << ", p " << m_pMin << "-" << m_pMax
            << ", min TPC clusters " << m_minTpcClusters << ", max events/segment " << m_maxEventsPerSegment
            << ", track map '" << m_trackMapName << "'" << std::endl;

  if (!m_mapFile.empty())
  {
    m_map = std::make_unique<dedxcorr::ClusterCorrMap>();
    if (!m_map->load(m_mapFile, m_mapKey, m_mapWithTrack))
    {
      std::cout << Name() << ": cannot load cluster correction map " << m_mapKey << "_{south,north}" << (m_mapWithTrack ? " + " + m_mapKey + "_trk" : std::string())
                << " from " << m_mapFile << " (missing or incomplete)" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    std::cout << Name() << ": cluster correction map " << m_mapKey << (m_mapWithTrack ? " with track factor" : "") << " from " << m_mapFile << " applied -> branch dedxc"
              << std::endl;
  }
  m_file = TFile::Open(m_outFileName.c_str(), "RECREATE");
  {
    // species (0 pion-like, 1 proton-like) x side x region x |z_c| (5 cm) x |tan lambda| (0.1) x cluster value
    const int nb[6] = {2, 2, 3, 22, 12, 200};
    const double lo[6] = {0, 0, 0, 0, 0, 0}, hi[6] = {2, 2, 3, 110, 1.2, 3000};
    m_mapRaw = new THnSparseF("hMapRaw", "clean seeds: species;side;region;|z_{c}|;|tan#lambda|;cluster value", 6, nb, lo, hi);
    m_mapCorr = new THnSparseF("hMapCorr", "clean seeds, corrected cluster values: species;side;region;|z_{c}|;|tan#lambda|;cluster value", 6, nb, lo, hi);
  }
  m_tree = new TTree("seeds", "TPC seeds with dE/dx (calc_dedx)");
  m_tree->Branch("run", &b_run, "run/I");
  m_tree->Branch("seg", &b_seg, "seg/I");
  m_tree->Branch("evt", &b_evt, "evt/I");
  m_tree->Branch("p", &b_p, "p/F");
  m_tree->Branch("pt", &b_pt, "pt/F");
  m_tree->Branch("eta", &b_eta, "eta/F");
  m_tree->Branch("q", &b_q, "q/S");
  m_tree->Branch("ntpc", &b_ntpc, "ntpc/S");
  m_tree->Branch("dedx", &b_dedx, "dedx/F");
  m_tree->Branch("dedxc", &b_dedxc, "dedxc/F");
  m_tree->Branch("corrst", &b_corrst, "corrst/S");
  m_tree->Branch("clean", &b_clean, "clean/S");
  m_tree->Branch("nsimatch", &b_nsimatch, "nsimatch/S");
  m_tree->Branch("xing", &b_xing, "xing/S");
  m_tree->Branch("zmean", &b_zmean, "zmean/F");
  m_tree->Branch("zabsmean", &b_zabsmean, "zabsmean/F");
  m_tree->Branch("sidefrac", &b_sidefrac, "sidefrac/F");
  m_tree->Branch("zcabsmean", &b_zcabsmean, "zcabsmean/F");
  m_tree->Branch("matched", &b_matched, "matched/S");
  m_tree->Branch("trkp", &b_trkp, "trkp/F");
  m_tree->Branch("trkpt", &b_trkpt, "trkpt/F");
  m_tree->Branch("trkquality", &b_trkquality, "trkquality/F");
  m_tree->Branch("trksil", &b_trknsil, "trksil/S");
  m_tree->Branch("trkcrossing", &b_trkcrossing, "trkcrossing/S");
  return Fun4AllReturnCodes::EVENT_OK;
}

int DedxObserver::process_event(PHCompositeNode *topNode)
{
  const auto t0 = std::chrono::steady_clock::now();
  ++m_nEventsSeen;

  b_run = -1;
  b_seg = -1;
  if (!m_segmentInputManager.empty())
  {
    Fun4AllInputManager *im = Fun4AllServer::instance()->getInputManager(m_segmentInputManager);
    if (im)
    {
      const auto rs = Fun4AllUtils::GetRunSegment(im->FileName());
      b_run = rs.first;
      b_seg = rs.second;
    }
  }
  auto &segCount = m_segEvents[b_seg];
  ++segCount.first;
  if (m_maxEventsPerSegment >= 0 && segCount.second >= m_maxEventsPerSegment)
  {
    m_moduleSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return Fun4AllReturnCodes::EVENT_OK;
  }
  ++segCount.second;
  ++m_nEventsUsed;

  auto *evtHeader = findNode::getClass<EventHeader>(topNode, "EventHeader");
  b_evt = evtHeader ? evtHeader->get_EvtSequence() : -1;

  auto *seeds = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  auto *clusters = findNode::getClass<TrkrClusterContainer>(topNode, m_clusterMapName);
  auto *acts = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!seeds || !clusters || !acts)
  {
    std::cout << Name() << ": missing node (TpcTrackSeedContainer, " << m_clusterMapName << " or ActsGeometry)" << std::endl;
    m_moduleSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // TPC seed id -> production track (SvtxTrack_v5 keeps the seed index)
  std::unordered_map<unsigned int, SvtxTrack *> trackOfSeed;
  if (!m_trackMapName.empty())
  {
    auto *tracks = findNode::getClass<SvtxTrackMap>(topNode, m_trackMapName);
    if (!tracks && !m_warnedNoTrackMap)
    {
      std::cout << Name() << ": no track map " << m_trackMapName << ", matched flag stays 0" << std::endl;
      m_warnedNoTrackMap = true;
    }
    if (tracks)
    {
      for (const auto &[key, track] : *tracks)
      {
        const unsigned int id = track->get_tpc_seed_id();
        if (id != USHRT_MAX)
        {
          trackOfSeed[id] = track;
        }
      }
    }
  }

  // TPC seed index -> its Si+TPC pair seeds (SvtxTrackSeedContainer in DST_TRKR_SEED): number of pairs and
  // their common crossing. (SiliconTrackSeedContainer is only checked for presence.)
  auto *svtxSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SvtxTrackSeedContainer");
  auto *siSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  struct SiMatch
  {
    short n = 0;
    short pairXing = SHRT_MAX;  // common crossing stored on the Si+TPC pair seeds, SHRT_MIN if they differ
  };
  std::unordered_map<unsigned int, SiMatch> siOfTpc;
  if (svtxSeeds && siSeeds)
  {
    for (unsigned int i = 0; i < svtxSeeds->size(); ++i)
    {
      TrackSeed *pair = svtxSeeds->get(i);
      if (!pair)
      {
        continue;
      }
      const unsigned int tpcIdx = pair->get_tpc_seed_index();
      const unsigned int siIdx = pair->get_silicon_seed_index();
      if (tpcIdx == std::numeric_limits<unsigned int>::max() || siIdx == std::numeric_limits<unsigned int>::max())
      {
        continue;
      }
      const short pxing = pair->get_crossing();
      auto [it, isNew] = siOfTpc.try_emplace(tpcIdx);
      SiMatch &m = it->second;
      if (isNew)
      {
        m.pairXing = pxing;
      }
      else if (m.pairXing != pxing)
      {
        m.pairXing = SHRT_MIN;
      }
      ++m.n;
    }
  }
  else if (!m_warnedNoSiSeeds)
  {
    std::cout << Name() << ": no SvtxTrackSeedContainer/SiliconTrackSeedContainer, Si match flags stay 0" << std::endl;
    m_warnedNoSiSeeds = true;
  }

  for (unsigned int id = 0; id < seeds->size(); ++id)
  {
    TrackSeed *seed = seeds->get(id);
    if (!seed)
    {
      continue;
    }
    const float p = seed->get_p();
    if (!(p >= m_pMin && p <= m_pMax))
    {
      continue;
    }
    // cheap cluster count first: most of the time is the positions below
    int ntpc = 0;
    for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
    {
      if (TrkrDefs::getTrkrId(*it) == TrkrDefs::tpcId)
      {
        ++ntpc;
      }
    }
    if (ntpc < m_minTpcClusters)
    {
      continue;
    }

    const auto si = siOfTpc.find(id);
    b_nsimatch = (si == siOfTpc.end()) ? 0 : si->second.n;
    b_xing = (si == siOfTpc.end()) ? SHRT_MAX : si->second.pairXing;
    // the crossing on the Si+TPC pair seeds (not the Si seed's own crossing, which differs): when all pairs of
    // this TPC seed agree it equals the production track crossing (81585 test: 11215/11215)
    // clean = Si-matched with a measured crossing != 0 (never crossing 0: unassigned tracks land there)
    const bool doDl = b_nsimatch > 0 && b_xing != 0 && b_xing != SHRT_MAX && b_xing != SHRT_MIN;

    // cluster list once (dedxcorr::trackClusters: values exactly as calc_dedx), raw dE/dx and - with a correction
    // map - the corrected dE/dx from the same list with dedxcorr::dedxFromClusters, the code the Stabilizer runs
    dedxcorr::trackClusters(seed, clusters, acts, m_thickness.data(), b_xing, m_clus);
    const int nfound = (int) m_clus.size();
    if (nfound == 0)
    {
      continue;
    }
    int corrStatus = 0;
    b_dedx = dedxcorr::dedxFromClusters(m_clus, b_xing, nullptr, corrStatus);
    b_dedxc = m_map ? dedxcorr::dedxFromClusters(m_clus, b_xing, m_map.get(), corrStatus) : b_dedx;
    if (m_map && m_mapWithTrack && corrStatus == dedxcorr::kCorrected)
    {
      b_dedxc *= m_map->trackFactor(std::abs(seed->get_eta()));  // second stage, as the Stabilizer
    }
    b_corrst = (short) corrStatus;
    double zsum = 0;
    double zabssum = 0;
    double zcabssum = 0;
    int npos = 0;
    for (const auto &c : m_clus)
    {
      zsum += c.z;
      zabssum += std::abs(c.z);
      zcabssum += c.absZc;
      if (c.z > 0)
      {
        ++npos;
      }
    }
    b_clean = doDl ? 1 : 0;
    if (doDl && ntpc >= 30 && std::abs(seed->get_eta()) < 1 && b_dedx > 0)
    {
      // per-cluster charge vs crossing-corrected |z|, by side and |tan(dip)| (to tell attachment from a path-length effect)
      auto &hs = segHists(b_seg);
      const float tanl = std::abs(seed->get_slope());
      const bool pionLike = p > 0.3 && p < 0.6 && b_dedx < 400;
      // proton-like (dE/dx level dependence of the map): 0.4-0.55 GeV/c, above the kaons (cut ~ 1/p^2, 2.7 sigma below
      // the golden proton peak at 0.55)
      const bool protonLike = p > 0.4 && p < 0.55 && b_dedx > 550 * std::pow(0.5 / p, 2) && b_dedx < 3000;
      for (const auto &c : m_clus)
      {
        hs[c.side]->Fill(c.absZc, c.value / b_dedx, tanl);
        if (pionLike)
        {
          hs[2 + c.side]->Fill(c.absZc, c.value, tanl);
        }
      }
      // run-level map input: species x side x region x |z_c| x |tan lambda| x cluster value (raw; corrected too if a map
      // is applied: closure)
      if (pionLike || protonLike)
      {
        double x[6] = {pionLike ? 0.5 : 1.5, 0, 0, 0, tanl, 0};
        for (const auto &c : m_clus)
        {
          x[1] = c.side + 0.5;
          x[2] = c.region + 0.5;
          x[3] = c.absZc;
          x[5] = c.value;
          m_mapRaw->Fill(x);
          if (m_map && corrStatus == dedxcorr::kCorrected)
          {
            x[5] = c.value * m_map->factor(c.side, c.region, c.absZc, c.absTanl);
            m_mapCorr->Fill(x);
          }
        }
      }
    }
    if (m_verifyDedx)
    {
      const float ref = TrackAnalysisUtils::calc_dedx(seed, clusters, acts, m_thickness.data());
      ++m_nVerified;
      const double diff = std::abs(ref - b_dedx);
      m_maxVerifyDiff = std::max(m_maxVerifyDiff, diff);
      if (diff != 0)
      {
        ++m_nVerifyMismatch;
      }
      // shared function (observer + Stabilizer): no map and a unit map must equal calc_dedx; a constant map of 2 must
      // give exactly 2x (seeds with a valid crossing only - without one the map is not applied)
      static dedxcorr::ClusterCorrMap unitMap, twoMap;
      if (!unitMap.ok())
      {
        TH3F u("u_unit", "", 22, 0, 110, 12, 0, 1.2, 3, 0, 3), t("u_two", "", 22, 0, 110, 12, 0, 1.2, 3, 0, 3);
        for (int i = 0; i <= u.GetNcells(); ++i)
        {
          u.SetBinContent(i, 1);
          t.SetBinContent(i, 2);
        }
        unitMap.set(u, u);
        twoMap.set(t, t);
      }
      int st = 0;
      if (dedxcorr::trackDedx(seed, clusters, acts, m_thickness.data(), b_xing, nullptr, st) != ref)
      {
        ++m_nHdrMismatch;
      }
      if (dedxcorr::trackDedx(seed, clusters, acts, m_thickness.data(), b_xing, &unitMap, st) != ref)
      {
        ++m_nUnitMismatch;
      }
      const float two = dedxcorr::trackDedx(seed, clusters, acts, m_thickness.data(), b_xing, &twoMap, st);
      if (st == dedxcorr::kCorrected)
      {
        ++m_nTwoTested;
        if (two != 2 * ref)
        {
          ++m_nTwoMismatch;
        }
      }
      else if (two != ref)
      {
        ++m_nTwoMismatch;  // not corrected (no crossing) -> must be the plain value
      }
    }
    b_p = p;
    b_pt = seed->get_pt();
    b_eta = seed->get_eta();
    b_q = seed->get_charge();
    b_ntpc = ntpc;
    b_zmean = zsum / nfound;
    b_zabsmean = zabssum / nfound;
    b_sidefrac = float(npos) / nfound;
    b_zcabsmean = doDl ? zcabssum / nfound : -1;

    const auto found = trackOfSeed.find(id);
    if (found != trackOfSeed.end())
    {
      SvtxTrack *t = found->second;
      b_matched = 1;
      b_trkp = t->get_p();
      b_trkpt = t->get_pt();
      b_trkquality = t->get_quality();
      b_trknsil = (t->get_silicon_seed_id() != USHRT_MAX) ? 1 : 0;
      b_trkcrossing = t->get_crossing();
    }
    else
    {
      b_matched = 0;
      b_trkp = -1;
      b_trkpt = -1;
      b_trkquality = -1;
      b_trknsil = -1;
      b_trkcrossing = SHRT_MIN;
    }
    m_tree->Fill();
    ++m_nStored;
  }

  m_moduleSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return Fun4AllReturnCodes::EVENT_OK;
}

std::array<TH3F *, 4> &DedxObserver::segHists(int seg)
{
  auto it = m_segHists.find(seg);
  if (it != m_segHists.end())
  {
    return it->second;
  }
  std::array<TH3F *, 4> h{};
  const char *sideName[2] = {"south", "north"};
  for (int sd = 0; sd < 2; ++sd)
  {
    h[sd] = new TH3F(Form("hNorm_%s_seg%d", sideName[sd], seg),
                     Form("clean seeds, seg %d, %s: cluster value / track dedx;|z_{c}| (cm);cluster/track;|tan#lambda|", seg, sideName[sd]),
                     22, 0, 110, 100, 0, 4, 4, 0, 1.2);
    h[2 + sd] = new TH3F(Form("hPion_%s_seg%d", sideName[sd], seg),
                         Form("clean pion-like seeds (0.3<p<0.6, dedx<400), seg %d, %s: cluster value;|z_{c}| (cm);cluster value;|tan#lambda|", seg, sideName[sd]),
                         22, 0, 110, 100, 0, 1000, 4, 0, 1.2);
    for (auto *hh : {h[sd], h[2 + sd]})
    {
      hh->SetDirectory(nullptr);
    }
  }
  return m_segHists.emplace(seg, h).first->second;
}

int DedxObserver::End(PHCompositeNode * /*topNode*/)
{
  if (!m_file)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  m_file->cd();
  m_segTree = new TTree("segs", "events seen / used per segment");
  int seg = 0;
  long seen = 0;
  long used = 0;
  m_segTree->Branch("seg", &seg, "seg/I");
  m_segTree->Branch("seen", &seen, "seen/L");
  m_segTree->Branch("used", &used, "used/L");
  for (const auto &[s, c] : m_segEvents)
  {
    seg = s;
    seen = c.first;
    used = c.second;
    m_segTree->Fill();
  }
  m_file->Write();
  m_file->cd();
  m_mapRaw->Write();
  if (m_map)
  {
    m_mapCorr->Write();
  }
  for (auto &[segNum, hs] : m_segHists)
  {
    TDirectory *d = m_file->mkdir(Form("seg%d", segNum));
    d->cd();
    for (auto *h : hs)
    {
      h->Write();
      delete h;
    }
  }
  m_file->Close();
  std::cout << Name() << ": events seen " << m_nEventsSeen << ", used " << m_nEventsUsed << ", seeds stored " << m_nStored
            << ", module time " << m_moduleSeconds << " s ("
            << (m_nEventsUsed ? 1000. * m_moduleSeconds / m_nEventsUsed : 0.) << " ms per used event)" << std::endl;
  if (m_verifyDedx)
  {
    std::cout << Name() << ": dedx check vs calc_dedx: " << m_nVerified << " seeds, " << m_nVerifyMismatch
              << " differ, max |diff| " << m_maxVerifyDiff << std::endl;
    std::cout << Name() << ": shared trackDedx check: no map " << m_nHdrMismatch << " differ, unit map " << m_nUnitMismatch
              << " differ, map 2: " << m_nTwoTested << " corrected, " << m_nTwoMismatch << " not exact" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
