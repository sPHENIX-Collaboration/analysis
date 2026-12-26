// [note] TPC - silicon z of ALL combined seeds (data tracks and embedded pions) of embedding chunk outputs, at a chosen
// SAMPA time bias: per seed, mean over its TPC clusters of z(cluster; tracking geometry with G4TPC::sampa_tzero_bias =
// bias, crossing-corrected) minus the silicon-seed line z0 + sinh(eta) * arc length; also the stored seed z0 values
// (tz, sz: fixed at the seeding step). emb = 1: TPC seed within 0.05 (eta-phi) of an embedded pion of the same charge.
// usage: cldat("chunk-dir list", "out.root", run, bias_ns)   (geometry-only Fun4All job on the existing emb_<tag>.root
//   files)
#include <GlobalVariables.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>
#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>
#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>
#include <trackbase/ActsGeometry.h>
#include <trackbase/TpcDefs.h>
#include <tpc/TpcGlobalPositionWrapper.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <TFile.h>
#include <TNtuple.h>
#include <TTree.h>
#include <TVector2.h>
#include <fstream>
#include <map>
#include <sstream>
#include <array>
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libtrack_io.so)
R__LOAD_LIBRARY(libtpc.so)

class ClusDat : public SubsysReco
{
 public:
  ClusDat(const std::string& lst, const std::string& fout)
    : SubsysReco("ClusDat")
    , m_fout(fout)
  {
    std::ifstream L(lst);
    std::string dir;
    int chunk = 0;
    while (L >> dir)
    {
      std::string tag = dir.substr(dir.rfind('/') + 1);
      TFile* pf = TFile::Open((dir + "/pairs_" + tag + ".root").c_str());
      if (!pf) continue;
      TTree* P = (TTree*) pf->Get("pairs");
      int sq, is;
      P->SetBranchAddress("seq", &sq);
      P->SetBranchAddress("isim", &is);
      for (Long64_t i = 0; i < P->GetEntries(); i++)
      {
        P->GetEntry(i);
        m_ev[sq] = chunk * 100000 + is;
      }
      pf->Close();
      for (int k = 0; k < 2; k++)
      {
        std::ifstream in(dir + "/side" + (k ? "x" : "0") + "_" + tag + ".txt");
        std::string l;
        while (std::getline(in, l))
        {
          std::istringstream ss(l);
          std::vector<double> v;
          double x;
          while (ss >> x) v.push_back(x);
          if (v.size() >= 9) m_side[chunk * 100000 + (int) v[0]].push_back(v);
        }
      }
      chunk++;
    }
    std::cout << "CLDAT chunks " << chunk << " paired events " << m_ev.size() << std::endl;
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* eh = findNode::getClass<EventHeader>(top, "EventHeader");
    auto* CL = findNode::getClass<TrkrClusterContainer>(top, "TRKR_CLUSTER_SEED");
    auto* TP = findNode::getClass<TrackSeedContainer>(top, "TpcTrackSeedContainer");
    auto* SI = findNode::getClass<TrackSeedContainer>(top, "SiliconTrackSeedContainer");
    auto* SS = findNode::getClass<TrackSeedContainer>(top, "SvtxTrackSeedContainer");
    auto* geo = findNode::getClass<ActsGeometry>(top, "ActsGeometry");
    m_nev++;
    if (!eh || !CL || !TP || !SI || !SS || !geo)
    {
      m_nonode++;
      return Fun4AllReturnCodes::EVENT_OK;
    }
    if (!m_nt)
    {
      m_gp.loadNodes(top);
      m_f = TFile::Open(m_fout.c_str(), "RECREATE");
      m_nt = new TNtuple("d", "", "emb:q:pt:teta:tz:seta:sz:xc:nm:ni:ncl:side:dzc:dzrms:zmean:rmean:seq");
    }
    const int seq = eh->get_EvtSequence();
    std::vector<std::array<double, 3>> tr;
    auto it = m_ev.find(seq);
    if (it != m_ev.end())
    {
      auto sit = m_side.find(it->second);
      if (sit != m_side.end())
        for (const auto& v : sit->second)
        {
          const double pt = std::hypot(v[6], v[7]);
          tr.push_back({std::asinh(v[8] / pt), std::atan2(v[7], v[6]), v[1] > 0 ? 1. : -1.});
        }
    }
    for (unsigned key = 0; key < SS->size(); key++)
    {
      auto* sv = SS->get(key);
      if (!sv) continue;
      const unsigned it1 = sv->get_tpc_seed_index(), is1 = sv->get_silicon_seed_index();
      if (it1 >= TP->size() || is1 >= SI->size()) continue;
      auto* ts = TP->get(it1);
      auto* ss = SI->get(is1);
      if (!ts || !ss) continue;
      const double pt = ts->get_pt();
      if (pt < 1 || pt > 20) continue;
      const int xc = ss->get_crossing();
      if (std::abs(xc) > 400) continue;
      const int q = ts->get_charge();
      int emb = 0;
      for (const auto& t : tr)
        if (t[2] == q && std::hypot(ts->get_eta() - t[0], TVector2::Phi_mpi_pi(ts->get_phi() - t[1])) < 0.05) emb = 1;
      int nm = 0, ni = 0;
      for (auto ck = ss->begin_cluster_keys(); ck != ss->end_cluster_keys(); ++ck)
      {
        const int id = TrkrDefs::getTrkrId(*ck);
        if (id == TrkrDefs::mvtxId)
          nm++;
        else if (id == TrkrDefs::inttId)
          ni++;
      }
      const double R = pt / (0.0029979 * 1.4), sz = ss->get_Z0(), tl = std::sinh(ss->get_eta());
      double s1 = 0, s2 = 0, sz1 = 0, sr1 = 0;
      int n = 0, nside[2] = {0, 0};
      for (auto ck = ts->begin_cluster_keys(); ck != ts->end_cluster_keys(); ++ck)
      {
        const auto ckey = *ck;
        if (TrkrDefs::getTrkrId(ckey) != TrkrDefs::tpcId) continue;
        auto* c = CL->findCluster(ckey);
        if (!c)
        {
          m_nocl++;
          continue;
        }
        const Acts::Vector3 g = m_gp.getGlobalPositionDistortionCorrected(ckey, c, xc);
        const double r = std::hypot(g.x(), g.y()), s = 2 * R * std::asin(std::min(1., r / (2 * R))),
                     d = g.z() - (sz + tl * s);
        if (std::fabs(d) > 6) continue;
        s1 += d;
        s2 += d * d;
        sz1 += g.z();
        sr1 += r;
        n++;
        nside[TpcDefs::getSide(ckey) ? 1 : 0]++;
      }
      if (n < 15) continue;
      m_ntrk++;
      (emb ? m_nemb : m_ndat)++;
      float x[17] = {(float) emb,
                     (float) q,
                     (float) pt,
                     (float) ts->get_eta(),
                     (float) ts->get_Z0(),
                     (float) ss->get_eta(),
                     (float) sz,
                     (float) xc,
                     (float) nm,
                     (float) ni,
                     (float) n,
                     (float) (nside[1] > nside[0] ? 1 : 0),
                     (float) (s1 / n),
                     (float) std::sqrt(std::max(0., s2 / n - s1 * s1 / n / n)),
                     (float) (sz1 / n),
                     (float) (sr1 / n),
                     (float) seq};
      m_nt->Fill(x);
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "CLDAT events " << m_nev << " (missing nodes " << m_nonode
              << ") | combined seeds pT>1 with >=15 TPC clusters " << m_ntrk << " : data " << m_ndat << " embedded "
              << m_nemb << " (clusters not in container " << m_nocl << ")" << std::endl;
    if (m_f)
    {
      m_f->cd();
      m_nt->Write();
      m_f->Close();
    }
    return 0;
  }

 private:
  std::string m_fout;
  std::map<int, int> m_ev;
  std::map<int, std::vector<std::vector<double>>> m_side;
  TpcGlobalPositionWrapper m_gp;
  TFile* m_f = nullptr;
  TNtuple* m_nt = nullptr;
  long m_nev = 0, m_nonode = 0, m_ntrk = 0, m_ndat = 0, m_nemb = 0, m_nocl = 0;
};

void cldat(const char* lst, const char* fout, int run, double bias, const std::string& dbtag = "2026p007")
{
  gSystem->Load("libg4dst.so");
  ACTSGEOM::mvtx_applymisalignment = true;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  auto* se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto* rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", dbtag);
  se->registerSubsystem(new FlagHandler());
  rc->set_IntFlag("RUNNUMBER", run);
  rc->set_uint64Flag("TIMESTAMP", run);
  auto* in = new Fun4AllDstInputManager("in");
  {
    std::ifstream L(lst);
    std::string d;
    while (L >> d) in->AddFile(d + "/emb_" + d.substr(d.rfind('/') + 1) + ".root");
  }
  se->registerInputManager(in);
  G4TPC::sampa_tzero_bias = bias;
  TpcReadoutInit(run);
  std::cout << "CLDAT run " << run << " vdrift " << G4TPC::tpc_drift_velocity_reco << " tzero " << G4TPC::tpc_tzero_reco
            << " sampa_tzero_bias " << G4TPC::sampa_tzero_bias << std::endl;
  TRACKING::use_slim_tracks = true;
  G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;
  G4TPC::ENABLE_STATIC_CORRECTIONS = false;
  G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;
  G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
  G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
  auto* ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(CDBInterface::instance()->getUrl("Tracking_Geometry"));
  se->registerInputManager(ingeo);
  G4TPC::REJECT_LASER_EVENTS = true;
  TRACKING::streaming_mode = true;
  TrackingInit();
  se->registerSubsystem(new ClusDat(lst, fout));
  se->run(0);
  se->End();
  delete se;
  gSystem->Exit(0);
}
