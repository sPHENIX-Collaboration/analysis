// [emb-diag] residuals of the clusters of embedded pions, as the track fit sees them (TRKR_CLUSTER_SEED of the chunk
// output, aligned Acts geometry of the CDB tag, TPC crossing correction), relative to the TRUE trajectory (helix from
// the generated vertex and momentum, B = 1.4 T).
// Geometry displacements are charge-even; helix-model errors (field map, energy loss) are charge-odd: analyse pi+ and
//   pi- together (clresana.C).
// usage: clres("chunk-dir list", "out.root", run, "2026p007")   (no reconstruction, reads existing emb_<tag>.root; ~3
//   min + geometry start-up)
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
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libtrack_io.so)
R__LOAD_LIBRARY(libtpc.so)

class ClusRes : public SubsysReco
{
 public:
  struct Ev
  {
    int chunk, isim, ok0, okx, xc;
  };
  ClusRes(const std::string& lst, const std::string& fout)
    : SubsysReco("ClusRes")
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
        m_ev[sq] = {chunk, is, 0, 0, 0};
      }
      pf->Close();
      for (int k = 0; k < 2; k++)
      {
        const char* s = k ? "x" : "0";
        {
          std::ifstream in(dir + "/vtx" + s + "_" + tag + ".txt");
          int i, q, c6, ok;
          double x, y, z;
          while (in >> i >> q >> x >> y >> z >> c6 >> ok)
            if (ok == 1 && m_ev.count(q))
            {
              if (k)
              {
                m_ev[q].okx = 1;
                m_ev[q].xc = c6;
              }
              else
                m_ev[q].ok0 = 1;
            }
        }
        {
          std::ifstream in(dir + "/side" + s + "_" + tag + ".txt");
          std::string l;
          while (std::getline(in, l))
          {
            std::istringstream ss(l);
            std::vector<double> v;
            double x;
            while (ss >> x) v.push_back(x);
            if (v.size() >= 9) m_side[k][chunk * 100000 + (int) v[0]].push_back(v);
          }
        }
      }
      chunk++;
    }
    std::cout << "CLRES chunks " << chunk << " paired events " << m_ev.size() << std::endl;
  }
  static bool hel(double x0, double y0, double z0, double px, double py, double pz, int k, double r, double& ph,
                  double& zh)
  {
    const double pt = std::hypot(px, py), R = pt / (0.0029979 * 1.4), p0 = std::atan2(py, px),
                 cx = x0 - k * R * std::sin(p0), cy = y0 + k * R * std::cos(p0);
    double a = std::sqrt(std::max(r * r - x0 * x0 - y0 * y0, 0.)) / R, x = 0, y = 0;
    for (int i = 0; i < 10; i++)
    {
      x = cx + k * R * std::sin(p0 + k * a);
      y = cy - k * R * std::cos(p0 + k * a);
      const double d = 2 * R * (x * std::cos(p0 + k * a) + y * std::sin(p0 + k * a));
      if (std::fabs(d) < 1e-9) return false;
      a -= (x * x + y * y - r * r) / d;
    }
    x = cx + k * R * std::sin(p0 + k * a);
    y = cy - k * R * std::cos(p0 + k * a);
    ph = std::atan2(y, x);
    zh = z0 + R * a * pz / pt;
    return a > 0 && a < 1.5 && std::fabs(std::hypot(x, y) - r) < 1e-4;
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* eh = findNode::getClass<EventHeader>(top, "EventHeader");
    auto* CL = findNode::getClass<TrkrClusterContainer>(top, "TRKR_CLUSTER_SEED");
    auto* TP = findNode::getClass<TrackSeedContainer>(top, "TpcTrackSeedContainer");
    auto* SI = findNode::getClass<TrackSeedContainer>(top, "SiliconTrackSeedContainer");
    auto* geo = findNode::getClass<ActsGeometry>(top, "ActsGeometry");
    m_nev++;
    if (!eh || !CL || !TP || !SI || !geo)
    {
      m_nonode++;
      return Fun4AllReturnCodes::EVENT_OK;
    }
    if (!m_nt)
    {
      m_gp.loadNodes(top);
      m_f = TFile::Open(m_fout.c_str(), "RECREATE");
      m_nt = new TNtuple("c", "", "q:pt:eta:phi0:z0:kx:xc:det:lay:side:sec:gx:gy:gz:dr1:dr2:dz1:dz2:seq:itr:lx:ly");
    }
    const int seq = eh->get_EvtSequence();
    auto it = m_ev.find(seq);
    if (it == m_ev.end()) return Fun4AllReturnCodes::EVENT_OK;
    const Ev& e = it->second;
    m_npair++;
    for (int k = 0; k < 2; k++)
    {
      if (!(k ? e.okx : e.ok0)) continue;
      const int xc = k ? e.xc : 0;
      auto sit = m_side[k].find(e.chunk * 100000 + e.isim);
      if (sit == m_side[k].end()) continue;
      for (const auto& v : sit->second)
      {
        if (std::abs((int) v[1]) != 211 || std::fabs(v[5]) > 10) continue;
        const int q = v[1] > 0 ? 1 : -1;
        const double pt = std::hypot(v[6], v[7]);
        if (pt < 1 || pt > 6) continue;
        const double eta = std::asinh(v[8] / pt), phi = std::atan2(v[7], v[6]);
        m_ngen++;
        TrackSeed *bt = nullptr, *bs = nullptr;
        double dt = 0.05, ds = 0.05;
        for (unsigned i = 0; i < TP->size(); i++)
        {
          auto* s = TP->get(i);
          if (!s || s->get_charge() != q) continue;
          const double d = std::hypot(TVector2::Phi_mpi_pi(s->get_phi() - phi), s->get_eta() - eta);
          if (d < dt)
          {
            dt = d;
            bt = s;
          }
        }
        for (unsigned i = 0; i < SI->size(); i++)
        {
          auto* s = SI->get(i);
          if (!s) continue;
          const double d = std::hypot(TVector2::Phi_mpi_pi(s->get_phi() - phi), s->get_eta() - eta);
          if (d < ds)
          {
            ds = d;
            bs = s;
          }
        }
        if (!bt || !bs) continue;
        m_ntrk++;
        for (TrackSeed* s : {bt, bs})
          for (auto ck = s->begin_cluster_keys(); ck != s->end_cluster_keys(); ++ck)
          {
            const auto key = *ck;
            auto* c = CL->findCluster(key);
            if (!c)
            {
              m_nocl++;
              continue;
            }
            const int det = TrkrDefs::getTrkrId(key);
            const Acts::Vector3 g = det == TrkrDefs::tpcId ? m_gp.getGlobalPositionDistortionCorrected(key, c, xc)
                                                           : geo->getGlobalPosition(key, c);
            const double r = std::hypot(g.x(), g.y()), pc = std::atan2(g.y(), g.x());
            double ph[2], zh[2];
            if (!hel(v[3], v[4], v[5], v[6], v[7], v[8], -q, r, ph[0], zh[0]) ||
                !hel(v[3], v[4], v[5], v[6], v[7], v[8], q, r, ph[1], zh[1]))
              continue;
            float x[22] = {(float) q,
                           (float) pt,
                           (float) eta,
                           (float) phi,
                           (float) v[5],
                           (float) k,
                           (float) xc,
                           (float) (det == TrkrDefs::mvtxId   ? 0
                                    : det == TrkrDefs::inttId ? 1
                                    : det == TrkrDefs::tpcId  ? 2
                                                              : 3),
                           (float) TrkrDefs::getLayer(key),
                           (float) (det == TrkrDefs::tpcId ? (int) TpcDefs::getSide(key) : (g.z() > 0)),
                           (float) (det == TrkrDefs::tpcId ? (int) TpcDefs::getSectorId(key) : -1),
                           (float) g.x(),
                           (float) g.y(),
                           (float) g.z(),
                           (float) (r * TVector2::Phi_mpi_pi(pc - ph[0])),
                           (float) (r * TVector2::Phi_mpi_pi(pc - ph[1])),
                           (float) (g.z() - zh[0]),
                           (float) (g.z() - zh[1]),
                           (float) seq,
                           (float) m_ntrk,
                           c->getLocalX(),
                           c->getLocalY()};
            m_nt->Fill(x);
          }
      }
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "CLRES events " << m_nev << " (missing nodes " << m_nonode << ") paired " << m_npair
              << " | embedded pions pT 1-6 " << m_ngen << " with TPC and Si seed " << m_ntrk << " | clusters "
              << (m_nt ? m_nt->GetEntries() : 0) << " (not in container " << m_nocl << ")" << std::endl;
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
  std::map<int, Ev> m_ev;
  std::map<int, std::vector<std::vector<double>>> m_side[2];
  TpcGlobalPositionWrapper m_gp;
  TFile* m_f = nullptr;
  TNtuple* m_nt = nullptr;
  long m_nev = 0, m_nonode = 0, m_npair = 0, m_ngen = 0, m_ntrk = 0, m_nocl = 0;
};

void clres(const char* lst, const char* fout, int run, const std::string& dbtag = "2026p007")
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
  TpcReadoutInit(run);
  std::cout << "CLRES run " << run << " vdrift " << G4TPC::tpc_drift_velocity_reco << std::endl;
  // same switches as the track-fit pass (reco/prod_ana591_2026p007/jobc_emb591.C)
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
  se->registerSubsystem(new ClusRes(lst, fout));
  se->run(0);
  se->End();
  delete se;
  gSystem->Exit(0);
}
