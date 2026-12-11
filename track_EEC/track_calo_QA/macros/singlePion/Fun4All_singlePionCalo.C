// Fun4All_singlePionCalo.C: calorimeter response of single pi+ / pi- (MDC2 run 17, p 0.1-10 GeV, full G4 detector) for the
// charge asymmetry seen in data calo jets: positive tracks of ~1 GeV peak at phi_trk - phi_jet ~ +0.47 / pT, i.e. where a
// positive particle reaches the OHCal (tile channelling along the -11.23 deg tilted OHCal tiles is the working hypothesis;
// memory: data-calojet-positive-dphi, macros/v14_plan.md, v15_plan.md).
// Inputs: G4Hits (truth only, the G4HIT nodes are not read) and DST_CALO_CLUSTER (TOWERINFO_CALIB_*, TOWERGEOM_* in the run
// node) of the same segments. No tracking: the truth pion stands in for the track.
// Output: one tree entry per event (tree "pi"): truth pion, calo sums, leading OHCal tower (E, position relative to the pion's
// vertex direction, 3x3 share), and the leading anti-kt R = 0.4 tower jet (as JetReco: retowered EMCal + IHCal + OHCal towers,
// eta from the truth vertex; native towers above 70 / 15 / 25 MeV). Standalone (does not use or need the trackCaloQA library).
//   root -b -q 'Fun4All_singlePionCalo.C(nEvents, "g4hits.list", "calo.list", "out.root")'
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <fastjet/ClusterSequence.hh>
#include <fastjet/PseudoJet.hh>

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libcalo_io.so)
R__LOAD_LIBRARY(libg4detectors_io.so)
R__LOAD_LIBRARY(libphg4hit.so)
R__LOAD_LIBRARY(libfastjet.so)

class SinglePionCalo : public SubsysReco
{
 public:
  explicit SinglePionCalo(const std::string &out)
    : SubsysReco("SinglePionCalo")
    , m_out(out)
  {
  }

  int Init(PHCompositeNode * /*topNode*/) override
  {
    m_file = new TFile(m_out.c_str(), "RECREATE");
    m_t = new TTree("pi", "single pion calo response (Fun4All_singlePionCalo.C)");
    const char *cn[3] = {"EM", "IH", "OH"};
    for (int k = 0; k < 3; k++) m_hTw[k] = new TH1D(Form("h_tw%s", cn[k]), Form("%s tower energy (native granularity), all events;E [GeV];towers", cn[k]), 600, -0.2, 1.0);
    m_t->Branch("pid", &v.pid);
    m_t->Branch("q", &v.q);
    m_t->Branch("p", &v.p);
    m_t->Branch("pt", &v.pt);
    m_t->Branch("eta", &v.eta);
    m_t->Branch("phi", &v.phi);
    m_t->Branch("vz", &v.vz);
    m_t->Branch("eEM", &v.eEM);
    m_t->Branch("eIH", &v.eIH);
    m_t->Branch("eOH", &v.eOH);
    m_t->Branch("eOHlead", &v.eOHlead);
    m_t->Branch("eOH3x3", &v.eOH3x3);
    m_t->Branch("ohDphi", &v.ohDphi);  // phi(lead OHCal tower) - phi(pion at the vertex)
    m_t->Branch("ohDeta", &v.ohDeta);  // eta(lead OHCal tower) - eta(pion), from the nominal vertex
    m_t->Branch("ohLocal", &v.ohLocal);  // position of the bent-track OHCal impact inside the lead tower phi bin, -0.5 .. 0.5
    m_t->Branch("ohImpactDphi", &v.ohImpactDphi);  // expected bend at the OHCal mid radius (charge-signed model, 1.4 T)
    m_t->Branch("eIHlead", &v.eIHlead);
    m_t->Branch("eEMlead", &v.eEMlead);
    m_t->Branch("nJ", &v.nJ);
    m_t->Branch("jPt", &v.jPt);
    m_t->Branch("jEta", &v.jEta);
    m_t->Branch("jPhi", &v.jPhi);
    m_t->Branch("jEmF", &v.jEmF);
    m_t->Branch("jIhF", &v.jIhF);
    m_t->Branch("jOhF", &v.jOhF);
    m_t->Branch("jDphi", &v.jDphi);  // phi(pion at the vertex) - phi(jet): the data observable is phi_trk - phi_jet
    m_t->Branch("jDeta", &v.jDeta);
    return Fun4AllReturnCodes::EVENT_OK;
  }

  int process_event(PHCompositeNode *topNode) override
  {
    v = Vars();
    auto *truth = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
    TowerInfoContainer *tc[3] = {findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC"),
                                 findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN"),
                                 findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT")};
    auto *geoIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    auto *geoOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
    if (!truth || !tc[0] || !tc[1] || !tc[2] || !geoIH || !geoOH)
    {
      if (m_warn++ < 3) std::cout << "SinglePionCalo: missing node (truth " << truth << ", towers " << tc[0] << " " << tc[1] << " " << tc[2] << ", geom " << geoIH << " " << geoOH << ")" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    // the generated pion
    const PHG4Particle *pi = nullptr;
    const auto range = truth->GetPrimaryParticleRange();
    for (auto it = range.first; it != range.second; ++it)
      if (it->second && std::abs(it->second->get_pid()) == 211)
      {
        pi = it->second;
        break;
      }
    if (!pi) return Fun4AllReturnCodes::ABORTEVENT;
    const double px = pi->get_px(), py = pi->get_py(), pz = pi->get_pz();
    v.pid = pi->get_pid();
    v.q = v.pid > 0 ? 1 : -1;
    v.pt = std::hypot(px, py);
    v.p = std::sqrt(v.pt * v.pt + pz * pz);
    v.eta = std::asinh(pz / v.pt);
    v.phi = std::atan2(py, px);
    if (const auto *vx = truth->GetVtx(pi->get_vtx_id())) v.vz = vx->get_z();
    // expected bend of the charged pion at the OHCal mid radius (helix inside the coil, straight line beyond; as trackCaloQA)
    {
      const double B = 1.4, coilR = 1.5, R = 2.25, rho = v.pt / (0.3 * B);
      const double a = std::asin(std::min(1.0, coilR / (2 * rho)));
      const double shift = 2 * a - std::asin(coilR * std::sin(a) / R);
      v.ohImpactDphi = -v.q * shift;  // positive particles bend to smaller phi for Bz > 0; the sign is checked against ohDphi
    }

    // towers on the 24 x 64 HCal grid: EMCal summed in 4 x 4 blocks (as the 0.1 x 0.1 retowering), native towers above threshold
    const double kThr[3] = {0.07, 0.015, 0.025};
    static double g[3][24][64];
    for (auto &a : g)
      for (auto &b : a)
        for (double &x : b) x = 0;
    for (int k = 0; k < 3; k++)
    {
      const int div = k == 0 ? 4 : 1;
      for (unsigned int ch = 0; ch < tc[k]->size(); ch++)
      {
        auto *tw = tc[k]->get_tower_at_channel(ch);
        if (!tw) continue;
        const double e = tw->get_energy();
        m_hTw[k]->Fill(e);
        if (e < kThr[k]) continue;  // above the run-17 sim pedestal-like populations (EM ~700 towers/event at 30-70 MeV, IH < 10, OH < 20 MeV)
        const unsigned int key = tc[k]->encode_key(ch);
        const int ie = tc[k]->getTowerEtaBin(key) / div, ip = tc[k]->getTowerPhiBin(key) / div;
        if (ie < 0 || ie >= 24 || ip < 0 || ip >= 64) continue;
        g[k][ie][ip] += e;
      }
    }
    int lie = -1, lip = -1;
    double lead[3] = {0, 0, 0};
    for (int k = 0; k < 3; k++)
      for (int ie = 0; ie < 24; ie++)
        for (int ip = 0; ip < 64; ip++)
        {
          const double e = g[k][ie][ip];
          if (e > 0) (k == 0 ? v.eEM : (k == 1 ? v.eIH : v.eOH)) += e;
          if (e > lead[k])
          {
            lead[k] = e;
            if (k == 2)
            {
              lie = ie;
              lip = ip;
            }
          }
        }
    v.eEMlead = lead[0];
    v.eIHlead = lead[1];
    v.eOHlead = lead[2];
    auto dphi = [](double a, double b)
    {
      double d = a - b;
      while (d > M_PI) d -= 2 * M_PI;
      while (d < -M_PI) d += 2 * M_PI;
      return d;
    };
    if (lie >= 0)
    {
      for (int a = lie - 1; a <= lie + 1; a++)
      {
        if (a < 0 || a >= 24) continue;
        for (int b = lip - 1; b <= lip + 1; b++) v.eOH3x3 += g[2][a][(b + 64) % 64];
      }
      v.ohDphi = dphi(geoOH->get_phicenter(lip), v.phi);
      v.ohDeta = geoOH->get_etacenter(lie) - v.eta;
      const double w = 2 * M_PI / 64;
      v.ohLocal = dphi(v.phi + v.ohImpactDphi, geoOH->get_phicenter(lip)) / w;
    }

    // anti-kt R = 0.4 on the towers (EM retowered, IH, OH as separate inputs), eta seen from the truth vertex
    const double kR[3] = {1.0, 1.27, 2.25};  // m, as trackCaloQA
    std::vector<fastjet::PseudoJet> in;
    for (int k = 0; k < 3; k++)
      for (int ie = 0; ie < 24; ie++)
        for (int ip = 0; ip < 64; ip++)
        {
          const double e = g[k][ie][ip];
          if (e <= 0) continue;
          const double eta0 = geoIH->get_etacenter(ie), ph = (k == 2 ? geoOH : geoIH)->get_phicenter(ip);
          const double eta = std::asinh(std::sinh(eta0) - v.vz / 100.0 / kR[k]);
          const double et = e / std::cosh(eta);
          fastjet::PseudoJet pj(et * std::cos(ph), et * std::sin(ph), et * std::sinh(eta), e);
          pj.set_user_index(k);
          in.push_back(pj);
        }
    fastjet::ClusterSequence cs(in, fastjet::JetDefinition(fastjet::antikt_algorithm, 0.4));
    auto jets = fastjet::sorted_by_pt(cs.inclusive_jets(1.0));
    v.nJ = jets.size();
    if (!jets.empty())
    {
      const auto &j = jets[0];
      v.jPt = j.pt();
      v.jEta = j.eta();
      v.jPhi = j.phi_std();
      double ek[3] = {0, 0, 0};
      for (const auto &c : j.constituents()) ek[c.user_index()] += c.E();
      const double es = ek[0] + ek[1] + ek[2];
      if (es > 0)
      {
        v.jEmF = ek[0] / es;
        v.jIhF = ek[1] / es;
        v.jOhF = ek[2] / es;
      }
      v.jDphi = dphi(v.phi, v.jPhi);
      v.jDeta = v.eta - v.jEta;
    }
    m_t->Fill();
    return Fun4AllReturnCodes::EVENT_OK;
  }

  int End(PHCompositeNode * /*topNode*/) override
  {
    m_file->cd();
    m_t->Write();
    for (auto *h : m_hTw) h->Write();
    m_file->Close();
    std::cout << "SinglePionCalo: wrote " << m_out << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  struct Vars
  {
    int pid{0}, q{0}, nJ{0};
    float p{0}, pt{0}, eta{0}, phi{0}, vz{0};
    float eEM{0}, eIH{0}, eOH{0}, eOHlead{0}, eOH3x3{0}, ohDphi{NAN}, ohDeta{NAN}, ohLocal{NAN}, ohImpactDphi{NAN}, eIHlead{0}, eEMlead{0};
    float jPt{0}, jEta{NAN}, jPhi{NAN}, jEmF{NAN}, jIhF{NAN}, jOhF{NAN}, jDphi{NAN}, jDeta{NAN};
  } v;
  std::string m_out;
  TFile *m_file{nullptr};
  TTree *m_t{nullptr};
  TH1D *m_hTw[3]{};
  int m_warn{0};
};

void Fun4All_singlePionCalo(const int nEvents = 100, const std::string &g4List = "g4hits.list", const std::string &caloList = "calo.list",
                            const std::string &out = "singlePionCalo.root")
{
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  recoConsts::instance()->set_IntFlag("RUNNUMBER", 17);

  // truth only from the G4Hits files
  auto *inG4 = new Fun4AllDstInputManager("G4In");
  inG4->AddListFile(g4List);
  for (const char *b : {"DST#MVTX#G4HIT_MVTX", "DST#INTT#G4HIT_INTT", "DST#TPC#G4HIT_TPC", "DST#MICROMEGAS#G4HIT_MICROMEGAS", "DST#BBC#G4HIT_BBC", "DST#CEMC#G4HIT_CEMC",
                        "DST#HCALIN#G4HIT_HCALIN", "DST#HCALOUT#G4HIT_HCALOUT", "DST#EPD#G4HIT_EPD", "DST#G4HIT_BH_1"})
    inG4->BranchSelect(b, 0);
  se->registerInputManager(inG4);

  // calibrated towers (and the tower geometry in the run node)
  auto *inCalo = new Fun4AllDstInputManager("CaloIn");
  inCalo->AddListFile(caloList);
  for (const char *b : {"DST#CEMC#TOWER_SIM_CEMC", "DST#CEMC#TOWERINFO_SIM_CEMC", "DST#CEMC#TOWER_RAW_CEMC", "DST#CEMC#TOWERINFO_RAW_CEMC", "DST#CEMC#TOWER_CALIB_CEMC",
                        "DST#CEMC#CLUSTER_CEMC", "DST#CEMC#CLUSTER_POS_COR_CEMC", "DST#HCALIN#TOWER_SIM_HCALIN", "DST#HCALIN#TOWERINFO_SIM_HCALIN", "DST#HCALIN#TOWER_RAW_HCALIN",
                        "DST#HCALIN#TOWERINFO_RAW_HCALIN", "DST#HCALIN#TOWER_CALIB_HCALIN", "DST#HCALIN#CLUSTER_HCALIN", "DST#HCALOUT#TOWER_SIM_HCALOUT",
                        "DST#HCALOUT#TOWERINFO_SIM_HCALOUT", "DST#HCALOUT#TOWER_RAW_HCALOUT", "DST#HCALOUT#TOWERINFO_RAW_HCALOUT", "DST#HCALOUT#TOWER_CALIB_HCALOUT",
                        "DST#HCALOUT#CLUSTER_HCALOUT"})
    inCalo->BranchSelect(b, 0);
  se->registerInputManager(inCalo);

  se->registerSubsystem(new SinglePionCalo(out));
  se->run(nEvents);
  se->End();
  delete se;
  gSystem->Exit(0);
}
