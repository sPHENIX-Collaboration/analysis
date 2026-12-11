// Fun4All_singlePionTile.C: hit-level version of Fun4All_singlePionCalo.C (tile-channelling test, singlePion v2).
// Adds the OHCal scintillator G4 hits (G4HIT_HCALOUT: one hit per track per tile crossing, tile = (row 0-319, ieta 0-23),
// tower iphi = row / 5) and asks whether big lead OHCal towers come from the primary pion running along one tile.
// Per event (tree "tile"): the variables of Fun4All_singlePionCalo.C plus light (G4 light_yield) sums: OHCal total and from
// the primary; lead tower (from the calibrated towers) light, primary share, brightest tile, number of lit tiles; the primary's
// scintillator path (total, longest single tile, tiles crossed) and its direction relative to radial at OHCal entry.
//
// Original header (Fun4All_singlePionCalo.C):
// Fun4All_singlePionCalo.C: calorimeter response of single pi+ / pi- (MDC2 run 17, p 0.1-10 GeV, full G4 detector) for the
// charge asymmetry seen in data calo jets: positive tracks of ~1 GeV peak at phi_trk - phi_jet ~ +0.47 / pT, i.e. where a
// positive particle reaches the OHCal (tile channelling along the -11.23 deg tilted OHCal tiles is the working hypothesis;
// memory: data-calojet-positive-dphi, macros/v14_plan.md, v15_plan.md).
// Inputs: G4Hits (truth only, the G4HIT nodes are not read) and DST_CALO_CLUSTER (TOWERINFO_CALIB_*, TOWERGEOM_* in the run
// node) of the same segments. No tracking: the truth pion stands in for the track.
// Output: one tree entry per event (tree "pi"): truth pion, calo sums, leading OHCal tower (E, position relative to the pion's
// vertex direction, 3x3 share), and the leading anti-kt R = 0.4 tower jet (as JetReco: retowered EMCal + IHCal + OHCal towers,
// eta from the truth vertex; native towers above 70 / 15 / 25 MeV). Standalone (does not use or need the trackCaloQA library).
//   root -b -q 'Fun4All_singlePionTile.C(nEvents, "g4hits.list", "calo.list", "out.root")'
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
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4HitDefs.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <fastjet/ClusterSequence.hh>
#include <fastjet/PseudoJet.hh>

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include <cmath>
#include <map>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libcalo_io.so)
R__LOAD_LIBRARY(libg4detectors_io.so)
R__LOAD_LIBRARY(libphg4hit.so)
R__LOAD_LIBRARY(libfastjet.so)

class SinglePionTile : public SubsysReco
{
 public:
  explicit SinglePionTile(const std::string &out)
    : SubsysReco("SinglePionTile")
    , m_out(out)
  {
  }

  int Init(PHCompositeNode * /*topNode*/) override
  {
    m_file = new TFile(m_out.c_str(), "RECREATE");
    m_t = new TTree("tile", "single pion OHCal tile-level response (Fun4All_singlePionTile.C)");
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
    // hit level (G4 light_yield, arbitrary units: compare ratios only)
    m_t->Branch("leadIeta", &v.leadIeta);
    m_t->Branch("leadIphi", &v.leadIphi);
    m_t->Branch("lyTot", &v.lyTot);                // all OHCal scintillator light
    m_t->Branch("lyPrim", &v.lyPrim);              // ... from the primary pion's own hits
    m_t->Branch("lyLead", &v.lyLead);              // light in the lead tower (5 tiles in phi x 1 in eta)
    m_t->Branch("lyLeadPrim", &v.lyLeadPrim);      // ... from the primary
    m_t->Branch("lyMaxTile", &v.lyMaxTile);        // brightest tile in the lead tower
    m_t->Branch("lyMaxTilePrim", &v.lyMaxTilePrim);  // ... from the primary
    m_t->Branch("nTileLead", &v.nTileLead);        // tiles in the lead tower with > 5% of its light
    m_t->Branch("primLenTot", &v.primLenTot);      // primary path in OHCal scintillator [cm]
    m_t->Branch("primLenMax", &v.primLenMax);      // longest primary path in one tile [cm]
    m_t->Branch("primLenMaxTile", &v.primLenMaxTile);  // primary path in the brightest lead-tower tile [cm]
    m_t->Branch("primNTile", &v.primNTile);        // tiles crossed by the primary
    m_t->Branch("primPsi", &v.primPsi);            // direction of the primary (xy) relative to radial at its first OHCal hit [deg], + = towards +phi
    m_t->Branch("primRin", &v.primRin);            // radius of that hit [cm]
    m_t->Branch("primRmax", &v.primRmax);          // largest radius reached by primary hits [cm]
    m_t->Branch("longPsi", &v.longPsi);            // direction relative to radial inside the primary's longest tile [deg]
    m_t->Branch("longR", &v.longR);                // mean radius of that tile segment [cm]
    // the track giving the most light in the brightest lead-tower tile (primary or secondary)
    m_t->Branch("domShare", &v.domShare);  // its share of that tile's light
    m_t->Branch("domLen", &v.domLen);      // its path in that tile [cm]
    m_t->Branch("domPsi", &v.domPsi);      // its direction relative to radial in that tile [deg] (longest segment)
    m_t->Branch("domR", &v.domR);          // mean radius of that segment [cm]
    m_t->Branch("domPid", &v.domPid);      // its PDG id (0 if not in the truth container)
    m_t->Branch("domP", &v.domP);          // its momentum at creation [GeV]
    m_t->Branch("domPrim", &v.domPrim);    // 1 if it is the primary pion
    m_t->Branch("leadMaxLen", &v.leadMaxLen);  // longest single-track path in any tile of the lead tower [cm]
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
      if (m_warn++ < 3) std::cout << "SinglePionTile: missing node (truth " << truth << ", towers " << tc[0] << " " << tc[1] << " " << tc[2] << ", geom " << geoIH << " " << geoOH << ")" << std::endl;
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
    hitLevel(topNode, truth, pi->get_track_id(), lie, lip);
    m_t->Fill();
    return Fun4AllReturnCodes::EVENT_OK;
  }

  int End(PHCompositeNode * /*topNode*/) override
  {
    m_file->cd();
    m_t->Write();
    for (auto *h : m_hTw) h->Write();
    m_file->Close();
    std::cout << "SinglePionTile: wrote " << m_out << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  static double psiDeg(double x0, double y0, double x1, double y1)
  {
    // angle of the step direction relative to the radial direction at its midpoint, + = rotated towards +phi
    const double xm = 0.5 * (x0 + x1), ym = 0.5 * (y0 + y1), dx = x1 - x0, dy = y1 - y0;
    const double rr = std::hypot(xm, ym), dd = std::hypot(dx, dy);
    if (rr <= 0 || dd <= 0) return NAN;
    const double c = (xm * dx + ym * dy) / (rr * dd), s = (xm * dy - ym * dx) / (rr * dd);
    return std::atan2(s, c) * 180 / M_PI;
  }

  struct TrkTile
  {
    double ly{0}, len{0}, segLen{0}, psi{NAN}, r{NAN};
  };

  void hitLevel(PHCompositeNode *topNode, PHG4TruthInfoContainer *truth, int primId, int lie, int lip)
  {
    auto *hits = findNode::getClass<PHG4HitContainer>(topNode, "G4HIT_HCALOUT");
    if (!hits)
    {
      if (m_warn++ < 3) std::cout << "SinglePionTile: no G4HIT_HCALOUT" << std::endl;
      return;
    }
    v.leadIeta = lie;
    v.leadIphi = lip;
    std::map<int, double> tileLy, tileLyPrim, tileLen;  // key = row * 24 + ieta
    std::map<std::pair<int, int>, TrkTile> tt;          // (tile key, track id)
    double firstT = 1e9, longLen = 0;
    for (auto it = hits->getHits().first; it != hits->getHits().second; ++it)
    {
      const PHG4Hit *h = it->second;
      const int row = static_cast<int>(it->first >> PHG4HitDefs::hit_idbits), ie = h->get_scint_id();  // the row is the container layer (in the key), not stored in the hit
      if (row < 0 || row >= 320 || ie < 0 || ie >= 24) continue;
      const int key = row * 24 + ie;
      const double ly = h->get_light_yield();
      const bool prim = h->get_trkid() == primId;
      v.lyTot += ly;
      tileLy[key] += ly;
      {
        const double len = std::sqrt(std::pow(h->get_x(1) - h->get_x(0), 2) + std::pow(h->get_y(1) - h->get_y(0), 2) + std::pow(h->get_z(1) - h->get_z(0), 2));
        TrkTile &x = tt[{key, h->get_trkid()}];
        x.ly += ly;
        x.len += len;
        if (len > x.segLen)
        {
          x.segLen = len;
          x.psi = psiDeg(h->get_x(0), h->get_y(0), h->get_x(1), h->get_y(1));
          x.r = 0.5 * (std::hypot(h->get_x(0), h->get_y(0)) + std::hypot(h->get_x(1), h->get_y(1)));
        }
      }
      if (!prim) continue;
      v.lyPrim += ly;
      tileLyPrim[key] += ly;
      const double len = std::sqrt(std::pow(h->get_x(1) - h->get_x(0), 2) + std::pow(h->get_y(1) - h->get_y(0), 2) + std::pow(h->get_z(1) - h->get_z(0), 2));
      tileLen[key] += len;
      v.primLenTot += len;
      v.primRmax = std::max<float>(v.primRmax, std::max(std::hypot(h->get_x(0), h->get_y(0)), std::hypot(h->get_x(1), h->get_y(1))));
      if (h->get_t(0) < firstT && len > 0)
      {
        firstT = h->get_t(0);
        v.primPsi = psiDeg(h->get_x(0), h->get_y(0), h->get_x(1), h->get_y(1));
        v.primRin = std::hypot(h->get_x(0), h->get_y(0));
      }
      if (len > longLen)
      {
        longLen = len;
        v.longPsi = psiDeg(h->get_x(0), h->get_y(0), h->get_x(1), h->get_y(1));
        v.longR = 0.5 * (std::hypot(h->get_x(0), h->get_y(0)) + std::hypot(h->get_x(1), h->get_y(1)));
      }
    }
    v.primNTile = tileLen.size();
    for (auto &kv : tileLen) v.primLenMax = std::max<float>(v.primLenMax, kv.second);
    if (lie < 0) return;
    int maxKey = -1;
    for (auto &kv : tileLy)
    {
      const int row = kv.first / 24, ie = kv.first % 24;
      if (ie != lie || row / 5 != lip) continue;
      v.lyLead += kv.second;
      v.lyLeadPrim += tileLyPrim.count(kv.first) ? tileLyPrim[kv.first] : 0;
      if (kv.second > v.lyMaxTile)
      {
        v.lyMaxTile = kv.second;
        maxKey = kv.first;
      }
    }
    if (maxKey >= 0)
    {
      v.lyMaxTilePrim = tileLyPrim.count(maxKey) ? tileLyPrim[maxKey] : 0;
      v.primLenMaxTile = tileLen.count(maxKey) ? tileLen[maxKey] : 0;
    }
    for (auto &kv : tileLy)
    {
      const int row = kv.first / 24, ie = kv.first % 24;
      if (ie == lie && row / 5 == lip && kv.second > 0.05 * v.lyLead) v.nTileLead++;
    }
    int domId = 0;
    double domLy = -1;
    for (auto &kv : tt)
    {
      const int key = kv.first.first, row = key / 24, ie = key % 24;
      if (ie == lie && row / 5 == lip) v.leadMaxLen = std::max<float>(v.leadMaxLen, kv.second.len);
      if (key != maxKey || kv.second.ly <= domLy) continue;
      domLy = kv.second.ly;
      domId = kv.first.second;
      v.domShare = v.lyMaxTile > 0 ? kv.second.ly / v.lyMaxTile : 0;
      v.domLen = kv.second.len;
      v.domPsi = kv.second.psi;
      v.domR = kv.second.r;
    }
    if (domLy >= 0)
    {
      v.domPrim = domId == primId;
      if (const PHG4Particle *d = truth->GetParticle(domId))
      {
        v.domPid = d->get_pid();
        v.domP = std::sqrt(d->get_px() * d->get_px() + d->get_py() * d->get_py() + d->get_pz() * d->get_pz());
      }
    }
  }

  struct Vars
  {
    int pid{0}, q{0}, nJ{0};
    float p{0}, pt{0}, eta{0}, phi{0}, vz{0};
    float eEM{0}, eIH{0}, eOH{0}, eOHlead{0}, eOH3x3{0}, ohDphi{NAN}, ohDeta{NAN}, ohLocal{NAN}, ohImpactDphi{NAN}, eIHlead{0}, eEMlead{0};
    float jPt{0}, jEta{NAN}, jPhi{NAN}, jEmF{NAN}, jIhF{NAN}, jOhF{NAN}, jDphi{NAN}, jDeta{NAN};
    int leadIeta{-1}, leadIphi{-1}, nTileLead{0}, primNTile{0};
    float lyTot{0}, lyPrim{0}, lyLead{0}, lyLeadPrim{0}, lyMaxTile{0}, lyMaxTilePrim{0};
    float primLenTot{0}, primLenMax{0}, primLenMaxTile{0}, primPsi{NAN}, primRin{NAN}, primRmax{0}, longPsi{NAN}, longR{NAN};
    float domShare{0}, domLen{0}, domPsi{NAN}, domR{NAN}, domP{0}, leadMaxLen{0};
    int domPid{0}, domPrim{0};
  } v;
  std::string m_out;
  TFile *m_file{nullptr};
  TTree *m_t{nullptr};
  TH1D *m_hTw[3]{};
  int m_warn{0};
};

void Fun4All_singlePionTile(const int nEvents = 100, const std::string &g4List = "g4hits.list", const std::string &caloList = "calo.list",
                            const std::string &out = "singlePionTile.root")
{
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  recoConsts::instance()->set_IntFlag("RUNNUMBER", 17);

  // truth and the OHCal scintillator hits from the G4Hits files
  auto *inG4 = new Fun4AllDstInputManager("G4In");
  inG4->AddListFile(g4List);
  for (const char *b : {"DST#MVTX#G4HIT_MVTX", "DST#INTT#G4HIT_INTT", "DST#TPC#G4HIT_TPC", "DST#MICROMEGAS#G4HIT_MICROMEGAS", "DST#BBC#G4HIT_BBC", "DST#CEMC#G4HIT_CEMC",
                        "DST#HCALIN#G4HIT_HCALIN", "DST#EPD#G4HIT_EPD", "DST#G4HIT_BH_1"})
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

  se->registerSubsystem(new SinglePionTile(out));
  se->run(nEvents);
  se->End();
  delete se;
  gSystem->Exit(0);
}
