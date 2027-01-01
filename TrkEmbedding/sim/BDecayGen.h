// [emb-b] single-B generator: one B meson per event, decayed by PYTHIA8 with its decay table, keeping only decays whose
// chain contains the D of the mode (rejection: the B is decayed again until it does). Mode from env SIMDMODE:
//   b0dp : B0 / B0bar (50/50) -> D+- X, D+- forced to K-+ pi+- pi+-      (species B0_Dplus)
//   bpd0 : B+ / B-   (50/50) -> D0 / D0bar X, D0 forced to K-+ pi+-    (species Bplus_D0)
// The B: pT flat in [ptmin, ptmax], y flat in |y| < ymax, phi uniform, at the target vertex (data vertex list as
//   DDecayGen3.h); proper decay time exponential with the PYTHIA c*tau0 (B0 455, B+ 491 um). PYTHIA decays every particle
//   with c*tau0 <= 1 mm (B, D, D*, tau, pi0, ...; K0 -> K_S0 / K_L0 at once), as the PYTHIA cards of the package; K_S0,
//   hyperons, charged pions and kaons are left to Geant4. Every final-state particle except neutrinos becomes a Geant4
//   primary at its production point. B0 - B0bar mixing by hand with PYTHIA's x_d (ParticleDecays:xBdMix = 0.776): PYTHIA
//   does not oscillate a B put into the record with ProcessLevel:all = off.
// Side file (layout of DDecayGen3.h / PyCharmTruth.h for the D, read by effD2.C) + 9 columns of the B:
//   iev pid_D ok x0 y0 z0 Px Py Pz (D) xd yd zd (D decay point) t_ps (D) Lxy (D decay point from x0) eta y (D)
//   K(pid px py pz) pi(...) pi(... or 0 0 0 0)  0 0  pid_B PxB PyB PzB xb yb zb (B decay point) tB_ps LxyB
//   (pid_B = flavour at production; after mixing the decaying B is its antiparticle)
//   If the chain has several such D, the side file has the one with the highest pT (its other D are counted in End).
#ifndef BDECAYGEN_H
#define BDECAYGEN_H
R__LOAD_LIBRARY(libpythia8.so)
#include <Pythia8/Pythia.h>
#include <fun4all/SubsysReco.h>
#include <g4main/PHG4InEvent.h>
#include <g4main/PHG4Particlev1.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <TRandom3.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <tuple>
#include <vector>
class BDecayGen : public SubsysReco
{
 public:
  BDecayGen(const std::string& vtxf, const std::string& sidef, double ptmin, double ptmax, double ymax, int seed)
    : SubsysReco("BDecayGen")
    , m_ptmin(ptmin)
    , m_ptmax(ptmax)
    , m_ymax(ymax)
    , m_rnd(seed)
    , m_side(sidef)
  {
    if (!vtxf.empty())
    {
      std::ifstream in(vtxf);
      int i, s, nt, ok;
      double x, y, z;
      while (in >> i >> s >> x >> y >> z >> nt >> ok) m_v.push_back({x, y, z, (double) ok});
    }
    m_mode = getenv("SIMDMODE") ? getenv("SIMDMODE") : "";
    if (m_mode == "b0dp")
    {
      m_bid = 511;
      m_did = 411;
    }
    else if (m_mode == "bpd0")
    {
      m_bid = 521;
      m_did = 421;
    }
    else
    {
      std::cout << "BDECAYGEN unknown SIMDMODE " << m_mode << std::endl;
      exit(1);
    }
    m_py.reset(new Pythia8::Pythia(std::string(getenv("PYTHIA8")) + "/xmldoc", false));
    std::vector<std::string> cmd = {"ProcessLevel:all = off", "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 1.0",
                                    "311:tau0 = 0", "Next:numberCount = 0", "Print:quiet = on", "Random:setSeed = on",
                                    "Random:seed = " + std::to_string(1 + std::abs(seed) % 900000000)};
    if (m_did == 411)
    {
      cmd.push_back("411:onMode = off");
      cmd.push_back("411:onIfMatch = 321 211 211");
    }
    else
    {
      cmd.push_back("421:onMode = off");
      cmd.push_back("421:onIfMatch = 321 211");
    }
    for (auto& c : cmd) m_py->readString(c);
    m_py->init();
    m_xd = m_py->settings.parm("ParticleDecays:xBdMix");
    std::cout << "BDECAYGEN mode " << m_mode << " B " << m_bid << " (m " << m_py->particleData.m0(m_bid) << ", c*tau "
              << m_py->particleData.tau0(m_bid) * 1e3 << " um) -> D " << m_did << " X, D forced to "
              << (m_did == 411 ? "K pi pi" : "K pi") << " | B pT " << ptmin << "-" << ptmax << " |y|<" << ymax
              << ", targets " << m_v.size() << ", side file " << sidef << std::endl;
  }
  int InitRun(PHCompositeNode* top) override
  {
    PHNodeIterator iter(top);
    auto* dst = dynamic_cast<PHCompositeNode*>(iter.findFirst("PHCompositeNode", "DST"));
    m_in = findNode::getClass<PHG4InEvent>(top, "PHG4INEVENT");
    if (!m_in)
    {
      m_in = new PHG4InEvent();
      dst->addNode(new PHIODataNode<PHObject>(m_in, "PHG4INEVENT", "PHObject"));
    }
    return 0;
  }
  int process_event(PHCompositeNode*) override
  {
    double x0 = -0.068 + m_rnd.Gaus(0, 0.002), y0 = 0.134 + m_rnd.Gaus(0, 0.002), z0 = -0.7 + m_rnd.Gaus(0, 7.0);
    int ok = 0;
    if (m_i < m_v.size() && m_v[m_i][3] > 0)
    {
      x0 = m_v[m_i][0];
      y0 = m_v[m_i][1];
      z0 = m_v[m_i][2];
      ok = 1;
      m_nset++;
    }
    const int q = m_rnd.Uniform() < 0.5 ? 1 : -1, bid = m_bid * q;
    const double m = m_py->particleData.m0(bid), pt = m_rnd.Uniform(m_ptmin, m_ptmax), y = m_rnd.Uniform(-m_ymax, m_ymax),
                 phi = m_rnd.Uniform(-M_PI, M_PI), mt = std::sqrt(m * m + pt * pt);
    const Pythia8::Vec4 pb(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));
    Pythia8::Event& ev = m_py->event;
    int sel = -1, nd = 0, tries = 0;
    bool mixed = false;
    while (sel < 0 && tries < 10000)
    {
      tries++;
      ev.reset();
      // B0 - B0bar mixing by hand (PYTHIA does not oscillate a B put into the record with ProcessLevel:all = off):
      //   decay time t from exp(-t/tau0), flavour flipped with probability sin^2(x_d t / 2 tau0), x_d = ParticleDecays:xBdMix
      const double t = m_py->particleData.tau0(bid) * m_py->rndm.exp();
      const bool flip = m_bid == 511 && m_rnd.Uniform() < std::pow(std::sin(0.5 * m_xd * t / m_py->particleData.tau0(bid)), 2);
      const int ib = ev.append(flip ? -bid : bid, 1, 0, 0, pb, m);
      ev[ib].tau(t);
      mixed = flip;
      if (!m_py->next()) continue;
      nd = 0;
      for (int j = 0; j < ev.size(); j++)
        if (std::abs(ev[j].id()) == m_did)
        {
          nd++;
          if (sel < 0 || ev[j].pT() > ev[sel].pT()) sel = j;
        }
    }
    m_tries += tries;
    if (sel < 0)
    {
      std::cout << "BDECAYGEN no D " << m_did << " in 10000 decays of B " << bid << std::endl;
      exit(1);
    }
    m_nd += nd;
    m_multi += nd > 1;
    // Geant4 primaries: final-state particles (no neutrinos) at their production points (PYTHIA mm -> cm)
    std::map<std::tuple<long, long, long>, int> vtx;
    int np = 0;
    for (int j = 0; j < ev.size(); j++)
    {
      const Pythia8::Particle& p = ev[j];
      if (!p.isFinal()) continue;
      const int a = std::abs(p.id());
      if (a == 12 || a == 14 || a == 16) continue;
      const double vx = x0 + p.xProd() * 0.1, vy = y0 + p.yProd() * 0.1, vz = z0 + p.zProd() * 0.1;
      const auto key = std::make_tuple(std::lround(vx * 1e7), std::lround(vy * 1e7), std::lround(vz * 1e7));
      auto it = vtx.find(key);
      if (it == vtx.end()) it = vtx.emplace(key, m_in->AddVtx(vx, vy, vz, 0.)).first;
      auto* g = new PHG4Particlev1();
      g->set_pid(p.id());
      g->set_px(p.px());
      g->set_py(p.py());
      g->set_pz(p.pz());
      g->set_e(p.e());
      m_in->AddParticle(it->second, g);
      np++;
    }
    m_np += np;
    // side file: the D and its K pi (pi), then the B
    const Pythia8::Particle& D = ev[sel];
    const double xd = x0 + D.xDec() * 0.1, yd = y0 + D.yDec() * 0.1, zd = z0 + D.zDec() * 0.1;
    const Pythia8::Particle& Bd = ev[1];  // the decaying B (flavour after mixing)
    const double xb = x0 + Bd.xDec() * 0.1, yb = y0 + Bd.yDec() * 0.1, zb = z0 + Bd.zDec() * 0.1;
    std::vector<int> dl = D.daughterList();
    std::sort(dl.begin(), dl.end(), [&](int a, int b) { return (std::abs(ev[a].id()) == 321) > (std::abs(ev[b].id()) == 321); });
    m_side << m_i << " " << D.id() << " " << ok << " " << x0 << " " << y0 << " " << z0 << " " << D.px() << " " << D.py() << " "
           << D.pz() << " " << xd << " " << yd << " " << zd << " " << D.tau() / 0.299792458 << " " << std::hypot(xd - x0, yd - y0)
           << " " << D.eta() << " " << D.y();
    for (size_t k = 0; k < 3; k++)
    {
      if (k >= dl.size())
      {
        m_side << "  0 0 0 0";
        continue;
      }
      const Pythia8::Particle& d = ev[dl[k]];
      m_side << "  " << d.id() << " " << d.px() << " " << d.py() << " " << d.pz();
    }
    const double Lb = std::sqrt(Bd.xDec() * Bd.xDec() + Bd.yDec() * Bd.yDec() + Bd.zDec() * Bd.zDec()),
                 tb = Lb * m / pb.pAbs();  // proper decay time of the B (mm/c) from its decay point (production at 0)
    m_side << "  0 0  " << bid << " " << Bd.px() << " " << Bd.py() << " " << Bd.pz() << " " << xb << " " << yb << " " << zb
           << " " << tb / 0.299792458 << " " << std::hypot(xb - x0, yb - y0) << "\n";
    m_mix += mixed;
    m_lxyd += std::hypot(xd - x0, yd - y0);
    m_lxyb += std::hypot(xb - x0, yb - y0);
    Pythia8::Vec4 s;
    for (int j : dl) s += ev[j].p();
    m_dm = std::max(m_dm, std::fabs(s.mCalc() - D.m()));
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_side.close();
    std::cout << "BDECAYGEN events " << m_i << " placed at data vertex " << m_nset << " | decays per accepted B "
              << (m_i ? double(m_tries) / m_i : 0.) << " (fraction with the D " << (m_tries ? double(m_i) / m_tries : 0.)
              << ") | D per event " << (m_i ? double(m_nd) / m_i : 0.) << ", events with >= 2 " << m_multi
              << " | B mixed " << m_mix << " | Geant4 primaries per event " << (m_i ? double(m_np) / m_i : 0.)
              << " | mean L_xy D " << (m_i ? m_lxyd / m_i * 1e4 : 0.) << " um, B " << (m_i ? m_lxyb / m_i * 1e4 : 0.)
              << " um | closure max |m(daughters) - m_D| " << m_dm * 1e6 << " keV" << std::endl;
    return 0;
  }

 private:
  double m_ptmin, m_ptmax, m_ymax;
  TRandom3 m_rnd;
  std::ofstream m_side;
  std::vector<std::array<double, 4>> m_v;
  std::string m_mode;
  int m_bid = 0, m_did = 0;
  std::unique_ptr<Pythia8::Pythia> m_py;
  PHG4InEvent* m_in = nullptr;
  unsigned int m_i = 0;
  int m_nset = 0, m_multi = 0, m_mix = 0;
  long m_tries = 0, m_nd = 0, m_np = 0;
  double m_lxyd = 0, m_lxyb = 0, m_dm = 0, m_xd = 0;
};
#endif
