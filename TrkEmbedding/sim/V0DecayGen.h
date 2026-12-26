// [pkg 20261209] species pi+-, K+-, p, pbar: one Geant4 primary at the vertex (no forced decay; Geant4 decays pi/K in
// flight), same side-file format (decay vertex = production vertex, no daughters: zeros). Rapidity range [SIMYMIN,
// SIMYMAX].
// [emb-v2l] pass-1 generator: one V0 per event decayed by hand into the charged channel with the decay point drawn from
// the exponential decay-time distribution TRUNCATED at L_xy <= LXYMAX (L_xy = pT/m * c*t depends only on pT and t, so
// the truncation probability is P(pT) = 1 - exp(-LXYMAX*m/(pT*c*tau)), known analytically). The two daughters are
// Geant4 primaries at the decay point (the V0 itself is not tracked). The V0 sits at the data-event vertex of the
// target list (same file format and logic as VtxSetter.h; beam spot if no target). pT flat in [ptmin, ptmax], rapidity
// y flat in [-ymax, ymax] (env SIMYMAX, default 1.1), phi uniform; isotropic two-body decay.
// Truth side file (one line per event, in event order = sim DST entry):
//   iev pid ok x0 y0 z0 px py pz xd yd zd tau_ps lxy ptrunc  pid1 px1 py1 pz1  pid2 px2 py2 pz2
#include <g4main/PHG4InEvent.h>
#include <g4main/PHG4Particlev1.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <fstream>
#include <array>
class V0DecayGen : public SubsysReco
{
 public:
  V0DecayGen(int pid, const std::string& vtxf, const std::string& sidef, double ptmin, double ptmax, double lxymax,
             int seed)
    : SubsysReco("V0DecayGen")
    , m_pid(pid)
    , m_ptmin(ptmin)
    , m_ptmax(ptmax)
    , m_lxy(lxymax)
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
    m_ymax = getenv("SIMYMAX") ? atof(getenv("SIMYMAX")) : 1.1;
    m_ymin = getenv("SIMYMIN") ? atof(getenv("SIMYMIN")) : -m_ymax;
    const int a = abs(pid);
    m_single = (a == 211 || a == 321 || a == 2212);
    if (!m_single && a != 310 && a != 3122)
    {
      std::cout << "V0DECAYGEN unknown pid " << pid << std::endl;
      gSystem->Exit(1);
    }
    m_m = a == 211 ? 0.13957039 : a == 321 ? 0.493677 : a == 2212 ? 0.93827209 : a == 310 ? 0.497611 : 1.115683;
    m_ctau = a == 310 ? 2.6844 : 7.89;  // GeV, cm (PDG)
    std::cout << "V0DECAYGEN pid " << pid << " pT " << ptmin << "-" << ptmax << " y " << m_ymin << ".." << m_ymax
              << " (flat in y), "
              << (m_single ? std::string("single Geant4 primary")
                           : "hand decay, L_xy <= " + std::to_string(lxymax) + " cm")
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
    const double pt = m_rnd.Uniform(m_ptmin, m_ptmax), y = m_rnd.Uniform(m_ymin, m_ymax),
                 phi = m_rnd.Uniform(-M_PI, M_PI);
    const double mt = std::sqrt(m_m * m_m + pt * pt);
    TLorentzVector V(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));
    if (m_single)
    {  // charged particle: one primary at the vertex
      const int vid = m_in->AddVtx(x0, y0, z0, 0.);
      auto* p = new PHG4Particlev1();
      p->set_pid(m_pid);
      p->set_px(V.Px());
      p->set_py(V.Py());
      p->set_pz(V.Pz());
      p->set_e(V.E());
      m_in->AddParticle(vid, p);
      m_side << m_i << " " << m_pid << " " << ok << " " << x0 << " " << y0 << " " << z0 << " " << V.Px() << " "
             << V.Py() << " " << V.Pz() << " " << x0 << " " << y0 << " " << z0 << " 0 0 1  0 0 0 0  0 0 0 0\n";
      m_i++;
      return 0;
    }
    // decay length c*t truncated so that L_xy = pt/m * ct <= m_lxy
    const double ctmax = m_lxy * m_m / pt, ptr = 1 - std::exp(-ctmax / m_ctau),
                 ct = -m_ctau * std::log(1 - m_rnd.Uniform() * ptr);
    const TVector3 dir = V.Vect().Unit();
    const double L = ct * V.P() / m_m;
    const double xd = x0 + L * dir.X(), yd = y0 + L * dir.Y(), zd = z0 + L * dir.Z();
    // isotropic two-body decay in the rest frame, charged channel
    int p1, p2;
    double m1, m2;
    const double mpi = 0.13957039, mp = 0.93827209;
    if (m_pid == 310)
    {
      p1 = 211;
      p2 = -211;
      m1 = m2 = mpi;
    }
    else if (m_pid == 3122)
    {
      p1 = 2212;
      p2 = -211;
      m1 = mp;
      m2 = mpi;
    }
    else
    {
      p1 = -2212;
      p2 = 211;
      m1 = mp;
      m2 = mpi;
    }
    const double M = m_m, q = std::sqrt((M * M - (m1 + m2) * (m1 + m2)) * (M * M - (m1 - m2) * (m1 - m2))) / (2 * M);
    const double ct2 = m_rnd.Uniform(-1, 1), st = std::sqrt(1 - ct2 * ct2), ph = m_rnd.Uniform(-M_PI, M_PI);
    TLorentzVector d1(q * st * std::cos(ph), q * st * std::sin(ph), q * ct2, std::hypot(q, m1)),
        d2(-d1.Px(), -d1.Py(), -d1.Pz(), std::hypot(q, m2));
    const TVector3 b = V.BoostVector();
    d1.Boost(b);
    d2.Boost(b);
    const int vid = m_in->AddVtx(xd, yd, zd, 0.);
    for (auto [pid, d] : {std::pair<int, TLorentzVector>{p1, d1}, std::pair<int, TLorentzVector>{p2, d2}})
    {
      auto* p = new PHG4Particlev1();
      p->set_pid(pid);
      p->set_px(d.Px());
      p->set_py(d.Py());
      p->set_pz(d.Pz());
      p->set_e(d.E());
      m_in->AddParticle(vid, p);
    }
    m_side << m_i << " " << m_pid << " " << ok << " " << x0 << " " << y0 << " " << z0 << " " << V.Px() << " " << V.Py()
           << " " << V.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
           << std::hypot(xd - x0, yd - y0) << " " << ptr << "  " << p1 << " " << d1.Px() << " " << d1.Py() << " "
           << d1.Pz() << "  " << p2 << " " << d2.Px() << " " << d2.Py() << " " << d2.Pz() << "\n";
    m_lxysum += std::hypot(xd - x0, yd - y0);
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_side.close();
    std::cout << "V0DECAYGEN events " << m_i << " placed at data vertex " << m_nset << " mean L_xy "
              << (m_i ? m_lxysum / m_i : 0) << " cm" << std::endl;
    return 0;
  }

 private:
  int m_pid;
  bool m_single = false;
  double m_ptmin, m_ptmax, m_lxy, m_ymax = 1.1, m_ymin = -1.1, m_m = 0, m_ctau = 0;
  TRandom3 m_rnd;
  std::ofstream m_side;
  std::vector<std::array<double, 4>> m_v;
  PHG4InEvent* m_in = nullptr;
  unsigned int m_i = 0;
  int m_nset = 0;
  double m_lxysum = 0;
};
