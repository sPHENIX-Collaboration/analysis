// [emb-charm] open-charm decay generator of the heavy-flavour embedding chain (HeavyFlavor/pp/code/emb6/DDecayGen3.h),
//   unchanged.
// Species of emb.cfg -> mode: Dplus dplus, D0 d0, Ds ds, Dplus_phipi dpphi, Lc lc, Dstar dstar (job_emb.sh).
// [emb-b] The B species (B0_Dplus b0dp, Bplus_D0 bpd0) use sim/BDecayGen.h instead.
// [hf-emb6] DDecayGen3 = DDecayGen2 + modes (env SIMDMODE):
//   dplus : D+- -> K-+ pi+- pi+-   3-body phase space (as DDecayGen.h)        m 1.86966, c*tau 311.8 um
//   lc    : Lambda_c+- -> p K- pi+ (c.c.), 3-body phase space (non-resonant)   m 2.28646, c*tau 60.7 um
//   dstar : D*+- -> D0 pi+- (prompt, at the primary vertex; isotropic), D0 -> K- pi+ (c.c.) after its flight (c*tau
//           122.9 um); the soft pion is a primary at the PV, K and pi at the D0 decay point. Side file: D* 4-momentum,
//           D0 decay point / L_xy / time.
// [hf-emb-dch] pass-1 generator for the D0 / Ds / D+ -> phi pi embedding (generalisation of DDecayGen.h, which stays
// unchanged for the running D+ -> K pi pi productions). Mode from env SIMDMODE:
//   d0    : D0 / D0bar (50/50) -> K-+ pi+-                         (2-body), m 1.86484, c*tau 122.9 um
//   ds    : Ds+- -> phi pi+-, phi -> K+ K-                          m 1.96835, c*tau 150.2 um
//   dpphi : D+- -> phi pi+-, phi -> K+ K-                           m 1.86966, c*tau 311.8 um
// phi: non-relativistic Breit-Wigner (Cauchy, TRandom::BreitWigner, m 1.019461, Gamma 4.249 MeV) truncated to [2 m_K +
//   1 MeV, 1.10];
// D(0-) -> phi(1-) pi(0-): the phi is longitudinally polarised -> K+ helicity angle (K+ direction in the phi frame
// w.r.t. the phi direction in the D frame) distributed as cos^2(theta); the phi decays at the D vertex (c*tau 46 fm).
// pT flat in [ptmin, ptmax], y flat in |y| < ymax, phi uniform; exponential decay time. Daughters are Geant4 primaries
//   at the D decay point.
// Side file (one line per event, same layout as DDecayGen.h, 3 daughter slots; an unused slot is "0 0 0 0"), plus 2
//   extra columns: iev pid ok x0 y0 z0 px py pz xd yd zd t_ps lxy eta y d1(pid px py pz) d2(...) d3(...) mKK_true
//   cos_hel
#include <g4main/PHG4InEvent.h>
#include <g4main/PHG4Particlev1.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <TRandom3.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <fstream>
#include <array>
#include <vector>
#include <TGenPhaseSpace.h>
class DDecayGen3 : public SubsysReco
{
 public:
  DDecayGen3(const std::string& vtxf, const std::string& sidef, double ptmin, double ptmax, double ymax, int seed)
    : SubsysReco("DDecayGen3")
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
    m_mode = getenv("SIMDMODE") ? getenv("SIMDMODE") : "d0";
    if (m_mode == "d0")
    {
      m_m = 1.86484;
      m_ctau = 0.01229;
      m_pid = 421;
    }
    else if (m_mode == "ds")
    {
      m_m = 1.96835;
      m_ctau = 0.01502;
      m_pid = 431;
    }
    else if (m_mode == "dpphi")
    {
      m_m = 1.86966;
      m_ctau = 0.03118;
      m_pid = 411;
    }
    else if (m_mode == "dplus")
    {
      m_m = 1.86966;
      m_ctau = 0.03118;
      m_pid = 411;
    }
    else if (m_mode == "lc")
    {
      m_m = 2.28646;
      m_ctau = 0.00607;
      m_pid = 4122;
    }
    else if (m_mode == "dstar")
    {
      m_m = 2.01026;
      m_ctau = 0.01229;
      m_pid = 413;
    }  // c*tau = D0's (the D* decays at the PV)
    else
    {
      std::cout << "DDECAYGEN2 unknown SIMDMODE " << m_mode << std::endl;
      exit(1);
    }
    std::cout << "DDECAYGEN3 mode " << m_mode << " pid " << m_pid << " m " << m_m << " c*tau " << m_ctau * 1e4
              << " um, pT " << ptmin << "-" << ptmax << " |y|<" << ymax << ", targets " << m_v.size() << ", side file "
              << sidef << std::endl;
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
  // isotropic 2-body decay of P (lab) into masses m1, m2; returns lab 4-vectors and the direction of daughter 1 in the
  //   P frame
  void twoBody(const TLorentzVector& P, double m1, double m2, TLorentzVector& d1, TLorentzVector& d2, double ct,
               double ph, const TVector3& axis)
  {
    const double M = P.M(),
                 p = std::sqrt(std::max(0., (M * M - (m1 + m2) * (m1 + m2)) * (M * M - (m1 - m2) * (m1 - m2)))) /
                     (2 * M);
    const double st = std::sqrt(std::max(0., 1 - ct * ct));
    TVector3 z = axis.Unit(), x = z.Orthogonal().Unit(), y = z.Cross(x);
    TVector3 dir = st * std::cos(ph) * x + st * std::sin(ph) * y + ct * z;
    d1.SetVectM(p * dir, m1);
    d2.SetVectM(-p * dir, m2);
    const TVector3 b = P.BoostVector();
    d1.Boost(b);
    d2.Boost(b);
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
    const int q = m_rnd.Uniform() < 0.5 ? 1 : -1;
    const int pid = m_pid * q;
    const double pt = m_rnd.Uniform(m_ptmin, m_ptmax), y = m_rnd.Uniform(-m_ymax, m_ymax),
                 phi = m_rnd.Uniform(-M_PI, M_PI);
    const double mt = std::sqrt(m_m * m_m + pt * pt);
    TLorentzVector D(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));
    const double mK = 0.493677, mpi = 0.13957039, mp = 0.93827209, mD0 = 1.86484;
    // flying particle: the D itself, or the D0 from the prompt D* decay
    TLorentzVector F = D, spi;
    if (m_mode == "dstar")
    {
      twoBody(D, mD0, mpi, F, spi, m_rnd.Uniform(-1, 1), m_rnd.Uniform(-M_PI, M_PI), TVector3(0, 0, 1));
    }
    const double mF = m_mode == "dstar" ? mD0 : m_m;
    const double ct = -m_ctau * std::log(1 - m_rnd.Uniform());
    const TVector3 dir = F.Vect().Unit();
    const double L = ct * F.P() / mF;
    const double xd = x0 + L * dir.X(), yd = y0 + L * dir.Y(), zd = z0 + L * dir.Z();
    std::vector<std::pair<int, TLorentzVector>> dau;
    double mkk = 0, chel = 0;
    if (m_mode == "d0" || m_mode == "dstar")
    {  // D0 -> K- pi+ ; D0bar -> K+ pi- (D*+ -> D0 pi+)
      TLorentzVector k, p;
      twoBody(F, mK, mpi, k, p, m_rnd.Uniform(-1, 1), m_rnd.Uniform(-M_PI, M_PI), TVector3(0, 0, 1));
      dau = {{-321 * q, k}, {211 * q, p}};
    }
    else if (m_mode == "dplus" || m_mode == "lc")
    {  // 3-body phase space: D+ -> K- pi+ pi+ ; Lc+ -> p K- pi+
      double ms[3] = {mK, mpi, mpi};
      int ids[3] = {-321 * q, 211 * q, 211 * q};
      if (m_mode == "lc")
      {
        ms[0] = mp;
        ms[1] = mK;
        ms[2] = mpi;
        ids[0] = 2212 * q;
        ids[1] = -321 * q;
        ids[2] = 211 * q;
      }
      TGenPhaseSpace ps;
      ps.SetDecay(F, 3, ms);
      double wmax = ps.GetWtMax(), w;
      do
      {
        w = ps.Generate();
      } while (m_rnd.Uniform() * wmax > w);
      for (int k = 0; k < 3; k++) dau.push_back({ids[k], *ps.GetDecay(k)});
    }
    else
    {  // D(s)+ -> phi pi+ (c.c.), phi -> K+ K-
      do
      {
        mkk = m_rnd.BreitWigner(m_mphi, m_gphi);
      } while (mkk < 2 * mK + 0.001 || mkk > 1.10);
      TLorentzVector ph, p;
      twoBody(D, mkk, mpi, ph, p, m_rnd.Uniform(-1, 1), m_rnd.Uniform(-M_PI, M_PI), TVector3(0, 0, 1));
      // helicity axis: phi direction in the D rest frame
      TLorentzVector phD = ph;
      phD.Boost(-D.BoostVector());
      do
      {
        chel = m_rnd.Uniform(-1, 1);
      } while (m_rnd.Uniform() > chel * chel);
      // decay phi in its own frame w.r.t. the helicity axis, then boost phi-frame -> D frame -> lab
      TLorentzVector kp, km;
      TLorentzVector rest(0, 0, 0, mkk);
      twoBody(rest, mK, mK, kp, km, chel, m_rnd.Uniform(-M_PI, M_PI), phD.Vect());
      kp.Boost(phD.BoostVector());
      km.Boost(phD.BoostVector());
      kp.Boost(D.BoostVector());
      km.Boost(D.BoostVector());
      dau = {{321, kp}, {-321, km}, {211 * q, p}};
    }
    const int vid = m_in->AddVtx(xd, yd, zd, 0.);
    if (m_mode == "dstar")
    {
      const int v0 = m_in->AddVtx(x0, y0, z0, 0.);
      auto* p = new PHG4Particlev1();
      p->set_pid(211 * q);
      p->set_px(spi.Px());
      p->set_py(spi.Py());
      p->set_pz(spi.Pz());
      p->set_e(spi.E());
      m_in->AddParticle(v0, p);
      dau.push_back({211 * q, spi});
    }
    m_side << m_i << " " << pid << " " << ok << " " << x0 << " " << y0 << " " << z0 << " " << D.Px() << " " << D.Py()
           << " " << D.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
           << std::hypot(xd - x0, yd - y0) << " " << (pt > 0 ? D.Eta() : 0.) << " " << y;
    for (size_t k = 0; k < 3; k++)
    {
      if (k >= dau.size())
      {
        m_side << "  0 0 0 0";
        continue;
      }
      const auto& d = dau[k].second;
      if (!(m_mode == "dstar" && k == 2))
      {
        auto* p = new PHG4Particlev1();
        p->set_pid(dau[k].first);
        p->set_px(d.Px());
        p->set_py(d.Py());
        p->set_pz(d.Pz());
        p->set_e(d.E());
        m_in->AddParticle(vid, p);
      }
      m_side << "  " << dau[k].first << " " << d.Px() << " " << d.Py() << " " << d.Pz();
    }
    m_side << "  " << mkk << " " << chel << "\n";
    // closure check of the decay kinematics (mother mass from the daughters)
    TLorentzVector sum;
    for (auto& d : dau) sum += d.second;
    m_dm = std::max(m_dm, std::fabs(sum.M() - m_m));
    m_dp = std::max(m_dp, (sum.Vect() - D.Vect()).Mag());
    m_lxysum += std::hypot(xd - x0, yd - y0);
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_side.close();
    std::cout << "DDECAYGEN3 events " << m_i << " placed at data vertex " << m_nset << " mean L_xy "
              << (m_i ? m_lxysum / m_i * 1e4 : 0) << " um | closure max |m-mD| " << m_dm * 1e6 << " keV, max |dp| "
              << m_dp * 1e6 << " keV" << std::endl;
    return 0;
  }

 private:
  double m_ptmin, m_ptmax, m_ymax, m_m = 0, m_ctau = 0, m_mphi = 1.019461, m_gphi = 0.004249;
  int m_pid = 0;
  std::string m_mode;
  TRandom3 m_rnd;
  std::ofstream m_side;
  std::vector<std::array<double, 4>> m_v;
  PHG4InEvent* m_in = nullptr;
  unsigned int m_i = 0;
  int m_nset = 0;
  double m_lxysum = 0, m_dm = 0, m_dp = 0;
};
