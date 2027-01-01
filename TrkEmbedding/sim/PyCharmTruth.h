// [emb-pysig] Truth of a PYTHIA8 signal event with an open-charm hadron decayed by PYTHIA (XING_X=pythia_sig, hijing_pysig), for the
// species that sim/PyDTruth.h (D+- -> K pi pi) does not cover. Mode:
//   d0    : D0 / D0bar -> K-+ pi+-                    card pythia8_MB_Detroit_D0_Kpi.cfg
//   ds    : Ds+- -> phi pi+-, phi -> K+ K-            card pythia8_MB_Detroit_Ds_phipi.cfg
//   lc    : Lambda_c+- -> p K-+ pi+-                  card pythia8_MB_Detroit_Lc_pKpi.cfg
//   dstar : D*+- -> D0 pi+-, D0 -> K-+ pi+-           card pythia8_MB_Detroit_Dstar_D0pi.cfg
//   b0dp  : [emb-b] D+- -> K-+ pi+- pi+- from a B0 / B0bar decay chain   card pythia8_bbbar_Detroit_B0_Dpm_Kpipi.cfg
//   bpd0  : [emb-b] D0 / D0bar -> K-+ pi+- from a B+- decay chain        card pythia8_bbbar_Detroit_Bp_D0_Kpi.cfg
//   In the B modes the side-file D is a D of the chain of a B of the mode (nearest B ancestor through D*, D**, ...);
//   ptmin / ymax select on the B (the event trigger), the highest-pT such B is taken, and its highest-pT D; the side line
//   gets 9 more columns: pid_B PxB PyB PzB xb yb zb (B decay point) tB_ps LxyB (as sim/BDecayGen.h). pid_B is the flavour at
//   production: PYTHIA oscillates B0 <-> B0bar in place (~20% of the B0 with the b bbar card), which the HepMC record
//   (status 1 / 2) does not mark; the B1 / B split below only matters for a record with explicit B -> B entries.
// Runs after the generator (register after InputRegister()). Reads PHHepMCGenEventMap; positions = collision vertex (cm) + HepMC position.
// Side file (layout of DDecayGen3.h, read by effD2.C; one line per event: the highest-pT signal particle with pT > ptmin, |y| < ymax
// and the decay chain of the mode):
//   i pid 1 x0 y0 z0 Px Py Pz xd yd zd t(ps) Lxy eta y  d1(pid px py pz) d2(...) d3(...)  mKK cos_hel
//   daughters in the order of DDecayGen3.h: d0 K pi -; ds K+ K- pi; lc p K pi; dstar K pi (of the D0) + the pion of the D*.
//   dstar: Px Py Pz eta y of the D*, decay point / time / Lxy of the D0. mKK and the K+ helicity angle are filled for ds, else 0.
// Truth file: as PyDTruth.h, per event the lines "T i pid px py pz vx vy vz r isD" for final charged pi/K/p/e/mu with pT > 0.1,
//   |eta| < 1.5 (isD = 1 daughter of the side-file particle, 2 daughter of another signal decay) and one line
//   "E i n sel x0 y0 z0 nprim pid pT y".
#ifndef PYCHARMTRUTH_H
#define PYCHARMTRUTH_H
#include <fun4all/SubsysReco.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <HepMC/GenEvent.h>
#include <HepMC/GenParticle.h>
#include <HepMC/GenVertex.h>
#include <HepMC/Units.h>
#include <TLorentzVector.h>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
class PyCharmTruth : public SubsysReco
{
 public:
  using PV = std::vector<const HepMC::GenParticle*>;
  PyCharmTruth(const std::string& mode, const std::string& side, const std::string& truth, double ptmin, double ymax)
    : SubsysReco("PyCharmTruth")
    , m_mode(mode)
    , m_pid(mode == "d0" || mode == "bpd0" ? 421 : (mode == "ds" ? 431 : (mode == "lc" ? 4122 : (mode == "dstar" ? 413 : (mode == "b0dp" ? 411 : 0)))))
    , m_bid(mode == "b0dp" ? 511 : (mode == "bpd0" ? 521 : 0))
    , m_ptmin(ptmin)
    , m_ymax(ymax)
    , m_side(side)
    , m_truth(truth)
  {
    m_truth.precision(7);
    std::cout << "PYCHARMTRUTH mode " << mode << " (pid " << m_pid << ") truth, side-file particle pT>" << ptmin
              << " |y|<" << ymax << ", side file " << side << ", truth file " << truth << std::endl;
  }
  static PV out(const HepMC::GenParticle* p)
  {
    PV v;
    if (const HepMC::GenVertex* dv = p->end_vertex())
      for (auto o = dv->particles_out_const_begin(); o != dv->particles_out_const_end(); ++o) v.push_back(*o);
    return v;
  }
  static const HepMC::GenParticle* find(const PV& v, int id)
  {
    for (const auto* q : v)
      if (q->pdg_id() == id) return q;
    return nullptr;
  }
  // D0 / D0bar -> K pi of opposite charge (two outgoing particles)
  static bool kpi(const HepMC::GenParticle* p, PV& d)
  {
    const PV o = out(p);
    if (o.size() != 2) return false;
    const HepMC::GenParticle *k = nullptr, *pi = nullptr;
    for (const auto* q : o)
    {
      if (std::abs(q->pdg_id()) == 321)
        k = q;
      else if (std::abs(q->pdg_id()) == 211)
        pi = q;
    }
    if (!k || !pi || (k->pdg_id() > 0) == (pi->pdg_id() > 0)) return false;
    d = {k, pi};
    return true;
  }
  // [emb-b] D+- -> K-+ pi+- pi+- (three outgoing particles)
  static bool kpipi(const HepMC::GenParticle* p, PV& d)
  {
    const int sg = p->pdg_id() > 0 ? 1 : -1;
    const PV o = out(p);
    if (o.size() != 3) return false;
    const HepMC::GenParticle* k = find(o, -321 * sg);
    PV pi;
    for (const auto* q : o)
      if (q->pdg_id() == 211 * sg) pi.push_back(q);
    if (!k || pi.size() != 2) return false;
    d = {k, pi[0], pi[1]};
    return true;
  }
  // [emb-b] nearest ancestor with |pid| == id (through the production vertices), nullptr if none within 10 steps
  static const HepMC::GenParticle* anc(const HepMC::GenParticle* p, int id)
  {
    for (int k = 0; k < 10 && p; k++)
    {
      const HepMC::GenVertex* v = p->production_vertex();
      if (!v || v->particles_in_size() == 0) return nullptr;
      p = *v->particles_in_const_begin();
      if (std::abs(p->pdg_id()) == id) return p;
    }
    return nullptr;
  }
  // final-state daughters of the decay chain of the mode; fly = the weakly decaying particle (the D0 for dstar)
  bool chain(const HepMC::GenParticle* p, PV& d, const HepMC::GenParticle*& fly) const
  {
    const int sg = p->pdg_id() > 0 ? 1 : -1;
    const PV o = out(p);
    fly = p;
    if (m_mode == "d0" || m_mode == "bpd0") return kpi(p, d);
    if (m_mode == "b0dp") return kpipi(p, d);
    if (m_mode == "lc")
    {
      const auto *a = find(o, 2212 * sg), *b = find(o, -321 * sg), *c = find(o, 211 * sg);
      if (o.size() != 3 || !a || !b || !c) return false;
      d = {a, b, c};
      return true;
    }
    if (m_mode == "ds")
    {
      const auto *ph = find(o, 333), *pi = find(o, 211 * sg);
      if (o.size() != 2 || !ph || !pi) return false;
      const PV k = out(ph);
      const auto *kp = find(k, 321), *km = find(k, -321);
      if (k.size() != 2 || !kp || !km) return false;
      d = {kp, km, pi};
      return true;
    }
    if (m_mode == "dstar")
    {
      const auto *d0 = find(o, 421 * sg), *pi = find(o, 211 * sg);
      if (o.size() != 2 || !d0 || !pi || !kpi(d0, d)) return false;
      d.push_back(pi);
      fly = d0;
      return true;
    }
    return false;
  }
  int process_event(PHCompositeNode* top) override
  {
    const int i = m_i++;
    auto* gm = findNode::getClass<PHHepMCGenEventMap>(top, "PHHepMCGenEventMap");
    if (!gm)
    {
      m_nomap++;
      return 0;
    }
    for (auto it = gm->begin(); it != gm->end(); ++it)
    {
      if (getenv("SIMHIJING") && it->first < 1) continue;  // the HIJING event (embedding id 0) is not the signal
      PHHepMCGenEvent* ge = it->second;
      HepMC::GenEvent* ev = ge ? ge->getEvent() : nullptr;
      if (!ev) continue;
      const double lf = HepMC::Units::conversion_factor(ev->length_unit(), HepMC::Units::CM),
                   mf = HepMC::Units::conversion_factor(ev->momentum_unit(), HepMC::Units::GEV);
      const double x0 = ge->get_collision_vertex().x(), y0 = ge->get_collision_vertex().y(),
                   z0 = ge->get_collision_vertex().z();
      auto lv = [mf](const HepMC::GenParticle* q)
      {
        TLorentzVector v;
        v.SetPxPyPzE(q->momentum().px() * mf, q->momentum().py() * mf, q->momentum().pz() * mf, q->momentum().e() * mf);
        return v;
      };
      struct DC
      {
        const HepMC::GenParticle *p, *fly, *B = nullptr, *B1 = nullptr;  // [emb-b] B: nearest B ancestor, B1: first B of its chain
        TLorentzVector D;
        PV d;
      };
      std::vector<DC> ds;
      for (auto pi = ev->particles_begin(); pi != ev->particles_end(); ++pi)
      {
        const HepMC::GenParticle* p = *pi;
        if (std::abs(p->pdg_id()) != m_pid) continue;
        m_nd++;
        if (!p->end_vertex())
        {
          m_nodecay++;
          continue;
        }
        DC c;
        c.p = p;
        if (m_bid)
        {  // [emb-b] only D of the chain of a B of the mode
          c.B = anc(p, m_bid);
          if (!c.B)
          {
            m_nob++;
            continue;
          }
          c.B1 = c.B;
          while (const HepMC::GenParticle* b = anc(c.B1, m_bid))
          {
            if (b == c.B1) break;
            const HepMC::GenVertex* v = c.B1->production_vertex();
            if (!v || *v->particles_in_const_begin() != b) break;  // only a direct B -> B (mixing) step
            c.B1 = b;
          }
        }
        if (!chain(p, c.d, c.fly))
        {
          m_other++;
          continue;
        }
        c.D = lv(p);
        ds.push_back(c);
      }
      m_nch += ds.size();
      if (ds.size() > 1) m_two++;
      int sel = -1;
      for (size_t j = 0; j < ds.size(); j++)
      {
        if (m_bid)
        {  // [emb-b] select on the B; highest-pT B, then highest-pT D
          const TLorentzVector b = lv(ds[j].B1);
          if (b.Pt() <= m_ptmin || fabs(b.Rapidity()) >= m_ymax) continue;
          if (sel < 0) { sel = j; continue; }
          const TLorentzVector bs = lv(ds[sel].B1);
          if (b.Pt() > bs.Pt() + 1e-9 || (std::fabs(b.Pt() - bs.Pt()) < 1e-9 && ds[j].D.Pt() > ds[sel].D.Pt())) sel = j;
          continue;
        }
        if (ds[j].D.Pt() > m_ptmin && fabs(ds[j].D.Rapidity()) < m_ymax && (sel < 0 || ds[j].D.Pt() > ds[sel].D.Pt()))
          sel = j;
      }
      if (sel >= 0)
      {
        const DC& c = ds[sel];
        const TLorentzVector F = lv(c.fly);
        const HepMC::GenVertex* pv = c.fly->production_vertex();
        const HepMC::FourVector dp = c.fly->end_vertex()->position();
        const double xp = x0 + (pv ? pv->position().x() * lf : 0.), yp = y0 + (pv ? pv->position().y() * lf : 0.),
                     zp = z0 + (pv ? pv->position().z() * lf : 0.);
        const double xd = x0 + dp.x() * lf, yd = y0 + dp.y() * lf, zd = z0 + dp.z() * lf,
                     L = std::sqrt((xd - xp) * (xd - xp) + (yd - yp) * (yd - yp) + (zd - zp) * (zd - zp));
        const double ct = F.P() > 0 ? L * F.M() / F.P() : 0.;
        m_side << i << " " << c.p->pdg_id() << " 1 " << x0 << " " << y0 << " " << z0 << " " << c.D.Px() << " "
               << c.D.Py() << " " << c.D.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
               << std::hypot(xd - x0, yd - y0) << " " << c.D.Eta() << " " << c.D.Rapidity();
        TLorentzVector s;
        for (size_t k = 0; k < 3; k++)
        {
          if (k >= c.d.size())
          {
            m_side << "  0 0 0 0";
            continue;
          }
          const TLorentzVector d = lv(c.d[k]);
          s += d;
          m_side << "  " << c.d[k]->pdg_id() << " " << d.Px() << " " << d.Py() << " " << d.Pz();
        }
        double mkk = 0, chel = 0;
        if (m_mode == "ds")
        {  // K+ direction in the phi frame w.r.t. the phi direction in the Ds frame, as DDecayGen3.h
          TLorentzVector kp = lv(c.d[0]), ph = kp + lv(c.d[1]);
          mkk = ph.M();
          kp.Boost(-c.D.BoostVector());
          ph.Boost(-c.D.BoostVector());
          kp.Boost(-ph.BoostVector());
          chel = kp.Vect().Mag() > 0 && ph.Vect().Mag() > 0 ? std::cos(kp.Vect().Angle(ph.Vect())) : 0.;
        }
        m_side << "  " << mkk << " " << chel;
        if (m_bid)
        {  // [emb-b] the B: first B of the chain (pid, momentum, production point), decay point of the nearest
          const TLorentzVector b = lv(c.B1);
          const HepMC::GenVertex* bpv = c.B1->production_vertex();
          const HepMC::FourVector bd = c.B->end_vertex()->position();
          const double bx0 = x0 + (bpv ? bpv->position().x() * lf : 0.), by0 = y0 + (bpv ? bpv->position().y() * lf : 0.),
                       bz0 = z0 + (bpv ? bpv->position().z() * lf : 0.);
          const double xb = x0 + bd.x() * lf, yb = y0 + bd.y() * lf, zb = z0 + bd.z() * lf,
                       Lb = std::sqrt((xb - bx0) * (xb - bx0) + (yb - by0) * (yb - by0) + (zb - bz0) * (zb - bz0));
          m_side << "  " << c.B1->pdg_id() << " " << b.Px() << " " << b.Py() << " " << b.Pz() << " " << xb << " " << yb << " " << zb
                 << " " << (b.P() > 0 ? Lb * b.M() / b.P() : 0.) / 0.0299792458 << " " << std::hypot(xb - x0, yb - y0);
          m_lxyb += std::hypot(xb - x0, yb - y0);
          m_mixb += (c.B1 != c.B);
        }
        m_side << "\n";
        m_nsel++;
        m_lxy += std::hypot(xd - x0, yd - y0);
        m_dm = std::max(m_dm, fabs(s.M() - c.D.M()));
        m_ptsum += c.D.Pt();
      }
      int nprim = 0;
      for (auto pi = ev->particles_begin(); pi != ev->particles_end(); ++pi)
      {
        const HepMC::GenParticle* p = *pi;
        if (p->status() != 1) continue;
        const int a = std::abs(p->pdg_id());
        if (a != 211 && a != 321 && a != 2212 && a != 11 && a != 13) continue;
        const double px = p->momentum().px() * mf, py = p->momentum().py() * mf, pz = p->momentum().pz() * mf,
                     pt = std::hypot(px, py);
        if (pt < 0.1) continue;
        const double eta = std::asinh(pz / pt);
        if (fabs(eta) > 1.5) continue;
        const HepMC::GenVertex* v = p->production_vertex();
        const double vx = v ? v->position().x() * lf : 0., vy = v ? v->position().y() * lf : 0.,
                     vz = v ? v->position().z() * lf : 0., r = std::sqrt(vx * vx + vy * vy + vz * vz);
        int isd = 0;
        for (size_t j = 0; j < ds.size(); j++)
          for (const auto* q : ds[j].d)
            if (q == p) isd = ((int) j == sel) ? 1 : 2;
        if (pt > 0.2 && fabs(eta) < 1.1 && r < 0.01) nprim++;
        m_truth << "T " << i << " " << p->pdg_id() << " " << px << " " << py << " " << pz << " " << x0 + vx << " "
                << y0 + vy << " " << z0 + vz << " " << r << " " << isd << "\n";
      }
      m_truth << "E " << i << " " << ds.size() << " " << sel << " " << x0 << " " << y0 << " " << z0 << " " << nprim
              << " " << (sel >= 0 ? ds[sel].p->pdg_id() : 0) << " " << (sel >= 0 ? ds[sel].D.Pt() : 0.) << " "
              << (sel >= 0 ? ds[sel].D.Rapidity() : 0.) << "\n";
      m_nprim += nprim;
      break;
    }
    return 0;
  }
  int End(PHCompositeNode* /*unused*/) override
  {
    m_side.close();
    m_truth.close();
    std::cout << "PYCHARMTRUTH events " << m_i << " | with a side-file particle " << m_nsel << " | pid " << m_pid
              << " in the records " << m_nd << ", decay chain of mode " << m_mode << " " << m_nch << ", other channel "
              << m_other << ", no decay vertex " << m_nodecay << " | events with >= 2 in the chain " << m_two
              << " | no HepMC map " << m_nomap << " | mean pT " << (m_nsel ? m_ptsum / m_nsel : 0.) << " mean L_xy "
              << (m_nsel ? m_lxy / m_nsel * 1e4 : 0.) << " um mean primaries " << (m_i ? double(m_nprim) / m_i : 0.)
              << " | max |m(daughters) - m| " << m_dm * 1e6 << " keV";
    if (m_bid)
      std::cout << " | [B " << m_bid << "] D not from such a B " << m_nob << ", B -> B entries in the record " << m_mixb << ", mean L_xy of the B "
                << (m_nsel ? m_lxyb / m_nsel * 1e4 : 0.) << " um";
    std::cout << std::endl;
    return 0;
  }

 private:
  std::string m_mode;
  int m_pid, m_bid;
  double m_ptmin, m_ymax, m_lxy = 0, m_dm = 0, m_ptsum = 0;
  std::ofstream m_side, m_truth;
  int m_i = 0, m_nsel = 0, m_nd = 0, m_nch = 0, m_other = 0, m_nodecay = 0, m_two = 0, m_nomap = 0, m_nob = 0, m_mixb = 0;
  double m_lxyb = 0;
  long m_nprim = 0;
};
#endif
