// [emb-hf] copy of ana591_p007/code/py/PyDTruth.h of the heavy-flavour chain (md5 38fc521f7b8a), formatted; code unchanged.
// [hf-p007 pyD] PyDTruth.h (2026-12-25): truth of a PYTHIA8 event with a D+- -> K-+ pi+- pi+- decayed by PYTHIA (card pythia8_MB_Detroit_Dpm_Kpipi.cfg).
// Runs after the generator (register after InputRegister()). Reads PHHepMCGenEventMap; positions = collision vertex (cm) + HepMC position.
// side file (format of DDecayGen3.h, read by effD2.C; one line per event, the highest-pT D+- -> K pi pi with pT > ptmin, |y| < ymax):
//   i pid 1 x0 y0 z0 Px Py Pz xd yd zd t(ps) Lxy eta y  pidK px py pz  pidpi px py pz  pidpi px py pz  0 0       (x0 y0 z0 = collision vertex)
// truth file: per event the lines "T i pid px py pz vx vy vz r isD" for final charged pi/K/p/e/mu with pT > 0.1, |eta| < 1.5 (v = production
//   vertex, r = its distance from the collision vertex in cm, isD = 1 daughter of the side-file D, 2 daughter of another D+- -> K pi pi) and one
//   line "E i nD sel x0 y0 z0 nprim pidD pTD yD" (nD = D+- -> K pi pi in the event, sel = index of the side-file D or -1, nprim = T particles
//   with pT > 0.2, |eta| < 1.1, r < 0.01 cm).
#ifndef PYDTRUTH_H
#define PYDTRUTH_H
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
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
class PyDTruth : public SubsysReco
{
 public:
  PyDTruth(const std::string& side, const std::string& truth, double ptmin, double ymax)
    : SubsysReco("PyDTruth")
    , m_ptmin(ptmin)
    , m_ymax(ymax)
    , m_side(side)
    , m_truth(truth)
  {
    m_truth.precision(7);
    std::cout << "PYDTRUTH D+- -> K pi pi truth, side-file D pT>" << ptmin << " |y|<" << ymax << ", side file " << side
              << ", truth file " << truth << std::endl;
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
      PHHepMCGenEvent* ge = it->second;
      HepMC::GenEvent* ev = ge ? ge->getEvent() : nullptr;
      if (!ev) continue;
      if (getenv("SIMHIJING") && it->first < 1)
        continue;  // [emb-hij] the HIJING event (embedding id 0) is not the signal
      const double lf = HepMC::Units::conversion_factor(ev->length_unit(), HepMC::Units::CM),
                   mf = HepMC::Units::conversion_factor(ev->momentum_unit(), HepMC::Units::GEV);
      const double x0 = ge->get_collision_vertex().x(), y0 = ge->get_collision_vertex().y(),
                   z0 = ge->get_collision_vertex().z();
      struct DC
      {
        const HepMC::GenParticle* p;
        TLorentzVector D;
        std::vector<const HepMC::GenParticle*> d;
      };
      std::vector<DC> ds;
      for (auto pi = ev->particles_begin(); pi != ev->particles_end(); ++pi)
      {
        const HepMC::GenParticle* p = *pi;
        if (std::abs(p->pdg_id()) != 411) continue;
        m_nd++;
        const HepMC::GenVertex* dv = p->end_vertex();
        if (!dv)
        {
          m_nodecay++;
          continue;
        }
        const int sg = p->pdg_id() > 0 ? 1 : -1;
        std::vector<const HepMC::GenParticle*> k, pp;
        int nout = 0;
        for (auto o = dv->particles_out_const_begin(); o != dv->particles_out_const_end(); ++o)
        {
          nout++;
          if ((*o)->pdg_id() == -321 * sg)
            k.push_back(*o);
          else if ((*o)->pdg_id() == 211 * sg)
            pp.push_back(*o);
        }
        if (nout != 3 || k.size() != 1 || pp.size() != 2)
        {
          m_other++;
          continue;
        }
        DC c;
        c.p = p;
        c.D.SetPxPyPzE(p->momentum().px() * mf, p->momentum().py() * mf, p->momentum().pz() * mf,
                       p->momentum().e() * mf);
        c.d = {k[0], pp[0], pp[1]};
        ds.push_back(c);
      }
      m_nkpp += ds.size();
      if (ds.size() > 1) m_two++;
      int sel = -1;
      for (size_t j = 0; j < ds.size(); j++)
        if (ds[j].D.Pt() > m_ptmin && fabs(ds[j].D.Rapidity()) < m_ymax && (sel < 0 || ds[j].D.Pt() > ds[sel].D.Pt()))
          sel = j;
      if (sel >= 0)
      {
        const DC& c = ds[sel];
        const HepMC::GenVertex* pv = c.p->production_vertex();
        const HepMC::FourVector dp = c.p->end_vertex()->position();
        const double xp = x0 + (pv ? pv->position().x() * lf : 0.), yp = y0 + (pv ? pv->position().y() * lf : 0.),
                     zp = z0 + (pv ? pv->position().z() * lf : 0.);
        const double xd = x0 + dp.x() * lf, yd = y0 + dp.y() * lf, zd = z0 + dp.z() * lf,
                     L = std::sqrt((xd - xp) * (xd - xp) + (yd - yp) * (yd - yp) + (zd - zp) * (zd - zp));
        const double ct = c.D.P() > 0 ? L * c.D.M() / c.D.P() : 0.;
        TLorentzVector s;
        m_side << i << " " << c.p->pdg_id() << " 1 " << x0 << " " << y0 << " " << z0 << " " << c.D.Px() << " "
               << c.D.Py() << " " << c.D.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
               << std::hypot(xd - x0, yd - y0) << " " << c.D.Eta() << " " << c.D.Rapidity();
        for (const auto* q : c.d)
        {
          TLorentzVector d;
          d.SetPxPyPzE(q->momentum().px() * mf, q->momentum().py() * mf, q->momentum().pz() * mf,
                       q->momentum().e() * mf);
          s += d;
          m_side << "  " << q->pdg_id() << " " << d.Px() << " " << d.Py() << " " << d.Pz();
        }
        m_side << "  0 0\n";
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
  int End(PHCompositeNode*) override
  {
    m_side.close();
    m_truth.close();
    std::cout << "PYDTRUTH events " << m_i << " | with a side-file D " << m_nsel << " | D+- in the records " << m_nd
              << ", K pi pi " << m_nkpp << ", other channel " << m_other << ", no decay vertex " << m_nodecay
              << " | events with >= 2 D+- -> K pi pi " << m_two << " | no HepMC map " << m_nomap << " | mean D pT "
              << (m_nsel ? m_ptsum / m_nsel : 0.) << " mean L_xy " << (m_nsel ? m_lxy / m_nsel * 1e4 : 0.)
              << " um mean primaries " << (m_i ? double(m_nprim) / m_i : 0.) << " | max |m(K pi pi) - m(D)| "
              << m_dm * 1e6 << " keV" << std::endl;
    return 0;
  }

 private:
  double m_ptmin, m_ymax, m_lxy = 0, m_dm = 0, m_ptsum = 0;
  std::ofstream m_side, m_truth;
  int m_i = 0, m_nsel = 0, m_nd = 0, m_nkpp = 0, m_other = 0, m_nodecay = 0, m_two = 0, m_nomap = 0;
  long m_nprim = 0;
};
#endif
