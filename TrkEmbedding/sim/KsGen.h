// [emb-hf] copy of ana591_p007/code/ks/KsGen.h of the heavy-flavour chain (md5 1ca19c66812c), formatted; code unchanged.
// [hf-p007 ks] KsGen.h (2026-12-26): K0S -> pi+ pi- generators / truth for the K0S embedding (job code/ks/job_emb9ks.sh, macro sim1_ks.C).
//  KsDecayGen : one K0S per event, pT flat in [ptmin, ptmax], y flat in |y| < ymax, phi uniform, exponential decay time (c*tau 2.6844 cm, not
//               truncated), isotropic decay; the two pions are Geant4 primaries at the decay point. K0S at the data vertex of the target list
//               (as DDecayGen3.h). Side file = layout of DDecayGen3.h with an empty third daughter slot (read by effKs.C):
//                 iev 310 ok x0 y0 z0 px py pz xd yd zd t_ps lxy eta y  211 px py pz  -211 px py pz  0 0 0 0  0 0
//  PyKsTruth  : truth of a PYTHIA8 event whose K0S were decayed by PYTHIA (card pythia8_MB_Detroit_K0S_pipi.cfg); runs after the generator.
//               Side file (same layout): the highest-pT K0S -> pi+ pi- with pT > ptmin, |y| < ymax (x0 y0 z0 = collision vertex).
//               Truth file = format of PyDTruth.h: "T i pid px py pz vx vy vz r isK" for final charged pi/K/p/e/mu with pT > 0.1, |eta| < 1.5
//               (r = distance of the production vertex from the collision vertex, isK = 1 daughter of the side-file K0S, 2 of another K0S) and
//               "E i nK sel x0 y0 z0 nprim 310 pT y" (nprim = T particles with pT > 0.2, |eta| < 1.1, r < 0.01 cm).
#ifndef KSGEN_H
#define KSGEN_H
#include <g4main/PHG4InEvent.h>
#include <g4main/PHG4Particlev1.h>
#include <fun4all/SubsysReco.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <HepMC/GenEvent.h>
#include <HepMC/GenParticle.h>
#include <HepMC/GenVertex.h>
#include <HepMC/Units.h>
#include <TRandom3.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
class KsDecayGen : public SubsysReco
{
 public:
  KsDecayGen(const std::string& vtxf, const std::string& sidef, double ptmin, double ptmax, double ymax, int seed)
    : SubsysReco("KsDecayGen")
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
    std::cout << "KSDECAYGEN pid 310 m " << m_m << " c*tau " << m_ctau << " cm, pT " << ptmin << "-" << ptmax << " |y|<"
              << ymax << ", targets " << m_v.size() << ", side file " << sidef << std::endl;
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
    const double pt = m_rnd.Uniform(m_ptmin, m_ptmax), y = m_rnd.Uniform(-m_ymax, m_ymax),
                 phi = m_rnd.Uniform(-M_PI, M_PI);
    const double mt = std::sqrt(m_m * m_m + pt * pt);
    TLorentzVector K(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));
    const double ct = -m_ctau * std::log(1 - m_rnd.Uniform());
    const TVector3 dir = K.Vect().Unit();
    const double L = ct * K.P() / m_m;
    const double xd = x0 + L * dir.X(), yd = y0 + L * dir.Y(), zd = z0 + L * dir.Z();
    const double mpi = 0.13957039, ps = std::sqrt(m_m * m_m / 4 - mpi * mpi), cth = m_rnd.Uniform(-1, 1),
                 sth = std::sqrt(1 - cth * cth), ph = m_rnd.Uniform(-M_PI, M_PI);
    TLorentzVector d[2];
    d[0].SetXYZM(ps * sth * std::cos(ph), ps * sth * std::sin(ph), ps * cth, mpi);
    d[1].SetXYZM(-d[0].Px(), -d[0].Py(), -d[0].Pz(), mpi);
    const TVector3 b = K.BoostVector();
    d[0].Boost(b);
    d[1].Boost(b);
    const int ids[2] = {211, -211};
    const int vid = m_in->AddVtx(xd, yd, zd, 0.);
    m_side << m_i << " 310 " << ok << " " << x0 << " " << y0 << " " << z0 << " " << K.Px() << " " << K.Py() << " "
           << K.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
           << std::hypot(xd - x0, yd - y0) << " " << K.Eta() << " " << y;
    for (int k = 0; k < 2; k++)
    {
      auto* p = new PHG4Particlev1();
      p->set_pid(ids[k]);
      p->set_px(d[k].Px());
      p->set_py(d[k].Py());
      p->set_pz(d[k].Pz());
      p->set_e(d[k].E());
      m_in->AddParticle(vid, p);
      m_side << "  " << ids[k] << " " << d[k].Px() << " " << d[k].Py() << " " << d[k].Pz();
    }
    m_side << "  0 0 0 0  0 0\n";
    const TLorentzVector sum = d[0] + d[1];
    m_dm = std::max(m_dm, std::fabs(sum.M() - m_m));
    m_dp = std::max(m_dp, (sum.Vect() - K.Vect()).Mag());
    m_lxysum += std::hypot(xd - x0, yd - y0);
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_side.close();
    std::cout << "KSDECAYGEN events " << m_i << " placed at data vertex " << m_nset << " mean L_xy "
              << (m_i ? m_lxysum / m_i : 0) << " cm | closure max |m-mK| " << m_dm * 1e6 << " keV, max |dp| "
              << m_dp * 1e6 << " keV" << std::endl;
    return 0;
  }

 private:
  double m_ptmin, m_ptmax, m_ymax, m_m = 0.497611, m_ctau = 2.6844;
  TRandom3 m_rnd;
  std::ofstream m_side;
  std::vector<std::array<double, 4>> m_v;
  PHG4InEvent* m_in = nullptr;
  unsigned int m_i = 0;
  int m_nset = 0;
  double m_lxysum = 0, m_dm = 0, m_dp = 0;
};
class PyKsTruth : public SubsysReco
{
 public:
  PyKsTruth(const std::string& side, const std::string& truth, double ptmin, double ymax)
    : SubsysReco("PyKsTruth")
    , m_ptmin(ptmin)
    , m_ymax(ymax)
    , m_side(side)
    , m_truth(truth)
  {
    m_truth.precision(7);
    std::cout << "PYKSTRUTH K0S -> pi+ pi- truth, side-file K0S pT>" << ptmin << " |y|<" << ymax << ", side file "
              << side << ", truth file " << truth << std::endl;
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
      struct KC
      {
        const HepMC::GenParticle* p;
        TLorentzVector K;
        std::vector<const HepMC::GenParticle*> d;
      };
      std::vector<KC> ks;
      for (auto pi = ev->particles_begin(); pi != ev->particles_end(); ++pi)
      {
        const HepMC::GenParticle* p = *pi;
        if (p->pdg_id() != 310) continue;
        m_nk++;
        const HepMC::GenVertex* dv = p->end_vertex();
        if (!dv)
        {
          m_nodecay++;
          continue;
        }
        const HepMC::GenParticle *pp = nullptr, *pm = nullptr;
        int nout = 0;
        for (auto o = dv->particles_out_const_begin(); o != dv->particles_out_const_end(); ++o)
        {
          nout++;
          if ((*o)->pdg_id() == 211)
            pp = *o;
          else if ((*o)->pdg_id() == -211)
            pm = *o;
        }
        if (nout != 2 || !pp || !pm)
        {
          m_other++;
          continue;
        }
        KC c;
        c.p = p;
        c.K.SetPxPyPzE(p->momentum().px() * mf, p->momentum().py() * mf, p->momentum().pz() * mf,
                       p->momentum().e() * mf);
        c.d = {pp, pm};
        ks.push_back(c);
      }
      m_npp += ks.size();
      if (ks.size() > 1) m_two++;
      int sel = -1;
      for (size_t j = 0; j < ks.size(); j++)
        if (ks[j].K.Pt() > m_ptmin && fabs(ks[j].K.Rapidity()) < m_ymax && (sel < 0 || ks[j].K.Pt() > ks[sel].K.Pt()))
          sel = j;
      if (sel >= 0)
      {
        const KC& c = ks[sel];
        const HepMC::GenVertex* pv = c.p->production_vertex();
        const HepMC::FourVector dp = c.p->end_vertex()->position();
        const double xp = x0 + (pv ? pv->position().x() * lf : 0.), yp = y0 + (pv ? pv->position().y() * lf : 0.),
                     zp = z0 + (pv ? pv->position().z() * lf : 0.);
        const double xd = x0 + dp.x() * lf, yd = y0 + dp.y() * lf, zd = z0 + dp.z() * lf,
                     L = std::sqrt((xd - xp) * (xd - xp) + (yd - yp) * (yd - yp) + (zd - zp) * (zd - zp));
        const double ct = c.K.P() > 0 ? L * c.K.M() / c.K.P() : 0.;
        TLorentzVector s;
        m_side << i << " 310 1 " << x0 << " " << y0 << " " << z0 << " " << c.K.Px() << " " << c.K.Py() << " "
               << c.K.Pz() << " " << xd << " " << yd << " " << zd << " " << ct / 0.0299792458 << " "
               << std::hypot(xd - x0, yd - y0) << " " << c.K.Eta() << " " << c.K.Rapidity();
        for (const auto* q : c.d)
        {
          TLorentzVector d;
          d.SetPxPyPzE(q->momentum().px() * mf, q->momentum().py() * mf, q->momentum().pz() * mf,
                       q->momentum().e() * mf);
          s += d;
          m_side << "  " << q->pdg_id() << " " << d.Px() << " " << d.Py() << " " << d.Pz();
        }
        m_side << "  0 0 0 0  0 0\n";
        m_nsel++;
        m_lxy += std::hypot(xd - x0, yd - y0);
        m_dm = std::max(m_dm, fabs(s.M() - c.K.M()));
        m_ptsum += c.K.Pt();
        m_rp = std::max(m_rp, std::sqrt((xp - x0) * (xp - x0) + (yp - y0) * (yp - y0) + (zp - z0) * (zp - z0)));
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
        int isk = 0;
        for (size_t j = 0; j < ks.size(); j++)
          for (const auto* q : ks[j].d)
            if (q == p) isk = ((int) j == sel) ? 1 : 2;
        if (pt > 0.2 && fabs(eta) < 1.1 && r < 0.01) nprim++;
        m_truth << "T " << i << " " << p->pdg_id() << " " << px << " " << py << " " << pz << " " << x0 + vx << " "
                << y0 + vy << " " << z0 + vz << " " << r << " " << isk << "\n";
      }
      m_truth << "E " << i << " " << ks.size() << " " << sel << " " << x0 << " " << y0 << " " << z0 << " " << nprim
              << " " << (sel >= 0 ? 310 : 0) << " " << (sel >= 0 ? ks[sel].K.Pt() : 0.) << " "
              << (sel >= 0 ? ks[sel].K.Rapidity() : 0.) << "\n";
      m_nprim += nprim;
      break;
    }
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    m_side.close();
    m_truth.close();
    std::cout << "PYKSTRUTH events " << m_i << " | with a side-file K0S " << m_nsel << " | K0S in the records " << m_nk
              << ", pi+ pi- " << m_npp << ", other channel " << m_other << ", no decay vertex " << m_nodecay
              << " | events with >= 2 K0S -> pi pi " << m_two << " | no HepMC map " << m_nomap << " | mean K0S pT "
              << (m_nsel ? m_ptsum / m_nsel : 0.) << " mean L_xy " << (m_nsel ? m_lxy / m_nsel : 0.)
              << " cm mean primaries " << (m_i ? double(m_nprim) / m_i : 0.) << " | max |m(pi pi) - m(K0S)| "
              << m_dm * 1e6 << " keV | max distance of the K0S production vertex from the collision " << m_rp << " cm"
              << std::endl;
    return 0;
  }

 private:
  double m_ptmin, m_ymax, m_lxy = 0, m_dm = 0, m_ptsum = 0, m_rp = 0;
  std::ofstream m_side, m_truth;
  int m_i = 0, m_nsel = 0, m_nk = 0, m_npp = 0, m_other = 0, m_nodecay = 0, m_two = 0, m_nomap = 0;
  long m_nprim = 0;
};
#endif
