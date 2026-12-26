#ifndef TPCG4SHIFT_H
#define TPCG4SHIFT_H
// [emb-align] TpcG4Shift: move the Geant4 TPC hits (G4HIT_TPC, entry and exit points) by the per-surface transform D =
// I*A^-1 of the TPC alignment of the reconstruction CDB tag (table tables/tpc_shift_table_<RUN>_<TAG>.txt, made from
// the Acts ideal / aligned TPC surface transforms). The reconstruction maps a TPC cluster to world coordinates with the
// aligned surface A; a simulated hit made in the ideal geometry I at world x is therefore reconstructed at A*I^-1*x.
// Moving it to D*x = I*A^-1*x first makes the aligned reconstruction return x, as for a data hit. TPC counterpart of
// SiG4Shift (silicon). Register after G4Setup() and before TPC_Cells().
// Surface lookup: readout layer of nearest radius, side = sign(z), nearest surface centre in phi on that side (144
//   surfaces per layer and side).
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <phool/getClass.h>
#include <TVector2.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

class TpcG4Shift : public SubsysReco
{
 public:
  explicit TpcG4Shift(const std::string& table)
    : SubsysReco("TpcG4Shift")
    , m_table(table)
  {
  }
  int InitRun(PHCompositeNode*) override
  {
    std::ifstream in(m_table);
    std::string line;
    while (std::getline(in, line))
    {
      std::istringstream ss(line);
      std::string k;
      ss >> k;
      if (k != "TPCSURF") continue;
      Surf s;
      int lay, idx, side;
      double zc, rc;
      ss >> lay >> idx >> side >> s.phi >> zc >> rc;
      m_rsum[lay] += rc;
      m_rn[lay]++;
      for (auto& x : s.R) ss >> x;
      for (auto& x : s.t) ss >> x;
      m_s[lay * 2 + side].push_back(s);
      m_nsurf++;
    }
    for (auto& [l, n] : m_rn) m_rlay[l] = m_rsum[l] / n;
    std::cout << "TPCG4SHIFT table " << m_table << " surfaces " << m_nsurf << " layer-sides " << m_s.size()
              << std::endl;
    return m_nsurf > 0 ? Fun4AllReturnCodes::EVENT_OK : Fun4AllReturnCodes::ABORTRUN;
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* c = findNode::getClass<PHG4HitContainer>(top, "G4HIT_TPC");
    if (!c) return Fun4AllReturnCodes::EVENT_OK;
    auto r = c->getHits();
    for (auto it = r.first; it != r.second; ++it)
    {
      PHG4Hit* h = it->second;
      const double xm = 0.5 * (h->get_x(0) + h->get_x(1)), ym = 0.5 * (h->get_y(0) + h->get_y(1)),
                   zm = 0.5 * (h->get_z(0) + h->get_z(1));
      // readout layer = nearest layer radius (the G4 hit layer index is not the tracking layer)
      const double rm = std::sqrt(xm * xm + ym * ym);
      int lay = -1;
      double dr = 1e9;
      for (auto& [l, r] : m_rlay)
        if (std::fabs(rm - r) < dr)
        {
          dr = std::fabs(rm - r);
          lay = l;
        }
      auto sv = m_s.find(lay * 2 + (zm > 0 ? 1 : 0));
      if (sv == m_s.end())
      {
        m_nmiss++;
        continue;
      }
      const double phi = std::atan2(ym, xm);
      const Surf* best = nullptr;
      double bd = 1e9;
      for (const auto& s : sv->second)
      {
        const double d = std::fabs(TVector2::Phi_mpi_pi(phi - s.phi));
        if (d < bd)
        {
          bd = d;
          best = &s;
        }
      }
      if (!best)
      {
        m_nmiss++;
        continue;
      }
      double sh = 0;
      for (int k = 0; k < 2; k++)
      {
        const double p[3] = {h->get_x(k), h->get_y(k), h->get_z(k)};
        double q[3];
        for (int i = 0; i < 3; i++)
          q[i] = best->R[3 * i] * p[0] + best->R[3 * i + 1] * p[1] + best->R[3 * i + 2] * p[2] + best->t[i];
        h->set_x(k, q[0]);
        h->set_y(k, q[1]);
        h->set_z(k, q[2]);
        sh += 0.5 *
              std::sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2]));
      }
      m_sum += sh;
      m_n++;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "TPCG4SHIFT hits shifted " << m_n << " mean shift " << (m_n ? m_sum / m_n : 0.)
              << " cm | no surface for layer/side " << m_nmiss << std::endl;
    return 0;
  }

 private:
  struct Surf
  {
    double phi = 0;
    std::array<double, 9> R{};
    std::array<double, 3> t{};
  };
  std::string m_table;
  std::map<int, std::vector<Surf>> m_s;
  std::map<int, double> m_rsum, m_rlay;
  std::map<int, long> m_rn;
  long m_nsurf = 0, m_n = 0, m_nmiss = 0;
  double m_sum = 0;
};
#endif
