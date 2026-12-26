// [emb-shift] pass-1 module: move every MVTX/INTT Geant4 hit so that, read back through the aligned (data)
// reconstruction geometry, it lies where the particle crossed the aligned sensor. Register after G4Setup(), before
// Mvtx_Cells()/Intt_Cells().
// Table (scripts/mkshift.py):
//   SENSOR det layer a b  D00..D22 Dx Dy Dz  W00..W22   D = I*A^-1 (global, cm): ideal surface transform times inverse
//     aligned one
//                                                     W = rotation G4-local -> world of the sensor (fitted from G4
//                                                       hits)
//   BOUNDS det layer index(chip|ladderz) thick_axis u_axis umin umax v_axis vmin vmax   (G4-local, cm; sensitive area)
// For a hit with world entry/exit p0,p1 and G4-local l0,l1: q = D p; l' = l + W^T (q - p); the shifted line is re-cut
// to the original thickness slice [l0[t], l1[t]]; world points are moved consistently. Hits whose new crossing leaves
// the sensitive area are removed.
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <phool/getClass.h>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
class SiG4Shift : public SubsysReco
{
 public:
  SiG4Shift(const std::string& table)
    : SubsysReco("SiG4Shift")
    , m_table(table)
  {
  }
  int Init(PHCompositeNode*) override
  {
    std::ifstream in(m_table);
    std::string line;
    int ns = 0, nb = 0;
    while (std::getline(in, line))
    {
      std::istringstream ss(line);
      std::string k;
      ss >> k;
      if (k == "SENSOR")
      {
        int d, l, a, b;
        ss >> d >> l >> a >> b;
        Sensor s;
        for (auto& x : s.D) ss >> x;
        for (auto& x : s.W) ss >> x;
        m_s[key(d, l, a, b)] = s;
        ns++;
      }
      else if (k == "BOUNDS")
      {
        int d, l, bi;
        Bounds bo;
        ss >> d >> l >> bi >> bo.t >> bo.u >> bo.umin >> bo.umax >> bo.v >> bo.vmin >> bo.vmax;
        m_b[d * 10000 + l * 100 + bi] = bo;
        nb++;
      }
    }
    std::cout << "SIG4SHIFT table " << m_table << " sensors " << ns << " bounds " << nb << std::endl;
    return ns > 0 ? Fun4AllReturnCodes::EVENT_OK : Fun4AllReturnCodes::ABORTRUN;
  }
  int process_event(PHCompositeNode* top) override
  {
    for (int d = 0; d < 2; d++)
    {
      auto* c = findNode::getClass<PHG4HitContainer>(top, d ? "G4HIT_INTT" : "G4HIT_MVTX");
      if (!c) continue;
      auto r = c->getHits();
      bool drop = false;
      for (auto it = r.first; it != r.second; ++it)
      {
        PHG4Hit* h = it->second;
        int l = h->get_layer();
        int a =
            d ? h->get_property_int(PHG4Hit::prop_ladder_phi_index) : h->get_property_int(PHG4Hit::prop_stave_index);
        int b = d ? h->get_property_int(PHG4Hit::prop_ladder_z_index) : h->get_property_int(PHG4Hit::prop_chip_index);
        auto si = m_s.find(key(d, l, a, b));
        auto bi = m_b.find(d * 10000 + l * 100 + b);
        if (si == m_s.end() || bi == m_b.end())
        {
          m_nmiss++;
          continue;
        }
        const Sensor& s = si->second;
        const Bounds& bo = bi->second;
        double p[2][3], lo[2][3], ln[2][3];
        for (int k = 0; k < 2; k++)
        {
          p[k][0] = h->get_x(k);
          p[k][1] = h->get_y(k);
          p[k][2] = h->get_z(k);
          lo[k][0] = h->get_local_x(k);
          lo[k][1] = h->get_local_y(k);
          lo[k][2] = h->get_local_z(k);
          double q[3];
          for (int i = 0; i < 3; i++)
            q[i] = s.D[3 * i] * p[k][0] + s.D[3 * i + 1] * p[k][1] + s.D[3 * i + 2] * p[k][2] + s.D[9 + i];
          double dq[3] = {q[0] - p[k][0], q[1] - p[k][1], q[2] - p[k][2]};
          for (int j = 0; j < 3; j++) ln[k][j] = lo[k][j] + s.W[j] * dq[0] + s.W[3 + j] * dq[1] + s.W[6 + j] * dq[2];
        }  // W^T dq
        const int t = bo.t;
        double den = ln[1][t] - ln[0][t];
        double lc[2][3];
        for (int k = 0; k < 2; k++)
        {
          if (std::fabs(den) > 1e-9)
          {
            double u = (lo[k][t] - ln[0][t]) / den;
            for (int j = 0; j < 3; j++) lc[k][j] = ln[0][j] + u * (ln[1][j] - ln[0][j]);
          }
          else
          {
            for (int j = 0; j < 3; j++) lc[k][j] = ln[k][j];
            lc[k][t] = lo[k][t];
          }
        }
        bool out = false;
        for (int k = 0; k < 2; k++)
        {
          if (lc[k][bo.u] < bo.umin || lc[k][bo.u] > bo.umax || lc[k][bo.v] < bo.vmin || lc[k][bo.v] > bo.vmax)
            out = true;
        }
        double sh = 0;
        for (int j = 0; j < 3; j++) sh += std::pow(0.5 * (lc[0][j] + lc[1][j] - lo[0][j] - lo[1][j]), 2);
        sh = std::sqrt(sh);
        m_sum[d] += sh;
        m_n[d]++;
        if (out)
        {
          h->set_edep(0);
          h->set_eion(0);
          drop = true;
          m_nout[d]++;
          continue;
        }
        for (int k = 0; k < 2; k++)
        {
          double dl[3] = {lc[k][0] - lo[k][0], lc[k][1] - lo[k][1], lc[k][2] - lo[k][2]};
          double dw[3];
          for (int i = 0; i < 3; i++)
            dw[i] = s.W[3 * i] * dl[0] + s.W[3 * i + 1] * dl[1] + s.W[3 * i + 2] * dl[2];  // W dl
          h->set_x(k, p[k][0] + dw[0]);
          h->set_y(k, p[k][1] + dw[1]);
          h->set_z(k, p[k][2] + dw[2]);
          h->set_local_x(k, lc[k][0]);
          h->set_local_y(k, lc[k][1]);
          h->set_local_z(k, lc[k][2]);
        }
      }
      if (drop) c->RemoveZeroEDep();
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode*) override
  {
    for (int d = 0; d < 2; d++)
      printf(
          "SIG4SHIFT %s hits %ld mean local shift %.4f cm removed (left sensitive area) %ld (%.4f) | no table entry %ld\n",
          d ? "INTT" : "MVTX", m_n[d], m_n[d] ? m_sum[d] / m_n[d] : 0., m_nout[d],
          m_n[d] ? double(m_nout[d]) / m_n[d] : 0., m_nmiss);
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  struct Sensor
  {
    std::array<double, 12> D;
    std::array<double, 9> W;
  };
  struct Bounds
  {
    int t, u, v;
    double umin, umax, vmin, vmax;
  };
  static long key(int d, int l, int a, int b) { return ((long) d * 100 + l) * 10000 + a * 100 + b; }
  std::string m_table;
  std::map<long, Sensor> m_s;
  std::map<int, Bounds> m_b;
  long m_n[2] = {0, 0}, m_nout[2] = {0, 0}, m_nmiss = 0;
  double m_sum[2] = {0, 0};
};
