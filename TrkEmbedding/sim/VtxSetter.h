// [emb-prod] pass 1: place each simulated event at the primary vertex of its paired data event (list in DST_COMBINED
//   order)
#include <g4main/PHG4SimpleEventGenerator.h>
#include <phhepmc/PHHepMCGenHelper.h>
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fstream>
class VtxSetter : public SubsysReco
{
 public:
  VtxSetter(PHG4SimpleEventGenerator* g, const std::string& f)
    : SubsysReco("VtxSetter")
    , m_g(g)
  {
    std::ifstream in(f);
    int i, s, nt, ok;
    double x, y, z;
    while (in >> i >> s >> x >> y >> z >> nt >> ok) m_v.push_back({x, y, z, (double) ok});
    std::cout << "VTXSETTER read " << m_v.size() << " vertices from " << f << std::endl;
  }
  int process_event(PHCompositeNode*) override
  {
    if (m_i < m_v.size() && m_v[m_i][3] > 0)
    {
      m_g->set_vertex_distribution_mean(m_v[m_i][0], m_v[m_i][1], m_v[m_i][2]);
      m_g->set_vertex_distribution_width(0., 0., 0.);
      m_nset++;
    }
    else
    {
      m_g->set_vertex_distribution_mean(-0.068, 0.134, -0.7);
      m_g->set_vertex_distribution_width(0.002, 0.002, 7.0);
    }
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "VTXSETTER events " << m_i << " placed at data vertex " << m_nset << std::endl;
    return 0;
  }

 private:
  PHG4SimpleEventGenerator* m_g;
  std::vector<std::array<double, 4>> m_v;
  unsigned int m_i = 0;
  int m_nset = 0;
};

// [emb-v0t] set by V0Filter: previous event rejected -> reuse its data vertex
namespace v0f
{
  inline bool reject = false;
  inline long nacc = 0;
}  // namespace v0f
// [emb-py] same for a HepMC generator (PHPythia8): vertex of the target data crossing, zero width
class VtxSetterPy : public SubsysReco
{
 public:
  VtxSetterPy(PHHepMCGenHelper* g, const std::string& f)
    : SubsysReco("VtxSetterPy")
    , m_g(g)
  {
    std::ifstream in(f);
    int i, s, nt, ok;
    double x, y, z;
    while (in >> i >> s >> x >> y >> z >> nt >> ok) m_v.push_back({x, y, z, (double) ok});
    std::cout << "VTXSETTER read " << m_v.size() << " vertices from " << f << std::endl;
    m_g->set_vertex_distribution_function(PHHepMCGenHelper::Gaus, PHHepMCGenHelper::Gaus, PHHepMCGenHelper::Gaus,
                                          PHHepMCGenHelper::Gaus);
  }
  int process_event(PHCompositeNode*) override
  {
    if (v0f::reject && m_i > 0)
    {
      m_i--;
      m_nset -= (m_v[m_i][3] > 0);
      v0f::reject = false;
    }  // [emb-v0t] retry the same data vertex
    if (m_i < m_v.size() && m_v[m_i][3] > 0)
    {
      m_g->set_vertex_distribution_mean(m_v[m_i][0], m_v[m_i][1], m_v[m_i][2], 0.);
      m_g->set_vertex_distribution_width(0., 0., 0., 0.);
      m_nset++;
    }
    else
    {
      m_g->set_vertex_distribution_mean(-0.068, 0.134, -0.7, 0.);
      m_g->set_vertex_distribution_width(0.002, 0.002, 7.0, 0.);
    }
    m_i++;
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "VTXSETTER events " << m_i << " placed at data vertex " << m_nset << std::endl;
    return 0;
  }

 private:
  PHHepMCGenHelper* m_g;
  std::vector<std::array<double, 4>> m_v;
  unsigned int m_i = 0;
  int m_nset = 0;
};

// [emb-hij] the same for a HepMC input manager (Fun4AllHepMCInputManager, the HIJING events): an input manager reads its
//   event before the modules run, so the constructor sets the vertex of the first event and process_event that of the
//   NEXT one. Counts the events and their impact parameter.
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <phool/getClass.h>
#include <HepMC/GenEvent.h>
#include <HepMC/HeavyIon.h>
class VtxSetterNext : public SubsysReco
{
 public:
  VtxSetterNext(PHHepMCGenHelper* g, const std::string& f, int id)
    : SubsysReco("VtxSetterNext")
    , m_g(g)
    , m_id(id)
  {
    std::ifstream in(f);
    int i, s, nt, ok;
    double x, y, z;
    while (in >> i >> s >> x >> y >> z >> nt >> ok) m_v.push_back({x, y, z, (double) ok});
    std::cout << "VTXSETTER read " << m_v.size() << " vertices from " << f << " (set one event ahead)" << std::endl;
    m_g->set_vertex_distribution_function(PHHepMCGenHelper::Gaus, PHHepMCGenHelper::Gaus, PHHepMCGenHelper::Gaus,
                                          PHHepMCGenHelper::Gaus);
    set(0);
  }
  void set(unsigned int i)
  {
    if (i < m_v.size() && m_v[i][3] > 0)
    {
      m_g->set_vertex_distribution_mean(m_v[i][0], m_v[i][1], m_v[i][2], 0.);
      m_g->set_vertex_distribution_width(0., 0., 0., 0.);
    }
    else
    {
      m_g->set_vertex_distribution_mean(-0.068, 0.134, -0.7, 0.);
      m_g->set_vertex_distribution_width(0.002, 0.002, 7.0, 0.);
    }
  }
  int process_event(PHCompositeNode* top) override
  {
    auto* gm = findNode::getClass<PHHepMCGenEventMap>(top, "PHHepMCGenEventMap");
    PHHepMCGenEvent* ge = gm ? gm->get(m_id) : nullptr;
    if (ge && ge->getEvent())
    {
      m_nev++;
      const double b = ge->getEvent()->heavy_ion() ? ge->getEvent()->heavy_ion()->impact_parameter() : -1.;
      m_bmin = std::min(m_bmin, b);
      m_bmax = std::max(m_bmax, b);
      const auto& v = ge->get_collision_vertex();
      if (m_i < m_v.size() && m_v[m_i][3] > 0)
      {
        m_nset++;
        if (std::fabs(v.x() - m_v[m_i][0]) < 1e-5 && std::fabs(v.y() - m_v[m_i][1]) < 1e-5 &&
            std::fabs(v.z() - m_v[m_i][2]) < 1e-5)
          m_nok++;
      }
    }
    m_i++;
    set(m_i);
    return 0;
  }
  int End(PHCompositeNode*) override
  {
    std::cout << "VTXSETTER events " << m_i << " | HIJING events on the node tree " << m_nev << ", impact parameter "
              << m_bmin << "-" << m_bmax << " fm | with a target vertex " << m_nset << ", placed there " << m_nok
              << std::endl;
    return 0;
  }

 private:
  PHHepMCGenHelper* m_g;
  int m_id;
  std::vector<std::array<double, 4>> m_v;
  unsigned int m_i = 0;
  int m_nev = 0, m_nset = 0, m_nok = 0;
  double m_bmin = 1e9, m_bmax = -1e9;
};
