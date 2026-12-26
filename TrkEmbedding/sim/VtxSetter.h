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
