#ifndef JETMETATEST_JETMETATEST_H
#define JETMETATEST_JETMETATEST_H

#include <fun4all/SubsysReco.h>

#include <string>
#include <vector>

class PHCompositeNode;
class TTree;

// Minimal jet TTree maker for the MetaDataTree tutorial.
// One entry per event: the jets of one JetContainer (pt, eta, phi, e).
// The output file is opened through PHTFileServer, so MetaDataTreeWriter can add its
// "provenance" tree to the SAME file by being given the same file name.
class JetMetaTest : public SubsysReco
{
 public:
  explicit JetMetaTest(const std::string &name = "JetMetaTest", const std::string &outfile = "jettree.root");
  ~JetMetaTest() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_jet_node(const std::string &node) { m_jetNode = node; }
  void set_min_pt(float pt) { m_minPt = pt; }

 private:
  std::string m_outfile;
  std::string m_jetNode{"AntiKt_Tower_r04"};
  float m_minPt{5.0};

  TTree *m_tree{nullptr};
  int m_event{0};
  std::vector<float> m_pt;
  std::vector<float> m_eta;
  std::vector<float> m_phi;
  std::vector<float> m_e;
};

#endif
