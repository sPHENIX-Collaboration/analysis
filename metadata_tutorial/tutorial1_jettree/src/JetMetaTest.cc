#include "JetMetaTest.h"

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <TTree.h>

#include <iostream>

JetMetaTest::JetMetaTest(const std::string &name, const std::string &outfile)
  : SubsysReco(name)
  , m_outfile(outfile)
{
}

int JetMetaTest::Init(PHCompositeNode * /*topNode*/)
{
  // 1) open the output file through PHTFileServer (NOT new TFile).
  //    open() also cd's into the file, so the TTree made next belongs to it.
  PHTFileServer::open(m_outfile, "RECREATE");

  m_tree = new TTree("ttree", "jets per event");
  m_tree->Branch("event", &m_event);
  m_tree->Branch("jet_pt", &m_pt);
  m_tree->Branch("jet_eta", &m_eta);
  m_tree->Branch("jet_phi", &m_phi);
  m_tree->Branch("jet_e", &m_e);
  return Fun4AllReturnCodes::EVENT_OK;
}

int JetMetaTest::process_event(PHCompositeNode *topNode)
{
  m_pt.clear();
  m_eta.clear();
  m_phi.clear();
  m_e.clear();

  auto *jets = findNode::getClass<JetContainer>(topNode, m_jetNode);
  if (!jets)
  {
    std::cout << Name() << ": no JetContainer " << m_jetNode << " on the node tree" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  for (auto *jet : *jets)
  {
    if (jet->get_pt() < m_minPt)
    {
      continue;
    }
    m_pt.push_back(jet->get_pt());
    m_eta.push_back(jet->get_eta());
    m_phi.push_back(jet->get_phi());
    m_e.push_back(jet->get_e());
  }
  m_tree->Fill();
  ++m_event;
  return Fun4AllReturnCodes::EVENT_OK;
}

int JetMetaTest::End(PHCompositeNode * /*topNode*/)
{
  // 2) no m_tree->Write() and no Close(): PHTFileServer writes the file (with the jet tree
  //    and, if MetaDataTreeWriter shares it, the provenance tree) when its last user calls write().
  PHTFileServer::write(m_outfile);
  return Fun4AllReturnCodes::EVENT_OK;
}
