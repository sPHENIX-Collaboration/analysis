#include "TriggerLumiCount.h"

#include <ffarawobjects/Gl1Packet.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/getClass.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>

namespace
{
  const float zcut[TriggerLumiCount::NZ - 1] = {30, 60, 200, 10, 1000};
}

TriggerLumiCount::TriggerLumiCount(const std::string &outfile, const std::string &name)
  : SubsysReco(name)
  , m_outfile(outfile)
{
}

int TriggerLumiCount::Init(PHCompositeNode * /*topNode*/)
{
  m_file = TFile::Open(m_outfile.c_str(), "RECREATE");
  m_tree = new TTree("lumi", "luminosity counts, one entry per DST segment");
  m_tree->Branch("run", &m_run, "run/I");
  m_tree->Branch("seg", &m_seg, "seg/I");
  m_tree->Branch("nevt", &m_nevt, "nevt/l");
  m_tree->Branch("nlowlive", &m_nlowlive, "nlowlive/l");
  m_tree->Branch("bco", m_bco, "bco[2]/l");
  m_tree->Branch("raw", m_raw, "raw[2][64]/l");
  m_tree->Branch("live", m_live, "live[2][64]/l");
  m_tree->Branch("scaled", m_scaled, "scaled[2][64]/l");
  m_tree->Branch("counts", m_counts, "counts[6][64]/l");
  m_tree->Branch("bunch", m_bunch, "bunch[121]/l");
  m_tree->Branch("nbunch", &m_nbunch, "nbunch/I");
  m_tree->Branch("ps", m_ps, "ps[64]/D");
  ResetCounters();
  return Fun4AllReturnCodes::EVENT_OK;
}

int TriggerLumiCount::process_event(PHCompositeNode *topNode)
{
  Gl1Packet *gl1 = findNode::getClass<Gl1Packet>(topNode, "14001");
  if (!gl1)
  {
    gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
  }
  if (!gl1)
  {
    std::cout << Name() << ": no GL1 packet, stop" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const int k = (m_nevt == 0) ? 0 : 1;
  for (int kk = k; kk < 2; ++kk)
  {
    m_bco[kk] = gl1->lValue(0, "BCO");
    for (int i = 0; i < 64; ++i)
    {
      m_raw[kk][i] = gl1->lValue(i, 0);
      m_live[kk][i] = gl1->lValue(i, 1);
      m_scaled[kk][i] = gl1->lValue(i, 2);
    }
  }

  const int64_t bunch = gl1->lValue(0, "BunchNumber");
  if (bunch >= 0 && bunch < 121)
  {
    ++m_bunch[bunch];
  }

  // livetime check, same arithmetic as triggercountmodule
  bool lowlive = false;
  if (m_clt && m_nevt != 0)
  {
    float ld18 = m_live[1][18] - m_live[0][18];
    float ld22 = m_live[1][22] - m_live[0][22];
    float rd18 = m_raw[1][18] - m_raw[0][18];
    float rd22 = m_raw[1][22] - m_raw[0][22];
    float lt18 = ld18 / rd18;
    float lt22 = ld22 / rd22;
    lowlive = (lt18 < 0.1 || lt22 < 0.1);
  }
  ++m_nevt;
  if (lowlive)
  {
    ++m_nlowlive;
    return Fun4AllReturnCodes::EVENT_OK;
  }

  // MBD z vertex, only if the vertex was reconstructed
  float z = NAN;
  GlobalVertexMap *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (vmap && !vmap->empty())
  {
    GlobalVertex *gv = vmap->begin()->second;
    if (gv)
    {
      for (auto it = gv->find_vertexes(GlobalVertex::MBD); it != gv->end_vertexes(); ++it)
      {
        if (it->first != GlobalVertex::MBD)
        {
          continue;
        }
        for (const auto *v : it->second)
        {
          if (v)
          {
            z = v->get_z();
          }
        }
      }
    }
  }

  const uint64_t trig = gl1->getScaledVector();
  for (int i = 0; i < 64; ++i)
  {
    if (!((trig >> i) & 1U))
    {
      continue;
    }
    ++m_counts[NZ - 1][i];
    if (std::isnan(z))
    {
      continue;
    }
    for (int iz = 0; iz < NZ - 1; ++iz)
    {
      if (std::fabs(z) < zcut[iz])
      {
        ++m_counts[iz][i];
      }
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void TriggerLumiCount::EndSegment(int run, int segment)
{
  if (m_nevt == 0)
  {
    return;
  }
  m_run = run;
  m_seg = segment;
  for (int i = 0; i < 64; ++i)
  {
    const uint64_t ds = m_scaled[1][i] - m_scaled[0][i];
    m_ps[i] = (ds == 0) ? 0 : static_cast<double>(m_live[1][i] - m_live[0][i]) / ds;
  }
  uint64_t total = 0;
  for (auto b : m_bunch)
  {
    total += b;
  }
  const int avg = static_cast<int>(total / 121.0);
  m_nbunch = 0;
  for (auto b : m_bunch)
  {
    if (b > static_cast<uint64_t>(avg / 5))
    {
      ++m_nbunch;
    }
  }
  m_tree->Fill();
  ResetCounters();
}

int TriggerLumiCount::End(PHCompositeNode * /*topNode*/)
{
  m_file->cd();
  m_tree->Write();
  m_file->Close();
  return Fun4AllReturnCodes::EVENT_OK;
}

void TriggerLumiCount::ResetCounters()
{
  m_nevt = 0;
  m_nlowlive = 0;
  for (int k = 0; k < 2; ++k)
  {
    m_bco[k] = 0;
    for (int i = 0; i < 64; ++i)
    {
      m_raw[k][i] = 0;
      m_live[k][i] = 0;
      m_scaled[k][i] = 0;
    }
  }
  for (auto &row : m_counts)
  {
    for (auto &c : row)
    {
      c = 0;
    }
  }
  for (auto &b : m_bunch)
  {
    b = 0;
  }
  m_nbunch = 0;
  for (auto &p : m_ps)
  {
    p = 0;
  }
}
