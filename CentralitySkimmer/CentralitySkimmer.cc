#include "CentralitySkimmer.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>
#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>
#include <epd/EpdGeom.h>
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>
#include <zdcinfo/Zdcinfo.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TFile.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iterator>
#include <limits>

namespace
{
  const float kNaN = std::numeric_limits<float>::quiet_NaN();
}

CentralitySkimmer::CentralitySkimmer(const std::string &outfile, const std::string &name)
  : SubsysReco(name)
  , m_outfile(outfile)
{
}

int CentralitySkimmer::Init(PHCompositeNode * /*topNode*/)
{
  m_file = TFile::Open(m_outfile.c_str(), "RECREATE");
  if (!m_file || m_file->IsZombie())
  {
    std::cout << PHWHERE << " cannot open " << m_outfile << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_file->SetCompressionSettings(505);  // zstd
  m_tree = new TTree("centTree", "one row per trigger; join on run and bco");

  m_tree->Branch("run", &b_run, "run/I");
  m_tree->Branch("segment", &b_segment, "segment/I");
  m_tree->Branch("evt", &b_evt, "evt/I");
  m_tree->Branch("bco", &b_bco, "bco/l");
  m_tree->Branch("trigLive", &b_trigLive, "trigLive/l");
  m_tree->Branch("trigScaled", &b_trigScaled, "trigScaled/l");

  m_tree->Branch("isMB", &b_isMB, "isMB/O");
  m_tree->Branch("centBin", &b_centBin, "centBin/I");
  m_tree->Branch("centCharge", &b_centCharge, "centCharge/F");

  // "/f[0,0,12]": float written with a 12-bit mantissa (0.02% precision)
  m_tree->Branch("mbdZ", &b_mbdZ, "mbdZ/F");
  m_tree->Branch("mbdZerr", &b_mbdZerr, "mbdZerr/F");
  m_tree->Branch("mbdT0", &b_mbdT0, "mbdT0/F");
  m_tree->Branch("mbdN", b_mbdN, "mbdN[2]/S");
  m_tree->Branch("mbdQ", b_mbdQ, "mbdQ[2]/F");
  m_tree->Branch("mbdT", b_mbdT, "mbdT[2]/F");
  m_tree->Branch("mbdPmtQ", b_mbdPmtQ, Form("mbdPmtQ[%d]/f[0,0,12]", NMBD));
  m_tree->Branch("mbdPmtT", b_mbdPmtT, Form("mbdPmtT[%d]/f[0,0,12]", NMBD));

  m_tree->Branch("epdE", b_epdE, Form("epdE[2][%d]/f[0,0,12]", NRING));
  m_tree->Branch("epdEtrunc", b_epdEtrunc, Form("epdEtrunc[2][%d]/f[0,0,12]", NRING));
  m_tree->Branch("epdN", b_epdN, Form("epdN[2][%d]/S", NRING));

  m_tree->Branch("epdQx", b_epdQx, Form("epdQx[%d][2][%d]/f[0,0,12]", NHARM, NRING));
  m_tree->Branch("epdQy", b_epdQy, Form("epdQy[%d][2][%d]/f[0,0,12]", NHARM, NRING));

  m_tree->Branch("zdcE", b_zdcE, "zdcE[2]/F");
  m_tree->Branch("zdcAdc", b_zdcAdc, Form("zdcAdc[2][%d]/F", NZDC));
  return Fun4AllReturnCodes::EVENT_OK;
}

void CentralitySkimmer::ClearRow()
{
  b_run = 0;
  b_evt = -1;
  b_segment = m_segment;
  b_bco = ~0ULL;
  b_trigLive = b_trigScaled = 0;
  b_isMB = false;
  b_centBin = -1;
  b_centCharge = kNaN;
  b_mbdZ = b_mbdZerr = b_mbdT0 = kNaN;
  for (int s = 0; s < 2; s++)
  {
    b_mbdN[s] = 0;
    b_mbdQ[s] = 0;
    b_mbdT[s] = kNaN;
    b_zdcE[s] = kNaN;
    std::fill(std::begin(b_zdcAdc[s]), std::end(b_zdcAdc[s]), kNaN);
    std::fill(std::begin(b_epdE[s]), std::end(b_epdE[s]), 0.);
    std::fill(std::begin(b_epdEtrunc[s]), std::end(b_epdEtrunc[s]), 0.);
    std::fill(std::begin(b_epdN[s]), std::end(b_epdN[s]), 0);
  }
  std::fill(&b_epdQx[0][0][0], &b_epdQx[0][0][0] + NHARM * 2 * NRING, 0.);
  std::fill(&b_epdQy[0][0][0], &b_epdQy[0][0][0] + NHARM * 2 * NRING, 0.);
  std::fill(std::begin(b_mbdPmtQ), std::end(b_mbdPmtQ), 0.);
  std::fill(std::begin(b_mbdPmtT), std::end(b_mbdPmtT), 0.);
}

int CentralitySkimmer::process_event(PHCompositeNode *topNode)
{
  ClearRow();
  m_nEvents++;

  auto *header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  auto *gl1 = findNode::getClass<Gl1Packet>(topNode, 14001);
  if (!gl1)
  {
    gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
  }
  auto *mbinfo = findNode::getClass<MinimumBiasInfo>(topNode, "MinimumBiasInfo");
  auto *cent = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
  auto *mbdout = findNode::getClass<MbdOut>(topNode, "MbdOut");
  auto *pmts = findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer");
  auto *epd = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_SEPD");
  auto *epdgeom = findNode::getClass<EpdGeom>(topNode, "TOWERGEOM_EPD");
  auto *zdc = findNode::getClass<Zdcinfo>(topNode, "Zdcinfo");
  auto *zdctowers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERS_ZDC");
  if (!header || !gl1 || !mbinfo || !cent || !mbdout || !pmts || !epd || !epdgeom || !zdc || !zdctowers)
  {
    if (m_nMissing++ == 0)
    {
      std::cout << PHWHERE << " missing node(s):" << (header ? "" : " EventHeader") << (gl1 ? "" : " Gl1Packet")
                << (mbinfo ? "" : " MinimumBiasInfo") << (cent ? "" : " CentralityInfo") << (mbdout ? "" : " MbdOut")
                << (pmts ? "" : " MbdPmtContainer") << (epd ? "" : " TOWERINFO_CALIB_SEPD") << (epdgeom ? "" : " TOWERGEOM_EPD") << (zdc ? "" : " Zdcinfo")
                << (zdctowers ? "" : " TOWERS_ZDC") << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }

  b_isMB = mbinfo->isAuAuMinimumBias();
  if (b_isMB)
  {
    m_nMinBias++;
  }
  else if (m_minBiasOnly)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  b_run = header->get_RunNumber();
  b_evt = header->get_EvtSequence();
  b_bco = gl1->lValue(0, "BCO");
  b_trigLive = gl1->lValue(0, "LiveVector");
  b_trigScaled = gl1->lValue(0, "ScaledVector");

  if (cent->has_centrality_bin(CentralityInfo::PROP::mbd_NS))
  {
    b_centBin = cent->get_centrality_bin(CentralityInfo::PROP::mbd_NS);
  }
  if (cent->has_quantity(CentralityInfo::PROP::mbd_NS))
  {
    b_centCharge = cent->get_quantity(CentralityInfo::PROP::mbd_NS);
  }

  b_mbdZ = mbdout->get_zvtx();
  b_mbdZerr = mbdout->get_zvtxerr();
  b_mbdT0 = mbdout->get_t0();
  for (int s = 0; s < 2; s++)
  {
    b_mbdN[s] = mbdout->get_npmt(s);
    b_mbdQ[s] = mbdout->get_q(s);
    b_mbdT[s] = mbdout->get_time(s);
  }
  for (int i = 0; i < NMBD; i++)
  {
    const MbdPmtHit *hit = pmts->get_pmt(i);
    b_mbdPmtQ[i] = hit->get_q();
    b_mbdPmtT[i] = hit->get_time();
  }

  const unsigned int ntiles = epd->size();
  for (unsigned int ch = 0; ch < ntiles; ch++)
  {
    const TowerInfo *tile = epd->get_tower_at_channel(ch);
    if (tile->get_isHot() || tile->get_isNoCalib() || tile->get_isNotInstr())
    {
      continue;
    }
    const float e = const_cast<TowerInfo *>(tile)->get_energy();
    if (!(e > m_epdThreshold))  // also skips NaN
    {
      continue;
    }
    const unsigned int key = TowerInfoDefs::encode_epd(ch);
    const unsigned int arm = TowerInfoDefs::get_epd_arm(key);
    const unsigned int ring = TowerInfoDefs::get_epd_rbin(key);
    if (arm > 1 || ring >= static_cast<unsigned int>(NRING))
    {
      continue;
    }
    const float w = std::min(e, m_epdCap);
    b_epdE[arm][ring] += w;
    b_epdEtrunc[arm][ring] += std::min(e, m_epdTruncCap);
    b_epdN[arm][ring]++;
    const double phi = epdgeom->get_phi(key);
    for (int n = 0; n < NHARM; n++)
    {
      b_epdQx[n][arm][ring] += w * std::cos((n + 1) * phi);
      b_epdQy[n][arm][ring] += w * std::sin((n + 1) * phi);
    }
  }

  // ZDC towers: channels 0, 2, 4 south and 8, 10, 12 north are the high-gain signals of the three modules,
  // the ones ZdcReco sums
  for (int s = 0; s < 2; s++)
  {
    b_zdcE[s] = zdc->get_zdc_energy(s);
    for (int m = 0; m < NZDC; m++)
    {
      b_zdcAdc[s][m] = zdctowers->get_tower_at_channel(8 * s + 2 * m)->get_energy();
    }
  }

  m_tree->Fill();
  m_nWritten++;
  return Fun4AllReturnCodes::EVENT_OK;
}

int CentralitySkimmer::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "CentralitySkimmer: events seen " << m_nEvents << ", written " << m_nWritten << ", minimum bias "
            << m_nMinBias << ", missing nodes " << m_nMissing << std::endl;
  if (m_file)
  {
    m_file->cd();
    TNamed settings("CentralitySkimmerSettings", Form("epdThreshold=%g nMIP; epdCap=%g nMIP; epdTruncCap=%g nMIP; minBiasOnly=%s", m_epdThreshold, m_epdCap, m_epdTruncCap, m_minBiasOnly ? "true" : "false"));
    settings.Write();
    m_tree->Write();
    m_file->Close();
    delete m_file;
    m_file = nullptr;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
