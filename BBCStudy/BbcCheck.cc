#include "BbcCheck.h"
#include "OnnxInfer.h"

#include <phool/phool.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>
#include <fun4all/Fun4AllServer.h>
#include <ffaobjects/EventHeaderv1.h>
#include <ffarawobjects/Gl1Packet.h>
#include <fun4all/Fun4AllReturnCodes.h>

#include <mbd/MbdDefs.h>
#include <mbd/MbdOut.h>
#include <mbd/MbdOutV2.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>
#include <mbd/MbdPmtContainerV1.h>
#include <mbd/MbdPmtHitV1.h>
#include <mbd/MbdRawContainer.h>
#include <mbd/MbdRawHit.h>
#include <mbd/MbdGeomV2.h>
#include <mbd/MbdCalib.h>
#include <mbd/MbdEvent.h>
#include <mbd/MbdReco.h>
#include <mbd/MbdSig.h>

#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfo.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/MbdVertex.h>

#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TString.h>
#include <TLorentzVector.h>
//#include <TMath.h>
#include <TSystem.h>

#include <iostream>
#include <cmath>
#include <cstdio>

using namespace std;
using namespace MbdDefs;

//____________________________________
BbcCheck::BbcCheck(const string &name) : SubsysReco(name),
    f_evt( 0 ),
    _tres( 0.05 ),
    _savefname( "bbcstudy.root" ),
    _savefile( 0 )
{ 
  onnx = new OnnxInfer("/sphenix/user/chiu/machinelearn/mbd_pileup/LightGBMLarge.onnx");
}

//___________________________________
int BbcCheck::Init(PHCompositeNode *topNode)
{
  cout << PHWHERE << " Saving to file " << _savefname << endl;
  //PHTFileServer::get().open( _outfile, "RECREATE");
  _savefile = new TFile( _savefname.c_str(), "RECREATE" );

  _mbdgeom = new MbdGeomV2();

  TString name, title;
  for (int ifeech=0; ifeech<256; ifeech++)
  {
    name = "h_tratio"; name += ifeech;
    h_tratio[ifeech] = new TH1F(name,name,1000,-1.0,1.0);
    h_tratio[ifeech]->SetXTitle("ratio");
    h_tratio[ifeech]->SetTitle( name );
    h_tratio[ifeech]->SetLineColor(4);

    name = "h2_tratio"; name += ifeech;
    h2_tratio[ifeech] = new TH2F(name,name,1510,-100,15000,1000,0,0.2);
    h2_tratio[ifeech]->SetXTitle("tdc");
    h2_tratio[ifeech]->SetYTitle("ratio");
    h2_tratio[ifeech]->SetTitle( name );

  }

  name = "h_badc_all";
  title = "bbc adc, all pmts";
  h_badc_all = new TH1F(name,title,1600,0,16000);

  for (int ipmt=0; ipmt<128; ipmt++)
  {
    name = "h_q"; name += ipmt;
    title = "bbc charge, ch "; title += ipmt;
    h_bbcq[ipmt] = new TH1F(name,title,1200,0,120);

    name = "h_badc"; name += ipmt;
    title = "mbd adc, feech "; title += ipmt;
    h_badc[ipmt] = new TH1F(name,title,1600,0,16000);

    name = "h_bttdc"; name += ipmt;
    title = "mbd ttdc, pmt "; title += ipmt;
    h_bttdc[ipmt] = new TH1F(name,title,1600,0,16000);

    // TGraph to track mean of bbcq distribution
    name = "g_bbcq"; name += ipmt;
    title = "mbdq, ch "; title += ipmt;
    g_bbcq[ipmt] = new TGraphErrors();
    g_bbcq[ipmt]->SetName(name);
    g_bbcq[ipmt]->SetTitle(name);

    /*
    name = "h_tdiff_ch"; name += ipmt;
    title = "tdiff, ch "; title += ipmt;
    h_tdiff_ch[ipmt] = new TH1F(name,title,600,-3,3);
    */

    name = "h_chi2ndf"; name += ipmt;
    h_chi2ndf[ipmt] = new TH1F(name,name,1024,0,40.96);
    h_chi2ndf[ipmt]->SetXTitle("chi2/ndf");
    h_chi2ndf[ipmt]->SetTitle( name );

    name = "h_fitinfo"; name += ipmt;
    h_fitinfo[ipmt] = new TH1F(name,name,16,0,16);
    h_fitinfo[ipmt]->SetXTitle("fit info");
    h_fitinfo[ipmt]->SetTitle( name );
  }

  for (int iarm=0; iarm<2; iarm++)
  {
    name = "h_bbcqtot"; name += iarm;
    title = "mbd charge, arm "; title += iarm;
    h_bbcqtot[iarm] = new TH1F(name,title,1800,0,1800); // npe for 1 mip = 120, and up to 30 mips are possible

    name = "h2_bbcqtot_bz"; name += iarm;
    title = "mbd charge, arm "; title += iarm; title += " vs z";
    h2_bbcqtot_bz[iarm] = new TH2F(name,title,20,-50.,50.,1200,0.,3600.);

    // nhits
    name = "h_bn"; name += iarm;
    title = "mbd npmt, arm "; title += iarm;
    h_bbcn[iarm] = new TH1F(name,title,65,-0.5,64.5); // npe for 1 mip = 120, and up to 30 mips are possible

    //
    name = "hevt_bbct"; name += iarm;
    title = "mbd times, arm "; title += iarm;
    hevt_bbct[iarm] = new TH1F(name,title,230,-11.5,11.5);
    hevt_bbct[iarm]->SetLineColor(4);
  }
  h_bbcqsum = new TH1F("h_bbcqsum","MBD.N + MBD.S charge",3600,0.,3600.);
  h2_bbcqsum = new TH2F("h2_bbcqsum","MBD.N vs MBD.S charge",1800,0.,1800.,1800,0.,1800.);

  h2_bbcqsum_bz = new TH2F("h2_bbcqsum_bz","BBCQsum vs z",20,-50.,50.,1200,0.,3600.);

  h_bbcnsum = new TH1F("h_bbcnsum","MBD npmt",129,-0.5,128.5);
  h2_bbcnsum = new TH2F("h2_bbcnsum","MBD N vs S npmt",65,-0.5,64.5,65,-0.5,64.5);

  h_zdcetot = new TH1F("h_zdcetot","ZDC Total Energy",820,4050,-50);
  h_zdces = new TH1F("h_zdces","ZDC.S Energy",500,250,0);
  h_zdcen = new TH1F("h_zdcen","ZDC.N Energy",500,250,0);
  h_zdctime = new TH1F("h_zdctime","ZDC Time",400,-20,20);
  h_zdcts = new TH1F("h_zdcts","ZDC.S Time",400,-20,20);
  h_zdctn = new TH1F("h_zdctn","ZDC.N Time",400,-20,20);
  for (int izdc=0; izdc<52; izdc++)
  {
    name = "h_zdce"; name += izdc;
    h_zdce[izdc] = new TH1F(name,name,500,250,0);
    name = "h_zdct"; name += izdc;
    h_zdct[izdc] = new TH1F(name,name,400,-20,20);
  }

  h_emcale = new TH1F("h_emcale","Emcal Energy",30000,-100,2900);
  h_emcale->SetXTitle("EMCal E_{tot} [GeV]");

  h2_emcale_bbcqsum = new TH2F("h2_emcale_bbcqsum","EMCal E_{tot} vs MBD Q_{sum}",900,0.,3600.,750,-100.,2900.);
  h2_emcale_bbcqsum->SetXTitle("MBD Q_{N}+Q_{S}");
  h2_emcale_bbcqsum->SetYTitle("EMCal E_{tot} [GeV]");

  h_ohcale = new TH1F("h_ohcale","OHCAL Energy",10000,-100,900);

  h_ihcale = new TH1F("h_ihcale","IHCAL Energy",10000,-100,900);

  h_bz = new TH1F("h_bz","MBD z-vertex",2400,-300,300);
  h_bz->SetXTitle("z_{VTX} [cm]");
  h_bpmt_bad = new TH1F("h_bpmt_bad","PMT for BAD MBD z-vertex",128,0,128);

  h_bt0 = new TH1F("h_bt0","MBD t0",2400,-30,30);
  h_bt0->SetXTitle("t_{0} [ns]");
  h_bts = new TH1F("h_bts","MBD t_{S}",2400,-30,30);
  h_bts->SetXTitle("t_{S} [ns]");
  h_btn = new TH1F("h_btn","MBD t_{N}",2400,-30,30);
  h_btn->SetXTitle("t_{N} [ns]");
  
  for (int ipmt=0; ipmt<128; ipmt++)
  {
    name = "h2_slew"; name += ipmt;
    title = "slew curve, ch "; title += ipmt;
    h2_slew[ipmt] = new TH2F(name,title,4000,-0.5,16000-0.5,500,-1,3);

    name = "h2_tqtt"; name += ipmt;
    title = "tq vs tt, ch "; title += ipmt;
    h2_tqtt[ipmt] = new TH2F(name,title,1000,-16.,16.,1000,-16.,16.);
    h2_tqtt[ipmt]->SetXTitle("tt [ns]");
    h2_tqtt[ipmt]->SetYTitle("tq [ns]");

    name = "h2_tqttdiff"; name += ipmt;
    title = "tq-tt vs tt, ch "; title += ipmt;
    h2_tqttdiff[ipmt] = new TH2F(name,title,1000,-16.,16.,600,-5.,5.);
    h2_tqttdiff[ipmt]->SetXTitle("tq [ns]");
    h2_tqttdiff[ipmt]->SetYTitle("tq-tt [ns]");

    name = "h_tqtt"; name += ipmt;
    title = "tq-tt, ch "; title += ipmt;
    h_tqttdiff[ipmt] = new TH1F(name,title,400,-2.0,2.0);
  }
  h2_tq = new TH2F("h2_tq","ch vs tq",900,-30,30,128,-0.5,128-0.5);
  h2_tt = new TH2F("h2_tt","ch vs tt",900,-30,30,128,-0.5,128-0.5);
  h2_tt->SetXTitle("tt [ns]");
  h2_tt->SetYTitle("ch");
  h2_tq->SetXTitle("tq [ns]");
  h2_tq->SetYTitle("ch");

  gaussian = new TF1("gaussian","gaus",0,20);
  gaussian->FixParameter(2,0.05);   // set sigma to 50 ps

  c_bbct = new TCanvas("c_bbct","BBC Times",1200,800);
  c_bbct->Divide(1,2);

  // Get the MbdReco Instance
  //chiu
  /*
  Fun4AllServer *se = Fun4AllServer::instance();
  if ( se )
  {
    SubsysReco *subsys = se->getSubsysReco("MbdReco");
    if (subsys)
    {
      MbdReco *mbdreco = dynamic_cast<MbdReco*>(subsys);
      if (mbdreco)
      {
        _mbdevent = mbdreco->GetMbdEvent();
      }
    }
  }
  */

  return 0;
}

//___________________________________
int BbcCheck::InitRun(PHCompositeNode *topNode)
{
  recoConsts *rc = recoConsts::instance();
  f_run = rc->get_IntFlag("RUNNUMBER");

  delete _mbdcal;
  _mbdcal = new MbdCalib();
  _mbdcal->Download_All();

  GetNodes(topNode);

  _savefile->cd();

  // MBD triggers
  if ( f_run>40000 && f_run<=54962 )
  {
    // run2
    _runyear = 2;

    mbdtrigbits.push_back(0x0400);    // MBDNS>=1(pp) or 2(AuAu)
    mbdtrigbits.push_back(0x0800);    // MBDNS>=2(pp) or 1(AuAu)
    mbdtrigbits.push_back(0x1000);    // MBD60 (or MBD10)
    mbdtrigbits.push_back(0x2000);    // MBD30 (or MBD30)
    mbdtrigbits.push_back(0x4000);    // MBD10 (or MBD60)
  }
  else if ( f_run>66000 && f_run<99999 )
  {
    // run3
    _runyear = 3;

    mbdtrigbits.push_back(0x0100);    // MBDNS>=1(pp) or 2(AuAu)
    mbdtrigbits.push_back(0x0200);    // MBDNS>=2(pp) or 1(AuAu)
    mbdtrigbits.push_back(0x0400);    // MBDNS>=1(pp) or 2(AuAu)
    mbdtrigbits.push_back(0x0800);    // MBDNS>=2(pp) or 1(AuAu)
    mbdtrigbits.push_back(0x1000);    // MBD60 (or MBD10)
    mbdtrigbits.push_back(0x2000);    // MBD30 (or MBD30)
    mbdtrigbits.push_back(0x4000);    // MBD10 (or MBD60)
    mbdtrigbits.push_back(0x8000);    // MBD10 (or MBD60)
  }

  TString name;
  TString title;
  for (size_t itrig=0; itrig<mbdtrigbits.size(); itrig++)
  {
    name = "h_bz"; name += itrig;
    title = "MBD z-vertex, strig "; title += itrig;
    TH1 *htemp = new TH1F(name,title,2400,-300,300);
    htemp->SetXTitle("z_{VTX} [cm]");
    htemp->SetLineColor(itrig+1);
    h_bztrig.push_back( htemp );

    name = "h_bzl"; name += itrig;
    title = "MBD z-vertex, ltrig "; title += itrig;
    htemp = new TH1F(name,title,2400,-300,300);
    htemp->SetXTitle("z_{VTX} [cm]");
    htemp->SetLineColor(itrig+1);
    h_bzltrig.push_back( htemp );

    name = "h_bt0"; name += itrig;
    title = "MBD t0, strig "; title += itrig;
    htemp = new TH1F(name,title,2400,-30,30);
    htemp->SetXTitle("t_{0} [ns]");
    htemp->SetLineColor(itrig+1);
    h_bt0trig.push_back( htemp );
  }

  _tree = new TTree("t","BbcCheck");
  _tree->Branch("run",&f_run,"run/I");
  _tree->Branch("ch",&f_ch,"ch/I");
  _tree->Branch("qmean",&f_qmean,"qmean/F");
  _tree->Branch("qmerr",&f_qmerr,"qmerr/F");

  return 0;
}

//__________________________________
//Call user instructions for every event
int BbcCheck::process_event(PHCompositeNode *topNode)
{
  GetNodes(topNode);

  nprocessed++;

  if ( _rawtree_flag && _tree2==nullptr )
  {
    TDirectory *origdir = gDirectory;
    _savefile->cd();

    _tree2 = new TTree("t2","BbcCheck Event Tree");
    _tree2->Branch("run",&f_run,"run/I");
    _tree2->Branch("evt",&f_evt,"evt/I");
    _tree2->Branch("cross",&f_cross,"cross/S");
    _tree2->Branch("rtrig",&f_rtrig,"rtrig/l");
    _tree2->Branch("ltrig",&f_ltrig,"ltrig/l");
    _tree2->Branch("strig",&f_strig,"strig/l");
    _tree2->Branch("emcale",&f_emcale,"emcale/F");
    //_tree2->Branch("bz",&f_bz,"bz/F");
    //_tree2->Branch("m",_mbdout);
    //MbdOutV2 *mbdoutv2 = static_cast<MbdOutV2*>(_mbdout);
    //_tree2->Branch("m","MbdOutV2",&mbdoutv2);
    assert( _mbdout != nullptr );
    _tree2->Branch("m","MbdOutV2",&_mbdout);
    
    //assert( _mbdpmts != nullptr );
    //_tree2->Branch("pmts","MbdPmtSimContainerV1",&_mbdpmts);  // need to add in check for simdst or not
    //_tree2->Branch("pmts","MbdPmtContainerV1",&_mbdpmts);

    origdir->cd();
  }

  f_evt = _evtheader->get_EvtSequence();
  if (f_evt%1000==0) cout << PHWHERE << "Event " << f_evt << "\t" << ", nprocessed = " << nprocessed << endl;

  // Only use MBDNS and CLOCK triggered events
  if ( _gl1raw != nullptr )
  {
    const uint64_t CLOCK = 0x1;        // ZDCNS trigger bits (run3auau)

    uint64_t MBDTRIGS = 0xfc00;        // MBDNS trigger bits
    uint64_t MBDWIDE = 0x4c00;         // MBDNS wide bits (no vtx cut or |z|<150), run3
    uint64_t ZDCNS = 0x2;              // ZDCNS trigger bits (run3auau)

    if ( _runyear == 2 )
    {
      MBDTRIGS = 0x7c00;               // MBDNS trigger bits
      MBDWIDE = 0xc00;                 // MBDNS wide bits (no vtx cut), run2
      ZDCNS = 0x8;                     // ZDCNS trigger bits
    }
    else if ( _runyear == 3 )
    {
      MBDTRIGS = 0x7c00;               // MBDNS trigger bits
      MBDWIDE = 0xc00;                 // MBDNS wide bits (no vtx cut), run2
      ZDCNS = 0x8;                     // ZDCNS trigger bits
    }

    //const uint64_t TRIGS = MBDTRIGS | ZDCNS | CLOCK;   // Triggers to keep
    const uint64_t TRIGS = MBDTRIGS;   // Triggers to keep (should put this in macro)

    f_cross = _gl1raw->getBunchNumber();
    f_rtrig = _gl1raw->getTriggerVector();
    f_ltrig = _gl1raw->getLiveVector();
    f_strig = _gl1raw->getScaledVector();

    if ( (f_strig&TRIGS) == 0 )
    {
      return Fun4AllReturnCodes::ABORTEVENT;
    }

    if ( f_strig&MBDWIDE )
    {
      mbdwide = 1;
    }
    else
    {
      mbdwide = 0;
    }

    if ( nprocessed<10 )
    {
      std::cout << "Trig " << nprocessed << std::endl;
      std::cout << hex;
      std::cout << "Raw\t" << f_rtrig << std::endl;
      std::cout << "Live\t" << f_ltrig << std::endl;
      std::cout << "Scaled\t" << f_strig << std::endl;
      std::cout << "AND\t" << std::hex << (f_strig&MBDTRIGS) << std::dec << std::endl;
      std::cout << "WIDE\t" << mbdwide << std::endl;
      std::cout << dec;

    }
    /*
    // before some run, there was only the trigger vector...
    uint64_t trigvec = _gl1raw->getTriggerVector();  // raw trigger only
    if ( (trigvec&MBDTRIGS) == 0 )
    {
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    */
  }

  // Initialize Variables
  f_bbcn[0] = 0;
  f_bbcn[1] = 0;
  f_bbcq[0] = 0.;
  f_bbcq[1] = 0.;
  f_bbct[0] = -9999.;
  f_bbct[1] = -9999.;
  f_bbcte[0] = -9999.;
  f_bbcte[1] = -9999.;
  f_bz = NAN;
  f_bt0 = NAN;
  f_emcale = NAN;
  hevt_bbct[0]->Reset();
  hevt_bbct[1]->Reset();

  // Get Truth Centrality Info
  //f_bimp = _evtheader->get_ImpactParameter();
  //f_ncoll = _evtheader->get_ncoll();
  //f_npart = _evtheader->get_npart();

  /*
  if ( f_evt<20 )
  {
    cout << "******** " << f_evt << " **************" << endl;
  }
  */

  if ( _check_waveforms )
  {
    CheckWaveforms(topNode);
  }

  CheckDST(topNode);

  if ( _rawtree_flag ) 
  {
    _tree2->Fill();
  }

  return 0;
}

//___________________________________
void BbcCheck::GetNodes(PHCompositeNode *topNode)
{
  // Get the DST objects

  _evtheader = findNode::getClass<EventHeaderv1>(topNode, "EventHeader");
  if (!_evtheader && f_evt<10) cout << PHWHERE << " EventHeader node not found on node tree" << endl;

  // MbdOut
  _mbdout = findNode::getClass<MbdOut>(topNode, "MbdOut");
  if(!_mbdout && f_evt<4) cout << PHWHERE << " MbdOut node not found on node tree" << endl;

  // MbdPmt Info
  _mbdpmts = findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer");
  if(!_mbdpmts && f_evt<4) cout << PHWHERE << " MbdPmtContainer node not found on node tree" << endl;

  // MbdRaw Info
  _mbdraws = findNode::getClass<MbdRawContainer>(topNode, "MbdRawContainer");
  if(!_mbdraws && f_evt<4) cout << PHWHERE << " MbdRawContainer node not found on node tree" << endl;

  // Get the raw gl1 data from event combined DST
  _gl1raw = findNode::getClass<Gl1Packet>(topNode, "14001");
  if(!_gl1raw)
  {
    // Try looking for raw packet
    _gl1raw = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
    if(!_gl1raw && f_evt<4) cout << PHWHERE << " Gl1Packet node not found on node tree" << endl;
  }
}

//______________________________________
int BbcCheck::End(PHCompositeNode *topNode)
{
  _savefile->cd();

  Double_t nevents = h_bbcqsum->Integral();
  h_bbcqsum->Fill(-1000,nevents); // underflow bin keeps track of nevents
  h_bbcqtot[0]->Fill(-1000,nevents); // underflow bin keeps track of nevents
  h_bbcqtot[1]->Fill(-1000,nevents); // underflow bin keeps track of nevents

  /*
  Double_t norm = 1.0/nevents;
  h_bbcqsum->Scale( norm );
  h2_bbcqsum->Scale( norm );

  h_bbcqtot[0]->Scale( norm );
  h_bbcqtot[1]->Scale( norm );
  */

  for (int ipmt=0; ipmt<BBC_N_PMT; ipmt++)
  {
    //h_bbcq[ipmt]->Scale( norm );

    // Fill info on q distribution
    f_ch = ipmt;
    f_qmean = h_bbcq[ipmt]->GetMean();
    f_qmerr = h_bbcq[ipmt]->GetMeanError();
    _tree->Fill();
    //cout << f_run << "\t" << f_ch << "\t" << f_qmean << "\t" << f_qmerr << endl;

    g_bbcq[ipmt]->SetPoint(0,f_run,f_qmean);
    g_bbcq[ipmt]->SetPointError(0,0,f_qmerr);
    g_bbcq[ipmt]->Write();
  }

  std::cout << "bad tdc: " << _nbadtdc << "\t" << _ntdc << "\t" << _nbadtdc/_ntdc << std::endl;
  cout << "Nevents processed integral " << nprocessed << "\t" << nevents << "\t" << nevents/nprocessed << endl;
  _savefile->Write();
  _savefile->Close();

  return 0;
}

void BbcCheck::CheckDST(PHCompositeNode *topNode)
{
  //cout << "In CheckDST" << endl;
  //Float_t bqs = _mbdout->get_q(0)/120.;
  //Float_t bqn = _mbdout->get_q(1)/120.;
  Float_t bqs = _mbdout->get_q(0);
  Float_t bqn = _mbdout->get_q(1);
  f_bbcq[0] = bqs;
  f_bbcq[1] = bqn;
  Float_t bn[2];
  bn[0] = _mbdout->get_npmt(0);
  bn[1] = _mbdout->get_npmt(1);
  f_bz = _mbdout->get_zvtx();
  f_bt0 = _mbdout->get_t0();
  Float_t btarm[2];
  btarm[0] = _mbdout->get_time(0);
  btarm[1] = _mbdout->get_time(1);

  h_bts->Fill( btarm[0] );
  h_btn->Fill( btarm[1] );

  //h_bz->Fill( f_bz );

  // Check the MbdVertexMap
  MbdVertexMap *mbdvtxmap = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  if ( mbdvtxmap && !mbdvtxmap->empty() )
  {
    MbdVertex *vtx = mbdvtxmap->begin()->second;
    if ( vtx )
    {
      float vtx_z = vtx->get_z();
      if ( !isnan(f_bz) && vtx_z != f_bz )
      {
        cout << "ERROR, mbdvertexmap does not match " << vtx_z << "\t" << f_bz << endl;
      }
      else
      {
        static int counter = 0;
        if ( counter<3 )
        {
          cout << "GOOD, mbdvertexmap vertex matches " << vtx_z << "\t" << f_bz << endl;
          counter++;
        }
      }
    }
  }
  else
  {
    static int counter = 0;
    if ( counter < 4 )
    {
      if ( mbdvtxmap && mbdvtxmap->empty() )
      {
        cout << "MbdVertexMap is empty" << endl;
      }
      else
      {
        cout << "MbdVertexMap not found" << endl;
      }
      counter++;
    }
  }

  // Check the GlobalVertex
  GlobalVertexMap *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if ( vertexmap && !vertexmap->empty() )
  {
    GlobalVertex *vtx = vertexmap->begin()->second;
    if ( vtx )
    {
      float vtx_z = vtx->get_z();
      if ( vtx_z != f_bz )
      {
        cout << "ERROR, vertices do not match " << vtx_z << "\t" << f_bz << endl;
      }
      else
      {
        static int counter = 0;
        if ( counter<3 )
        {
          cout << "GOOD, globalvertexmap vertex matches " << vtx_z << "\t" << f_bz << endl;
          counter++;
        }
      }
    }
  }
  else
  {
    static int counter = 0;
    if ( counter < 4 )
    {
      if ( vertexmap && vertexmap->empty() )
      {
        cout << "GlobalVertexMap is empty" << endl;
      }
      else
      {
        cout << "GlobalVertexMap not found" << endl;
      }
      counter++;
    }
  }

  //IsPileup();

  // only use used for strange noisy runs
  //if ( std::abs(f_bz)>30. ) return;

  if ( mbdwide )
  {
    h_bz->Fill( f_bz );
    h_bt0->Fill( f_bt0 );
  }

  // Fill zvtx for each mbd trigger
  for (size_t itrig=0; itrig<mbdtrigbits.size(); itrig++)
  {
    if ( f_strig&mbdtrigbits[itrig] )
    {
      h_bztrig[itrig]->Fill( f_bz );
      h_bt0trig[itrig]->Fill( f_bt0 );
    }
    if ( f_ltrig&mbdtrigbits[itrig] )
    {
      h_bzltrig[itrig]->Fill( f_bz );
    }
  }

  //cout << "bz " << f_bz << endl;
  if ( std::abs(f_bz)>60. ) return;
  //if ( bqn<10 && bqs>150 ) return;

  //Float_t r = (4.4049/4.05882);
  Float_t r = 1.0;

  h_bbcqsum->Fill( (bqn+bqs)*r );
  h_bbcqtot[0]->Fill( bqs*r );
  h_bbcqtot[1]->Fill( bqn*r );
  h2_bbcqsum->Fill( bqn*r, bqs*r );

  h2_bbcqtot_bz[0]->Fill( f_bz, bqs );
  h2_bbcqtot_bz[1]->Fill( f_bz, bqn );
  h2_bbcqsum_bz->Fill( f_bz, bqn+bqs );

  h_bbcn[0]->Fill( bn[0] );
  h_bbcn[1]->Fill( bn[1] );
  h_bbcnsum->Fill( bn[0] + bn[1] );
  h2_bbcnsum->Fill( bn[0], bn[1] );

  //cout << "npmts " << _mbdpmts->get_npmt() << endl;
  // Fill info from each PMT
  //for (int ipmt=0; ipmt<_mbdpmts->get_npmt(); ipmt++)
  for (int ipmt=0; ipmt<128; ipmt++)
  {
    if ( _mbdraws )
    {
      Float_t adc = _mbdraws->get_pmt(ipmt)->get_adc();
      Float_t ttdc = _mbdraws->get_pmt(ipmt)->get_ttdc();

      if ( adc != 0. )
      {
        h_badc_all->Fill( adc );
        h_badc[ipmt]->Fill( adc );
        h_bttdc[ipmt]->Fill( ttdc );

        //chiu
        /*
        h_chi2ndf[ipmt]->Fill( _mbdraws->get_pmt(ipmt)->get_chi2ndf() ); 
        h_fitinfo[ipmt]->Fill( _mbdraws->get_pmt(ipmt)->get_fitinfo() ); 
        */
      }

      if ( _mbdraws->get_pmt(ipmt)->get_badtdc() )
      {
        //chiu
        //cout << "badtdc " << f_evt << "\t" << ipmt << endl;
        //cout << _mbdraws->get_pmt(ipmt)->get_badtdc() << endl;
        _nbadtdc += 1.0;
      }
      _ntdc += 1.0;
    }

    int arm = ipmt/64;
    Float_t q = _mbdpmts->get_pmt(ipmt)->get_q();

    if ( q==0. ) continue;

    Float_t t = _mbdpmts->get_pmt(ipmt)->get_time();
    Float_t tt = _mbdpmts->get_pmt(ipmt)->get_tt();
    Float_t tq = _mbdpmts->get_pmt(ipmt)->get_tq();
    //Float_t phi = mbdgeom->get_phi(ipmt);   // get phi angle

    hevt_bbct[arm]->Fill( tt );

    /*
    MbdPmtHitV1 *p = (MbdPmtHitV1*)_mbdpmts->get_pmt(ipmt);
    p->identify();
    t = p->get_time();
    tt = p->get_tt();
    std::cout << "t " << f_evt << "\t" << ipmt << "\t" << t << "\t" << tt << std::endl;
    */

    if ( fabs(t) < 25. )
    {
      h_bbcq[ipmt]->Fill( q*r );
    }

    h2_tt->Fill( t, ipmt );
    h2_tq->Fill( tq, ipmt );

    Float_t adc = q * _mbdcal->get_qgain(ipmt);

    if ( std::abs(f_bz)<60. )
    {
      if ( (bn[arm] > 20) && (t != btarm[arm]) )
      {
        double armtime = (btarm[arm] - t/bn[arm])*bn[arm]/(bn[arm]-1);
        
        h2_slew[ipmt]->Fill( adc, t - armtime );

        //if ( ipmt==0 ) cout << ipmt << ":\t" << adc << "\t" << t << "\t" << t-armtime << "\t" << btarm[arm] << "\t" << bn[arm] << endl;
      }

      h2_tqtt[ipmt]->Fill( t, tq );
      h2_tqttdiff[ipmt]->Fill( tq, tq - t );
      h_tqttdiff[ipmt]->Fill( tq - t );
    }
  }

  //chiu
  /*
  if ( _mbdraws && (f_evt==658 || f_evt==665 || f_evt==794 || f_evt==796) )
  {
    std::cout << "mbdraws evt " << f_evt << std::endl;
    _mbdraws->Print();
    std::cout << "mbdpmts evt " << f_evt << std::endl;
    _mbdpmts->Print();
  }
  */

  /*
  if ( bn[0]>20 && _mbdpmts->get_pmt(0)->get_q()>0. )
  {
    c_bbct->cd(1);
    hevt_bbct[0]->Draw();
    c_bbct->cd(2);
    hevt_bbct[1]->Draw();
    gPad->Modified();
    gPad->Update();
    std::string junk;
    std::cout << " ???";
    std::cin >> junk;
  }
  */

  // Analyze other subsystems
  //process_gl1( topNode );
  process_zdc( topNode );
  process_emcal( topNode );
  //process_ohcal( topNode );
  //process_ihcal( topNode );
}

void BbcCheck::CheckWaveforms(PHCompositeNode *topNode)
{
  if ( _mbdsig[0] == nullptr )
  {
    TString name;

    for (int ifeech=0; ifeech<256; ifeech++)
    {
      _mbdsig[ifeech] = _mbdevent->GetSig(ifeech);

      int tq = (ifeech/8)%2;   // 0=time ch, 1=charge ch
      if ( tq==1 ) continue;  // skip q channels

      // correction
      name = "fit_tratio"; name += ifeech;
      fit_tratio[ifeech] = new TF1(name,"pol3",0,15000);
      //std::cout << name << std::endl;
      for (int ipar=0; ipar<4; ipar++)
      {
        fit_tratio[ifeech]->SetParameter(ipar,_mbdcal->get_pileup(ifeech,ipar+1));
        //std::cout << "pileup" << ipar << "\t" << _mbdcal->get_pileup(ifeech,ipar+1) << std::endl;
      }
    }
  }

  // Read in data
  for (int ifeech=0; ifeech<256; ifeech++)
  {
    int tq = (ifeech/8)%2;   // 0=time ch, 1=charge ch
    if ( tq==1 ) continue;  // skip q channels

    double pedrms = _mbdcal->get_pedrms(ifeech);
    pedrms = 7.0;  // over-ride for now

    int maxsamp = _mbdcal->get_sampmax( ifeech );

    TGraphErrors *g_subpulse = _mbdsig[ifeech]->GetGraph();
    if ( g_subpulse==nullptr )
    {
      continue;
    }
    Double_t *adc = g_subpulse->GetY();

    // skip if there is a pre-pulse or post-pulse
    if ( adc[0]>(6.0*pedrms) || adc[1]>(6.0*pedrms) || adc[15]>1500. )
    {
      continue;
    }

    if ( maxsamp <= 0 )
    {
      continue;
    }

    Double_t tdc8 = adc[maxsamp];
    if ( tdc8 > 6.0*pedrms && tdc8>400. )
    {
      Double_t tdc14 = adc[maxsamp+6];

      Double_t ratio = (tdc8*fit_tratio[ifeech]->Eval(tdc8) / tdc14) - 1.0;
      h_tratio[ifeech]->Fill( ratio );

      h2_tratio[ifeech]->Fill( tdc8, tdc14/tdc8 );

      //std::cout << ifeech << "\t" << maxsamp << "\t" << ratio << "\t" << tdc14 << "\t" <<  tdc8 << std::endl; 
    }

  }

}

bool BbcCheck::IsPileup()
{
  std::vector<float> features;
  for (int ipmt=0; ipmt<128; ipmt++)
  {
    int arm = ipmt/64;
    Float_t q = _mbdpmts->get_pmt(ipmt)->get_q();
    Float_t t = _mbdpmts->get_pmt(ipmt)->get_time();
    Float_t tt = _mbdpmts->get_pmt(ipmt)->get_tt();
    Float_t tq = _mbdpmts->get_pmt(ipmt)->get_tq();

    features.push_back(q);
    features.push_back(tt);

    /*
       if ( !isnan(tt) )
       {
       cout << ipmt << "\t" << q << "\t" << tt << "\t" << tq << endl;
       }
       */
  }

  /*
     std::vector<float> result = onnx->Predict( features );
     std::cout << "IsPileup: ";
     for (float v : result) std::cout << v << "\t";
     std::cout << std::endl;
     */

  return true;
}

int BbcCheck::Getpeaktime(TH1 * h)
{
  int getmaxtime, tcut = -1;

  for(int bin = 1; bin < h->GetNbinsX()+1; bin++)
  {
    double c = h->GetBinContent(bin);
    double max = h->GetMaximum();
    int bincenter = h->GetBinCenter(bin);
    if(max == c)
    {
      getmaxtime = bincenter;
      if(getmaxtime != -1) tcut = getmaxtime;
    }
  }

  return tcut;
}

/*
void BbcCheck::process_gl1( PHCompositeNode *topNode )
{
}
*/


void BbcCheck::process_zdc( PHCompositeNode *topNode )
{
  TowerInfoContainer* zdctowers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERS_ZDC");
  if (zdctowers)
  {
    int range = 1;
    double zdc_e[2] {0.,0.};

    int size = zdctowers->size(); //online towers should be the same!
    for (int ich = 0; ich < size; ich++)
    {
      if ( ich>51 )
      {
        std::cout << "ERROR, zdc index is " << ich << std::endl;
        continue;
      }

      TowerInfo* zdctower = zdctowers->get_tower_at_channel(ich);
      float zdce = zdctower->get_energy();
      auto zdct = zdctower->get_time();
      h_zdctime->Fill( zdct );

      if (ich==0||ich==2||ich==4)
      {
        zdc_e[0] += zdce;
      }
      else if (ich == 8 || ich == 10 || ich == 12)
      {
        zdc_e[1] += zdce;
      }

      h_zdce[ich]->Fill( zdce );
      h_zdct[ich]->Fill( zdct );

      //std::cout << "zdc" << ich << ": " << zdce << "\t" << zdct << std::endl;
    }

    double zdc_etot = zdc_e[0] + zdc_e[1];

    h_zdcetot->Fill( zdc_etot );
    h_zdces->Fill( zdc_e[0] );
    h_zdcen->Fill( zdc_e[1] );
    //std::cout << "zdc: " << zdc_etot << std::endl;
  }
}


void BbcCheck::process_emcal( PHCompositeNode *topNode )
{
  TowerInfoContainer* towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC");
  if (!towers)
  {
    static int counter = 0;
    if ( counter < 4 )
    {
      cout << PHWHERE << " TOWERINFO_CALIB_CEMC not found, skipping emcal" << endl;
      counter++;
    }
    return;
  }

  f_emcale = get_calo_esum( towers );
  h_emcale->Fill( f_emcale );

  // compare with MBD charge sum (same event selection as h_bbcqsum)
  Float_t bqsum = f_bbcq[0] + f_bbcq[1];
  h2_emcale_bbcqsum->Fill( bqsum, f_emcale );
}

void BbcCheck::process_ohcal( PHCompositeNode *topNode )
{
  TowerInfoContainer* towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
  if (towers)
  {
    double etot = get_calo_esum( towers );
    h_ohcale->Fill(etot);
  }
}

void BbcCheck::process_ihcal( PHCompositeNode *topNode )
{
  TowerInfoContainer* towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
  if (towers)
  {
    double etot = get_calo_esum( towers );
    h_ihcale->Fill(etot);
  }
}

double BbcCheck::get_calo_esum(TowerInfoContainer *towerContainer)
{
  double totalCaloEnergy = 0.;

  if (!towerContainer) return 0.;

  // Sum over all calibrated towers, skipping towers flagged as
  // hot, bad chi2, not instrumented, or uncalibrated (get_isGood()),
  // as well as any tower with a non-finite energy.
  // Negative energies are kept so that pedestal fluctuations average out.
  unsigned int ntowers = towerContainer->size();
  for (unsigned int ich = 0; ich < ntowers; ich++)
  {
    TowerInfo *tower = towerContainer->get_tower_at_channel(ich);
    if ( !tower ) continue;
    if ( !tower->get_isGood() ) continue;

    double energy = tower->get_energy();
    if ( !std::isfinite(energy) ) continue;

    totalCaloEnergy += energy;
  }

  return totalCaloEnergy;
}
