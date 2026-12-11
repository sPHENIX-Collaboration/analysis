#include "SingleTrackAN.h"

#include <uspin/SpinDBContent.h>
#include <uspin/SpinDBContentv1.h>

#include <calotrigger/TriggerRunInfo.h>
#include <ffarawobjects/Gl1Packet.h>

#include <trackbase_historic/SvtxTrack.h> 
#include <trackbase_historic/SvtxTrackMap.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <ffaobjects/RunHeader.h>
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>

#include <phool/PHNodeIterator.h> 
#include <phool/recoConsts.h>

#include <bcolumicount/StreamingBcoInfo.h>
#include <bcolumicount/StreamingLumiInfo.h>


#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TString.h>
#include <TTree.h>
#include <TVector3.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

//____________________________________________________________________________..
SingleTrackAN::SingleTrackAN(const std::string &name):
 SubsysReco(name)
{
  // TODO: Add Verbosity switch
  std::cout << "SingleTrackAN::SingleTrackAN(const std::string &name) Calling ctor" << std::endl;
}

//____________________________________________________________________________..
SingleTrackAN::~SingleTrackAN()
{
  // TODO: Add Verbosity switch
  std::cout << "SingleTrackAN::~SingleTrackAN() Calling dtor" << std::endl;
}

//____________________________________________________________________________..
int SingleTrackAN::Init([[maybe_unused]] PHCompositeNode *topNode)
{
  // TODO: Add Verbosity switch
  std::cout << "SingleTrackAN::Init(PHCompositeNode *topNode) Initializing" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}







//____________________________________________________________________________..
int SingleTrackAN::InitRun([[maybe_unused]] PHCompositeNode *topNode)
{
  // TODO: Add Verbosity switch
  //std::cout << "SingleTrackAN::InitRun(PHCompositeNode *topNode) Initializing for Run XXX" << std::endl;

  auto* runHeader = findNode::getClass<RunHeader>(topNode, "RunHeader");
  if (!runHeader)
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  runnum = recoConsts::instance()->get_IntFlag("RUNNUMBER");
  outfile = new TFile(m_output_filename.c_str(), "RECREATE");
  outfile->cd();

  spindb = findNode::getClass<SpinDBContent>(topNode, "SpinDBContent");
  if (!spindb)
  {
    std::cout << PHWHERE << ":: SpinDB node missing! Skipping run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // StreamingLumiInfo node should be accessed once per run, can be done in InitRun
  // IMPORTANT: Since the steering macro builds this node on the fly, and luminosity information is not calculated until EndRun, DO NOT try to access the output until EndRun
  streaming_lumi_info = findNode::getClass<StreamingLumiInfo>(topNode, "STREAMINGLUMIINFO");
  if (!streaming_lumi_info)
  {
    std::cout << PHWHERE << ":: StreamingLumi node missing! Skipping run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  
  hbunchnum = new TH1F("hbunchnum", "Bunch Number", 120, 0, 120);
  hsphnxbunchnum = new TH1F("hsphnxbunchnum", "Sphenix Bunch Number", 120, 0, 120);
  hmultiplicity = new TH1F("hmultiplicity", "Multiplicity", 100, 0, 100);
  hcrossing = new TH1F("hcrossing", "Crossing", 550, -150, 400);
  htrackBunch = new TH1F("htrackBunch", "Track Bunch", 120, 0, 120);
  hbspin = new TH1F("hbspin", "Blue Spin", 3, -1, 2);
  hyspin = new TH1F("hyspin", "Yellow Spin", 3, -1, 2);

  singleTrackTree = new TTree("singleTrackTree", "Single Track Analysis Tree");
  singleTrackTree->SetDirectory(outfile);
  singleTrackTree->Branch("bunchnum", &bunchnum, "bunchnum/I");
  singleTrackTree->Branch("sphnxbunchnum", &sphnxbunchnum, "sphnxbunchnum/I");
  singleTrackTree->Branch("multiplicity", &multiplicity, "multiplicity/I");
  singleTrackTree->Branch("crossing", &crossing, "crossing/I");
  singleTrackTree->Branch("trackBunch", &trackBunch, "trackBunch/I");
  singleTrackTree->Branch("bspin", &bspin, "bspin/I");
  singleTrackTree->Branch("yspin", &yspin, "yspin/I");
  singleTrackTree->Branch("bco", &bco, "bco/l");
  singleTrackTree->Branch("bcowindowlow", &bcowindowlow, "bcowindowlow/l");
  singleTrackTree->Branch("bcowindowhigh", &bcowindowhigh, "bcowindowhigh/l");
  singleTrackTree->Branch("usable_bco_tag", &usable_bco_tag, "usable_bco_tag/O");
  singleTrackTree->Branch("doublecount", &doublecount, "doublecount/O");
  singleTrackTree->Branch("p", &p, "p/F");
  singleTrackTree->Branch("pt", &pt, "pt/F");
  singleTrackTree->Branch("pz", &pz, "pz/F");
  singleTrackTree->Branch("xf", &xf, "xf/F");
  singleTrackTree->Branch("eta", &eta, "eta/F");
  singleTrackTree->Branch("phi", &phi, "phi/F");
  singleTrackTree->Branch("bphi", &bphi, "bphi/F");
  singleTrackTree->Branch("yphi", &yphi, "yphi/F");
  singleTrackTree->Branch("quality", &quality, "quality/F");
  singleTrackTree->Branch("charge", &charge, "charge/F");

  runTree = new TTree("runTree", "Tree for quantities needed only once per run");
  runTree->SetDirectory(outfile);
  runTree->Branch("runnum", &runnum, "runnum/I");
  runTree->Branch("bpol", &bpol, "bpol/F");
  runTree->Branch("bpolerr", &bpolerr, "bpolerr/F");
  runTree->Branch("ypol", &ypol, "ypol/F");
  runTree->Branch("ypolerr", &ypolerr, "ypolerr/F");
  runTree->Branch("lumi", &lumi, "lumi/D");
  runTree->Branch("bunchnumber_lumi", &bunchnumber_lumi);
  runTree->Branch("spin_pattern_blue", &spinPatternBlue);
  runTree->Branch("spin_pattern_yellow", &spinPatternYellow);


  // Double check that this is working as expected... It seems like the sphnxbunchnum and bunchnum distributions are identical, which makes me think xingshift is 0
  xingshift = spindb->GetCrossingShift();

  spindb->GetPolarizationBlue(0,bpol,bpolerr);
  spindb->GetPolarizationYellow(0,ypol,ypolerr);

  for (int i = 0; i < 120; i++)
  {
    spinPatternBlue[i] = -1*spindb->GetSpinPatternBlue(i); //-1 for IP12 -> IP8
    spinPatternYellow[i] = -1*spindb->GetSpinPatternYellow(i); //-1 for IP12 -> IP8
    std::cout << spinPatternBlue[i] << " " << spinPatternYellow[i] << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int SingleTrackAN::process_event([[maybe_unused]] PHCompositeNode *topNode)
{


  Gl1Packet* gl1packet = findNode::getClass<Gl1Packet>(topNode, "GL1RAWHIT");
  bunchnum = gl1packet->getBunchNumber(); // this will get me triggered crossing bunch number
  sphnxbunchnum = (bunchnum + xingshift) % 120;

  // StreamingBcoInfo node is added to the node tree from running the StreamingBco() function in the steering macro
  // This is accessed on a per event basis to save / use information about the current bco and truncated streaming window
  StreamingBcoInfo* bcoinfo = findNode::getClass<StreamingBcoInfo>(topNode, "STREAMINGBCOINFO");
  bco = bcoinfo->get_bco();
  // Boolean variable that determines if current gl1 bco is usable for unbiased streaming analysis
  // WARNING! Do not use this boolean to skip the entire event, as this will skip the entire trigger frame (streaming window)
  // only skip tracks coming from this exact crossing (crossing = 0 when iterating over the SvtxTrackMax)
  usable_bco_tag = bcoinfo->get_usable_bco_tag();
  // std::pair<uint64_t, uint64_t> with bco of start and end of streaming window
  auto window = bcoinfo->get_bco_streaming_window();
  bcowindowlow = window.first;
  bcowindowhigh = window.second;


  // Check BCO output -- TODO: add Verbosity switch //

  //std::cout << "BCO: " << bco << std::endl;
  //std::cout << "Usable BCO Tag: " << usable_bco_tag << std::endl;
  //std::cout << "BCO Streaming Window: " << bcowindowlow << " to " << bcowindowhigh << std::endl;


  SvtxTrackMap* trackmap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  if (!trackmap)
  {
    trackmap = findNode::getClass<SvtxTrackMap>(topNode, "TrackMap");
    if (!trackmap)
    {
      std::cout
          << "TrackSpin::process_event - Error can not find DST trackmap node SvtxTrackMap" << std::endl;
      exit(-1);
    }
  }
  multiplicity = trackmap->size();
  for (SvtxTrackMap::Iter iter = trackmap->begin(); iter != trackmap->end(); ++iter)
  {
    
    SvtxTrack* track = iter->second;
    crossing = track->get_crossing();
    // While iterating over trackmap, the truncated bco window can be used to remove duplicates from the analysis chain (or mark them with a boolean like "doublecount" below)
    if (crossing > int(bcowindowhigh - bco))
    {
      doublecount = true;
    }
    else
    {
      doublecount = false;
    }
    // Removing duplicate tracks from overlapping streaming windows amounts to skipping the event when this condition is true
    // NOTE: In this case, these cuts are implemented at a later stage of the analysis
    /*
    if (doublecount)
    {
        continue;
    }
    */

    // Removing tracks from biased trigger crossings amounts to skipping events where the following condition is true
    // NOTE: In this case, these cuts are implemented at a later stage of the analysis
    /*
    if (!usable_bco_tag && crossing == 0)
    {
        continue;
    }
    */

    charge = track->get_charge();
    quality = track->get_quality();
    p = track->get_p();
    pt = track->get_pt();
    pz = track->get_pz();
    xf = (2*pz)/200;
    eta = track->get_eta();
    phi = track->get_phi();
    bphi = phi - TMath::Pi() / 2.;
    //std::cout << " TMath::Pi() : " << TMath::Pi() << std::endl;
    yphi = phi + TMath::Pi() / 2.;

    bphi = bphi < -1 * TMath::Pi() ? bphi + 2 * TMath::Pi() : bphi;
    yphi = yphi > TMath::Pi() ? yphi - 2 * TMath::Pi() : yphi;

    // It seems like sphnxbunchnum and bunchnum have identical distributions. Is this expected?
    trackBunch = crossing + sphnxbunchnum;
    while (trackBunch < 0)
    {
      trackBunch += NBUNCHES;
    }
    trackBunch %= NBUNCHES;
    
    bspin = spinPatternBlue[trackBunch];
    yspin = spinPatternYellow[trackBunch];


    singleTrackTree->Fill();
    
  }

    // TODO: Add Verbosity switch
    //std::cout << "SingleTrackAN::process_event(PHCompositeNode *topNode) Processing Event" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int SingleTrackAN::ResetEvent([[maybe_unused]] PHCompositeNode *topNode)
{
  // TODO: Add Verbosity switch
  //std::cout << "SingleTrackAN::ResetEvent(PHCompositeNode *topNode) Resetting internal structures, prepare for next event" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int SingleTrackAN::EndRun(const int runnumber)
{
  // double that stores the luminosity in the streaming data calculated with "MBD N&S >=1" Gl1P scalers
  lumi = streaming_lumi_info->get_lumi();
  // std::array<double,120> that stores the luminosity in the streaming data for the different bunchIDs calculated with "MBD N&S >=1" Gl1P scalers
  bunchnumber_lumi = streaming_lumi_info->get_bunchnumber_lumi();

  // double that stores the luminosity in the streaming data calculated with "ZDC Coincidence" Gl1P scalers
  // NOTE: Not currently used in this analysis
  //lumi_ZDC = streaming_lumi_info->get_lumi_ZDC();

  // std::array<double,120> that stores the luminosity in the streaming data for the different bunchIDs calculated with "ZDC Coincidence" Gl1P scalers
  //bunchnumber_lumi_ZDC = streaming_lumi_info->get_bunchnumber_lumi_ZDC();


  runTree->Fill();

  // TODO: Add Verbosity switch
  std::cout << "SingleTrackAN::EndRun(const int runnumber) Ending Run for Run " << runnumber << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int SingleTrackAN::End([[maybe_unused]] PHCompositeNode *topNode)
{
  // TODO: Add Verbosity switch
  std::cout << "SingleTrackAN::End(PHCompositeNode *topNode) This is the End..." << std::endl;  


  outfile->cd();
  singleTrackTree->Write();
  runTree->Write();
  outfile->Close();



  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int SingleTrackAN::Reset([[maybe_unused]] PHCompositeNode *topNode)
{
 std::cout << "SingleTrackAN::Reset(PHCompositeNode *topNode) being Reset" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
void SingleTrackAN::Print(const std::string &what) const
{
  std::cout << "SingleTrackAN::Print(const std::string &what) const Printing info for " << what << std::endl;
}



