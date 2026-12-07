//____________________________________________________________________________..
//
// This is a template for a Fun4All SubsysReco module with all methods from the
// $OFFLINE_MAIN/include/fun4all/SubsysReco.h baseclass
// You do not have to implement all of them, you can just remove unused methods
// here and in TrackingEfficiencyDSTProcessing.h.
//
// TrackingEfficiencyDSTProcessing(const std::string &name = "TrackingEfficiencyDSTProcessing")
// everything is keyed to TrackingEfficiencyDSTProcessing, duplicate names do work but it makes
// e.g. finding culprits in logs difficult or getting a pointer to the module
// from the command line
//
// TrackingEfficiencyDSTProcessing::~TrackingEfficiencyDSTProcessing()
// this is called when the Fun4AllServer is deleted at the end of running. Be
// mindful what you delete - you do loose ownership of object you put on the node tree
//
// int TrackingEfficiencyDSTProcessing::Init(PHCompositeNode *topNode)
// This method is called when the module is registered with the Fun4AllServer. You
// can create historgrams here or put objects on the node tree but be aware that
// modules which haven't been registered yet did not put antyhing on the node tree
//
// int TrackingEfficiencyDSTProcessing::InitRun(PHCompositeNode *topNode)
// This method is called when the first event is read (or generated). At
// this point the run number is known (which is mainly interesting for raw data
// processing). Also all objects are on the node tree in case your module's action
// depends on what else is around. Last chance to put nodes under the DST Node
// We mix events during readback if branches are added after the first event
//
// int TrackingEfficiencyDSTProcessing::process_event(PHCompositeNode *topNode)
// called for every event. Return codes trigger actions, you find them in
// $OFFLINE_MAIN/include/fun4all/Fun4AllReturnCodes.h
//   everything is good:
//     return Fun4AllReturnCodes::EVENT_OK
//   abort event reconstruction, clear everything and process next event:
//     return Fun4AllReturnCodes::ABORT_EVENT; 
//   proceed but do not save this event in output (needs output manager setting):
//     return Fun4AllReturnCodes::DISCARD_EVENT; 
//   abort processing:
//     return Fun4AllReturnCodes::ABORT_RUN
// all other integers will lead to an error and abort of processing
//
// int TrackingEfficiencyDSTProcessing::ResetEvent(PHCompositeNode *topNode)
// If you have internal data structures (arrays, stl containers) which needs clearing
// after each event, this is the place to do that. The nodes under the DST node are cleared
// by the framework
//
// int TrackingEfficiencyDSTProcessing::EndRun(const int runnumber)
// This method is called at the end of a run when an event from a new run is
// encountered. Useful when analyzing multiple runs (raw data). Also called at
// the end of processing (before the End() method)
//
// int TrackingEfficiencyDSTProcessing::End(PHCompositeNode *topNode)
// This is called at the end of processing. It needs to be called by the macro
// by Fun4AllServer::End(), so do not forget this in your macro
//
// int TrackingEfficiencyDSTProcessing::Reset(PHCompositeNode *topNode)
// not really used - it is called before the dtor is called
//
// void TrackingEfficiencyDSTProcessing::Print(const std::string &what) const
// Called from the command line - useful to print information when you need it
//
// [[maybe_unused]] suppresses compiler warnings if topNode is not used in this method
//
//____________________________________________________________________________..

#include "TrackingEfficiencyDSTProcessing.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrack_v5.h>

//____________________________________________________________________________..
TrackingEfficiencyDSTProcessing::TrackingEfficiencyDSTProcessing(const std::string &name):
 SubsysReco(name)
{
  std::cout << "TrackingEfficiencyDSTProcessing::TrackingEfficiencyDSTProcessing(const std::string &name) Calling ctor" << std::endl;
}

//____________________________________________________________________________..
TrackingEfficiencyDSTProcessing::~TrackingEfficiencyDSTProcessing()
{
  std::cout << "TrackingEfficiencyDSTProcessing::~TrackingEfficiencyDSTProcessing() Calling dtor" << std::endl;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::Init([[maybe_unused]] PHCompositeNode *topNode)
{
  std::cout << "TrackingEfficiencyDSTProcessing::Init(PHCompositeNode *topNode) Initializing" << std::endl;

  m_outfile = new TFile(m_outfile_name.c_str(),"RECREATE");

  m_track_occupancy = make3DHistogram("track_occupancy","track occupancy in crossing range",m_pt_bins,m_eta_bins,m_phi_bins);
  m_track_occupancy_on_vertex = make3DHistogram("track_occupancy_on_vertex","track occupancy assigned to PV in crossing range",m_pt_bins,m_eta_bins,m_phi_bins);
  m_track_occupancy_positive = make3DHistogram("track_occupancy_positive","track occupancy, positively-charged tracks",m_pt_bins,m_eta_bins,m_phi_bins);
  m_track_occupancy_negative = make3DHistogram("track_occupancy_negative","track occupancy, negatively-charged tracks",m_pt_bins,m_eta_bins,m_phi_bins);

  int n_crossingbins = (m_max_crossing - m_min_crossing) + 1;
  if(n_crossingbins < 1)
  {
    std::cout << PHWHERE << " invalid crossing range [" << m_min_crossing << ", " << m_max_crossing << "]" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  m_crossings_w_vertex = new TH1F("crossings_w_vertex","Crossings with vertex",n_crossingbins,m_min_crossing-0.5,m_max_crossing+0.5);
  m_vertex_crossings = new TH1F("vertex_crossings","Vertex crossings",n_crossingbins,m_min_crossing-0.5,m_max_crossing+0.5);
  m_track_crossings = new TH1F("track_crossings","Track crossings",n_crossingbins,m_min_crossing-0.5,m_max_crossing+0.5);
  m_all_track_crossings = new TH1F("all_track_crossings","all track crossings",n_crossingbins,m_min_crossing-0.5,m_max_crossing+0.5);

  m_vertex_tree = new TTree("vertex_tree","vertex tree");
  m_vertex_tree->Branch("id",&m_vertex_id);
  m_vertex_tree->Branch("x",&m_vertex_x);
  m_vertex_tree->Branch("y",&m_vertex_y);
  m_vertex_tree->Branch("z",&m_vertex_z);
  m_vertex_tree->Branch("t",&m_vertex_t);
  m_vertex_tree->Branch("chi2",&m_vertex_chi2);
  m_vertex_tree->Branch("ndf",&m_vertex_ndf);
  m_vertex_tree->Branch("crossing",&m_vertex_crossing);
  m_vertex_tree->Branch("covariance",m_vertex_covariance);
  m_vertex_tree->Branch("ntracks",&m_vertex_ntracks);

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::InitRun([[maybe_unused]] PHCompositeNode *topNode)
{
  std::cout << "TrackingEfficiencyDSTProcessing::InitRun(PHCompositeNode *topNode) Initializing for Run XXX" << std::endl;

  m_trackmap = findNode::getClass<SvtxTrackMap>(topNode,m_trackmap_name);
  m_vertexmap = findNode::getClass<SvtxVertexMap>(topNode,m_vertexmap_name);
  if(m_isdata)
  {
    m_gl1 = findNode::getClass<Gl1Packet>(topNode,"GL1RAWHIT");
    if(!m_gl1)
    {
      std::cout << PHWHERE << " cannot find Gl1Packet named GL1RAWHIT" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
  }

  if(!m_trackmap)
  {
    std::cout << PHWHERE << " cannot find SvtxTrackMap named " << m_trackmap_name << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  if(!m_vertexmap)
  {
    std::cout << PHWHERE << " cannot find SvtxVertexMap named " << m_vertexmap_name << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackingEfficiencyDSTProcessing::get_nmaps(SvtxTrack* track) const
{
  // SvtxTrack_v5 has no seed pointers and instead stores number of seed clusters
  if(track->get_silicon_seed() == nullptr && track->get_tpc_seed() == nullptr)
  {
    SvtxTrack_v5* trackv5 = dynamic_cast<SvtxTrack_v5*>(track);
    return trackv5->get_nmvtx_clusters();
  }

  TrackSeed* si_seed = track->get_silicon_seed();
  if(!si_seed)
  {
    return 0;
  }
  else
  {
    int nmaps = 0;
    for(auto it = si_seed->begin_cluster_keys(); it != si_seed->end_cluster_keys(); ++it)
    {
      TrkrDefs::cluskey ckey = *it;
      if(TrkrDefs::getTrkrId(ckey) == TrkrDefs::TrkrId::mvtxId)
      {
        nmaps++;
      }
    }
    return nmaps;
  }
}

int TrackingEfficiencyDSTProcessing::get_nintt(SvtxTrack* track) const
{
  // SvtxTrack_v5 has no seed pointers and instead stores number of seed clusters
  if(track->get_silicon_seed() == nullptr && track->get_tpc_seed() == nullptr)
  {
    SvtxTrack_v5* trackv5 = dynamic_cast<SvtxTrack_v5*>(track);
    return trackv5->get_nintt_clusters();
  }

  TrackSeed* si_seed = track->get_silicon_seed();
  if(!si_seed)
  {
    return 0;
  }
  else
  {
    int nintt = 0;
    for(auto it = si_seed->begin_cluster_keys(); it != si_seed->end_cluster_keys(); ++it)
    {
      TrkrDefs::cluskey ckey = *it;
      if(TrkrDefs::getTrkrId(ckey) == TrkrDefs::TrkrId::inttId)
      {
        nintt++;
      }
    }
    return nintt;
  }
}

int TrackingEfficiencyDSTProcessing::get_ntpc(SvtxTrack* track) const
{
  // SvtxTrack_v5 has no seed pointers and instead stores number of seed clusters
  if(track->get_silicon_seed() == nullptr && track->get_tpc_seed() == nullptr)
  {
    SvtxTrack_v5* trackv5 = dynamic_cast<SvtxTrack_v5*>(track);
    return trackv5->get_ntpc_clusters();
  }

  TrackSeed* tpc_seed = track->get_tpc_seed();
  if(!tpc_seed)
  {
    return 0;
  }
  else
  {
    int ntpc = 0;
    for(auto it = tpc_seed->begin_cluster_keys(); it != tpc_seed->end_cluster_keys(); ++it)
    {
      TrkrDefs::cluskey ckey = *it;
      if(TrkrDefs::getTrkrId(ckey) == TrkrDefs::TrkrId::tpcId)
      {
        ntpc++;
      }
    }
    return ntpc;
  }
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::process_event([[maybe_unused]] PHCompositeNode *topNode)
{
  //std::cout << "TrackingEfficiencyDSTProcessing::process_event(PHCompositeNode *topNode) Processing Event" << std::endl;

  bool MB_trigger = false;
  if(m_isdata)
  {
    uint64_t triggervec = m_gl1->getScaledVector();
    MB_trigger = ((triggervec >> 12) & 1) == 1;
  }

  std::set<short> thisevent_crossings_w_vertex;
  std::set<int> thisevent_vertex_ids_in_crossing_range;

  for(auto& it : *m_vertexmap)
  {
    // int vertex_ID = it.first;
    SvtxVertex* vertex = it.second;
    short crossing = vertex->get_beam_crossing();
    float pvz = vertex->get_z();
    if(crossing >= m_min_crossing && crossing <= m_max_crossing && fabs(pvz) <= m_max_pvz && (!m_isdata || (m_isdata && MB_trigger)))
    {
      m_vertex_crossings->Fill(crossing);

      thisevent_crossings_w_vertex.insert(crossing);
      thisevent_vertex_ids_in_crossing_range.insert(vertex->get_id());

      m_vertex_id = vertex->get_id();
      m_vertex_x = vertex->get_x();
      m_vertex_y = vertex->get_y();
      m_vertex_z = vertex->get_z();
      m_vertex_t = vertex->get_t();
      m_vertex_chi2 = vertex->get_chisq();
      m_vertex_ndf = vertex->get_ndof();
      m_vertex_crossing = vertex->get_beam_crossing();
      int index = 0;
      for(int i=0;i<3;i++)
      {
        for(int j=0;j<=i;j++)
        {
          m_vertex_covariance[index] = vertex->get_error(i,j);
          index++;
        }
      }
      m_vertex_ntracks = vertex->size_tracks();

      m_vertex_tree->Fill();
    }
  }

  for(short crossing : thisevent_crossings_w_vertex)
  {
    m_crossings_w_vertex->Fill(crossing);
  }

  for(auto& it : *m_trackmap)
  {
    //int track_ID = it.first;
    SvtxTrack* track = it.second;

    m_all_track_crossings->Fill(track->get_crossing());

    bool passing_track = track->get_crossing() >= m_min_crossing && track->get_crossing() <= m_max_crossing &&
                         track->get_pt() >= m_min_track_pT && track->get_quality() <= m_max_quality &&
                         get_nmaps(track) >= m_min_nmaps && get_nintt(track) >= m_min_nintt && get_ntpc(track) >= m_min_ntpc;

    SvtxVertex* track_pv = m_vertexmap->get(track->get_vertex_id());

    bool valid_track_pvz = track_pv && fabs(track_pv->get_z()) <= m_max_pvz;

    if(passing_track && valid_track_pvz && (!m_isdata || (m_isdata && MB_trigger)))
    {
      m_track_occupancy->Fill(track->get_pt(),track->get_eta(),track->get_phi());
      if(thisevent_vertex_ids_in_crossing_range.contains(track->get_vertex_id()))
      {
        m_track_occupancy_on_vertex->Fill(track->get_pt(),track->get_eta(),track->get_phi());
        m_track_crossings->Fill(track->get_crossing());
        if(track->get_charge() == 1)
        {
          m_track_occupancy_positive->Fill(track->get_pt(),track->get_eta(),track->get_phi());
        }
        else if(track->get_charge() == -1)
        {
          m_track_occupancy_negative->Fill(track->get_pt(),track->get_eta(),track->get_phi());
        }
      }
    }
  }

  thisevent_crossings_w_vertex.clear();
  thisevent_vertex_ids_in_crossing_range.clear();

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::ResetEvent([[maybe_unused]] PHCompositeNode *topNode)
{
  std::cout << "TrackingEfficiencyDSTProcessing::ResetEvent(PHCompositeNode *topNode) Resetting internal structures, prepare for next event" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::EndRun(const int runnumber)
{
  std::cout << "TrackingEfficiencyDSTProcessing::EndRun(const int runnumber) Ending Run for Run " << runnumber << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::End([[maybe_unused]] PHCompositeNode *topNode)
{
  std::cout << "TrackingEfficiencyDSTProcessing::End(PHCompositeNode *topNode) This is the End..." << std::endl;

  m_outfile->cd();
  m_track_occupancy->Write();
  m_track_occupancy_on_vertex->Write();
  m_track_occupancy_positive->Write();
  m_track_occupancy_negative->Write();
  m_crossings_w_vertex->Write();
  m_vertex_crossings->Write();
  m_track_crossings->Write();
  m_all_track_crossings->Write();
  m_vertex_tree->Write();
  m_outfile->Close();

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int TrackingEfficiencyDSTProcessing::Reset([[maybe_unused]] PHCompositeNode *topNode)
{
 std::cout << "TrackingEfficiencyDSTProcessing::Reset(PHCompositeNode *topNode) being Reset" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
void TrackingEfficiencyDSTProcessing::Print(const std::string &what) const
{
  std::cout << "TrackingEfficiencyDSTProcessing::Print(const std::string &what) const Printing info for " << what << std::endl;
}
