//____________________________________________________________________________..
//
// This is a template for a Fun4All SubsysReco module with all methods from the
// $OFFLINE_MAIN/include/fun4all/SubsysReco.h baseclass
// You do not have to implement all of them, you can just remove unused methods
// here and in BCODuplicateRemover.h.
//
// BCODuplicateRemover(const std::string &name = "BCODuplicateRemover")
// everything is keyed to BCODuplicateRemover, duplicate names do work but it makes
// e.g. finding culprits in logs difficult or getting a pointer to the module
// from the command line
//
// BCODuplicateRemover::~BCODuplicateRemover()
// this is called when the Fun4AllServer is deleted at the end of running. Be
// mindful what you delete - you do loose ownership of object you put on the node tree
//
// int BCODuplicateRemover::Init(PHCompositeNode *topNode)
// This method is called when the module is registered with the Fun4AllServer. You
// can create historgrams here or put objects on the node tree but be aware that
// modules which haven't been registered yet did not put antyhing on the node tree
//
// int BCODuplicateRemover::InitRun(PHCompositeNode *topNode)
// This method is called when the first event is read (or generated). At
// this point the run number is known (which is mainly interesting for raw data
// processing). Also all objects are on the node tree in case your module's action
// depends on what else is around. Last chance to put nodes under the DST Node
// We mix events during readback if branches are added after the first event
//
// int BCODuplicateRemover::process_event(PHCompositeNode *topNode)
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
// int BCODuplicateRemover::ResetEvent(PHCompositeNode *topNode)
// If you have internal data structures (arrays, stl containers) which needs clearing
// after each event, this is the place to do that. The nodes under the DST node are cleared
// by the framework
//
// int BCODuplicateRemover::EndRun(const int runnumber)
// This method is called at the end of a run when an event from a new run is
// encountered. Useful when analyzing multiple runs (raw data). Also called at
// the end of processing (before the End() method)
//
// int BCODuplicateRemover::End(PHCompositeNode *topNode)
// This is called at the end of processing. It needs to be called by the macro
// by Fun4AllServer::End(), so do not forget this in your macro
//
// int BCODuplicateRemover::Reset(PHCompositeNode *topNode)
// not really used - it is called before the dtor is called
//
// void BCODuplicateRemover::Print(const std::string &what) const
// Called from the command line - useful to print information when you need it
//
// [[maybe_unused]] suppresses compiler warnings if topNode is not used in this method
//
//____________________________________________________________________________..

#include "BCODuplicateRemover.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

//____________________________________________________________________________..
BCODuplicateRemover::BCODuplicateRemover(const std::string &name):
 SubsysReco(name)
{
  std::cout << "BCODuplicateRemover::BCODuplicateRemover(const std::string &name) Calling ctor" << std::endl;
}

//____________________________________________________________________________..
BCODuplicateRemover::~BCODuplicateRemover()
{
  std::cout << "BCODuplicateRemover::~BCODuplicateRemover() Calling dtor" << std::endl;
}

//____________________________________________________________________________..
int BCODuplicateRemover::Init([[maybe_unused]] PHCompositeNode *topNode)
{
  //std::cout << "BCODuplicateRemover::Init(PHCompositeNode *topNode) Initializing" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::InitRun([[maybe_unused]] PHCompositeNode *topNode)
{
  //std::cout << "BCODuplicateRemover::InitRun(PHCompositeNode *topNode) Initializing for Run XXX" << std::endl;

  m_trackmap = findNode::getClass<SvtxTrackMap>(topNode,m_trackmap_name);
  m_evtheader = findNode::getClass<EventHeader>(topNode,"EventHeader");
  m_gl1packet = findNode::getClass<Gl1Packet>(topNode,"GL1RAWHIT");
  // GL1 packet may have one of two names
  if(!m_gl1packet)
  {
    m_gl1packet = findNode::getClass<Gl1Packet>(topNode,"Gl1Packet");
  }

  if(!m_trackmap)
  {
    std::cout << PHWHERE << " cannot find SvtxTrackMap named " << m_trackmap_name << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  if(!m_evtheader)
  {
    std::cout << PHWHERE << " cannot find EventHeader" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  if(!m_gl1packet)
  {
    std::cout << PHWHERE << " cannot find GL1Packet" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::process_event([[maybe_unused]] PHCompositeNode *topNode)
{
  std::cout << "BCODuplicateRemover::process_event(PHCompositeNode *topNode) Processing Event" << std::endl;

  std::cout << "initial trackmap size: " << m_trackmap->size() << std::endl;

  std::vector<int> track_IDs_to_delete;

  uint64_t current_GL1_BCO = static_cast<uint64_t>(m_gl1packet->lValue(0,"BCO"));

  if(Verbosity()>0)
  {
    std::cout << "current GL1 BCO: " << current_GL1_BCO << std::endl;
    std::cout << "previous GL1 BCO: " << m_previous_GL1_BCO << std::endl;
    std::cout << "delta_BCO: " << current_GL1_BCO - m_previous_GL1_BCO << std::endl;
  }

  for(auto& it : *m_trackmap)
  {
    int track_ID = it.first;
    SvtxTrack* track = it.second;

    if(Verbosity()>4)
    {
      std::cout << "track " << track_ID <<", crossing " << track->get_crossing() << std::endl;
    }

    // delete tracks whose crossings are out of range
    if(m_useDeltaBCOCut && (track->get_crossing() < m_minDeltaBCO || track->get_crossing() > m_maxDeltaBCO))
    {
      if(Verbosity()>2)
      {
        std::cout << "removing track " << track_ID << ", crossing " << track->get_crossing() << " out of range [" << m_minDeltaBCO << ", " << m_maxDeltaBCO << "]" << std::endl;
      }
      track_IDs_to_delete.push_back(track_ID);
      continue;
    }

    std::vector<float> track_variables = 
    {
      track->get_px(),
      track->get_py(),
      track->get_pz(),
      track->get_x(),
      track->get_y(),
      track->get_z(),
      track->get_quality()
    };

    const std::string track_key = buildCandidateKey(track_variables);

    if(Verbosity()>4)
    {
      std::cout << "track variables: (";
      for(size_t i=0;i<track_variables.size();i++)
      {
        std::cout << track_variables[i];
        if(i<track_variables.size()-1)
        {
          std::cout << ", ";
        }
      }
      std::cout << ")" << std::endl;
      std::cout << "track key: " << track_key << std::endl;
    }

    // build set of keys for next event
    m_currentEventKeys.insert(track_key);
    // check for membership in previous event
    if(m_previousEventKeys.contains(track_key))
    {
      if(Verbosity()>2)
      {
        std::cout << "removing track " << track_ID << ", crossing " << track->get_crossing() << " because duplicate in previous event was found" << std::endl;
      }
      track_IDs_to_delete.push_back(track_ID);
    }
  }

  for(int track_ID : track_IDs_to_delete)
  {
    m_trackmap->erase(track_ID);
  }

  m_previous_GL1_BCO = current_GL1_BCO;
  m_previousEventKeys = m_currentEventKeys;

  track_IDs_to_delete.clear();
  m_currentEventKeys.clear();

  std::cout << "final trackmap size: " << m_trackmap->size() << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::ResetEvent([[maybe_unused]] PHCompositeNode *topNode)
{
  //std::cout << "BCODuplicateRemover::ResetEvent(PHCompositeNode *topNode) Resetting internal structures, prepare for next event" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::EndRun(const int runnumber)
{
  std::cout << "BCODuplicateRemover::EndRun(const int runnumber) Ending Run for Run " << runnumber << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::End([[maybe_unused]] PHCompositeNode *topNode)
{
  //std::cout << "BCODuplicateRemover::End(PHCompositeNode *topNode) This is the End..." << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int BCODuplicateRemover::Reset([[maybe_unused]] PHCompositeNode *topNode)
{
 //std::cout << "BCODuplicateRemover::Reset(PHCompositeNode *topNode) being Reset" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
void BCODuplicateRemover::Print(const std::string &what) const
{
  std::cout << "BCODuplicateRemover::Print(const std::string &what) const Printing info for " << what << std::endl;
}
