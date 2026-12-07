// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef BCODUPLICATEREMOVER_H
#define BCODUPLICATEREMOVER_H

#include <fun4all/SubsysReco.h>

#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>

#include <trackbase_historic/SvtxTrackMap.h>

#include <string>
#include <set>

class PHCompositeNode;

class BCODuplicateRemover : public SubsysReco
{
 public:

  BCODuplicateRemover(const std::string &name = "BCODuplicateRemover");

  ~BCODuplicateRemover() override;

  /** Called during initialization.
      Typically this is where you can book histograms, and e.g.
      register them to Fun4AllServer (so they can be output to file
      using Fun4AllServer::dumpHistos() method).
   */
  int Init(PHCompositeNode *topNode) override;

  /** Called for first event when run number is known.
      Typically this is where you may want to fetch data from
      database, because you know the run number. A place
      to book histograms which have to know the run number.
   */
  int InitRun(PHCompositeNode *topNode) override;

  /** Called for each event.
      This is where you do the real work.
   */
  int process_event(PHCompositeNode *topNode) override;

  /// Clean up internals after each event.
  int ResetEvent(PHCompositeNode *topNode) override;

  /// Called at the end of each run.
  int EndRun(const int runnumber) override;

  /// Called at the end of all processing.
  int End(PHCompositeNode *topNode) override;

  /// Reset
  int Reset(PHCompositeNode * /*topNode*/) override;

  void Print(const std::string &what = "ALL") const override;

  void enableDeltaBCOCut(long long minDeltaBCO, long long maxDeltaBCO)
  {
    m_useDeltaBCOCut = true;
    m_minDeltaBCO = minDeltaBCO;
    m_maxDeltaBCO = maxDeltaBCO;
  }

  void disableDeltaBCOCut()
  {
    m_useDeltaBCOCut = false;
  }

  void setTrackMapName(const std::string& trackmap_name)
  {
    m_trackmap_name = trackmap_name;
  }

  static std::string buildCandidateKey(const std::vector<float>& candidateVariables)
  {
    std::string key;
    key.reserve(candidateVariables.size() * 16);

    for (float value : candidateVariables)
    {
      const long long roundedValue = llround(value * 1e6);
      key += std::to_string(roundedValue);
      key += "_";
    }

    return key;
  }

 private:

  bool m_useDeltaBCOCut = true;
  long long m_minDeltaBCO = 0;
  long long m_maxDeltaBCO = 350;
  long long m_deltaBCO = -1;

  uint64_t m_previous_GL1_BCO = 0;

  std::set<std::string> m_currentEventKeys;
  std::set<std::string> m_previousEventKeys;

  std::string m_trackmap_name = "SvtxTrackMap";
  SvtxTrackMap* m_trackmap = nullptr;

  EventHeader* m_evtheader = nullptr;
  Gl1Packet* m_gl1packet = nullptr;
};

#endif // BCODUPLICATEREMOVER_H
