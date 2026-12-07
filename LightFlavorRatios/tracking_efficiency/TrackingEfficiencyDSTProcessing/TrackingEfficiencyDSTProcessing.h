// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef TRACKINGEFFICIENCYDSTPROCESSING_H
#define TRACKINGEFFICIENCYDSTPROCESSING_H

#include <fun4all/SubsysReco.h>

#include <trackbase_historic/SvtxTrackMap.h>
#include <globalvertex/SvtxVertexMap.h>
#include <trackbase/TrackVertexCrossingAssoc.h>
#include <ffarawobjects/Gl1Packet.h>

#include <resonance_geometricacceptance/HistogramTools.h>

#include <TFile.h>
#include <TH1F.h>
#include <TH3F.h>

#include <string>

class PHCompositeNode;

class TrackingEfficiencyDSTProcessing : public SubsysReco
{
 public:

  TrackingEfficiencyDSTProcessing(const std::string &name = "TrackingEfficiencyDSTProcessing");

  ~TrackingEfficiencyDSTProcessing() override;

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

  int get_nmaps(SvtxTrack* track) const;
  int get_nintt(SvtxTrack* track) const;
  int get_ntpc(SvtxTrack* track) const;

  void isData(bool isdata)
  {
    m_isdata = isdata;
  }

  void setTrackMapName(const std::string& trackmap_name)
  {
    m_trackmap_name = trackmap_name;
  }

  void setVertexMapName(const std::string& vertexmap_name)
  {
    m_vertexmap_name = vertexmap_name;
  }

  void setTrackVertexCrossingAssocName(const std::string& crossingassoc_name)
  {
    m_track_vertex_crossing_assoc_name = crossingassoc_name;
  }

  void setOutputFilename(const std::string& outfile_name)
  {
    m_outfile_name = outfile_name;
  }

  void setPtBins(const HistogramInfo& pt_bins)
  {
    m_pt_bins = pt_bins;
  }

  void setEtaBins(const HistogramInfo& eta_bins)
  {
    m_eta_bins = eta_bins;
  }

  void setPhiBins(const HistogramInfo& phi_bins)
  {
    m_phi_bins = phi_bins;
  }

  void setCrossingRange(int min_crossing, int max_crossing)
  {
    m_min_crossing = min_crossing;
    m_max_crossing = max_crossing;
  }

  void setMinTrackpT(float pT)
  {
    m_min_track_pT = pT;
  }

  void setMinNMVTX(int n)
  {
    m_min_nmaps = n;
  }

  void setMinNINTT(int n)
  {
    m_min_nintt = n;
  }

  void setMinNTPC(int n)
  {
    m_min_ntpc = n;
  }

  void setMaxQuality(float quality)
  {
    m_max_quality = quality;
  }

  void setMaxPVz(float pvz)
  {
    m_max_pvz = pvz;
  }

 private:

  bool m_isdata = false;

  float m_min_track_pT = 0.2;
  int m_min_nmaps = 1;
  int m_min_nintt = 1;
  int m_min_ntpc = 20;
  float m_max_quality = 300.;
  float m_max_pvz = 10.;

  int m_min_crossing = 1;
  int m_max_crossing = 350;

  HistogramInfo m_pt_bins = HistogramInfo("pT","pT",makeLogBins(16,0.2,5.));
  HistogramInfo m_eta_bins = HistogramInfo("eta","#eta",16,-1.1,1.1);
  HistogramInfo m_phi_bins = HistogramInfo("phi","#phi",25,-M_PI,M_PI);

  std::string m_trackmap_name = "SvtxTrackMap";
  std::string m_vertexmap_name = "SvtxVertexMap";
  std::string m_track_vertex_crossing_assoc_name = "TrackVertexCrossingAssocMap";
  std::string m_outfile_name = "test.root";

  TFile* m_outfile = nullptr;
  TH3F* m_track_occupancy = nullptr;
  TH3F* m_track_occupancy_on_vertex = nullptr;
  TH3F* m_track_occupancy_positive = nullptr;
  TH3F* m_track_occupancy_negative = nullptr;
  TH1F* m_crossings_w_vertex = nullptr;
  TH1F* m_vertex_crossings = nullptr;
  TH1F* m_track_crossings = nullptr;
  TH1F* m_all_track_crossings = nullptr;

  TTree* m_vertex_tree = nullptr;
  unsigned int m_vertex_id;
  float m_vertex_x;
  float m_vertex_y;
  float m_vertex_z;
  float m_vertex_t;
  float m_vertex_chi2;
  unsigned int m_vertex_ndf;
  short m_vertex_crossing;
  float m_vertex_covariance[6];
  unsigned int m_vertex_ntracks;

  Gl1Packet* m_gl1 = nullptr;

  SvtxTrackMap* m_trackmap = nullptr;
  SvtxVertexMap* m_vertexmap = nullptr;
  TrackVertexCrossingAssoc* m_track_vertex_crossing_assoc = nullptr;
};

#endif // TRACKINGEFFICIENCYDSTPROCESSING_H
