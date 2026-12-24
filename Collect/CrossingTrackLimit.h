//  -*- C++ -*-.
#ifndef CROSSINGTRACKLIMIT_H
#define CROSSINGTRACKLIMIT_H

// CrossingTrackLimit: skips trigger frames with corrupted INTT data. In such a
// frame one INTT ladder has ~700 or more clusters (normally < 250, pp and O+O),
// which gives thousands of tracks. KFParticle pairs the tracks of a frame, so
// one such frame can keep a job busy for days.
// Temporary: to be removed once the cause is fixed upstream.
//
// Run it before KFParticle and Collect. It returns ABORTEVENT (no later module
// sees the frame) if
//  - one INTT ladder has more than maxInttLadder clusters (sum over z and time
//    buckets). Not a multiplicity cut: busy O+O frames spread over all ladders;
//  - or one crossing has more than maxTracks tracks. The crossing with the
//    excess tracks often has no reconstructed vertex, so by default every crossing
//    is tested; setRequireVertex(true) tests only crossings with a vertex.
// 0 = that limit is off. Everything below is filled with or without limits.
// The seed DSTs only keep clusters that are on seeds; the counts refer to those.
//
// write(), into the current directory:
//   histograms, before the cut, log bins 0.5 - 1e6 (draw with SetLogx):
//     hntrkXingVtx    tracks per crossing with a vertex (none attached: underflow)
//     hntrkXingAll    tracks per crossing with at least one track
//     hnclusInttMax   clusters in the hottest INTT ladder, one entry per frame
//     hnclusInttLadder  2D: every INTT ladder, one entry per ladder and frame (0
//                     clusters: underflow); x = ladder: layer 3 phi 0-11 = 0-11, layer 4
//                     = 12-23, layer 5 phi 0-15 = 24-39, layer 6 = 40-55 (SetLogy)
//   tree skippedFrames: one row per skipped frame
//   tree frameCounts:   one row per input segment, frames seen and skipped

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

class PHCompositeNode;
class TH1;
class TH2;

class CrossingTrackLimit : public SubsysReco
{
 public:
  explicit CrossingTrackLimit(const std::string &name = "CrossingTrackLimit");
  ~CrossingTrackLimit() override;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setTrackMapName(const std::string &name) { m_trackMapName = name; }
  void setVertexMapName(const std::string &name) { m_vertexMapName = name; }
  void setMaxTracks(const unsigned int n) { m_maxTracks = n; }
  void setMaxInttLadder(const unsigned int n) { m_maxInttLadder = n; }
  // input manager whose current file gives the segment (jobs read several)
  void setSegmentInputManager(const std::string &name) { m_segmentInputManager = name; }
  void setRequireVertex(const bool b) { m_requireVertex = b; }

  // write histograms and trees to the current directory (after End())
  void write() const;
  // cut and counts as "key=value; ..." for the provenance (after End())
  std::string provenance() const;

 private:
  struct Skipped
  {
    int segment = -1;
    int evt = -1;
    uint64_t bco = ~0ULL;     // GL1 BCO of the frame, ~0 if there is none
    int reason = 0;           // bit 0: INTT ladder, bit 1: tracks in a crossing
    int ntrk = 0;             // tracks in the frame
    int nvtx = 0;             // vertices in the frame
    int xing = 0;             // crossing with the most tracks
    int ntrkXing = 0;         // its tracks
    int ntrkXingVtx = 0;      // most tracks in a crossing with a vertex
    int nmvtx = 0;            // clusters in the frame
    int nintt = 0;
    int ntpc = 0;
    int inttLayer = -1;       // hottest INTT ladder (tracking layer 3-6)
    int inttPhi = -1;
    int ninttLadder = 0;      // its clusters
  };
  struct Counts
  {
    int seen = 0;
    int skipped = 0;
  };

  std::string m_trackMapName = "SvtxTrackMap";
  std::string m_vertexMapName = "SvtxVertexMap";
  std::string m_segmentInputManager;
  unsigned int m_maxTracks = 0;
  unsigned int m_maxInttLadder = 0;
  bool m_requireVertex = false;

  std::unique_ptr<TH1> m_hVtx;
  std::unique_ptr<TH1> m_hAll;
  std::unique_ptr<TH1> m_hIntt;
  std::unique_ptr<TH2> m_hLadder;

  long m_nFrames = 0;
  std::vector<Skipped> m_skipped;
  std::map<int, Counts> m_counts;  // by segment
};

#endif
