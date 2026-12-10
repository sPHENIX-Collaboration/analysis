//  -*- C++ -*-.
#ifndef TRACKVERTEXASSOCFIX_H
#define TRACKVERTEXASSOCFIX_H

// TrackVertexAssocFix: redoes the vertex id of tracks that PHSimpleVertexFinder
// assigned after the vertex fit ("leftover" tracks). Run it after the vertex
// finder (or on DST_TRKR_TRACKS input) and before PHActsVertexPropagator,
// KFParticle and Collect.
//
// PHSimpleVertexFinder (coresoftware 34dd4a734, unchanged since 6ce2cf52f)
// gives every track of a crossing that is in no vertex's track list the id of
// a vertex of that crossing, without adding it to that vertex's list:
//  - at any distance in z;
//  - not the nearest vertex: the loop stores the signed dz (maxdz = dz), so a
//    first vertex with dz < 0 blocks all later ones.
// Tracks that a vertex lists (used in its fit) are not changed here.
//
// For each other track (with another vertex id, or none), this module takes
// the z of the track at its closest transverse approach to the vertex (x,y)
// (straight line from the stored state; vertices sit on the beam line), and
// assigns the vertex of the track's crossing with the smallest |dz|, if
// |dz| < maxDz; otherwise the track gets no vertex (UINT_MAX). Tracks without a vertex id are included so
// that the result does not depend on GlobalVertexReco, which, if run before,
// gives them a vertex id of any crossing.
// The z at the transverse approach is used, not the stored z, because the
// stored state is at the 3D point of closest approach to the (wrong) vertex
// (on O+O run 82674 the two differ little: 70.4% of the not-listed tracks are
// beyond 1.5 cm with either).
//
// After this, the stored track states of changed tracks are still at the
// point of closest approach to the old vertex. Run PHActsVertexPropagator
// after this module to move them (it propagates every track to its vertex,
// tracks without one to the point (0,0,0)).

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;

class TrackVertexAssocFix : public SubsysReco
{
 public:
  explicit TrackVertexAssocFix(const std::string &name = "TrackVertexAssocFix");
  ~TrackVertexAssocFix() override = default;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setTrackMapName(const std::string &name) { m_trackMapName = name; }
  void setVertexMapName(const std::string &name) { m_vertexMapName = name; }
  // maximum |z_track - z_vertex| (cm) to give a not-listed track a vertex id
  void setMaxDz(const float dz) { m_maxDz = dz; }

 private:
  std::string m_trackMapName = "SvtxTrackMap";
  std::string m_vertexMapName = "SvtxVertexMap";
  float m_maxDz = 1.5;

  long m_nEvents = 0;
  long m_nTracks = 0;
  long m_nListed = 0;   // in their vertex's track list: unchanged
  long m_nSame = 0;     // not listed, nearest vertex within maxDz is the input one
  long m_nMoved = 0;    // not listed, moved to another vertex within maxDz
  long m_nCleared = 0;  // not listed, no vertex within maxDz: id cleared
  long m_nAdded = 0;    // no vertex id on input, vertex within maxDz assigned
  long m_nNone = 0;     // no vertex id on input, none within maxDz
};

#endif
