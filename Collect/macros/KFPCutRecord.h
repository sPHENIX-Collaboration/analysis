#ifndef COLLECT_MACROS_KFPCUTRECORD_H
#define COLLECT_MACROS_KFPCUTRECORD_H

// KFPCutRecord: the KFParticle selection setters the production macro uses,
// passed through to KFParticle_sPHENIX and remembered, so the values the job
// ran with can be written to the output as provenance (one TNamed per
// species, "KFPcuts_<species>", see writeKFPCutRecord below).
//
// Use it in place of the KFParticle_sPHENIX pointer for every selection
// setter:   KFPCutRecord ks(kfparticle_ks);  ks.setMinDIRA(0.99);
// A setter called twice keeps its first position and its last value, so the
// record shows the final selection (base cuts overridden by a cut set).
// Non-selection settings (node names, output, verbosity) stay on the
// KFParticle_sPHENIX pointer and are not recorded.
//
// Record format: "key=value; key=value; ...". Limits that do not cut are
// written as they were set (FLT_MAX as "inf"); ranges as "lo..hi".

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <TNamed.h>

#include <cfloat>
#include <cstdio>
#include <string>
#include <vector>

class KFPCutRecord
{
 public:
  explicit KFPCutRecord(KFParticle_sPHENIX *k)
    : m_k(k)
  {
  }

  // mother
  void setMinimumMass(float v) { m_k->setMinimumMass(v); put("massMin", v); }
  void setMaximumMass(float v) { m_k->setMaximumMass(v); put("massMax", v); }
  void setMinDIRA(float v) { m_k->setMinDIRA(v); put("DIRAmin", v); }
  void setMotherPT(float v) { m_k->setMotherPT(v); put("motherPTmin", v); }
  void setMotherPV_DCA(float v) { m_k->setMotherPV_DCA(v); put("motherPV_DCAmax", v); }
  void setMotherPV_DCA_StdDev(float v) { m_k->setMotherPV_DCA_StdDev(v); put("motherPV_DCA_StdDevMax", v); }
  void setFlightDistancechi2(float v) { m_k->setFlightDistancechi2(v); put("flightDistanceChi2min", v); }
  void setMaximumMotherVertexVolume(float v) { m_k->setMaximumMotherVertexVolume(v); put("motherVertexVolumeMax", v); }
  void setDecayLengthRange(float lo, float hi) { m_k->setDecayLengthRange(lo, hi); put("decayLength", lo, hi); }
  void setDecayLengthRange_XY(float lo, float hi) { m_k->setDecayLengthRange_XY(lo, hi); put("decayLength_xy", lo, hi); }
  void setDecayTimeRange(float lo, float hi) { m_k->setDecayTimeRange(lo, hi); put("decayTime", lo, hi); }

  // pair vertex
  void setMaximumDaughterDCA(float v) { m_k->setMaximumDaughterDCA(v); put("pairDCAmax", v); }
  void setMaximumDaughterDCA_XY(float v) { m_k->setMaximumDaughterDCA_XY(v); put("pairDCA_xyMax", v); }
  void setMaximumVertexchi2nDOF(float v) { m_k->setMaximumVertexchi2nDOF(v); put("vertexChi2nDOFmax", v); }

  // daughter tracks
  void setMinimumTrackPT(float v) { m_k->setMinimumTrackPT(v); put("trackPTmin", v); }
  void setMaximumTrackPTchi2(float v) { m_k->setMaximumTrackPTchi2(v); put("trackPTchi2max", v); }
  void setMaximumTrackchi2nDOF(float v) { m_k->setMaximumTrackchi2nDOF(v); put("trackChi2nDOFmax", v); }
  void setMinimumTrackPV_DCA(float v) { m_k->setMinimumTrackPV_DCA(v); put("trackPV_DCAmin", v); }
  void setMinimumTrackPV_DCA_XY(float v) { m_k->setMinimumTrackPV_DCA_XY(v); put("trackPV_DCA_xyMin", v); }
  void setMinimumTrackPV_DCA_StdDev(float v) { m_k->setMinimumTrackPV_DCA_StdDev(v); put("trackPV_DCA_StdDevMin", v); }
  void setMinimumTrackPV_DCA_StdDev_XY(float v) { m_k->setMinimumTrackPV_DCA_StdDev_XY(v); put("trackPV_DCA_StdDev_xyMin", v); }
  void setMinMVTXhits(int n) { m_k->setMinMVTXhits(n); put("MVTXmin", n); }
  void setMinINTThits(int n) { m_k->setMinINTThits(n); put("INTTmin", n); }
  void setMinTPChits(int n) { m_k->setMinTPChits(n); put("TPCmin", n); }
  void useTPConlyTracks(bool b) { m_k->useTPConlyTracks(b); put("TPConlyTracks", b); }

  // PID and crossings
  void usePID(bool b) { m_k->usePID(b); put("usePID", b); }
  void setPIDacceptFraction(float v) { m_k->setPIDacceptFraction(v); put("PIDacceptFraction", v); }
  void bunchCrossingZeroOnly(bool b) { m_k->bunchCrossingZeroOnly(b); put("crossingZeroOnly", b); }
  void requireBunchCrossingMatch(bool b) { m_k->requireBunchCrossingMatch(b); put("sameCrossingTracks", b); }
  void requireTrackVertexBunchCrossingMatch(bool b) { m_k->requireTrackVertexBunchCrossingMatch(b); put("trackVertexSameCrossing", b); }
  void constrainToPrimaryVertex(bool b) { m_k->constrainToPrimaryVertex(b); put("PVconstraint", b); }
  void allowZeroMassTracks(bool b) { m_k->allowZeroMassTracks(b); put("zeroMassTracks", b); }

  // a free-form entry (e.g. the cut-set name)
  void note(const std::string &key, const std::string &value) { set(key, value); }

  std::string str() const
  {
    std::string s;
    for (size_t i = 0; i < m_keys.size(); ++i)
    {
      if (i) s += "; ";
      s += m_keys[i] + "=" + m_values[i];
    }
    return s;
  }

 private:
  static std::string num(double v)
  {
    if (v >= FLT_MAX) return "inf";
    if (v <= -FLT_MAX) return "-inf";
    char b[32];
    snprintf(b, sizeof b, "%g", v);
    return b;
  }
  void set(const std::string &key, const std::string &value)
  {
    for (size_t i = 0; i < m_keys.size(); ++i)
    {
      if (m_keys[i] == key)
      {
        m_values[i] = value;
        return;
      }
    }
    m_keys.push_back(key);
    m_values.push_back(value);
  }
  void put(const std::string &key, double v) { set(key, num(v)); }
  void put(const std::string &key, int n) { set(key, std::to_string(n)); }
  void put(const std::string &key, bool b) { set(key, b ? "true" : "false"); }
  void put(const std::string &key, double lo, double hi) { set(key, num(lo) + ".." + num(hi)); }

  KFParticle_sPHENIX *m_k;
  std::vector<std::string> m_keys;  // in the order first set (plain vectors: cling-safe)
  std::vector<std::string> m_values;
};

// Write one provenance entry: TNamed <name> with the record as its title,
// into the current directory.
inline void writeProvenanceEntry(const std::string &name, const std::string &title)
{
  TNamed n(name.c_str(), title.c_str());
  n.Write();
}

#endif  // COLLECT_MACROS_KFPCUTRECORD_H
