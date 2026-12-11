//  -*- C++ -*-.
#ifndef TPCONLYSEEDDEDUP_H
#define TPCONLYSEEDDEDUP_H

// TpcOnlySeedDedup: for TPC-only tracking (PHActsTrkFitter::forceTpcOnlyFit)
// on the Si-TPC matched seeds. A TPC seed matched to several silicon seeds
// appears once per match in SvtxTrackSeedContainer. With forceTpcOnlyFit the
// fit uses only the TPC seed and the track crossing (silicon source links are
// filtered out, start point and direction come from the TPC seed), so copies
// with the same TPC seed and crossing give the same fit, and PHTrackCleaner
// keeps at most one of them. This module erases those copies before the fit.
// Key: (TPC seed, has a silicon seed, crossing, and the crossing estimate when
// the crossing is not set). The first entry of each key is kept.

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;

class TpcOnlySeedDedup : public SubsysReco
{
 public:
  explicit TpcOnlySeedDedup(const std::string &name = "TpcOnlySeedDedup");
  ~TpcOnlySeedDedup() override = default;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void setSeedMapName(const std::string &name) { m_seedName = name; }

 private:
  std::string m_seedName = "SvtxTrackSeedContainer";
  long m_nEvents = 0;
  long m_nIn = 0;
  long m_nKept = 0;
};

#endif
