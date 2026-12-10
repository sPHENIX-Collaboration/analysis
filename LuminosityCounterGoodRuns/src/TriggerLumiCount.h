#ifndef TRIGGERLUMICOUNT_H
#define TRIGGERLUMICOUNT_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>

class PHCompositeNode;
class TFile;
class TTree;

// Counts what the luminosity needs, one row per DST segment:
//   GL1 raw/live/scaled scalers and BCO of the first and last event,
//   recorded events per trigger bit for 6 |z| windows (MBD vertex),
//   events per bunch number.
class TriggerLumiCount : public SubsysReco
{
 public:
  explicit TriggerLumiCount(const std::string &outfile, const std::string &name = "TriggerLumiCount");
  ~TriggerLumiCount() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // write the row of the segment just read and reset the counters
  void EndSegment(int run, int segment);

  // drop events whose bit 18 or 22 livetime since the segment start is below 0.1
  void SetLivetimeCheck(bool b) { m_clt = b; }

  static constexpr int NZ = 6;  // |z| < 30, 60, 200, 10, 1000 cm, no vertex cut

 private:
  void ResetCounters();

  std::string m_outfile;
  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};
  bool m_clt{true};

  // one row
  int m_run{0};
  int m_seg{0};
  uint64_t m_nevt{0};         // events read
  uint64_t m_nlowlive{0};     // events dropped by the livetime check
  uint64_t m_bco[2]{};        // first, last event
  uint64_t m_raw[2][64]{};    // GL1 scalers of the first and last event
  uint64_t m_live[2][64]{};
  uint64_t m_scaled[2][64]{};
  uint64_t m_counts[NZ][64]{};  // recorded events per scaled trigger bit
  uint64_t m_bunch[121]{};    // events per bunch number
  int m_nbunch{0};            // filled bunches, same rule as triggercountmodule
  double m_ps[64]{};          // live / scaled between first and last event
};

#endif
