#ifndef INTT_CALO_TRKUSER_H
#define INTT_CALO_TRKUSER_H

#include <vector>

class TH1D;

namespace intt_calo_user {

// GL1 trigger and EMCal photon-candidate selections.
inline constexpr unsigned long long mbdVertex10cmMask = 1ULL << 12;
inline constexpr float minPhotonEnergy = 0.4F;
inline constexpr float minPhotonProbability = 0.3F;

// Axis settings for the vertex, cluster, and diphoton histograms.
struct HistogramBinning {
  int bins;
  double min;
  double max;
};

inline constexpr HistogramBinning vertexZBinning{100, -50.0, 50.0};
inline constexpr HistogramBinning clusterCountBinning{100, -0.5, 99.5};
inline constexpr HistogramBinning clusterEnergyBinning{100, 0.0, 5.0};
inline constexpr HistogramBinning clusterProbabilityBinning{100, 0.0, 1.0};
inline constexpr HistogramBinning diphotonMassBinning{100, 0.0, 1.0};

// Diphoton mass fit range and Gaussian starting parameters.
inline constexpr double massFitMin = 0.05;
inline constexpr double massFitMax = 0.25;
inline constexpr double gausMeanStart = 0.14;
inline constexpr double gausSigmaStart = 0.02;

// Cartesian coordinates read alongside the SYSTEM's caloTree branches.
inline std::vector<float> *emcX_p = nullptr;
inline std::vector<float> *emcY_p = nullptr;

// Inclusive vertex histogram and histograms for MBD-triggered events.
inline TH1D *h1_zgvtx_p = nullptr;
inline TH1D *h1_zgvtx_mbd_p = nullptr;
inline TH1D *h1_emcal_count_mbd_p = nullptr;
inline TH1D *h1_emcal_energy_mbd_p = nullptr;
inline TH1D *h1_emcal_prob_mbd_p = nullptr;

// Histograms for MBD-triggered events with at least two photon candidates.
inline TH1D *h1_zgvtx_mbd_diphoton_p = nullptr;
inline TH1D *h1_emcal_energy_mbd_diphoton_p = nullptr;
inline TH1D *h1_mgg_p = nullptr;

}  // namespace intt_calo_user

// User analysis hooks called by the SYSTEM.
void INTT_Calo_trkUser_Init(void);
void INTT_Calo_trkUser_End(void);
void INTT_Calo_trkUser(void);

#endif
