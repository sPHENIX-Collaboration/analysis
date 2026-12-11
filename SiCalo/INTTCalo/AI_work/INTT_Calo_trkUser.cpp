// Measure global vertex Z, EMCal cluster observables, and the diphoton invariant mass.
// Write the analysis histograms to the SYSTEM's ROOT output file.
#include "INTT_Calo_trkUser.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <Math/Vector4D.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TStyle.h>
#include <TTree.h>

void INTT_Calo_trkUser_Init(void) {
  using namespace intt_calo_user;

  // Read the cluster X and Y coordinates with the other caloTree branches.
  if (caloTree->SetBranchAddress("x", &emcX_p) < 0 ||
      caloTree->SetBranchAddress("y", &emcY_p) < 0) {
    throw std::runtime_error("Could not bind caloTree cluster X and Y coordinates");
  }

  // Create the inclusive vertex histogram and MBD-triggered event and cluster histograms.
  hfile->cd();
  h1_zgvtx_p = new TH1D("h1_zgvtx",
      "Global vertex Z (all events);zgvtx [cm];Events",
      vertexZBinning.bins, vertexZBinning.min, vertexZBinning.max);
  h1_zgvtx_mbd_p = new TH1D("h1_zgvtx_mbd",
      "Global vertex Z (MBD_NS_vtx_10cm);zgvtx [cm];Events",
      vertexZBinning.bins, vertexZBinning.min, vertexZBinning.max);
  h1_emcal_count_mbd_p = new TH1D("h1_emcal_count_mbd",
      "EMCal multiplicity (MBD_NS_vtx_10cm);EMCal clusters per event;Events",
      clusterCountBinning.bins, clusterCountBinning.min, clusterCountBinning.max);
  h1_emcal_energy_mbd_p = new TH1D("h1_emcal_energy_mbd",
      "EMCal energy (MBD_NS_vtx_10cm);Cluster energy [GeV];Clusters",
      clusterEnergyBinning.bins, clusterEnergyBinning.min, clusterEnergyBinning.max);
  h1_emcal_prob_mbd_p = new TH1D("h1_emcal_prob_mbd",
      "EMCal probability (MBD_NS_vtx_10cm, E #geq 0.4 GeV);Cluster probability;Clusters",
      clusterProbabilityBinning.bins, clusterProbabilityBinning.min, clusterProbabilityBinning.max);

  // Create the histograms for MBD-triggered events with at least two photon candidates.
  h1_zgvtx_mbd_diphoton_p = new TH1D("h1_zgvtx_mbd_diphoton",
      "Global vertex Z (MBD, #geq 2 photon candidates);zgvtx [cm];Events",
      vertexZBinning.bins, vertexZBinning.min, vertexZBinning.max);
  h1_emcal_energy_mbd_diphoton_p = new TH1D("h1_emcal_energy_mbd_diphoton",
      "Photon candidate energy (MBD, #geq 2 candidates);Cluster energy [GeV];Candidates",
      clusterEnergyBinning.bins, clusterEnergyBinning.min, clusterEnergyBinning.max);
  h1_mgg_p = new TH1D("h1_mgg",
      "Diphoton invariant mass (MBD_NS_vtx_10cm);m_{#gamma#gamma} [GeV/c^{2}];Pairs",
      diphotonMassBinning.bins, diphotonMassBinning.min, diphotonMassBinning.max);
}

void INTT_Calo_trkUser(void) {
  using namespace intt_calo_user;

  // Fill vertex Z once per event before requiring the MBD_NS_vtx_10cm trigger.
  h1_zgvtx_p->Fill(zgvtx);
  if ((scaledtrig & mbdVertex10cmMask) == 0) {
    return;
  }

  // Fill vertex Z and cluster multiplicity once per MBD-triggered event.
  const std::size_t clusterCount = energy->size();
  h1_zgvtx_mbd_p->Fill(zgvtx);
  h1_emcal_count_mbd_p->Fill(static_cast<double>(clusterCount));

  // In triggered events, fill all cluster energies and the probabilities for E >= 0.4 GeV.
  // Select photon candidates that also have probability >= 0.3.
  std::vector<std::size_t> candidateIndices;
  for (std::size_t i = 0; i < clusterCount; ++i) {
    const float clusterEnergy = (*energy)[i];
    h1_emcal_energy_mbd_p->Fill(clusterEnergy);
    if (clusterEnergy >= minPhotonEnergy) {
      const float probability = emc_prob->at(i);
      h1_emcal_prob_mbd_p->Fill(probability);
      if (probability >= minPhotonProbability) {
        candidateIndices.push_back(i);
      }
    }
  }

  if (candidateIndices.size() < 2) {
    return;
  }

  // For MBD-triggered events with at least two candidates, fill vertex Z and candidate energies.
  // Build massless four-momenta with directions from (0, 0, zgvtx) to the cluster centers.
  h1_zgvtx_mbd_diphoton_p->Fill(zgvtx);
  std::vector<ROOT::Math::PxPyPzEVector> photonMomenta;
  photonMomenta.reserve(candidateIndices.size());
  for (const std::size_t i : candidateIndices) {
    const double clusterEnergy = (*energy)[i];
    h1_emcal_energy_mbd_diphoton_p->Fill(clusterEnergy);

    const double x = emcX_p->at(i);
    const double y = emcY_p->at(i);
    const double dz = static_cast<double>(emc_z->at(i)) - zgvtx;
    const double distance = std::hypot(x, y, dz);
    if (distance == 0.0 || !std::isfinite(distance) || !std::isfinite(clusterEnergy)) {
      continue;
    }
    const double momentumScale = clusterEnergy / distance;
    photonMomenta.emplace_back(x * momentumScale, y * momentumScale, dz * momentumScale,
                               clusterEnergy);
  }

  // In triggered events, fill invariant mass once per distinct pair with valid momenta.
  for (std::size_t i = 0; i < photonMomenta.size(); ++i) {
    for (std::size_t j = i + 1; j < photonMomenta.size(); ++j) {
      const ROOT::Math::PxPyPzEVector diphoton = photonMomenta[i] + photonMomenta[j];
      // Clamp negative roundoff for pairs with nearly parallel momenta.
      h1_mgg_p->Fill(std::sqrt(std::max(0.0, diphoton.M2())));
    }
  }
}

void INTT_Calo_trkUser_End(void) {
  using namespace intt_calo_user;

  // Fit the diphoton peak plus a quadratic background with a binned likelihood.
  gStyle->SetOptFit(1111);
  TF1 massFit("pi0_mass_fit", "gaus(0)+pol2(3)", massFitMin, massFitMax);
  const double backgroundStart = std::max(1.0, h1_mgg_p->GetBinContent(
      h1_mgg_p->FindFixBin(massFitMin)));
  const double peakStart = std::max(1.0, h1_mgg_p->GetBinContent(
      h1_mgg_p->FindFixBin(gausMeanStart)) - backgroundStart);
  massFit.SetParameters(peakStart, gausMeanStart, gausSigmaStart,
                        backgroundStart, 0.0, 0.0);
  h1_mgg_p->Fit(&massFit, "L", "", massFitMin, massFitMax);

  // Write the analysis histograms and the attached mass fit to the SYSTEM output file.
  hfile->cd();
  h1_zgvtx_p->Write();
  h1_zgvtx_mbd_p->Write();
  h1_emcal_count_mbd_p->Write();
  h1_emcal_energy_mbd_p->Write();
  h1_emcal_prob_mbd_p->Write();
  h1_zgvtx_mbd_diphoton_p->Write();
  h1_emcal_energy_mbd_diphoton_p->Write();
  h1_mgg_p->Write();
}
