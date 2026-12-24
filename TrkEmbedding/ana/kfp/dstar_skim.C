// [emb-charm] from the heavy-flavour KFParticle macros (HeavyFlavor/pp/ana591_p007/macros/kfp/dstar_skim.C), unchanged.
// dstar_skim.C : in-job post-processing of the KFP_Dstar ntuple (called after se->End(), BEFORE slimming).
// For every candidate compute from the stored D0 daughters (pT, eta, phi, charge) and the soft pion (track_3):
//   RS: kaon = D0 daughter with charge opposite to pi_s; WS: kaon = daughter with the same charge as pi_s
//   mKpi_RS, mKpipi_RS, dm_RS = mKpipi_RS - mKpi_RS  (and _WS), kfIsRS = KF's K/pi assignment equals RS
// New branches are appended; all original branches are kept. Candidates are kept if dm_RS < maxDM or dm_WS < maxDM
// (maxDM <= 0: keep all). Replaces the file in place.
#include <TFile.h>
#include <TLorentzVector.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

bool dstarSkim(const std::string &fname, float maxDM)
{
  const double mK = 0.493677, mPi = 0.13957039;
  TFile *in = TFile::Open(fname.c_str());
  if (!in || in->IsZombie()) return false;
  TTree *t = (TTree *) in->Get("DecayTree");
  if (!t)
  {
    in->Close();
    return false;
  }
  float pt[3], eta[3], phi[3];
  Char_t q[3];
  Int_t pdg1;
  const char *pre[3] = {"D0_track_1_", "D0_track_2_", "track_3_"};
  for (int i = 0; i < 3; ++i)
  {
    t->SetBranchAddress(Form("%spT", pre[i]), &pt[i]);
    t->SetBranchAddress(Form("%spseudorapidity", pre[i]), &eta[i]);
    t->SetBranchAddress(Form("%sphi", pre[i]), &phi[i]);
    t->SetBranchAddress(Form("%scharge", pre[i]), &q[i]);
  }
  t->SetBranchAddress("D0_track_1_PDG_ID", &pdg1);
  std::string tmp = fname + ".dskim.tmp";
  TFile *out = TFile::Open(tmp.c_str(), "RECREATE");
  TTree *c = t->CloneTree(0);
  c->SetBasketSize("*", 32000);  // KFParticle books covariance branches with 6/21-byte baskets
  float mKpi_RS, mKpipi_RS, dm_RS, mKpi_WS, mKpipi_WS, dm_WS;
  Bool_t kfIsRS;
  c->Branch("mKpi_RS", &mKpi_RS);
  c->Branch("mKpipi_RS", &mKpipi_RS);
  c->Branch("dm_RS", &dm_RS);
  c->Branch("mKpi_WS", &mKpi_WS);
  c->Branch("mKpipi_WS", &mKpipi_WS);
  c->Branch("dm_WS", &dm_WS);
  c->Branch("kfIsRS", &kfIsRS);
  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; ++i)
  {
    t->GetEntry(i);
    TLorentzVector s;
    s.SetPtEtaPhiM(pt[2], eta[2], phi[2], mPi);
    for (int ws = 0; ws < 2; ++ws)
    {
      const bool k1 = ws ? (q[0] == q[2]) : (q[0] == -q[2]);  // track 1 is the kaon
      TLorentzVector a, b;
      a.SetPtEtaPhiM(pt[0], eta[0], phi[0], k1 ? mK : mPi);
      b.SetPtEtaPhiM(pt[1], eta[1], phi[1], k1 ? mPi : mK);
      const double m2 = (a + b).M(), m3 = (a + b + s).M();
      if (ws) { mKpi_WS = m2; mKpipi_WS = m3; dm_WS = m3 - m2; }
      else { mKpi_RS = m2; mKpipi_RS = m3; dm_RS = m3 - m2; }
    }
    kfIsRS = ((std::abs(pdg1) == 321) == (q[0] == -q[2]));
    if (maxDM > 0 && !(dm_RS < maxDM || dm_WS < maxDM)) continue;
    c->Fill();
  }
  c->Write();
  const Long64_t nout = c->GetEntries();
  out->Close();
  in->Close();
  gSystem->Rename(tmp.c_str(), fname.c_str());
  std::cout << "dstarSkim: " << fname << " maxDM " << maxDM << " entries " << n << " -> " << nout << std::endl;
  return true;
}
