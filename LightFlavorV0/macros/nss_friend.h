// nss_friend.h - nsiseeds3 (friends of join_nss3.C, hermes_tmp/nsiseeds2/v3; header lines below describe the nsiseeds2 layout with nsiseeds3_tables / v3/mc_out): attach the entry-aligned friend tree "nss" (branches nSiClass*, nSiSeeds* ...) to a KFParticle tree.
// data: .../PolyseedDatasetNN_u02/output/<sp>_reco/X.root -> .../PolyseedDatasetNN_u02/nsiseeds2_tables/<sp>_reco/nss_X.root
// MC  : .../SIM/pp/kfp_production_sim_slim_pvsvx/<sp>_reco/X.root -> hermes_tmp/nsiseeds2/mc_out/friends/<sp>_reco/nss_X.root
// Written by join_nss2.C (hermes_tmp/nsiseeds2); class thresholds hermes_tmp/nsiseeds2/res/classes_{data,mc}.txt.
#ifndef NSS_FRIEND_H
#define NSS_FRIEND_H
#include <TChain.h>
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>
#include <iostream>
#include <string>
inline std::string nss_friend_path(std::string s)
{
  const std::string d = "/PolyseedDatasetNN_u02/output/", m = "/SIM/pp/kfp_production_sim_slim_pvsvx/";
  size_t p = s.find(d);
  if (p != std::string::npos) s.replace(p, d.size(), "/PolyseedDatasetNN_u02/nsiseeds3_tables/");
  else if ((p = s.find("/PolyseedDatasetNN_u02_runs/run_")) != std::string::npos) s.replace(p, 32, "/PolyseedDatasetNN_u02_runs/nsiseeds3_tables/run_");
  else if ((p = s.find(m)) != std::string::npos) s.replace(p, m.size(), "/SIM/pp/analysis/LightFlavorRatios/hermes_tmp/nsiseeds2/v4/mc_out/friends/");
  // [lfv0-merged] package data stage: .../merged/<kind>_reco/X.root -> .../merged/friends/<kind>_reco/nss_X.root (prod/fill/job_fill.sh)
  else if ((p = s.find("/merged/pipi_reco/")) != std::string::npos || (p = s.find("/merged/ppi_reco/")) != std::string::npos) s.insert(p + 8, "friends/");
  else return "";
  size_t b = s.rfind('/'); s.insert(b + 1, "nss_");
  return s;
}
inline void nss_fail(const std::string& w) { std::cout << "ERROR nss friend: " << w << std::endl; gSystem->Exit(3); }
inline void nss_attach(TChain* t)
{
  TChain* fr = new TChain("nss");
  for (auto* o : *t->GetListOfFiles()) {
    std::string fp = nss_friend_path(o->GetTitle());
    if (fp.empty() || gSystem->AccessPathName(fp.c_str())) nss_fail("missing friend for " + std::string(o->GetTitle()) + " (" + fp + ")");
    fr->Add(fp.c_str());
  }
  if (fr->GetEntries() != t->GetEntries()) nss_fail("entry mismatch " + std::to_string(fr->GetEntries()) + " vs " + std::to_string(t->GetEntries()));
  t->AddFriend(fr);
  std::cout << "nss friend attached: " << fr->GetNtrees() << " files, " << fr->GetEntries() << " entries" << std::endl;
}
inline void nss_attach(TTree* t, const std::string& kfpfile)
{
  std::string fp = nss_friend_path(kfpfile);
  if (fp.empty() || gSystem->AccessPathName(fp.c_str())) nss_fail("missing friend for " + kfpfile + " (" + fp + ")");
  TTree* f = t->AddFriend("nss", fp.c_str())->GetTree();
  if (!f || f->GetEntries() != t->GetEntries()) nss_fail("entry mismatch for " + fp);
}
#endif
