// gateHists.C (2026-12-16): dE/dx vs p of observer seeds, raw and stabilized with a dE/dx table, for deriving the KFP
// dE/dx gates on stabilized values. Seeds: ntpc >= 30, |eta| < 1. Only segments with a calibration (flag 0 neighbours,
// DedxStabilizer::calibration) are filled - raw and stabilized from the same seeds.
//   root -b -q -l 'gateHists.C+("obs.root","table.root","out.root")'   (needs libdedxstab, install_dedxstab sourced)
#include <dedxstab/DedxStabilizer.h>

#include <TFile.h>
#include <TH2F.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>

R__LOAD_LIBRARY(libdedxstab.so)

void gateHists(const char *in, const char *table, const char *out)
{
  DedxStabilizer stab;
  stab.setTableFile(table);
  if (!stab.loadTable()) return;
  TFile fi(in);
  auto *t = dynamic_cast<TTree *>(fi.Get("seeds"));
  if (!t)
  {
    std::cout << "gateHists: no seeds tree in " << in << std::endl;
    return;
  }
  int run = 0, seg = 0;
  float p = 0, eta = 0, dedx = 0;
  short ntpc = 0, q = 0;
  t->SetBranchStatus("*", false);
  for (const char *b : {"run", "seg", "p", "eta", "dedx", "ntpc", "q"}) t->SetBranchStatus(b, true);
  t->SetBranchAddress("run", &run);
  t->SetBranchAddress("seg", &seg);
  t->SetBranchAddress("p", &p);
  t->SetBranchAddress("eta", &eta);
  t->SetBranchAddress("dedx", &dedx);
  t->SetBranchAddress("ntpc", &ntpc);
  t->SetBranchAddress("q", &q);
  // log-spaced p bins 0.1-3 GeV/c, dE/dx 0-2000
  const int np = 120;
  double pb[np + 1];
  for (int i = 0; i <= np; ++i) pb[i] = 0.1 * std::pow(30., double(i) / np);
  TFile fo(out, "RECREATE");
  auto *hRaw = new TH2F("hRaw", "raw;p (GeV/c);dE/dx", np, pb, 1000, 0, 2000);
  auto *hStab = new TH2F("hStab", "stabilized;p (GeV/c);dE/dx", np, pb, 1000, 0, 2000);
  int curRun = -1, curSeg = -1;
  bool ok = false;
  double g = 1, d = 0;
  long nIn = 0, nOk = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i)
  {
    t->GetEntry(i);
    if (ntpc < 30 || std::abs(eta) > 1 || !(dedx > 0)) continue;
    ++nIn;
    if (run != curRun || seg != curSeg)
    {
      curRun = run;
      curSeg = seg;
      ok = stab.calibration(run, seg, g, d);
    }
    if (!ok) continue;
    ++nOk;
    hRaw->Fill(p, dedx);
    hStab->Fill(p, (dedx - d) / g);
  }
  fo.Write();
  std::cout << "GATEHISTS " << in << ": " << nIn << " seeds, " << nOk << " in calibrated segments" << std::endl;
}
