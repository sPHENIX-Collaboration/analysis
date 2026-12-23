// gateHists.C: dE/dx vs p of observer seeds, raw and stabilized with a dE/dx table, for deriving the KFP
// dE/dx gates on stabilized values. Seeds: ntpc >= 30, |eta| < 1. Only segments with a calibration (flag 0 neighbours,
// DedxStabilizer::calibration) are filled - raw and stabilized from the same seeds.
//   root -b -q -l 'gateHists.C+("obs.root","table.root","out.root")'   (needs libdedxstab, install_dedxstab sourced)
// A table that carries correction maps (TNamed "corrmap"): the seeds must come from an observer run with the cluster map
// applied (branch dedxc, the residual pass); "stabilized" = (dedxc * R(|eta|) - delta) / g with R from the table, exactly
// the Stabilizer's value, and only z-corrected seeds (corrst 2) are filled. raw = uncorrected dedx, same seeds.
#include <dedxstab/DedxClusterCorr.h>
#include <dedxstab/DedxStabilizer.h>

#include <TFile.h>
#include <TH2F.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <memory>

R__LOAD_LIBRARY(libdedxstab.so)

void gateHists(const char *in, const char *table, const char *out)
{
  DedxStabilizer stab;
  stab.setTableFile(table);
  if (!stab.loadTable()) return;
  bool corr = false;
  {
    std::unique_ptr<TFile> ft(TFile::Open(table));
    corr = ft && ft->Get("corrmap");
  }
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
  float dedxc = 0;
  short corrst = 0;
  if (corr)
  {
    if (!t->GetBranch("dedxc") || !t->GetBranch("corrst"))
    {
      std::cout << "gateHists: table " << table << " is z/angle-corrected but " << in << " has no dedxc (needs observer seeds with the cluster map applied)" << std::endl;
      return;
    }
    t->SetBranchStatus("dedxc", true);
    t->SetBranchStatus("corrst", true);
    t->SetBranchAddress("dedxc", &dedxc);
    t->SetBranchAddress("corrst", &corrst);
  }
  std::unique_ptr<dedxcorr::ClusterCorrMap> map;
  int mapRun = -1;
  // log-spaced p bins 0.1-3 GeV/c, dE/dx 0-6000 (low-p kaon and proton peaks reach ~4000)
  const int np = 120;
  double pb[np + 1];
  for (int i = 0; i <= np; ++i) pb[i] = 0.1 * std::pow(30., double(i) / np);
  TFile fo(out, "RECREATE");
  auto *hRaw = new TH2F("hRaw", "raw;p (GeV/c);dE/dx", np, pb, 3000, 0, 6000);
  auto *hStab = new TH2F("hStab", "stabilized;p (GeV/c);dE/dx", np, pb, 3000, 0, 6000);
  // wide view split by charge, for the light nuclei (deriveNucleiGates.C): p to 5 GeV/c, dE/dx to 24000
  const int npw = 138;
  double pbw[npw + 1];
  for (int i = 0; i <= npw; ++i) pbw[i] = 0.1 * std::pow(30., double(i) / np);
  auto *hPos = new TH2F("hStabPos", "stabilized, q > 0;p (GeV/c);dE/dx", npw, pbw, 2400, 0, 24000);
  auto *hNeg = new TH2F("hStabNeg", "stabilized, q < 0;p (GeV/c);dE/dx", npw, pbw, 2400, 0, 24000);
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
      if (ok && corr && run != mapRun)
      {
        mapRun = run;
        map = std::make_unique<dedxcorr::ClusterCorrMap>();
        if (!map->load(table, Form("corr_%d", run), true))
        {
          std::cout << "gateHists: no corr_" << run << " maps in " << table << std::endl;
          map.reset();
        }
      }
      if (corr && !map) ok = false;
    }
    if (!ok) continue;
    if (corr && corrst != 2) continue;
    ++nOk;
    hRaw->Fill(p, dedx);
    const double v = ((corr ? dedxc * map->trackFactor(std::abs(eta)) : dedx) - d) / g;
    hStab->Fill(p, v);
    (q > 0 ? hPos : hNeg)->Fill(p, v);
  }
  fo.Write();
  std::cout << "GATEHISTS " << in << ": " << nIn << " seeds, " << nOk << " in calibrated segments" << std::endl;
}
