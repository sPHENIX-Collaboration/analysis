// [emb-charm] KFParticle reconstruction of embedded open-charm decays with the RELEASE KFParticle_sPHENIX (no private library):
//   Dplus : [D+ -> K^- pi^+ pi^+]cc      Ds : [D_s+ -> {phi -> K^+ K^-} pi^+]cc      Lc : [Lambda_c+ -> proton^+ K^- pi^+]cc
//   Ks    : K_S0 -> pi^+ pi^- (Ks channel of the same data production; makeKshort copied unchanged)   [emb-hf]
//   D0    : [D0 -> K^- pi^+]cc           Dstar : [D*+ -> {D0 -> K^- pi^+} pi^+]cc (+ Delta M branches and skim, dstar_skim.C)
// Settings and default cuts are those of the heavy-flavour data production macro (X. Dong's Fun4All_run3pp_KFP.C, "prod" cut set,
// functions kfpCommon / makeD0 / CharmCuts / makeCharm3 / DstarCuts / makeDstar, copied unchanged): daughters and primary vertex from the same crossing, no PID,
// every topological variable written to one flat ntuple (tree DecayTree) per channel. That macro runs with a patched library whose
// only effect on these channels is a looser single-track preselection before the combinatorics (CPU); the candidates are the same.
// Cut overrides: env KFP_CHARM_CUTS="Dplus:trkPt=0.5,trkPVDCA=0.01;Lc:trkPt=0.5" (keys = members of CharmCuts), KFP_DSTAR_CUTS="trkPt=0.2,d0MinPt=1.5"
// (members of DstarCuts), KFP_DSTAR_MAXDM (D* candidates kept if Delta M of the right- or wrong-sign assignment is below it; default 0.20).
// Optional second input: env KFP_SEEDLIST = text file with DST_TRKR_SEED file(s) of the same events.
// Usage: root.exe -b -q 'Fun4All_charm_KFP.C(nEvents, "DST_TRKR_TRACKS_..._<run>-<seg>.root", "outdir", "Dplus")'
//   output outdir/KFP_<channel>_<run>_<seg>.root; a file with only the event count is written when there is no candidate.
#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Magnet.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <ffamodules/CDBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <phool/recoConsts.h>

#include <TSystem.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>

#include <cfloat>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "dstar_skim.C"  // D*: right-sign / wrong-sign masses and Delta M branches, Delta M skim

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libkfparticle_sphenix.so)

namespace KFPrun3pp
{
  bool getTriggerInfo = false;  // no trigger block (as the "prod" cut set)
  bool getDetectorInfo = true;  // per-daughter MVTX/INTT/TPC/TPOT nHits / nStates
  bool getDetailedTracking = false;  // per-cluster vectors: large
  bool getdEdx = true;          // per-daughter TPC dE/dx
  bool getAllPVInfo = false;    // vectors with DCA to every PV: large
  bool prod = true;             // "prod" cut set of the data production (D0: daughter PV-DCA > 0.003 cm, DIRA > 0.9)
  int verbosity = 0;
}  // namespace KFPrun3pp

// settings shared by all channels
void kfpCommon(KFParticle_sPHENIX *kfp, const std::string &outfile, bool xMatch)
{
  kfp->Verbosity(KFPrun3pp::verbosity);
  kfp->usePID(false);  // loose: no dE/dx PID cut, dE/dx is stored instead
  kfp->dontUseGlobalVertex(true);
  kfp->requireBunchCrossingMatch(xMatch);             // all daughters from the same crossing
  kfp->requireTrackVertexBunchCrossingMatch(xMatch);  // PV crossing == daughter crossing
  kfp->getAllPVInfo(KFPrun3pp::getAllPVInfo);
  kfp->allowZeroMassTracks();
  kfp->use2Dmatching(false);
  kfp->getTriggerInfo(KFPrun3pp::getTriggerInfo);
  kfp->getDetectorInfo(KFPrun3pp::getDetectorInfo);
  kfp->getDetailedTracking(KFPrun3pp::getDetailedTracking);  // default in KFP is true!
  kfp->get_dEdx_info(KFPrun3pp::getdEdx);
  kfp->saveDST(false);
  kfp->saveParticleContainer(false);
  kfp->magFieldFile("FIELDMAP_TRACKING");
  kfp->constrainToPrimaryVertex(true);  // pick a PV, compute pointing / decay-length w.r.t. it
  if (getenv("EMBTRUTHMAPS")) kfp->doTruthMatching(true);  // [emb-truthB] EMBTRUTH=2, 3: reads SvtxPHG4ParticleMap + G4TruthInfo of the embedded DST

  // remove all lifetime / significance requirements (stored, cut offline)
  kfp->setFlightDistancechi2(-1.);
  kfp->setDecayLengthRange(-FLT_MAX, FLT_MAX);
  kfp->setDecayLengthRange_XY(-FLT_MAX, FLT_MAX);
  kfp->setDecayTimeRange(-FLT_MAX, FLT_MAX);
  kfp->setDecayTimeRange_XY(-FLT_MAX, FLT_MAX);
  kfp->setMinDecayTimeSignificance(-FLT_MAX);
  kfp->setMinDecayLengthSignificance(-FLT_MAX);
  kfp->setMinDecayLengthSignificance_XY(-FLT_MAX);
  kfp->setMotherPV_DCA_StdDev(FLT_MAX);
  kfp->setMaximumDaughterDCA_XY(FLT_MAX);
  kfp->setMinimumTrackPV_DCA(-1.);
  kfp->setMinimumTrackPV_DCA_StdDev(-1.);
  kfp->setMaximumTrackchi2nDOF(FLT_MAX);
  kfp->setMotherPT(0);

  kfp->setOutputName(outfile);
}

KFParticle_sPHENIX *makeKshort(const std::string &name, const std::string &outfile, bool xMatch)
{
  auto *kfp = new KFParticle_sPHENIX(name);
  kfp->setDecayDescriptor("K_S0 -> pi^+ pi^-");
  kfpCommon(kfp, outfile, xMatch);
  kfp->setMinimumTrackPT(0.1);
  kfp->setMinMVTXhits(0);
  kfp->setMinINTThits(0);
  kfp->setMinTPChits(20);
  kfp->setMaximumDaughterDCA(0.5);  // cm
  kfp->setMaximumVertexchi2nDOF(20);
  kfp->setMinDIRA(0.8);
  kfp->setMinimumMass(0.40);
  kfp->setMaximumMass(0.60);
  kfp->setMaximumMotherVertexVolume(0.1);
  if (KFPrun3pp::prod)
  {
    kfp->setMinimumTrackPV_DCA(0.05);  // cm
    kfp->setMinDIRA(0.9);
  }
  return kfp;
}

KFParticle_sPHENIX *makeD0(const std::string &name, const std::string &outfile, bool xMatch)
{
  // NOTE: with "[...]cc" KFParticle keeps one mass hypothesis per track pair (best PV-DCA chi2);
  // the swapped (K<->pi) mass can be recomputed offline from the stored daughter momenta.
  auto *kfp = new KFParticle_sPHENIX(name);
  kfp->setDecayDescriptor("[D0 -> K^- pi^+]cc");
  kfpCommon(kfp, outfile, xMatch);
  kfp->setMinimumTrackPT(0.2);
  kfp->setMinMVTXhits(2);  // need MVTX pointing for charm
  kfp->setMinINTThits(0);
  kfp->setMinTPChits(20);
  kfp->setMaximumDaughterDCA(0.05);  // 500 um
  kfp->setMaximumVertexchi2nDOF(20);
  kfp->setMinDIRA(0.0);
  kfp->setMinimumMass(1.60);
  kfp->setMaximumMass(2.10);
  kfp->setMaximumMotherVertexVolume(0.1);
  if (KFPrun3pp::prod)
  {
    kfp->setMinimumTrackPV_DCA(0.003);  // cm = 30 um
    kfp->setMinDIRA(0.9);
  }
  return kfp;
}

struct CharmCuts
{
  std::string name, descriptor;
  float trkPt;        // GeV/c, every daughter
  int minMVTX;        // MVTX states per daughter
  int minTPC;         // TPC states per daughter
  float trkPVDCA;     // cm, min 3D DCA of every daughter to the PVs of its crossing
  float maxPairDCA;   // cm, max DCA between any two daughters
  float maxVtxChi2;   // secondary-vertex chi2/ndf
  float minDIRA;      // cos(pointing angle) w.r.t. the PV
  float mLo, mHi;     // GeV/c^2, mother mass window
  float maxVtxVol;    // cm^3
  float iLo, iHi;     // GeV/c^2, mass window of the 2-track intermediate (phi for Ds; 0 = no intermediate)
};
// CPU: the release KFParticle builds all track triplets of a plain 3-body decay before the single-track cuts (pT, PV-DCA).

// optional overrides for cut tuning, from the environment, e.g.
//   KFP_CHARM_CUTS="Dplus:trkPt=0.5,trkPVDCA=0.01;Lc:trkPt=0.5"
void applyCharmOverrides(CharmCuts &c)
{
  const char *env = gSystem->Getenv("KFP_CHARM_CUTS");
  if (!env) return;
  std::stringstream ss(env);
  std::string blk;
  while (std::getline(ss, blk, ';'))
  {
    auto colon = blk.find(':');
    if (colon == std::string::npos || blk.substr(0, colon) != c.name) continue;
    std::stringstream kv(blk.substr(colon + 1));
    std::string item;
    while (std::getline(kv, item, ','))
    {
      auto eq = item.find('=');
      if (eq == std::string::npos) continue;
      std::string k = item.substr(0, eq);
      float v = std::stof(item.substr(eq + 1));
      if (k == "trkPt") c.trkPt = v;
      else if (k == "minMVTX") c.minMVTX = (int) v;
      else if (k == "minTPC") c.minTPC = (int) v;
      else if (k == "trkPVDCA") c.trkPVDCA = v;
      else if (k == "maxPairDCA") c.maxPairDCA = v;
      else if (k == "maxVtxChi2") c.maxVtxChi2 = v;
      else if (k == "minDIRA") c.minDIRA = v;
      else if (k == "mLo") c.mLo = v;
      else if (k == "mHi") c.mHi = v;
      else if (k == "maxVtxVol") c.maxVtxVol = v;
      else if (k == "iLo") c.iLo = v;
      else if (k == "iHi") c.iHi = v;
      else { std::cout << "KFP_CHARM_CUTS: unknown key " << k << std::endl; gSystem->Exit(1); }
    }
  }
}

CharmCuts charmCutsDefault(const std::string &ch)
{
  //                 name  descriptor                                            pT   MVTX TPC trkDCA pairDCA chi2 DIRA  mLo   mHi   vol  iLo   iHi
  if (ch == "Dplus") return {"Dplus", "[D+ -> K^- pi^+ pi^+]cc",                    0.5, 2,  20, 0.005, 0.03,   10, 0.95, 1.70, 2.05, 0.1, 0, 0};
  if (ch == "Ds")    return {"Ds", "[D_s+ -> {phi -> K^+ K^-} pi^+]cc",             0.5, 2,  20, 0.005, 0.03,   10, 0.95, 1.75, 2.10, 0.1, 0.99, 1.05};
  if (ch == "Lc")    return {"Lc", "[Lambda_c+ -> proton^+ K^- pi^+]cc",            0.5, 2,  20, 0.005, 0.03,   10, 0.95, 2.15, 2.42, 0.1, 0, 0};
  std::cout << "charmCuts: unknown channel " << ch << std::endl;
  gSystem->Exit(1);
  return {};
}

CharmCuts charmCuts(const std::string &ch)
{
  CharmCuts c = charmCutsDefault(ch);
  applyCharmOverrides(c);
  return c;
}

void printCharmCuts(const CharmCuts &c)
{
  std::cout << "CHARMCUTS " << c.name << " | " << c.descriptor << " | trk pT>" << c.trkPt << " MVTX>=" << c.minMVTX
            << " TPC>=" << c.minTPC << " trkPVDCA>" << c.trkPVDCA << " | pairDCA<" << c.maxPairDCA << " vtxChi2/ndf<"
            << c.maxVtxChi2 << " DIRA>" << c.minDIRA << " mass " << c.mLo << "-" << c.mHi << " vtxVol<" << c.maxVtxVol;
  if (c.iHi > 0) std::cout << " | intermediate mass " << c.iLo << "-" << c.iHi;
  std::cout << std::endl;
}

KFParticle_sPHENIX *makeCharm3(const std::string &ch, const std::string &outfile)
{
  const CharmCuts c = charmCuts(ch);
  printCharmCuts(c);
  auto *kfp = new KFParticle_sPHENIX(c.name + "_reco");
  kfp->setDecayDescriptor(c.descriptor);
  kfpCommon(kfp, outfile, true);
  kfp->setMinimumTrackPT(c.trkPt);
  kfp->setMinMVTXhits(c.minMVTX);
  kfp->setMinINTThits(0);
  kfp->setMinTPChits(c.minTPC);
  kfp->setMinimumTrackPV_DCA(c.trkPVDCA);
  kfp->setMaximumDaughterDCA(c.maxPairDCA);
  kfp->setMaximumVertexchi2nDOF(c.maxVtxChi2);
  kfp->setMinDIRA(c.minDIRA);
  kfp->setMinimumMass(c.mLo);
  kfp->setMaximumMass(c.mHi);
  kfp->setMaximumMotherVertexVolume(c.maxVtxVol);
  if (c.iHi > 0)
  {
    // the intermediate decays at the mother vertex: no pointing / flight / PV-DCA requirement on it
    kfp->constrainIntermediateMasses(false);
    kfp->setIntermediateMassRange({{c.iLo, c.iHi}});
    kfp->setIntermediateMinPT({0.});
    kfp->setIntermediateMinDIRA({-1.1});
    kfp->setIntermediateMinFDchi2({-1.});
    kfp->setIntermediateMaxVertexVolume({c.maxVtxVol});
    kfp->setIntermediatePV_DCARange({{-1., FLT_MAX}});
    kfp->setIntermediatePV_DCARange_XY({{-1., FLT_MAX}});
    kfp->setIntermediatePV_DCA_StdDevRange({{-1., FLT_MAX}});
    kfp->setIntermediatePV_DCA_StdDevRange_XY({{-1., FLT_MAX}});
  }
  return kfp;
}

// ---------------------------------------------------------------------------------------------
// [DSTAR] D*+ -> D0 pi+_soft, D0 -> K- pi+ (+ c.c.), cf. STAR PRD 86 (2012) 072013 (arXiv:1204.4244)
// Descriptor "[D*+ -> {D0 -> K^- pi^+} pi^+]cc" (stock KFParticle, intermediate path).
// Facts from the ana.581 source (KFParticle_eventReconstruction::buildChain):
//  - the D0 intermediate keeps ONE K/pi assignment per track pair (smallest mass error), chosen BEFORE the soft pion is
//    added; the D* stage only checks the total charge (D0 counts as neutral), so the soft pion is NOT required to match
//    the D0 flavour: right-sign (K-+ pi+- pi_s+-) and wrong-sign (K+- pi-+ pi_s+-) combinations are both written.
//    -> classify RS/WS offline from the charges and recompute M(Kpi), M(Kpipi) for the assignment implied by pi_s.
//  - all single-track cuts (pT, hits, PV-DCA) are common to the D0 daughters and the soft pion: the track pT cut is the
//    soft-pion cut of the paper (0.15) and no track PV-DCA cut is applied in the job (pi_s is primary); D0 daughter
//    pT / DCA cuts are applied offline.
//  - the pair-DCA, vertex chi2/ndf and volume cuts apply to the D0 pair AND to the (D0, pi_s) vertex.
//  - the D* vertex coincides with the PV: no pointing / flight cut on the mother (DIRA > -1.1).
// The D0 window is wide (side bands + K/pi-swapped assignment); Delta M = M(Kpipi) - M(Kpi) is computed offline.
struct DstarCuts
{
  float trkPt;       // GeV/c, all tracks (= soft pion cut)
  int minMVTX, minTPC;
  float maxPairDCA;  // cm, D0 pair and (D0, pi_s)
  float maxVtxChi2;  // chi2/ndf of D0 and D* vertex fits
  float d0Lo, d0Hi;  // GeV/c^2 D0 (KF assignment) window
  float d0MinPt;     // GeV/c
  float d0MinDIRA;   // D0 pointing to the PV
  float d0MaxVol;    // cm^3
  float mLo, mHi;    // GeV/c^2 D* (KF) window
  float maxVtxVol;   // cm^3, D* vertex
};

DstarCuts dstarCuts()
{
  //          pT    MVTX TPC pairDCA chi2 d0Lo  d0Hi  d0pT d0DIRA d0Vol mLo   mHi   vol
  DstarCuts c{0.15, 2,   20, 0.05,   20,  1.55, 2.25, 1.0, 0.0,   0.1,  1.70, 2.50, 1.0};
  const char *env = gSystem->Getenv("KFP_DSTAR_CUTS");  // e.g. "trkPt=0.2,d0MinPt=1.5"
  if (env)
  {
    std::stringstream kv(env);
    std::string item;
    while (std::getline(kv, item, ','))
    {
      auto eq = item.find('=');
      if (eq == std::string::npos) continue;
      std::string k = item.substr(0, eq);
      float v = std::stof(item.substr(eq + 1));
      if (k == "trkPt") c.trkPt = v;
      else if (k == "minMVTX") c.minMVTX = (int) v;
      else if (k == "minTPC") c.minTPC = (int) v;
      else if (k == "maxPairDCA") c.maxPairDCA = v;
      else if (k == "maxVtxChi2") c.maxVtxChi2 = v;
      else if (k == "d0Lo") c.d0Lo = v;
      else if (k == "d0Hi") c.d0Hi = v;
      else if (k == "d0MinPt") c.d0MinPt = v;
      else if (k == "d0MinDIRA") c.d0MinDIRA = v;
      else if (k == "d0MaxVol") c.d0MaxVol = v;
      else if (k == "mLo") c.mLo = v;
      else if (k == "mHi") c.mHi = v;
      else if (k == "maxVtxVol") c.maxVtxVol = v;
      else { std::cout << "KFP_DSTAR_CUTS: unknown key " << k << std::endl; gSystem->Exit(1); }
    }
  }
  std::cout << "DSTARCUTS [D*+ -> {D0 -> K^- pi^+} pi^+]cc | trk pT>" << c.trkPt << " MVTX>=" << c.minMVTX << " TPC>="
            << c.minTPC << " no trk PV-DCA cut | pairDCA<" << c.maxPairDCA << " vtxChi2/ndf<" << c.maxVtxChi2
            << " | D0 " << c.d0Lo << "-" << c.d0Hi << " pT>" << c.d0MinPt << " DIRA>" << c.d0MinDIRA << " vol<" << c.d0MaxVol
            << " | D* " << c.mLo << "-" << c.mHi << " vol<" << c.maxVtxVol << " no DIRA/FD cut" << std::endl;
  return c;
}

KFParticle_sPHENIX *makeDstar(const std::string &outfile)
{
  const DstarCuts c = dstarCuts();
  auto *kfp = new KFParticle_sPHENIX("Dstar_reco");
  kfp->setDecayDescriptor("[D*+ -> {D0 -> K^- pi^+} pi^+]cc");
  kfpCommon(kfp, outfile, true);
  kfp->setMinimumTrackPT(c.trkPt);
  kfp->setMinMVTXhits(c.minMVTX);
  kfp->setMinINTThits(0);
  kfp->setMinTPChits(c.minTPC);
  kfp->setMinimumTrackPV_DCA(-1.);
  kfp->setMaximumDaughterDCA(c.maxPairDCA);
  kfp->setMaximumVertexchi2nDOF(c.maxVtxChi2);
  kfp->setMinDIRA(-1.1);
  kfp->setMinimumMass(c.mLo);
  kfp->setMaximumMass(c.mHi);
  kfp->setMaximumMotherVertexVolume(c.maxVtxVol);
  kfp->constrainIntermediateMasses(false);
  kfp->setIntermediateMassRange({{c.d0Lo, c.d0Hi}});
  kfp->setIntermediateMinPT({c.d0MinPt});
  kfp->setIntermediateMinDIRA({c.d0MinDIRA});
  kfp->setIntermediateMinFDchi2({-1.});
  kfp->setIntermediateMaxVertexVolume({c.d0MaxVol});
  kfp->setIntermediatePV_DCARange({{-1., FLT_MAX}});
  kfp->setIntermediatePV_DCARange_XY({{-1., FLT_MAX}});
  kfp->setIntermediatePV_DCA_StdDevRange({{-1., FLT_MAX}});
  kfp->setIntermediatePV_DCA_StdDevRange_XY({{-1., FLT_MAX}});
  return kfp;
}

void Fun4All_charm_KFP(const int nEvents = -1, const std::string &input = "input.root", const std::string &outdir = "./", const std::string &channels = "Dplus")
{
  std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(input);
  const int runnumber = runseg.first;
  const int segment = runseg.second;
  std::stringstream tag;
  tag << std::setw(8) << std::setfill('0') << runnumber << "_" << std::setw(5) << std::setfill('0') << segment;
  gSystem->mkdir(outdir.c_str(), true);
  auto outname = [&](const std::string &ch) { return outdir + "/KFP_" + ch + "_" + tag.str() + ".root"; };

  auto *rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", runnumber);
  rc->set_IntFlag("RUNSEGMENT", segment);
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", runnumber);
  std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");
  TpcReadoutInit(runnumber);
  G4TRACKING::SC_CALIBMODE = false;
  Enable::MVTX_APPLYMISALIGNMENT = true;
  ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;
  TRACKING::streaming_mode = true;

  auto *se = Fun4AllServer::instance();
  se->Verbosity(1);
  auto *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
  ingeo->AddFile(geofile);
  se->registerInputManager(ingeo);
  TrackingInit();
  auto *in = new Fun4AllDstInputManager("TrackInputManager");
  std::cout << "Adding input " << input << std::endl;
  in->AddFile(input);
  se->registerInputManager(in);
  if (const char *sl = getenv("KFP_SEEDLIST"))
  {
    auto *ins = new Fun4AllDstInputManager("SeedInputManager");
    std::ifstream sf(sl);
    std::string sfn;
    while (sf >> sfn)
    {
      std::cout << "Adding seed input " << sfn << std::endl;
      ins->AddFile(sfn);
    }
    se->registerInputManager(ins);
  }

  std::vector<std::string> outputs;
  std::stringstream cs(channels);
  std::string ch;
  while (std::getline(cs, ch, ','))
  {
    if (ch.empty()) continue;
    if (ch == "D0") se->registerSubsystem(makeD0("D0_reco", outname(ch), true));
    else if (ch == "Ks") se->registerSubsystem(makeKshort("Ks_reco", outname(ch), true));
    else if (ch == "Dstar") se->registerSubsystem(makeDstar(outname(ch)));
    else se->registerSubsystem(makeCharm3(ch, outname(ch)));   // Dplus, Ds, Lc; stops on an unknown channel
    outputs.push_back(outname(ch));
  }
  if (outputs.empty())
  {
    std::cout << "No channel" << std::endl;
    gSystem->Exit(1);
  }

  se->run(nEvents);
  se->End();
  se->PrintTimer();

  // D*: RS/WS masses and Delta M branches; keep candidates with Delta M (RS or WS) below maxDM
  for (const auto &o : outputs)
  {
    if (o.find("KFP_Dstar_") == std::string::npos || gSystem->AccessPathName(o.c_str())) continue;
    float maxDM = 0.20;
    if (const char *e = gSystem->Getenv("KFP_DSTAR_MAXDM")) maxDM = std::stof(e);
    if (!dstarSkim(o, maxDM))
    {
      std::cout << "dstarSkim FAILED" << std::endl;
      gSystem->Exit(1);
    }
  }

  // number of processed events, stored in every candidate file (hadd sums TParameter<Long64_t>)
  const Long64_t nProcessed = se->EventCounter();
  std::cout << "nEventsProcessed " << nProcessed << std::endl;
  int nmissing = 0;
  for (const auto &o : outputs)
  {
    if (gSystem->AccessPathName(o.c_str()))
    {
      // KFParticle writes no file when there is no candidate: write one with only the event count
      TFile fe(o.c_str(), "RECREATE");
      TNamed("noCandidates", "KFParticle produced no candidate in this job").Write();
      fe.Close();
      std::cout << "no candidates, wrote event count only: " << o << std::endl;
    }
    TFile fu(o.c_str(), "UPDATE");
    TParameter<Long64_t> np("nEventsProcessed", nProcessed);
    np.Write();
    fu.Close();
    bool ok = !gSystem->AccessPathName(o.c_str());
    std::cout << (ok ? "OUTPUT " : "MISSING ") << o << std::endl;
    if (!ok) ++nmissing;
  }
  delete se;
  if (nmissing == 0) std::cout << "All done" << std::endl;
  gSystem->Exit(nmissing == 0 ? 0 : 1);
}
