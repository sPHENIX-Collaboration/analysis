#include "trackCaloQA.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>

#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>

#include <ffarawobjects/Gl1Packet.h>

#include <pdbcalbase/PdbParameterMap.h>

#include <phool/recoConsts.h>

#include <tpcconditions/TpcConditions.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/TpcDefs.h>

#include <trackbase_historic/SvtxPHG4ParticleMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeedHelper.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/RawCluster.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>

#include <ffaobjects/EventHeader.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <HepMC/GenEvent.h>
#include <HepMC/PdfInfo.h>

#include <CLHEP/Vector/ThreeVector.h>

#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>

#include <metadata/MetaDataTree.h>

#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <fastjet/ClusterSequence.hh>
#include <fastjet/PseudoJet.hh>

#include <Acts/Definitions/Algebra.hpp>

#include <TDatabasePDG.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TMath.h>
#include <TParticlePDG.h>
#include <TTree.h>
#include <TVector2.h>

#include <algorithm>
#include <array>
#include <functional>
#include <array>
#include <climits>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace
{
  const double kPtCut[trackCaloQA::kNPt] = {0.2, 0.5, 1.0};
  const char *kPtName[trackCaloQA::kNPt] = {"pt02", "pt05", "pt10"};
  const char *kPtTitle[trackCaloQA::kNPt] = {"p_{T} > 0.2 GeV", "p_{T} > 0.5 GeV", "p_{T} > 1.0 GeV"};
  const char *kObjName[trackCaloQA::kNObj] = {"trk", "tpc", "si", "match", "matchBest"};
  const char *kObjTitle[trackCaloQA::kNObj] = {"tracks", "TPC seeds", "silicon seeds", "matched seeds", "closest-#Deltaz matched seeds"};
  const char *kConeName[2] = {"jet", "perp"};
  const char *kRegName[3] = {"toward", "trans", "away"};
  const char *kVtxName[2] = {"lead", "sub"};
  const char *kEffVarName[trackCaloQA::kNEffVar] = {"pt", "eta", "phi", "vtxZ", "dRjet"};
  const char *kEffVarTitle[trackCaloQA::kNEffVar] = {"truth p_{T} [GeV]", "truth #eta", "truth #phi", "truth vertex z [cm]", "#DeltaR to closest truth jet"};

  // crossing axis: -50..549, unset (SHRT_MAX) in the last bin
  const int kXingMax = 550;
  int xingBin(short int x) { return x == SHRT_MAX ? kXingMax : std::clamp<int>(x, -50, kXingMax - 1); }

  std::vector<double> lin(int n, double lo, double hi)
  {
    std::vector<double> b(n + 1);
    for (int i = 0; i <= n; i++) b[i] = lo + (hi - lo) * i / n;
    return b;
  }
  // track pT bins for 2D/3D histograms
  const std::vector<double> kPtBins = {0, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 20};
  const int kNPtBins = kPtBins.size() - 1;
  // jet pT axis of the per-jet histograms
  const int kNJetPt = 14;
  const double kJetPtLo = 0;
  const double kJetPtHi = 70;
  // GEM load current axis of the h_gem_* histograms (golden Run 25 pp runs: ~1.9 - 4.8)
  const int kNGem = 60;
  const double kGemLo = 0;
  const double kGemHi = 6;
  const char *kGemTitle = "GEM load current (median G4 IMon)";

  bool isNeutrino(int pid)
  {
    const int a = std::abs(pid);
    return a == 12 || a == 14 || a == 16;
  }

  // clusters per detector: SvtxTrack_v5 stores counts; older versions carry the seeds
  void countClusters(SvtxTrack *track, int &nMvtx, int &nIntt, int &nTpc, int &nTpot)
  {
    nMvtx = nIntt = nTpc = nTpot = 0;
    if (auto *v5 = dynamic_cast<SvtxTrack_v5 *>(track))
    {
      nMvtx = v5->get_nmvtx_clusters();
      nIntt = v5->get_nintt_clusters();
      nTpc = v5->get_ntpc_clusters();
      nTpot = v5->get_ntpot_clusters();
      return;
    }
    for (TrackSeed *seed : {track->get_silicon_seed(), track->get_tpc_seed()})
    {
      if (!seed) continue;
      for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
      {
        switch (TrkrDefs::getTrkrId(*it))
        {
        case TrkrDefs::mvtxId: nMvtx++; break;
        case TrkrDefs::inttId: nIntt++; break;
        case TrkrDefs::tpcId: nTpc++; break;
        case TrkrDefs::micromegasId: nTpot++; break;
        default: break;
        }
      }
    }
  }
}  // namespace

//____________________________________________________________________________..
trackCaloQA::trackCaloQA(const std::string &name)
  : SubsysReco(name)
{
}

//____________________________________________________________________________..
double trackCaloQA::dphi(double a, double b)
{
  return std::remainder(a - b, 2 * M_PI);
}

int trackCaloQA::pdgCharge(int pid)
{
  if (auto it = m_chargeCache.find(pid); it != m_chargeCache.end()) return it->second;
  const TParticlePDG *p = TDatabasePDG::Instance()->GetParticle(pid);
  const int q = p ? (int) std::lround(p->Charge() / 3.0) : 0;
  m_chargeCache[pid] = q;
  return q;
}

//____________________________________________________________________________.. booking helpers
TH1D *trackCaloQA::H1(const std::string &name, const std::string &title, int nx, double xlo, double xhi)
{
  auto *h = new TH1D(name.c_str(), title.c_str(), nx, xlo, xhi);
  m_hists.push_back(h);
  return h;
}
TH1D *trackCaloQA::H1(const std::string &name, const std::string &title, int nx, const double *xb)
{
  auto *h = new TH1D(name.c_str(), title.c_str(), nx, xb);
  m_hists.push_back(h);
  return h;
}
TH2D *trackCaloQA::H2(const std::string &name, const std::string &title, int nx, double xlo, double xhi, int ny, double ylo, double yhi)
{
  auto *h = new TH2D(name.c_str(), title.c_str(), nx, xlo, xhi, ny, ylo, yhi);
  m_hists.push_back(h);
  return h;
}
TH2D *trackCaloQA::H2(const std::string &name, const std::string &title, int nx, const double *xb, int ny, double ylo, double yhi)
{
  auto *h = new TH2D(name.c_str(), title.c_str(), nx, xb, ny, ylo, yhi);
  m_hists.push_back(h);
  return h;
}
TH3D *trackCaloQA::H3(const std::string &name, const std::string &title, int nx, double xlo, double xhi, int ny, double ylo, double yhi, int nz, double zlo, double zhi)
{
  auto *h = new TH3D(name.c_str(), title.c_str(), nx, xlo, xhi, ny, ylo, yhi, nz, zlo, zhi);
  m_hists.push_back(h);
  return h;
}
TH3D *trackCaloQA::H3(const std::string &name, const std::string &title, int nx, const double *xb, int ny, const double *yb, int nz, const double *zb)
{
  auto *h = new TH3D(name.c_str(), title.c_str(), nx, xb, ny, yb, nz, zb);
  m_hists.push_back(h);
  return h;
}

void trackCaloQA::labelLevels(TH1 *h, int obj, char axis)
{
  TAxis *ax = axis == 'x' ? h->GetXaxis() : (axis == 'y' ? h->GetYaxis() : h->GetZaxis());
  std::vector<std::string> names;
  if (obj == kTrk)
  {
    names = {"all", "xing 0", "lead vtx", Form("DCA_{xy}<%g, DCA_{z}<%g", m_dcaXYCut, m_dcaZCut),
             Form("n_{INTT}#geq%d", m_minInttHits), Form("n_{MVTX}#geq%d", m_minMvtxHits), Form("n_{TPC}>%d", m_minTPCHits - 1),
             Form("quality<%g", m_qualityCut)};
  }
  else
  {
    names = {"all", "xing 0", Form("|#Deltaz_{vtx}|<%g", m_seedDzCut)};
  }
  for (int i = 0; i < (int) names.size() && i < ax->GetNbins(); i++) ax->SetBinLabel(i + 1, names[i].c_str());
}

//____________________________________________________________________________..
int TrackVertexIdCache::process_event(PHCompositeNode *topNode)
{
  m_ids.clear();
  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  if (!trackmap) return Fun4AllReturnCodes::EVENT_OK;
  for (const auto &[key, track] : *trackmap)
  {
    if (track) m_ids[key] = track->get_vertex_id();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int trackCaloQA::Init(PHCompositeNode * /*topNode*/)
{
  outfile = new TFile(m_outfileName.c_str(), "RECREATE");
  TH1::SetDefaultSumw2(true);  // fills are cross-section weighted in simulation
  bookReco();
  bookV12();
  bookV13();
  bookV14();
  bookV15();
  bookV16();
  bookV17();
  bookV18();
  bookV19();
  bookV20();
  bookV21();
  if (m_doTruth) bookTruth();
  return Fun4AllReturnCodes::EVENT_OK;
}

void trackCaloQA::bookReco()
{
  const std::vector<double> lvlB = lin(kNLvl, -0.5, kNLvl - 0.5);
  const std::vector<double> jetB = lin(kNJetPt, kJetPtLo, kJetPtHi);

  h_sampleNorm = H1("h_sampleNorm", "sample normalisation;;", 5, 0.5, 5.5);
  const char *normLabels[5] = {"events processed", "#sigma [pb] #times events", "pass sample cuts", "fail truth-jet window", "fail reco-jet max"};
  for (int i = 0; i < 5; i++) h_sampleNorm->GetXaxis()->SetBinLabel(i + 1, normLabels[i]);
  h_leadTruthJetPt = H1("h_leadTruthJetPt", "leading truth jet (sample-cut node), all events;p_{T} [GeV];events", 100, 0, 100);
  h_leadTruthJetPt_acc = H1("h_leadTruthJetPt_acc", "leading truth jet, events passing sample cuts;p_{T} [GeV];events", 100, 0, 100);
  h_leadRawRecoJetPt_acc = H1("h_leadRawRecoJetPt_acc", "leading uncalibrated reco jet, events passing sample cuts;p_{T} [GeV];events", 100, 0, 100);
  h_evtCutflow = H1("h_evtCutflow", "reco event selection;;events", 5, -0.5, 4.5);
  // "lead" vertex everywhere below = the chosen merged crossing-0 vertex (see setVertexChoice),
  // "sub" = the merged crossing-0 vertex with the most tracks among the others
  const char *evtLabels[5] = {"all", "MBD |z|", "xing-0 vtx choice", "vtx |z|", "calo jet"};
  for (int i = 0; i < 5; i++) h_evtCutflow->GetXaxis()->SetBinLabel(i + 1, evtLabels[i]);
  h_nJets = H1("h_nJets", "selected calo jets;;jets", 1, -0.5, 0.5);
  h_jetPt = H1("h_jetPt", "selected calo jets;p_{T}^{jet} [GeV];jets", 70, 0, 70);
  h_jetEtaPhi = H2("h_jetEtaPhi", "selected calo jets;#eta;#phi", 28, -0.7, 0.7, 64, -M_PI, M_PI);
  h_jetEtaPhi_si = H3("h_jetEtaPhi_si", "selected calo jets;#eta;#phi;0 no / 1 some xing-0 Si seeds p_{T} > 0.5 in cone, 15-20 GeV; 2 / 3 same, p_{T} #geq 20 GeV",
                      28, -0.7, 0.7, 64, -M_PI, M_PI, 4, -0.5, 3.5);
  {
    const std::string ct = "0 / 1 no / some xing-0 Si seeds in cone, 15-20 GeV; 2 / 3 same, #geq 20 GeV";
    h_ns_leadFrac = H3("h_ns_leadFrac", "selected calo jets;lead tower E / raw jet E;lead tower calo (0 EM, 1 IH, 2 OH);" + ct, 50, 0, 1, 3, -0.5, 2.5, 4, -0.5, 3.5);
    h_ns_leadMap = H3("h_ns_leadMap", "selected calo jets, lead tower;i#eta;i#phi;class * 3 + calo (0 EM, 1 IH, 2 OH)", 24, -0.5, 23.5, 64, -0.5, 63.5, 12, -0.5, 11.5);
    h_ns_leadTime = H3("h_ns_leadTime", "selected calo jets;lead tower time [samples];lead tower calo;" + ct, 200, -5, 5, 3, -0.5, 2.5, 4, -0.5, 3.5);
    h_ns_leadChi2 = H3("h_ns_leadChi2", "selected calo jets;log_{10} lead tower #chi^{2};lead tower calo;" + ct, 90, -1, 8, 3, -0.5, 2.5, 4, -0.5, 3.5);
    h_ns_leadStatus = H2("h_ns_leadStatus", "selected calo jets, lead tower;;" + ct, 9, -0.5, 8.5, 4, -0.5, 3.5);
    const char *stl[9] = {"all", "hot", "badChi2", "notInstr", "noCalib", "ZS", "recovered", "saturated", "!good"};
    for (int i = 0; i < 9; i++) h_ns_leadStatus->GetXaxis()->SetBinLabel(i + 1, stl[i]);
    h_ns_lead2 = H3("h_ns_lead2", "selected calo jets;lead tower E / raw jet E;2nd tower E / lead tower E;" + ct, 50, 0, 1, 50, 0, 1, 4, -0.5, 3.5);
    h_ns_nTwr = H2("h_ns_nTwr", "selected calo jets;constituent towers E > 0.1 GeV;" + ct, 101, -0.5, 100.5, 4, -0.5, 3.5);
    h_ns_width = H2("h_ns_width", "selected calo jets;E-weighted #LT#DeltaR#GT of towers to the axis;" + ct, 50, 0, 0.5, 4, -0.5, 3.5);
    h_ns_frac = H3("h_ns_frac", "selected calo jets;OHCal fraction;EMCal fraction;" + ct, 22, -0.05, 1.05, 22, -0.05, 1.05, 4, -0.5, 3.5);
    h_ns_mbdQ_nSi = H3("h_ns_mbdQ_nSi", "selected calo jets;MBD charge sum N+S;crossing-0 Si seeds p_{T} > 0.5 in cone;0 = 15-20 GeV, 1 = #geq 20 GeV", 100, 0, 400, 31, -0.5, 30.5, 2, -0.5, 1.5);
    h_ns_mbdQNS = H3("h_ns_mbdQNS", "selected calo jets;MBD charge S;MBD charge N;" + ct, 100, 0, 200, 100, 0, 200, 4, -0.5, 3.5);
    h_ns_mbdNpmt = H3("h_ns_mbdNpmt", "selected calo jets;MBD PMTs hit S;MBD PMTs hit N;" + ct, 65, -0.5, 64.5, 65, -0.5, 64.5, 4, -0.5, 3.5);
    h_ns_nSiEvt = H3("h_ns_nSiEvt", "selected calo jets;crossing-0 Si seeds p_{T} > 0.5 outside the cone;in cone;0 = 15-20 GeV, 1 = #geq 20 GeV", 101, -0.5, 100.5, 31, -0.5, 30.5, 2, -0.5, 1.5);
    h_ns_nSiAnyX = H2("h_ns_nSiAnyX", "selected calo jets;Si seeds p_{T} > 0.5 in cone, any crossing;" + ct, 31, -0.5, 30.5, 4, -0.5, 3.5);
    h_ns_siXing = H2("h_ns_siXing", "Si seeds p_{T} > 0.5 in selected calo jet cones;crossing (last bin = unset);" + ct, kXingMax + 51, -50.5, kXingMax + 0.5, 4, -0.5, 3.5);
    h_ns_nTrkEvt = H2("h_ns_nTrkEvt", "selected calo jets;tracks p_{T} > 0.5 passing all cuts, outside the cone;" + ct, 101, -0.5, 100.5, 4, -0.5, 3.5);
    h_ns_vtxNtrk = H2("h_ns_vtxNtrk", "selected calo jets;tracks in the lead vertex;" + ct, 101, -0.5, 100.5, 4, -0.5, 3.5);
    h_ns_nVtx0 = H2("h_ns_nVtx0", "selected calo jets;crossing-0 track vertices;" + ct, 11, -0.5, 10.5, 4, -0.5, 3.5);
    h_ns_vtxMbdDz = H2("h_ns_vtxMbdDz", "selected calo jets;z_{vtx} - z_{MBD} [cm];" + ct, 200, -10, 10, 4, -0.5, 3.5);
    h_ns_vtxZ = H2("h_ns_vtxZ", "selected calo jets;lead vertex z [cm];" + ct, 60, -30, 30, 4, -0.5, 3.5);
    h_ns_lead = H3("h_ns_lead", "selected calo jets;0 = leading selected jet, 1 = not;selected jets in the event;" + ct, 2, -0.5, 1.5, 8, 0.5, 8.5, 4, -0.5, 3.5);
    h_ns_dijet = H3("h_ns_dijet", "selected calo jets;|#Delta#phi| to the highest-p_{T} other selected jet (< 0 = none);p_{T}^{other} / p_{T};" + ct, 33, -0.2, M_PI, 30, 0, 3, 4, -0.5, 3.5);
    h_ns_run = H2("h_ns_run", "selected calo jets;run;" + ct, 5000, 78000 - 0.5, 83000 - 0.5, 4, -0.5, 3.5);
    h_ns_shape = H3("h_ns_shape", "selected calo jets;E-weighted RMS of tower i#eta;RMS of tower i#phi;" + ct, 40, 0, 4, 40, 0, 4, 4, -0.5, 3.5);
    h_ns_colFrac = H2("h_ns_colFrac", "selected calo jets;largest single-i#phi column E / jet E;" + ct, 50, 0, 1, 4, -0.5, 3.5);
    h_ns_tGrad = H3("h_ns_tGrad", "selected calo jets, #geq 3 OHCal towers E > 0.3 GeV;OHCal tower time slope vs i#eta [samples / tower];0 = jet #eta < 0, 1 = #geq 0;" + ct,
                    80, -0.4, 0.4, 2, -0.5, 1.5, 4, -0.5, 3.5);
    h_ns_stripN = H3("h_ns_stripN", "selected calo jets;OHCal towers E > 0.2 GeV, lead i#phi #pm 1, |#Deltai#eta| > 4;same, 16 i#phi away (control);" + ct, 31, -0.5, 30.5, 31, -0.5, 30.5, 4, -0.5, 3.5);
    h_ns_stripE = H3("h_ns_stripE", "selected calo jets;OHCal E, lead i#phi #pm 1, |#Deltai#eta| > 4 [GeV];same, 16 i#phi away (control) [GeV];" + ct, 50, 0, 10, 50, 0, 10, 4, -0.5, 3.5);
    h_ns_stripIH = H3("h_ns_stripIH", "selected calo jets;IHCal towers E > 0.1 GeV, lead i#phi #pm 1, |#Deltai#eta| > 4;same, 16 i#phi away (control);" + ct, 31, -0.5, 30.5, 31, -0.5, 30.5, 4, -0.5, 3.5);
  }
  h_jetEta_vtxZ = H2("h_jetEta_vtxZ", "selected calo jets;lead vertex z [cm];jet #eta", 20, -10, 10, 28, -0.7, 0.7);
  h_jetEta_mbdZ = H2("h_jetEta_mbdZ", "selected calo jets;MBD z [cm];jet #eta", 20, -10, 10, 28, -0.7, 0.7);

  h_nVtx_all = H1("h_nVtx_all", "track vertices, any crossing;vertices;events", 26, -0.5, 25.5);
  h_nVtx_xing0 = H1("h_nVtx_xing0", "crossing-0 track vertices;vertices;events", 11, -0.5, 10.5);
  h_vtxNtrk_lead_sub = H2("h_vtxNtrk_lead_sub", "crossing-0 vertices (sub = 0 if none);tracks in lead vertex;tracks in sub-lead vertex", 101, -0.5, 100.5, 101, -0.5, 100.5);
  h_vtxZ = H1("h_vtxZ", "lead crossing-0 vertex;z [cm];events", 200, -20, 20);
  h_vtxXY = H2("h_vtxXY", "lead crossing-0 vertex;x [cm];y [cm]", 200, -0.5, 0.5, 200, -0.5, 0.5);
  h_vtxZ_mbdZ = H2("h_vtxZ_mbdZ", ";lead vertex z [cm];MBD z [cm]", 100, -20, 20, 100, -20, 20);
  h_vtx_dz_lead_sub = H1("h_vtx_dz_lead_sub", "merged crossing-0 vertices;z_{lead} - z_{sub} [cm];events", 400, -40, 40);
  h_vtxGrp_nRaw_nMerged = H2("h_vtxGrp_nRaw_nMerged", "events passing MBD |z|;crossing-0 vertices;merged crossing-0 vertices", 11, -0.5, 10.5, 11, -0.5, 10.5);
  h_vtxGrp_mbdDz_12 = H2("h_vtxGrp_mbdDz_12", "events passing MBD |z|, #geq 2 merged crossing-0 vertices;|z - z_{MBD}| closest [cm];|z - z_{MBD}| 2nd closest [cm]", 100, 0, 20, 100, 0, 20);
  h_vtxGrp_choice = H1("h_vtxGrp_choice", "events passing MBD |z| with a merged crossing-0 vertex;;events", 3, -0.5, 2.5);
  h_vtxGrp_choice->GetXaxis()->SetBinLabel(1, "1 vertex");
  h_vtxGrp_choice->GetXaxis()->SetBinLabel(2, "#geq2, MBD-closest = most tracks");
  h_vtxGrp_choice->GetXaxis()->SetBinLabel(3, "#geq2, they differ");
  h_vtxSel_mbdDz = H1("h_vtxSel_mbdDz", "chosen merged crossing-0 vertex, before the MBD match cut;z_{vtx} - z_{MBD} [cm];events", 400, -40, 40);
  h_trkAssoc_id_dca = H2("h_trkAssoc_id_dca", "crossing-0 tracks, events with a chosen vertex;in lead vertex by vertex id;in lead vertex by |DCA_{z}|", 2, -0.5, 1.5, 2, -0.5, 1.5);
  h_mbdQsum = H1("h_mbdQsum", "selected events;MBD charge sum N+S;events", 200, 0, 400);
  h_jetVtx_has = H1("h_jetVtx_has", "tower jets (raw jet container);;events", 2, -0.5, 1.5);
  h_jetVtx_has->GetXaxis()->SetBinLabel(1, "no vertex (z = 0)");
  h_jetVtx_has->GetXaxis()->SetBinLabel(2, "with vertex");
  h_jetVtx_dz = H1("h_jetVtx_dz", "vertex the tower jets were built with;z_{jet vtx} - z_{lead xing-0 vtx} [cm];events", 400, -40, 40);
  h_jetVtx_dzMbd = H1("h_jetVtx_dzMbd", "vertex the tower jets were built with;z_{jet vtx} - z_{MBD} [cm];events", 400, -40, 40);
  h_dEta_jetVtxDz = H2("h_dEta_jetVtxDz", "tracks p_{T} > 0.5 in lead vertex, |#Delta#phi| < 0.4;z_{jet vtx} - z_{lead xing-0 vtx} [cm];#eta - #eta_{jet}", 40, -20, 20, 80, -0.8, 0.8);

  for (int o = 0; o < kNObj; o++)
  {
    const std::string on = kObjName[o];
    const std::string ot = kObjTitle[o];
    for (int c = 0; c < kNPt; c++)
    {
      const std::string cn = kPtName[c];
      const std::string ct = kPtTitle[c];
      const std::vector<double> nB = lin(61, -0.5, 60.5);
      const std::vector<double> sB = lin(120, 0, 60);
      for (int r = 0; r < 2; r++)
      {
        const std::string rt = r == 0 ? "jet cone" : "perp cone";
        h_nCone[o][c][r] = H3("h_n_" + on + "_" + cn + "_" + kConeName[r], ot + " " + ct + ", " + rt + ";p_{T}^{jet} [GeV];count;cut level",
                              kNJetPt, jetB.data(), 61, nB.data(), kNLvl, lvlB.data());
        h_sumPtCone[o][c][r] = H3("h_sumPt_" + on + "_" + cn + "_" + kConeName[r], ot + " " + ct + ", " + rt + ";p_{T}^{jet} [GeV];#Sigma p_{T} [GeV];cut level",
                                  kNJetPt, jetB.data(), 120, sB.data(), kNLvl, lvlB.data());
        labelLevels(h_nCone[o][c][r], o, 'z');
        labelLevels(h_sumPtCone[o][c][r], o, 'z');
      }
      const std::vector<double> fB = lin(50, 0, 2);
      h_chFrac[o][c] = H3("h_chFrac_" + on + "_" + cn, ot + " " + ct + ", jet cone;p_{T}^{jet} [GeV];#Sigma p_{T} / p_{T}^{jet};cut level",
                          kNJetPt, jetB.data(), 50, fB.data(), kNLvl, lvlB.data());
      labelLevels(h_chFrac[o][c], o, 'z');
      const std::vector<double> regB = lin(101, -0.5, 100.5);
      for (int g = 0; g < 3; g++)
      {
        h_nRegion[o][c][g] = H3("h_nRegion_" + on + "_" + cn + "_" + kRegName[g], ot + " " + ct + " |#eta|<1.1, " + kRegName[g] + " region of leading jet;p_{T}^{lead jet} [GeV];count;cut level",
                                kNJetPt, jetB.data(), 101, regB.data(), kNLvl, lvlB.data());
        labelLevels(h_nRegion[o][c][g], o, 'z');
      }
      for (int v = 0; v < 2; v++)
      {
        h_nInVtx[o][c][v] = H2("h_nInVtx_" + on + "_" + cn + "_" + kVtxName[v],
                               ot + " " + ct + " in " + kVtxName[v] + " crossing-0 vertex (levels below the vertex requirement equal it);cut level;count",
                               kNLvl, -0.5, kNLvl - 0.5, 101, -0.5, 100.5);
        labelLevels(h_nInVtx[o][c][v], o, 'x');
      }
    }

    const std::vector<double> d1 = lin(80, -1, 1);
    const std::vector<double> zB = lin(20, -10, 10);
    const std::vector<double> de = lin(80, -0.8, 0.8);
    const std::vector<double> drB = lin(50, 0, 1);
    h_dEtaDPhi[o] = H3("h_dEtaDPhi_" + on, ot + " p_{T} > 0.5 GeV;#phi - #phi_{jet};#eta - #eta_{jet};cut level", 80, d1.data(), 80, d1.data(), kNLvl, lvlB.data());
    h_dEta_vtxZ[o] = H3("h_dEta_vtxZ_" + on, ot + " p_{T} > 0.5 GeV, |#Delta#phi| < 0.4;lead vertex z [cm];#eta - #eta_{jet};cut level", 20, zB.data(), 80, de.data(), kNLvl, lvlB.data());
    for (int q = 0; q < 2; q++)
    {
      h_dPhi_pt[o][q] = H3(Form("h_dPhi_pt_%s_%s", on.c_str(), q ? "pos" : "neg"), Form("%s charge %s, |#Delta#eta| < 0.4;#phi - #phi_{jet};p_{T} [GeV];cut level", ot.c_str(), q ? "+" : "-"),
                           80, de.data(), kNPtBins, kPtBins.data(), kNLvl, lvlB.data());
      labelLevels(h_dPhi_pt[o][q], o, 'z');
    }
    h_dR_pt[o] = H3("h_dR_pt_" + on, ot + ";#DeltaR to jet axis;p_{T} [GeV];cut level", 50, drB.data(), kNPtBins, kPtBins.data(), kNLvl, lvlB.data());
    labelLevels(h_dEtaDPhi[o], o, 'z');
    labelLevels(h_dEta_vtxZ[o], o, 'z');
    labelLevels(h_dR_pt[o], o, 'z');

    const std::vector<double> etaB = lin(48, -1.2, 1.2);
    const std::vector<double> phiB = lin(128, -M_PI, M_PI);
    h_etaPhi[o] = H3("h_etaPhi_" + on, ot + ", selected events;#eta;#phi;cut level", 48, etaB.data(), 128, phiB.data(), kNLvl, lvlB.data());
    labelLevels(h_etaPhi[o], o, 'z');
    h_pt_lvl[o] = H2("h_pt_lvl_" + on, ot + ", selected events;p_{T} [GeV];cut level", 200, 0, 20, kNLvl, -0.5, kNLvl - 0.5);
    labelLevels(h_pt_lvl[o], o, 'y');

    h_lostSums[o] = H2("h_lostSums_" + on, ot + " p_{T} > 0.2 GeV, x = N_{jet} - N_{perp} (all), y = x(all) - x(xing 0);p_{T}^{jet} [GeV];sums",
                       kNJetPt, jetB.data(), 6, -0.5, 5.5);
    const char *sumLab[6] = {"#Sigma w x", "#Sigma w y", "#Sigma w^{2} x^{2}", "#Sigma w^{2} y^{2}", "#Sigma w^{2} x y", "#Sigma w"};
    for (int i = 0; i < 6; i++) h_lostSums[o]->GetYaxis()->SetBinLabel(i + 1, sumLab[i]);
    const std::vector<double> xcB = lin(kXingMax + 51, -50.5, kXingMax + 0.5);
    const std::vector<double> coneB = lin(2, -0.5, 1.5);
    const std::vector<double> jet4 = {0, 15, 20, 30, 70};
    h_xingCone[o] = H3("h_xingCone_" + on, ot + " p_{T} > 0.2 GeV;crossing (last bin = unset);0 = jet cone, 1 = perp cone;p_{T}^{jet} [GeV]",
                       kXingMax + 51, xcB.data(), 2, coneB.data(), 4, jet4.data());
  }

  h_nMvtx_lvl = H2("h_nMvtx_lvl", "tracks;MVTX clusters;cut level", 8, -0.5, 7.5, kNLvl, -0.5, kNLvl - 0.5);
  h_nIntt_lvl = H2("h_nIntt_lvl", "tracks;INTT clusters;cut level", 8, -0.5, 7.5, kNLvl, -0.5, kNLvl - 0.5);
  h_nTpc_lvl = H2("h_nTpc_lvl", "tracks;TPC clusters;cut level", 61, -0.5, 60.5, kNLvl, -0.5, kNLvl - 0.5);
  h_nTpot_lvl = H2("h_nTpot_lvl", "tracks;TPOT clusters;cut level", 5, -0.5, 4.5, kNLvl, -0.5, kNLvl - 0.5);
  h_chi2_lvl = H2("h_chi2_lvl", "tracks;#chi^{2}/ndf;cut level", 200, 0, 50, kNLvl, -0.5, kNLvl - 0.5);
  h_quality_lvl = H2("h_quality_lvl", "tracks;track quality;cut level", 200, 0, 50, kNLvl, -0.5, kNLvl - 0.5);
  for (TH1 *h : {(TH1 *) h_nMvtx_lvl, (TH1 *) h_nIntt_lvl, (TH1 *) h_nTpc_lvl, (TH1 *) h_nTpot_lvl, (TH1 *) h_chi2_lvl, (TH1 *) h_quality_lvl}) labelLevels(h, kTrk, 'y');

  const std::vector<double> lvlB2 = lin(kNLvl, -0.5, kNLvl - 0.5);
  const std::vector<double> phi64 = lin(64, -M_PI, M_PI);
  const std::vector<double> dxy = lin(200, -1, 1);
  const std::vector<double> dzB = lin(200, -2, 2);
  const std::vector<double> eta22 = lin(22, -1.1, 1.1);
  h_dcaXY_phi = H3("h_dcaXY_phi", "crossing-0 tracks;track #phi;DCA_{xy} to lead vertex [cm];cut level", 64, phi64.data(), 200, dxy.data(), kNLvl, lvlB2.data());
  h_dcaXY0_phi = H3("h_dcaXY0_phi", "crossing-0 tracks;track #phi;DCA_{xy} to (0, 0, z_{vtx}) [cm];cut level", 64, phi64.data(), 200, dxy.data(), kNLvl, lvlB2.data());
  h_dcaXY_pt = H3("h_dcaXY_pt", "crossing-0 tracks;p_{T} [GeV];DCA_{xy} to lead vertex [cm];cut level", kNPtBins, kPtBins.data(), 200, dxy.data(), kNLvl, lvlB2.data());
  h_dcaZ_eta = H3("h_dcaZ_eta", "crossing-0 tracks;#eta;DCA_{z} to lead vertex [cm];cut level", 22, eta22.data(), 200, dzB.data(), kNLvl, lvlB2.data());
  for (TH1 *h : {(TH1 *) h_dcaXY_phi, (TH1 *) h_dcaXY0_phi, (TH1 *) h_dcaXY_pt, (TH1 *) h_dcaZ_eta}) labelLevels(h, kTrk, 'z');

  h_xing_nIntt = H2("h_xing_nIntt", "all tracks;crossing (last bin = unset);INTT clusters", kXingMax + 51, -50.5, kXingMax + 0.5, 6, -0.5, 5.5);
  const std::vector<double> st3 = lin(3, -0.5, 2.5);
  h_xingStat_pt_eta = H3("h_xingStat_pt_eta", "all tracks;p_{T} [GeV];#eta;0 = xing 0, 1 = other xing, 2 = unset", kNPtBins, kPtBins.data(), 22, eta22.data(), 3, st3.data());
  h_xingStat_nSil = H2("h_xingStat_nSil", "all tracks;MVTX + INTT clusters;0 = xing 0, 1 = other xing, 2 = unset", 11, -0.5, 10.5, 3, -0.5, 2.5);

  const std::vector<double> drj = lin(40, 0, 2);
  const std::vector<double> ntpcB = lin(61, -0.5, 60.5);
  const std::vector<double> nsilB = lin(11, -0.5, 10.5);
  const std::vector<double> chiB = lin(100, 0, 50);
  h_nTpc_dRjet = H3("h_nTpc_dRjet", "tracks;#DeltaR to closest calo jet;TPC clusters;cut level", 40, drj.data(), 61, ntpcB.data(), kNLvl, lvlB2.data());
  h_nSil_dRjet = H3("h_nSil_dRjet", "tracks;#DeltaR to closest calo jet;MVTX + INTT clusters;cut level", 40, drj.data(), 11, nsilB.data(), kNLvl, lvlB2.data());
  h_chi2_dRjet = H3("h_chi2_dRjet", "tracks;#DeltaR to closest calo jet;#chi^{2}/ndf;cut level", 40, drj.data(), 100, chiB.data(), kNLvl, lvlB2.data());
  const std::vector<double> qB = lin(100, 0, 400);
  const std::vector<double> ntB = lin(151, -0.5, 150.5);
  h_nTrk_mbdQ = H3("h_nTrk_mbdQ", "tracks p_{T} > 0.2 per event;MBD charge sum N+S;tracks;cut level", 100, qB.data(), 151, ntB.data(), kNLvl, lvlB2.data());
  h_quality_dRjet = H3("h_quality_dRjet", "tracks;#DeltaR to closest calo jet;track quality;cut level", 40, drj.data(), 100, chiB.data(), kNLvl, lvlB2.data());
  for (TH1 *h : {(TH1 *) h_nTpc_dRjet, (TH1 *) h_nSil_dRjet, (TH1 *) h_chi2_dRjet, (TH1 *) h_quality_dRjet, (TH1 *) h_nTrk_mbdQ}) labelLevels(h, kTrk, 'z');

  h_tpcMatch_pt_eta = H3("h_tpcMatch_pt_eta", "TPC seeds;TPC seed p_{T} [GeV];#eta;0 = no Si cand, 1 = Si cand, 2 = xing-0 Si cand", kNPtBins, kPtBins.data(), 22, eta22.data(), 3, st3.data());
  h_tpcMatch_phi = H2("h_tpcMatch_phi", "TPC seeds p_{T} > 0.5;#phi;0 = no Si cand, 1 = Si cand, 2 = xing-0 Si cand", 128, -M_PI, M_PI, 3, -0.5, 2.5);
  h_tpcMatch_dRjet = H2("h_tpcMatch_dRjet", "TPC seeds p_{T} > 0.5;#DeltaR to closest calo jet;0 = no Si cand, 1 = Si cand, 2 = xing-0 Si cand", 40, 0, 2, 3, -0.5, 2.5);
  h_candDEta_pt = H2("h_candDEta_pt", "Si candidates of TPC seeds;TPC seed p_{T} [GeV];#eta_{TPC} - #eta_{Si}", kNPtBins, kPtBins.data(), 100, -0.1, 0.1);
  h_candDPhi_pt = H2("h_candDPhi_pt", "Si candidates of TPC seeds;TPC seed p_{T} [GeV];#phi_{TPC} - #phi_{Si}", kNPtBins, kPtBins.data(), 100, -0.2, 0.2);
  h_candDZ_pt = H2("h_candDZ_pt", "crossing-0 Si candidates of TPC seeds;TPC seed p_{T} [GeV];z_{TPC} - z_{Si} [cm]", kNPtBins, kPtBins.data(), 100, -10, 10);
  h_tpcNCand_pt = H2("h_tpcNCand_pt", "TPC seeds;TPC seed p_{T} [GeV];Si candidates", kNPtBins, kPtBins.data(), 21, -0.5, 20.5);

  const std::vector<double> cat5 = lin(5, -0.5, 4.5);
  const std::vector<double> inJet2 = lin(2, -0.5, 1.5);
  h_pairXingCat = H3("h_pairXingCat", "TPC-Si pairs;TPC seed p_{T} [GeV];pair crossing from;0 = all pairs, 1 = TPC seed in a calo jet cone",
                     kNPtBins, kPtBins.data(), 5, cat5.data(), 2, inJet2.data());
  const char *catLab[5] = {"Si = TPC", "Si (TPC differs)", "TPC (Si differs)", "unset", "other"};
  for (int i = 0; i < 5; i++) h_pairXingCat->GetYaxis()->SetBinLabel(i + 1, catLab[i]);
  // crossing axes in steps of 5, unset (xingBin = 550) in the last bin
  h_pairXing_siTpc = H2("h_pairXing_siTpc", "TPC-Si pairs;Si seed crossing (last bin = unset);TPC seed crossing (last bin = unset)", 121, -52.5, 552.5, 121, -52.5, 552.5);
  h_pairXing_estDiff = H2("h_pairXing_estDiff", "TPC-Si pairs with a crossing and an estimate;TPC seed p_{T} [GeV];pair crossing - geometric estimate",
                          kNPtBins, kPtBins.data(), 101, -50.5, 50.5);
  const std::vector<double> nc20 = lin(20, 0.5, 20.5);
  const std::vector<double> dz100 = lin(100, -10, 10);
  h_candDZ_nCand = H3("h_candDZ_nCand", "TPC-Si pairs;Si candidates of the TPC seed (20 = 20 or more);z_{TPC} - z_{Si} [cm];0 = all pairs, 1 = crossing-0 pairs",
                      20, nc20.data(), 100, dz100.data(), 2, inJet2.data());
  h_tpcNCandUnique_pt = H2("h_tpcNCandUnique_pt", "TPC seeds;TPC seed p_{T} [GeV];distinct Si seeds among the candidates", kNPtBins, kPtBins.data(), 21, -0.5, 20.5);
  h_tpcNCand_rawUnique = H2("h_tpcNCand_rawUnique", "TPC seeds with candidates;Si candidates (pairs);distinct Si seeds", 21, -0.5, 20.5, 21, -0.5, 20.5);
  {
    const std::vector<double> nB31 = lin(31, -0.5, 30.5);
    const std::vector<double> tB = lin(120, -30, 30);
    const std::vector<double> zB = lin(2, -0.5, 1.5);
    h_tc_nSi = H3("h_tc_nSi", "crossing-0 Si seeds p_{T} > 0.5 GeV, jet cone;p_{T}^{jet} [GeV];count;t_{jet} - t_{MBD} [ns] (underflow = no time)",
                  kNJetPt, jetB.data(), 31, nB31.data(), 120, tB.data());
    h_tc_nTrk = H3("h_tc_nTrk", "tracks p_{T} > 0.5 GeV passing all cuts, jet cone;p_{T}^{jet} [GeV];count;t_{jet} - t_{MBD} [ns] (underflow = no time)",
                   kNJetPt, jetB.data(), 31, nB31.data(), 120, tB.data());
    h_tc_leadT = H3("h_tc_leadT", "selected calo jets;p_{T}^{jet} [GeV];t_{jet} [ns];0 = no, 1 = some crossing-0 Si seeds p_{T} > 0.5 in cone",
                    kNJetPt, jetB.data(), 120, tB.data(), 2, zB.data());
    h_tc_dtMbd = H3("h_tc_dtMbd", "selected calo jets;p_{T}^{jet} [GeV];t_{jet} - t_{MBD} [ns];0 = no, 1 = some crossing-0 Si seeds p_{T} > 0.5 in cone",
                    kNJetPt, jetB.data(), 120, tB.data(), 2, zB.data());
    const std::vector<double> ohB = lin(55, -0.05, 1.05);
    const std::vector<double> c4B = lin(4, -0.5, 3.5);
    const std::vector<double> dpB = lin(80, -1, 1);
    h_oh_cls = H3("h_oh_cls", "selected calo jets;p_{T}^{jet} [GeV];OHCal energy fraction;0 no xing-0 Si seeds, 1 bent + track, 2 mirrored - track, 3 other",
                  kNJetPt, jetB.data(), 55, ohB.data(), 4, c4B.data());
    h_oh_dphiPt = H3("h_oh_dphiPt", "crossing-0 tracks 0.75 < p_{T} < 2 GeV, |#Delta#eta| < 0.4, 15 < p_{T}^{jet} < 30 GeV;(#phi - #phi_{jet}) p_{T} [GeV];jet OHCal energy fraction;0 = -, 1 = +",
                     80, dpB.data(), 55, ohB.data(), 2, zB.data());
    h_jetFrac = H3("h_jetFrac", "calo jets passing p_{T} and #eta;OHCal energy fraction;EMCal energy fraction;0 = fails, 1 = passes the fraction cuts",
                   55, ohB.data(), 55, ohB.data(), 2, zB.data());
    h_jetIhFrac = H3("h_jetIhFrac", "calo jets passing p_{T} and #eta;IHCal energy fraction;p_{T}^{jet} [GeV];0 = fails, 1 = passes the fraction cuts",
                     55, ohB.data(), kNJetPt, jetB.data(), 2, zB.data());
    const std::vector<double> tcB = lin(120, -30, 30);
    const std::vector<double> fB = lin(9, -0.5, 8.5);
    const std::vector<double> oh11B = lin(11, -0.05, 1.05);
    h_tcut_t = H3("h_tcut_t", "TimingCut, events with a selected calo jet;leading jet time [ns];corrected leading jet time [ns];leading jet OHCal fraction",
                  120, tcB.data(), 120, tcB.data(), 11, oh11B.data());
    h_tcut_flags = H3("h_tcut_flags", "TimingCut;p_{T}^{lead jet} [GeV];passLeadt | passDeltat<<1 | passMbdDt<<2 (8 = no node);0 = no, 1 = some crossing-0 Si seeds in the lead jet",
                      kNJetPt, jetB.data(), 9, fB.data(), 2, zB.data());
    h_tcut_dtMbd = H2("h_tcut_dtMbd", "TimingCut;p_{T}^{lead jet} [GeV];corrected leading jet time - MBD time [ns]", kNJetPt, jetB.data(), 120, -30, 30);

    // jet-trigger emulation (0.8 x 0.8 tower E_T patches)
    const std::vector<double> peB = lin(80, 0, 40);
    const std::vector<double> emB = lin(22, -0.05, 1.05);
    const char *pn[3] = {"own", "other", "event"};
    const char *pt[3] = {"max patch containing the jet axis", "max patch not overlapping the jet cone", "event max patch"};
    for (int k = 0; k < 3; k++)
    {
      h_trg_nTrk[k] = H3(std::string("h_trg_nTrk_") + pn[k], std::string("selected calo jets;p_{T}^{jet} [GeV];tracks p_{T} > 0.5 passing all cuts in cone;") + pt[k] + " E_{T} [GeV]",
                         kNJetPt, jetB.data(), 31, nB31.data(), 80, peB.data());
      h_trg_nSi[k] = H3(std::string("h_trg_nSi_") + pn[k], std::string("selected calo jets;p_{T}^{jet} [GeV];crossing-0 Si seeds p_{T} > 0.5 in cone;") + pt[k] + " E_{T} [GeV]",
                        kNJetPt, jetB.data(), 31, nB31.data(), 80, peB.data());
    }
    h_trg_ownOther = H3("h_trg_ownOther", "selected calo jets;p_{T}^{jet} [GeV];own patch E_{T} [GeV];other patch E_{T} [GeV]", kNJetPt, jetB.data(), 80, peB.data(), 80, peB.data());
    h_trg_emFrac = H3("h_trg_emFrac", "selected calo jets;p_{T}^{jet} [GeV];EMCal energy fraction;own patch E_{T} [GeV]", kNJetPt, jetB.data(), 22, emB.data(), 80, peB.data());
    h_trg_nTrkEm = H3("h_trg_nTrkEm", "selected calo jets;p_{T}^{jet} [GeV];tracks p_{T} > 0.5 passing all cuts in cone;EMCal energy fraction", kNJetPt, jetB.data(), 31, nB31.data(), 22, emB.data());
    h_trg_evtPatch = H2("h_trg_evtPatch", "events with a selected calo jet;p_{T}^{lead jet} [GeV];event max patch E_{T} [GeV]", kNJetPt, jetB.data(), 80, 0, 40);
  }

  h_siXing_nIntt = H2("h_siXing_nIntt", "Si seeds;crossing (last bin = unset);INTT clusters on the seed", kXingMax + 51, -50.5, kXingMax + 0.5, 6, -0.5, 5.5);
  const std::vector<double> n5 = lin(6, -0.5, 5.5);
  h_siXingStat_nIntt_nMvtx = H3("h_siXingStat_nIntt_nMvtx", "Si seeds;0 = xing 0, 1 = other xing, 2 = unset;INTT clusters;MVTX clusters", 3, st3.data(), 6, n5.data(), 6, n5.data());
  const std::vector<double> nvB = lin(26, -0.5, 25.5);
  for (int o = 0; o < kNObj; o++)
  {
    h_xingAll[o] = H1(std::string("h_xingAll_") + kObjName[o], std::string(kObjTitle[o]) + " p_{T} > 0.2 GeV, selected events;crossing (last bin = unset);count", kXingMax + 51, -50.5, kXingMax + 0.5);
    h_lostSumsVtx[o] = H2(std::string("h_lostSumsVtx_") + kObjName[o],
                          std::string(kObjTitle[o]) + " p_{T} > 0.2 GeV, 15 < p_{T}^{jet} < 70 GeV, sums as h_lostSums;track vertices not at crossing 0;sums",
                          26, nvB.data(), 6, -0.5, 5.5);
  }

  // ---------------- vs the TPC GEM load current
  {
    const std::string gt = kGemTitle;
    const std::vector<double> gB = lin(kNGem, kGemLo, kGemHi);
    h_gem_avail = H1("h_gem_avail", "events reaching the reco selection;;events", 2, -0.5, 1.5);
    h_gem_avail->GetXaxis()->SetBinLabel(1, "no GEM current");
    h_gem_avail->GetXaxis()->SetBinLabel(2, "GEM current");
    h_gem_cutflow = H2("h_gem_cutflow", "reco event selection;" + gt + ";step", kNGem, kGemLo, kGemHi, 5, -0.5, 4.5);
    for (int i = 0; i < 5; i++) h_gem_cutflow->GetYaxis()->SetBinLabel(i + 1, evtLabels[i]);
    h_gem_run = H2("h_gem_run", "selected events;run;" + gt, 5000, 78000 - 0.5, 83000 - 0.5, kNGem, kGemLo, kGemHi);
    const std::vector<double> c4 = lin(4, -0.5, 3.5);
    h_gem_nVtx = H3("h_gem_nVtx", "selected events;" + gt + ";track vertices;0 all, 1 xing 0, 2 not xing 0, 3 merged xing 0",
                    kNGem, gB.data(), 26, nvB.data(), 4, c4.data());
    h_gem_mbdQ = H2("h_gem_mbdQ", "selected events;" + gt + ";MBD charge sum N+S", kNGem, kGemLo, kGemHi, 100, 0, 400);
    h_gem_nTrk = H3("h_gem_nTrk", "tracks p_{T} > 0.2 per event;" + gt + ";tracks;cut level", kNGem, gB.data(), 151, ntB.data(), kNLvl, lvlB.data());
    h_gem_xingStat = H3("h_gem_xingStat", "all tracks, selected events;" + gt + ";p_{T} [GeV];0 = xing 0, 1 = other xing, 2 = unset",
                        kNGem, gB.data(), kNPtBins, kPtBins.data(), 3, st3.data());
    h_gem_nTpc = H3("h_gem_nTpc", "tracks;" + gt + ";TPC clusters;cut level", kNGem, gB.data(), 61, ntpcB.data(), kNLvl, lvlB.data());
    h_gem_nSil = H3("h_gem_nSil", "tracks;" + gt + ";MVTX + INTT clusters;cut level", kNGem, gB.data(), 11, nsilB.data(), kNLvl, lvlB.data());
    for (TH1 *h : {(TH1 *) h_gem_nTrk, (TH1 *) h_gem_nTpc, (TH1 *) h_gem_nSil}) labelLevels(h, kTrk, 'z');
    h_gem_jetPt = H2("h_gem_jetPt", "selected calo jets;" + gt + ";p_{T}^{jet} [GeV]", kNGem, kGemLo, kGemHi, 70, 0, 70);
    const std::vector<double> nB = lin(61, -0.5, 60.5);
    for (int o = 0; o < kNObj; o++)
    {
      for (int c = 0; c < kNPt; c++)
      {
        for (int r = 0; r < 2; r++)
        {
          h_gem_nCone[o][c][r] = H3(std::string("h_gem_n_") + kObjName[o] + "_" + kPtName[c] + "_" + kConeName[r],
                                    std::string(kObjTitle[o]) + " " + kPtTitle[c] + ", " + (r == 0 ? "jet cone" : "perp cone") + ";" + gt + ";count;cut level",
                                    kNGem, gB.data(), 61, nB.data(), kNLvl, lvlB.data());
          labelLevels(h_gem_nCone[o][c][r], o, 'z');
        }
      }
      h_gem_lostSums[o] = H2(std::string("h_gem_lostSums_") + kObjName[o],
                             std::string(kObjTitle[o]) + " p_{T} > 0.2 GeV, 15 < p_{T}^{jet} < 70 GeV, sums as h_lostSums;" + gt + ";sums",
                             kNGem, kGemLo, kGemHi, 6, -0.5, 5.5);
    }
    const std::vector<double> nB31 = lin(31, -0.5, 30.5);
    h_gem_nSiJet = H3("h_gem_nSiJet", "crossing-0 Si seeds p_{T} > 0.5 GeV, jet cone;" + gt + ";p_{T}^{jet} [GeV];count",
                      kNGem, gB.data(), kNJetPt, jetB.data(), 31, nB31.data());
    h_gem_nTrkJet = H3("h_gem_nTrkJet", "tracks p_{T} > 0.5 GeV passing all cuts, jet cone;" + gt + ";p_{T}^{jet} [GeV];count",
                       kNGem, gB.data(), kNJetPt, jetB.data(), 31, nB31.data());
    const std::vector<double> ohB = lin(55, -0.05, 1.05);
    const std::vector<double> zB = lin(2, -0.5, 1.5);
    h_gem_ohFrac = H3("h_gem_ohFrac", "selected calo jets;" + gt + ";OHCal energy fraction;0 = no, 1 = some crossing-0 Si seeds p_{T} > 0.5 in cone",
                      kNGem, gB.data(), 55, ohB.data(), 2, zB.data());
    h_gem_tpcMatch = H2("h_gem_tpcMatch", "TPC seeds p_{T} > 0.5;" + gt + ";0 = no Si cand, 1 = Si cand, 2 = xing-0 Si cand", kNGem, kGemLo, kGemHi, 3, -0.5, 2.5);
  }
}

//____________________________________________________________________________.. v12 histograms
void trackCaloQA::bookV12()
{
  // jet pT bins (last bin also holds > 60); v13 raw-pT selection: raw 10-12-15-20-30-60
  const std::vector<double> jb5 = m_selectRaw ? std::vector<double>{10, 12, 15, 20, 30, 60} : std::vector<double>{15, 20, 25, 30, 40, 60};
  const double jLo = m_selectRaw ? 10 : 15;  // lower edge of the 45 x 1 GeV jet-pT axes
  const std::vector<double> cat8 = lin(8, -0.5, 7.5);
  const std::string catT = "cat = si + 2 role (si 0 no / 1 some xing-0 Si seed; role 0 all, 1 tag, 2 probe, 3 untagged)";
  auto L = [](int n) { return lin(n, -0.5, n - 0.5); };

  // section 1
  h12_jetPt = H2("h12_jetPt", "selected calo jets;p_{T}^{jet} [GeV];" + catT, 90, 10, 100, 8, -0.5, 7.5);
  {
    const std::vector<double> eB = lin(22, -1.1, 1.1), pB = lin(32, -M_PI, M_PI);
    h12_jetEtaPhi = H3("h12_jetEtaPhi", "selected calo jets;#eta;#phi;" + catT, 22, eB.data(), 32, pB.data(), 8, cat8.data());
  }
  const std::vector<double> fB = lin(22, -0.05, 1.05), chB = lin(50, 0, 2);
  h12_ohFrac = H3("h12_ohFrac", "selected calo jets;OHCal fraction;p_{T}^{jet} [GeV];" + catT, 22, fB.data(), 5, jb5.data(), 8, cat8.data());
  h12_emFrac = H3("h12_emFrac", "selected calo jets;EMCal fraction;p_{T}^{jet} [GeV];" + catT, 22, fB.data(), 5, jb5.data(), 8, cat8.data());
  h12_chFrac = H3("h12_chFrac", "selected calo jets, tracks p_{T} > 0.2 all cuts;#Sigma p_{T} / p_{T}^{jet};p_{T}^{jet} [GeV];" + catT, 50, chB.data(), 5, jb5.data(), 8, cat8.data());
  {
    const std::vector<double> z32 = L(32);
    h12_trkPt = H3("h12_trkPt", "tracks all cuts;p_{T} [GeV];p_{T}^{jet} [GeV];(cat * 2 + charge(0 -, 1 +)) * 2 + (0 cone, 1 perp cone)", kNPtBins, kPtBins.data(), 5, jb5.data(), 32, z32.data());
    const std::vector<double> dB = lin(120, -1.2, 1.2);
    h12_dPhi = H3("h12_dPhi", "tracks all cuts, |#Delta#eta| < R;#Delta#phi (track - jet);p_{T} [GeV];(cat * 2 + charge) * 2 + (p_{T}^{jet} #geq 25)", 120, dB.data(), kNPtBins, kPtBins.data(), 32, z32.data());
    h12_dEta = H3("h12_dEta", "tracks all cuts, |#Delta#phi| < R;#Delta#eta (track - jet);p_{T} [GeV];(cat * 2 + charge) * 2 + (p_{T}^{jet} #geq 25)", 120, dB.data(), kNPtBins, kPtBins.data(), 32, z32.data());
    const std::vector<double> rB = lin(50, 0, 1), z16 = L(16);
    h12_dR = H3("h12_dR", "tracks all cuts;#DeltaR to the calo jet axis;p_{T} [GeV];cat * 2 + charge", 50, rB.data(), kNPtBins, kPtBins.data(), 16, z16.data());
    h12_dRch = H3("h12_dRch", "tracks all cuts;#DeltaR to the charged axis;p_{T} [GeV];cat * 2 + charge", 50, rB.data(), kNPtBins, kPtBins.data(), 16, z16.data());
  }
  // section 2
  {
    const std::vector<double> pB = lin(45, jLo, jLo + 45), c4 = L(4), bB = lin(60, 0, 3);
    const std::string pc = "pair: si_{tag} + 2 si_{probe}";
    h12_tpPair = H3("h12_tpPair", "tag-probe pairs |#Delta#phi| > 3#pi/4;p_{T}^{tag} [GeV];p_{T}^{probe} [GeV];" + pc, 45, pB.data(), 45, pB.data(), 4, c4.data());
    h12_tpBal = H3("h12_tpBal", "tag-probe pairs;p_{T}^{probe} / p_{T}^{tag};p_{T}^{tag} [GeV];" + pc, 60, bB.data(), 5, jb5.data(), 4, c4.data());
    h12_tpDphi = H2("h12_tpDphi", "tag-probe pairs;|#Delta#phi|;" + pc, 50, 3 * M_PI / 4, M_PI, 4, -0.5, 3.5);
  }
  // section 3
  {
    const std::vector<double> eB = lin(22, -1.1, 1.1), pB = lin(64, -M_PI, M_PI), z6 = L(6), z2 = L(2), z4 = L(4), z3 = L(3);
    const std::vector<double> ptC = {0.2, 0.5, 1, 2, 5, 20};
    h12_qPtEta = H3("h12_qPtEta", "tracks all cuts;p_{T} [GeV];#eta;charge * 3 + (0 event, 1 jet cone, 2 transverse region)", kNPtBins, kPtBins.data(), 22, eB.data(), 6, z6.data());
    h12_qPhi = H3("h12_qPhi", "tracks all cuts;#phi;p_{T} [GeV];charge * 3 + region", 64, pB.data(), 5, ptC.data(), 6, z6.data());
    const std::vector<double> vzB = lin(40, -20, 20);
    h12_qVz = H3("h12_qVz", "tracks all cuts;lead vertex z [cm];p_{T} [GeV];charge", 40, vzB.data(), 5, ptC.data(), 2, z2.data());
    const std::vector<double> runB = lin(5000, 78000 - 0.5, 83000 - 0.5);
    h12_qRun = H3("h12_qRun", "tracks all cuts;run;p_{T} [GeV];charge", 5000, runB.data(), 5, ptC.data(), 2, z2.data());
    const std::vector<double> gB = lin(kNGem, kGemLo, kGemHi);
    h12_qGem = H3("h12_qGem", "tracks all cuts;GEM load current;p_{T} [GeV];charge", kNGem, gB.data(), 5, ptC.data(), 2, z2.data());
    const std::vector<double> lvlB = lin(kNLvl, -0.5, kNLvl - 0.5);
    h12_qLvl = H3("h12_qLvl", "tracks;cut level;p_{T} [GeV];charge * 2 + in jet cone", kNLvl, lvlB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    labelLevels(h12_qLvl, kTrk, 'x');
    h12_qSeed = H3("h12_qSeed", "all tracks (no cuts);p_{T} [GeV];0 TPC+Si, 1 TPC only, 2 Si only;charge * 2 + in jet cone", kNPtBins, kPtBins.data(), 3, z3.data(), 4, z4.data());
    const std::vector<double> rB = lin(100, 0, 2), dqB = lin(100, -0.2, 0.2);
    h12_ratTpc = H3("h12_ratTpc", "tracks all cuts;p_{T}^{track} / p_{T}^{TPC seed};p_{T} [GeV];charge * 2 + in jet cone", 100, rB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    h12_ratSi = H3("h12_ratSi", "tracks all cuts;p_{T}^{track} / p_{T}^{Si seed};p_{T} [GeV];charge * 2 + in jet cone", 100, rB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    h12_dqpt = H3("h12_dqpt", "tracks all cuts;q/p_{T}^{track} - q/p_{T}^{seed} [1/GeV];p_{T} [GeV];charge * 2 + (0 TPC seed, 1 Si seed)", 100, dqB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    const std::vector<double> dpB = lin(100, -0.2, 0.2);
    h12_candDPhi = H3("h12_candDPhi", "Si candidates of TPC seeds;TPC seed p_{T} [GeV];#phi_{TPC} - #phi_{Si};TPC seed charge", kNPtBins, kPtBins.data(), 100, dpB.data(), 2, z2.data());
    h12_tQ = H3("h12_tQ", "truth charged primaries, reco-selected events;p_{T} [GeV];#eta;charge * 2 + in a reco jet cone", kNPtBins, kPtBins.data(), 22, eB.data(), 4, z4.data());
  }
  // section 4
  {
    const std::vector<double> xB = lin(120, -1.2, 1.2), ptB = {0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5}, z34 = L(34);
    h12_bend = H3("h12_bend", "tracks all cuts |#Delta#eta| < R, jets 15-30 GeV;#Delta#phi #times p_{T} [GeV];p_{T} [GeV];charge * 17 + split (0-3 jet #eta, 4-11 jet #phi, 12-16 OHCal frac)",
                  120, xB.data(), 7, ptB.data(), 34, z34.data());
  }
  // section 5 / C
  {
    const std::vector<double> oB = lin(80, -0.4, 0.4), qB = lin(13, -6.5, 6.5), z4 = L(4);
    h12_axisOff = H3("h12_axisOff", "jets with >= 2 tracks p_{T} > 0.5 in cone;#phi_{calo} - #phi_{charged};net track charge;si + 2 (p_{T}^{jet} #geq 25)", 80, oB.data(), 13, qB.data(), 4, z4.data());
    h12_axisOffEta = H3("h12_axisOffEta", "same;#eta_{calo} - #eta_{charged};net track charge;si + 2 (p_{T}^{jet} #geq 25)", 80, oB.data(), 13, qB.data(), 4, z4.data());
    const std::vector<double> nnB = lin(50, 0, 0.25);
    h12_effNN = H3("h12_effNN", "truth charged primaries;#DeltaR to the nearest other truth charged p_{T} > 0.2;truth p_{T} [GeV];(0 all, 1 track at all cuts) * 2 + in truth jet", 50, nnB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
  }
  // A / G
  {
    const std::vector<double> eB = lin(60, 0, 3), ptB = {0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5}, z8 = L(8);
    h12_isoE = H3("h12_isoE", "isolated tracks all cuts;E(3#times3) / p;p_{T} [GeV];calo (0 EM, 1 IH, 2 OH, 3 sum) * 2 + charge", 60, eB.data(), 7, ptB.data(), 8, z8.data());
    const std::vector<double> aB = lin(60, -45, 45), etB = lin(22, -1.1, 1.1), posB = lin(10, 0, 1);
    const std::string zt = "charge * 4 + p_{T} bin (0.5-0.8-1.1-1.5-3)";
    h12_isoAng = H3("h12_isoAng", "isolated tracks;OHCal E(3#times3) / p;angle between the track and the tile plane [deg];" + zt, 60, eB.data(), 60, aB.data(), 8, z8.data());
    h12_isoEta = H3("h12_isoEta", "isolated tracks;OHCal E(3#times3) / p;track #eta;" + zt, 60, eB.data(), 22, etB.data(), 8, z8.data());
    h12_isoPos = H3("h12_isoPos", "isolated tracks;OHCal E(3#times3) / p;impact position in the OHCal tower #phi (0-1);" + zt, 60, eB.data(), 10, posB.data(), 8, z8.data());
  }
  // B
  {
    const std::vector<double> y4 = L(4), epB = lin(50, 0, 10), ptB = {0.5, 0.75, 1, 1.5, 2, 3}, z4 = L(4), nB = lin(31, -0.5, 30.5), jB = lin(45, jLo, jLo + 45);
    h12_spFrac = H3("h12_spFrac", "selected calo jets;p_{T}^{jet} [GeV];0 lead tower not OHCal, 1 no track, 2 negative, 3 positive track at the lead tower;" + catT, 5, jb5.data(), 4, y4.data(), 8, cat8.data());
    h12_spEp = H3("h12_spEp", "jets with a track (p_{T} 0.5-3) projected to within 1 tower of the OHCal lead tower;lead tower E / p;track p_{T} [GeV];si * 2 + charge", 50, epB.data(), 5, ptB.data(), 4, z4.data());
    h12_spNTrk = H3("h12_spNTrk", "selected calo jets;p_{T}^{jet} [GeV];tracks p_{T} > 0.5 all cuts in cone;si * 2 + (lead tower E/p > 2 from one track)", 45, jB.data(), 31, nB.data(), 4, z4.data());
  }
  // D
  {
    const std::vector<double> pB = lin(60, 0, 60), eB = lin(18, -0.9, 0.9), z3 = L(3);
    h12_chJet = H3("h12_chJet", "anti-k_{T} R=0.4 charged jets, selected events;p_{T}^{ch jet} [GeV];#eta;0 crossing-0 tracks, 1 all cuts, 2 truth charged", 60, pB.data(), 18, eB.data(), 3, z3.data());
  }
  // E
  {
    const std::vector<double> rB = lin(40, 0, 40), oB = lin(10, 0, 1), z2 = L(2), y3 = L(3), nB = lin(31, -0.5, 30.5);
    h12_rawSi = H3("h12_rawSi", "selected calo jets;raw jet p_{T} [GeV];OHCal fraction;si", 40, rB.data(), 10, oB.data(), 2, z2.data());
    h12_rawQ = H3("h12_rawQ", "tracks 0.75-2 GeV all cuts |#Delta#eta| < R;raw jet p_{T} [GeV];0 bent window (q #Delta#phi p_{T} in 0.3-0.65), 1 mirrored, 2 other;charge", 40, rB.data(), 3, y3.data(), 2, z2.data());
    h12_rawNTrk = H3("h12_rawNTrk", "selected calo jets;raw jet p_{T} [GeV];tracks p_{T} > 0.5 all cuts in cone;si", 40, rB.data(), 31, nB.data(), 2, z2.data());
  }
  // F
  {
    const std::vector<double> pB = lin(60, 0.1, 3.1), dB = lin(200, 0, 3000), z8 = L(8);
    h12_dedx = H3("h12_dedx", "tracks all cuts, #geq 20 TPC clusters;p [GeV];dE/dx [ADC/cm];charge * 4 + (0 event, 1 jet cone, 2 bent window, 3 |DCA_{xy}| > 0.1)", 60, pB.data(), 200, dB.data(), 8, z8.data());
    h12_dedxRun = H2("h12_dedxRun", "negative tracks all cuts p 0.4-0.6 GeV;run;dE/dx [ADC/cm]", 5000, 78000 - 0.5, 83000 - 0.5, 50, 0, 1000);
  }
  // I
  h12_assoc = H2("h12_assoc", "crossing-0 tracks passing all cuts by DCA to the lead vertex;in the lead vertex track list;", 2, -0.5, 1.5, 1, -0.5, 0.5);
  h12_assocMiss = H2("h12_assocMiss", "those not in the list;MVTX clusters;INTT clusters", 8, -0.5, 7.5, 6, -0.5, 5.5);
  h12_vtxNearDz = H1("h12_vtxNearDz", "events with >= 2 crossing-0 vertices;z_{lead} - z_{nearest other} [cm]", 200, -10, 10);
  {
    const std::vector<double> dB = lin(60, 0, 12), z2 = L(2), nB = lin(61, -0.5, 60.5);
    const std::string ct = "0 = MBD-closest is the busiest, 1 = the other is";
    h_xVtx_mbdDz = H3("h_xVtx_mbdDz", "events with >= 2 crossing-0 vertices;|z_{A} - z_{MBD}| (A MBD-closest) [cm];|z_{B} - z_{MBD}| (B busiest other) [cm];" + ct, 60, dB.data(), 60, dB.data(), 2, z2.data());
    h_xVtx_ntrk = H3("h_xVtx_ntrk", "events with >= 2 crossing-0 vertices;tracks in A's list;tracks in B's list;" + ct, 61, nB.data(), 61, nB.data(), 2, z2.data());
    h_xVtx_dz = H2("h_xVtx_dz", "events with >= 2 crossing-0 vertices;z_{B} - z_{A} [cm];" + ct, 100, -25, 25, 2, -0.5, 1.5);
    const std::vector<double> jB = lin(45, jLo, jLo + 45), y80 = lin(80, -0.5, 79.5), z4 = L(4), cB = lin(50, 0, 2), dpB = lin(50, -1, 1), dB2 = lin(120, -1.2, 1.2), rB = lin(50, 0, 1),
                              dxyB = lin(100, -1, 1), dzB = lin(100, -2, 2);
    const std::string zt = "choice: 0 MBD-closest (A), 1 busiest (B)";
    h_xVtx_nCone = H3("h_xVtx_nCone", "events where B is the busiest;p_{T}^{jet} [GeV];tracks p_{T} > 0.5 in cone (0-39) / perp cone (40-79);si * 2 + choice", 45, jB.data(), 80, y80.data(), 4, z4.data());
    h_xVtx_chFrac = H3("h_xVtx_chFrac", "events where B is the busiest;p_{T}^{jet} [GeV];#Sigma p_{T} / p_{T}^{jet} (tracks p_{T} > 0.2);si * 2 + choice", 45, jB.data(), 50, cB.data(), 4, z4.data());
    h_xVtx_dEtaDPhi = H3("h_xVtx_dEtaDPhi", "events where B is the busiest, tracks p_{T} > 0.5;#Delta#phi;#Delta#eta;" + zt, 50, dpB.data(), 50, dpB.data(), 2, z2.data());
    h_xVtx_dPhi = H3("h_xVtx_dPhi", "events where B is the busiest, |#Delta#eta| < R;#Delta#phi;p_{T} [GeV];charge * 2 + choice", 120, dB2.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    h_xVtx_dR = H3("h_xVtx_dR", "events where B is the busiest;#DeltaR;p_{T} [GeV];" + zt, 50, rB.data(), kNPtBins, kPtBins.data(), 2, z2.data());
    const std::vector<double> y2 = L(2);
    h_xVtx_trkPt = H3("h_xVtx_trkPt", "events where B is the busiest, event-wide;p_{T} [GeV];charge;" + zt, kNPtBins, kPtBins.data(), 2, y2.data(), 2, z2.data());
    h_xVtx_dca = H3("h_xVtx_dca", "events where B is the busiest, crossing-0 tracks in the vertex list;DCA_{xy} [cm];DCA_{z} [cm];" + zt, 100, dxyB.data(), 100, dzB.data(), 2, z2.data());
  }
}

void trackCaloQA::bookV13()
{
  auto L = [](int n) { return lin(n, -0.5, n - 0.5); };
  const double jLo = m_selectRaw ? 10 : 15;
  const std::vector<double> jB = lin(45, jLo, jLo + 45), z2 = L(2), z4 = L(4), z6 = L(6), z8 = L(8), z10 = L(10);
  const std::vector<double> jb5 = m_selectRaw ? std::vector<double>{10, 12, 15, 20, 30, 60} : std::vector<double>{15, 20, 25, 30, 40, 60};
  const std::string pt = m_selectRaw ? "raw p_{T}^{jet} [GeV]" : "p_{T}^{jet} [GeV]";
  {
    const std::vector<double> cB = lin(80, 0, 80);
    h13_calRaw = H3("h13_calRaw", "selected calo jets;" + pt + ";calibrated p_{T}^{jet} [GeV];si", 45, jB.data(), 80, cB.data(), 2, z2.data());
  }
  {
    const std::vector<double> dB = lin(120, -0.15, 0.15), ptB = {1, 1.5, 2, 3, 5, 8}, ipB = lin(64, -0.5, 63.5), eB = lin(22, -1.1, 1.1);
    const std::string zt = "calo (0 EM retowered, 1 IH, 2 OH) * 2 + charge";
    h13_isoCen = H3("h13_isoCen", "isolated tracks all cuts;#phi_{centroid 5#times5} - #phi_{proj} [rad];p_{T} [GeV];" + zt, 120, dB.data(), 5, ptB.data(), 6, z6.data());
    h13_isoCenPhi = H3("h13_isoCenPhi", "isolated tracks p_{T} > 2;#phi_{centroid} - #phi_{proj} [rad];projected tower i#phi;" + zt, 120, dB.data(), 64, ipB.data(), 6, z6.data());
    h13_isoCenEta = H3("h13_isoCenEta", "isolated tracks p_{T} > 2;#phi_{centroid} - #phi_{proj} [rad];track #eta;" + zt, 120, dB.data(), 22, eB.data(), 6, z6.data());
    h13_isoCenDEta = H3("h13_isoCenDEta", "isolated tracks all cuts;#eta_{centroid 5#times5} - #eta_{proj, detector};p_{T} [GeV];" + zt, 120, dB.data(), 5, ptB.data(), 6, z6.data());
  }
  {
    const std::vector<double> dB = lin(120, -1.2, 1.2), rB = lin(50, 0, 1), xB = lin(120, -1.2, 1.2), ptB = {0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5};
    h13_dPhiC = H3("h13_dPhiC", "tracks all cuts, corrected axis, |#Delta#eta| < R;#Delta#phi (track - corrected jet);p_{T} [GeV];(si * 2 + charge) * 2 + high jet p_{T}", 120, dB.data(), kNPtBins, kPtBins.data(), 8, z8.data());
    h13_dRC = H3("h13_dRC", "tracks all cuts, corrected axis;#DeltaR;p_{T} [GeV];si * 2 + charge", 50, rB.data(), kNPtBins, kPtBins.data(), 4, z4.data());
    h13_bendC = H3("h13_bendC", "tracks all cuts, corrected axis, low-p_{T} jets;#Delta#phi #times p_{T} [GeV];p_{T} [GeV];charge * 5 + OHCal fraction bin (/0.2)", 120, xB.data(), 7, ptB.data(), 10, z10.data());
  }
  {
    const std::vector<double> oB = lin(10, 0, 1), cB = lin(50, 0, 2);
    const std::string dt = "def * 2 + si (def 0: R 0.4 calo axis, 1: R 0.6, 2: R 0.4 bend-aware seeds and corrected axis)";
    h13_siDef = H3("h13_siDef", "selected calo jets;" + pt + ";OHCal fraction;" + dt, 45, jB.data(), 10, oB.data(), 6, z6.data());
    h13_siDefCh = H3("h13_siDefCh", "selected calo jets;#Sigma p_{T}^{trk} / p_{T}^{jet};" + pt + ";" + dt, 50, cB.data(), 5, jb5.data(), 6, z6.data());
    h13_noSiPhi = H2("h13_noSiPhi", "selected calo jets;jet #phi;" + dt, 256, -M_PI, M_PI, 6, -0.5, 5.5);
  }
  h13_jetEvSi = H3("h13_jetEvSi", "selected calo jets;" + pt + ";si;event has a crossing-0 Si seed p_{T} > 0.5", 45, jB.data(), 2, z2.data(), 2, z2.data());
  h13_tpPairEv = H3("h13_tpPairEv", "tag-probe pairs;tag " + pt + ";si_{tag} + 2 si_{probe};event Si", 45, jB.data(), 4, z4.data(), 2, z2.data());
}

void trackCaloQA::bookV14()
{
  auto L = [](int n) { return lin(n, -0.5, n - 0.5); };
  const std::vector<double> z4 = L(4), z6 = L(6), z2 = L(2);
  const std::string zt = "(m - 1) * 2 + si (m 1 no track, 2 negative, 3 positive track at the lead tower)";
  const std::string zm = "charge * 2 + matched (0 other track in the cone, 1 track at the lead tower)";
  {
    const std::vector<double> ieB = L(24), ipB = L(64);
    h14_leadMap = H3("h14_leadMap", "jets raw 10-15, OHCal lead tower;lead tower i#eta;lead tower i#phi;" + zt, 24, ieB.data(), 64, ipB.data(), 6, z6.data());
  }
  {
    const std::vector<double> tB = lin(120, -6, 6), cB = lin(90, -1, 8), eB = {0, 1, 2, 3, 4, 6, 8, 12, 20, 40};
    h14_leadTime = H3("h14_leadTime", "jets raw < 22, OHCal lead tower;lead tower time [samples];lead tower E [GeV];" + zt, 120, tB.data(), 9, eB.data(), 6, z6.data());
    h14_leadChi2 = H3("h14_leadChi2", "jets raw < 22, OHCal lead tower;log_{10} lead tower #chi^{2};lead tower E [GeV];" + zt, 90, cB.data(), 9, eB.data(), 6, z6.data());
  }
  {
    const std::vector<double> sB = lin(50, 0, 1), fB = lin(60, 0, 3), nB = lin(31, -0.5, 30.5);
    h14_leadShape = H3("h14_leadShape", "jets raw < 22, OHCal lead tower;E_{lead} / E_{OH 3#times3};E_{EM+IH 3#times3} / E_{lead};" + zt, 50, sB.data(), 60, fB.data(), 6, z6.data());
    h14_leadFrac = H3("h14_leadFrac", "jets raw < 22, OHCal lead tower;E_{lead} / E_{raw jet};OHCal towers > 0.3 GeV in the jet;" + zt, 50, sB.data(), 31, nB.data(), 6, z6.data());
  }
  {
    const std::vector<double> eB = lin(80, 0, 20), pB = {0.5, 0.75, 1, 1.5, 2, 3, 5};
    h14_leadE = H3("h14_leadE", "jets raw < 22, track at the OHCal lead tower;lead tower E [GeV];track p [GeV];charge * 2 + si", 80, eB.data(), 6, pB.data(), 4, z4.data());
    const std::vector<double> dB = lin(60, -1.5, 1.5);
    h14_mPos = H3("h14_mPos", "track at the OHCal lead tower;q (#phi_{proj} - #phi_{lead}) / tower width;(#eta_{proj} - #eta_{lead}) / tower width;charge * 2 + si", 60, dB.data(), 60, dB.data(), 4, z4.data());
  }
  {
    const std::vector<double> tB = lin(61, -0.5, 60.5), sB = lin(40, -0.5, 39.5), xyB = lin(100, -0.5, 0.5), zB = lin(80, -0.2, 0.2), qB = lin(50, 0, 10), etB = lin(22, -1.1, 1.1),
                              pB = lin(25, 0.5, 3), dB = lin(100, 0, 2000), aB = lin(90, -45, 45), ptB = {0.5, 0.75, 1, 1.5, 2, 3};
    h14_mCl = H3("h14_mCl", "all-cut tracks 0.5-3 GeV in jets raw < 22 with an OHCal lead tower;TPC clusters;MVTX * 5 + INTT clusters;" + zm, 61, tB.data(), 40, sB.data(), 4, z4.data());
    h14_mDca = H3("h14_mDca", "same;DCA_{xy} [cm];DCA_{z} [cm];" + zm, 100, xyB.data(), 80, zB.data(), 4, z4.data());
    h14_mQual = H3("h14_mQual", "same;track quality;track #eta;" + zm, 50, qB.data(), 22, etB.data(), 4, z4.data());
    h14_mDedx = H3("h14_mDedx", "same;p [GeV];dE/dx [ADC/cm];" + zm, 25, pB.data(), 100, dB.data(), 4, z4.data());
    h14_mAng = H3("h14_mAng", "same;track angle to the OHCal tile plane [deg];p_{T} [GeV];" + zm, 90, aB.data(), 5, ptB.data(), 4, z4.data());
  }
  {
    const std::vector<double> runB = lin(5000, 78000 - 0.5, 83000 - 0.5), mB = L(4);
    h14_run = H3("h14_run", "selected jets raw 10-15;run;m (0 lead not OHCal, 1 no track, 2 -, 3 + track at the OHCal lead tower);si", 5000, runB.data(), 4, mB.data(), 2, z2.data());
  }
}

// ---- v15 (macros/v15_plan.md)
namespace
{
  // y axis of the v15 histograms: -1..0 lead tower not in the OHCal, then E_lead / E_OH(3x3) of an OHCal lead
  const std::vector<double> kV15FracB = {-1, 0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 1.0001};
}

void trackCaloQA::bookV15()
{
  h15_prefilter = H1("h15_prefilter", "pre-filter before trackCaloQA (unweighted);1 events seen, 2 rejected;events", 2, 0.5, 2.5);
  const int nF = (int) kV15FracB.size() - 1;
  const std::string yT = "lead tower: -1..0 not OHCal, else E_{lead} / E_{OH 3#times3}";
  {
    const std::vector<double> xB = lin(50, 10, 60), zB = lin(2, -0.5, 1.5);
    h15_selFrac = H3("h15_selFrac", "jets passing the other selection cuts;raw p_{T} [GeV];" + yT + ";0 dropped, 1 kept by the v15 cut", 50, xB.data(), nF, kV15FracB.data(), 2, zB.data());
  }
  {
    const std::vector<double> xB = lin(72, 4, 40), zB = lin(6, -0.5, 5.5);
    h15_lowJet = H3("h15_lowJet", "raw jets p_{T} > 4, |#eta| < max;raw p_{T} [GeV];" + yT + ";all-cut track 0.5-3 GeV at the OHCal lead (0 none, 1 -, 2 +) * 2 + bad tower in the 3#times3", 72, xB.data(), nF, kV15FracB.data(), 6, zB.data());
    const std::vector<double> tB = lin(41, -1, 40), z27 = lin(nF * 3, -0.5, nF * 3 - 0.5);
    h15_resp = H3("h15_resp", "raw jets p_{T} > 4 (sim);matched truth jet p_{T} [GeV] (-1..0 none within #DeltaR 0.3);raw p_{T} [GeV];lead class (0 not OHCal, 1-8 E_{lead}/E_{3#times3} bins) * 3 + track at the lead (0 none, 1 -, 2 +)", 41, tB.data(), 72, xB.data(), nF * 3, z27.data());
  }
}

void trackCaloQA::addPrefilteredEvents(long nRejected, long nSeen)
{
  if (h_sampleNorm)
  {
    h_sampleNorm->Fill(1, (double) nRejected);
    h_sampleNorm->Fill(2, (double) nRejected * m_xsec);
  }
  if (h15_prefilter)
  {
    h15_prefilter->Fill(1, (double) nSeen);
    h15_prefilter->Fill(2, (double) nRejected);
  }
}

void trackCaloQA::prepV15(PHCompositeNode *topNode)
{
  m_v15tc[0] = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_CEMC_RETOWER");
  m_v15tc[1] = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALIN");
  m_v15tc[2] = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALOUT");
  m_v15Ok = m_v15tc[0] && m_v15tc[1] && m_v15tc[2];
  if (!m_v15Ok) return;
  for (int a = 0; a < 24; a++)
    for (int b = 0; b < 64; b++)
    {
      m_gOH[a][b] = 0;
      m_bOH[a][b] = false;
    }
  TowerInfoContainer *tc = m_v15tc[2];
  for (unsigned int ch = 0; ch < tc->size(); ch++)
  {
    auto *tw = tc->get_tower_at_channel(ch);
    if (!tw) continue;
    const unsigned int key = tc->encode_key(ch);
    const int ie = tc->getTowerEtaBin(key), ip = tc->getTowerPhiBin(key);
    if (ie < 0 || ie >= 24 || ip < 0 || ip >= 64) continue;
    m_bOH[ie][ip] = tw->get_isGood();
    m_gOH[ie][ip] = m_bOH[ie][ip] ? tw->get_energy() : 0;
  }
}

trackCaloQA::LeadOH trackCaloQA::leadOH(Jet *raw) const
{
  LeadOH L;
  if (!raw || !m_v15Ok) return L;
  for (const auto &comp : raw->get_comp_vec())
  {
    int k = -1;
    if (comp.first == Jet::CEMC_TOWERINFO_RETOWER) k = 0;
    else if (comp.first == Jet::HCALIN_TOWERINFO) k = 1;
    else if (comp.first == Jet::HCALOUT_TOWERINFO || comp.first == Jet::HCALOUT_TOWER) k = 2;
    if (k < 0) continue;
    auto *tw = m_v15tc[k]->get_tower_at_channel(comp.second);
    if (!tw) continue;
    const double e = tw->get_energy();
    if (e > L.e)
    {
      const unsigned int key = m_v15tc[k]->encode_key(comp.second);
      L.cal = k;
      L.e = e;
      L.ie = m_v15tc[k]->getTowerEtaBin(key);
      L.ip = m_v15tc[k]->getTowerPhiBin(key);
    }
  }
  if (L.cal == 2 && L.ie >= 0 && L.ie < 24 && L.ip >= 0 && L.ip < 64)
  {
    double sum = L.e;
    for (int a = L.ie - 1; a <= L.ie + 1; a++)
    {
      if (a < 0 || a >= 24) continue;
      for (int db = -1; db <= 1; db++)
      {
        if (a == L.ie && db == 0) continue;
        const int b = (L.ip + db + 64) % 64;
        if (!m_bOH[a][b]) L.dead = true;
        sum += std::max(0.0, m_gOH[a][b]);
      }
    }
    L.frac = L.e / sum;
  }
  else if (L.cal == 2)
  {
    L.cal = -1;  // OHCal lead outside the 24 x 64 grid: unusable
  }
  return L;
}

int trackCaloQA::fracBin(const LeadOH &L)
{
  if (L.cal != 2) return 0;
  for (int i = (int) kV15FracB.size() - 2; i >= 1; i--)
    if (L.frac >= kV15FracB[i]) return i;
  return 1;
}

void trackCaloQA::fillV15(PHCompositeNode *topNode, const std::vector<Cand> &tr, float zv)
{
  if (!m_v15Ok) return;
  auto *rawJ = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
  auto *geoOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!geoOH) geoOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  if (!rawJ || !geoOH) return;
  JetContainer *tJ = m_doTruth ? findNode::getClass<JetContainer>(topNode, m_truthJetNode) : nullptr;
  // all-cut tracks 0.5-3 GeV projected to OHCal mid-depth, as the v12 / v14 lead-tower match
  const double R = 2.25;
  auto bendShift = [&](double pt)
  {
    const double rho = pt / (0.3 * m_bField);
    if (R <= m_coilR) return std::asin(std::min(1.0, R / (2 * rho)));
    const double a = std::asin(std::min(1.0, m_coilR / (2 * rho)));
    return 2 * a - std::asin(m_coilR * std::sin(a) / R);
  };
  struct P
  {
    int ie;
    int ip;
    int q;
    float pt;
  };
  std::vector<P> pr;
  for (const auto &cd : tr)
  {
    if (cd.level < kLvlQuality || cd.pt < 0.5 || cd.pt > 3) continue;
    const double phi = TVector2::Phi_mpi_pi(cd.phi - (cd.charge > 0 ? 1 : -1) * bendShift(cd.pt));
    const double zHit = zv / 100.0 + R * std::sinh(cd.eta);
    const int ie = geoOH->get_etabin(std::asinh(zHit / R)), ip = geoOH->get_phibin(phi);
    if (ie < 0 || ie >= 24 || ip < 0 || ip >= 64) continue;
    pr.push_back({ie, ip, cd.charge > 0 ? 1 : 0, cd.pt});
  }
  for (auto *j : *rawJ)
  {
    if (!j || j->get_pt() < 4 || std::abs(j->get_eta()) > m_jetEtaMax) continue;
    const LeadOH L = leadOH(j);
    int trk = 0;
    if (L.cal == 2)
    {
      float best = -1;
      for (const auto &p : pr)
      {
        int dp = std::abs(p.ip - L.ip);
        dp = std::min(dp, 64 - dp);
        if (std::abs(p.ie - L.ie) > 1 || dp > 1) continue;
        if (p.pt > best)
        {
          best = p.pt;
          trk = 1 + p.q;
        }
      }
    }
    const double y = L.cal == 2 ? std::min(L.frac, 1.0) : -0.5;
    const double x = std::min<double>(j->get_pt(), 39.99);
    h15_lowJet->Fill(x, y, trk * 2 + (L.dead ? 1 : 0), m_w);
    if (tJ)
    {
      double tpt = -0.5;
      for (auto *t : *tJ)
      {
        if (!t) continue;
        const double dr = std::hypot(t->get_eta() - j->get_eta(), dphi(t->get_phi(), j->get_phi()));
        if (dr < 0.3 && t->get_pt() > tpt) tpt = t->get_pt();
      }
      h15_resp->Fill(std::min(tpt, 39.99), x, fracBin(L) * 3 + trk, m_w);
    }
  }
}

// =====================================================================================
// v16 (macros/v16_plan.md)
void trackCaloQA::bookV16()
{
  const std::string cT = "c16 = (role * 4 + raw p_{T} bin) * 2 + si (role 0 all, 1 probe; bins 10-15, 15-20, 20-30, #geq 30; si 0 none, 1 some)";
  h16_tpcN = H3("h16_tpcN", "selected jets;TPC seeds p_{T} > 0.5 in the region;region (0 cone, 1 perp) * 4 + status (0 no Si cand, 1 non-xing-0 only, 2 xing-0, 3 all);" + cT, 41, -0.5, 40.5, 8, -0.5, 7.5, 16, -0.5, 15.5);
  h16_tpcDz = H3("h16_tpcDz", "TPC seeds p_{T} > 0.5 in a selected-jet region;z_{0} - z_{vtx} [cm];region * 3 + status;" + cT, 150, -150, 150, 6, -0.5, 5.5, 16, -0.5, 15.5);
  h16_tpcMed = H3("h16_tpcMed", "selected jets, #geq 2 TPC seeds in the cone;median z_{0} - z_{vtx} [cm];half inter-quartile range of z_{0} [cm];" + cT, 150, -150, 150, 30, 0, 30, 16, -0.5, 15.5);
  h16_tpcEta = H3("h16_tpcEta", "selected jets, #geq 2 TPC seeds in the cone;TPC #eta (p_{T}-weighted) - calo #eta;TPC #eta - calo #eta seen from the median z_{0};" + cT, 80, -1, 1, 80, -1, 1, 16, -0.5, 15.5);
  h16_tpcFrac = H3("h16_tpcFrac", "selected jets;#Sigma p_{T} TPC seeds (p_{T} > 0.5) in the cone / jet p_{T};0 all seeds, 1 status-0 seeds;" + cT, 40, 0, 2, 2, -0.5, 1.5, 16, -0.5, 15.5);
  h16_mbdRms = H3("h16_mbdRms", "selected jets;MBD south hit-time RMS [ns];MBD north hit-time RMS [ns];" + cT, 50, 0, 10, 50, 0, 10, 16, -0.5, 15.5);
  h16_mbdGap = H3("h16_mbdGap", "selected jets;MBD south largest hit-time gap [ns];MBD north largest hit-time gap [ns];" + cT, 50, 0, 10, 50, 0, 10, 16, -0.5, 15.5);
  h16_bunch = H2("h16_bunch", "selected jets;GL1 bunch number;" + cT, 120, -0.5, 119.5, 16, -0.5, 15.5);
  h16_rate = H2("h16_rate", "selected jets;raw rate of the rate bit [kHz];" + cT, 250, 0, 1000, 16, -0.5, 15.5);
  h16_evBunch = H1("h16_evBunch", "selected events;GL1 bunch number;events", 120, -0.5, 119.5);
  h16_evRate = H1("h16_evRate", "selected events;raw rate of the rate bit [kHz];events", 250, 0, 1000);
  h16_rateBits = H2("h16_rateBits", "events after the trigger selection;GL1 bit;raw rate [kHz]", 64, -0.5, 63.5, 1000, 0, 2000);
  h16_tTruth = H3("h16_tTruth", "selected jets (sim);truth charged primaries p_{T} > 0.5 in the cone;of them with a matched TPC seed;" + cT, 21, -0.5, 20.5, 21, -0.5, 20.5, 16, -0.5, 15.5);
  h16_tTruthSi = H3("h16_tTruthSi", "selected jets (sim);truth charged primaries p_{T} > 0.5 in the cone;of them with a matched crossing-0 Si seed;" + cT, 21, -0.5, 20.5, 21, -0.5, 20.5, 16, -0.5, 15.5);
  h16_lowJet = H3("h16_lowJet", "raw jets p_{T} > 4, |#eta| < max;raw p_{T} [GeV];origin (0 signal, 1 in-time |dz|<25, 2 in-time |dz|#geq25, 3 out-of-time, 4 no truth in cone, 5 no truth);si * 3 + TPC (0 no seed, 1 median |z_{0}-z_{vtx}|<10, 2 #geq 10)",
                  72, 4, 40, 6, -0.5, 5.5, 6, -0.5, 5.5);
  h16_preSel = H3("h16_preSel", "raw jets #geq 10 GeV, every triggered event;raw p_{T} [GeV];0 no xing-0 MBD vtx, 1 |z_{MBD}| > cut, 2 no track vtx, 3 vtx-MBD mismatch, 4 |z_{vtx}| > cut, 5 selected;si", 30, 10, 40, 6, -0.5, 5.5, 2, -0.5, 1.5);
  h16_preMbdZ = H3("h16_preMbdZ", "raw jets #geq 10 GeV, every triggered event;z_{MBD} [cm] (-249: none);raw p_{T} bin;si", 100, -250, 250, 4, -0.5, 3.5, 2, -0.5, 1.5);
}

void trackCaloQA::bookV17()
{
  const std::string cT = "c17 = raw p_{T} bin (10-15, 15-20, 20-30, #geq 30) * 4 + d1 + 2 d2";
  const std::string cR = "c17 * 2 + region (0 cone, 1 perp)";
  h17_spXing = H3("h17_spXing", "vertex TPC seeds with a xing-0 Si partner;own crossing (0 zero, 1 non-zero, 2 unset) * 6 + n INTT;n MVTX;" + cR, 18, -0.5, 17.5, 6, -0.5, 5.5, 32, -0.5, 31.5);
  h17_spPt = H3("h17_spPt", "vertex TPC seeds with a xing-0 Si partner;Si p_{T} / TPC p_{T};Si p_{T} [GeV];" + cR, 60, 0, 3, 50, 0, 5, 32, -0.5, 31.5);
  h17_spDir = H3("h17_spDir", "vertex TPC seeds with a xing-0 Si partner;#eta_{Si} - #eta_{TPC};#phi_{Si} - #phi_{TPC};" + cR, 80, -0.2, 0.2, 80, -0.2, 0.2, 32, -0.5, 31.5);
  h17_spFail = H2("h17_spFail", "vertex TPC seeds with a xing-0 Si partner;failed: bit 0 own crossing #neq 0, bit 1 Si p_{T} #leq 0.5, bit 2 Si direction outside R;" + cR, 8, -0.5, 7.5, 32, -0.5, 31.5);
  h17_spDR = H2("h17_spDR", "vertex TPC seeds with a xing-0 Si partner;#DeltaR(Si direction, region axis);" + cR, 60, 0, 1.2, 32, -0.5, 31.5);
  h17_siDef = H2("h17_siDef", "selected jets;raw p_{T} [GeV];pattern d1 + 2 d2 + 4 d3 + 8 d4 (bit = has one)", 30, 10, 40, 16, -0.5, 15.5);
  h17_fch = H3("h17_fch", "selected jets, vertex TPC seeds;(#Sigma p_{T} cone - perp) / raw p_{T};#Sigma p_{T} perp / raw p_{T};" + cT, 125, -0.5, 2, 40, 0, 1, 16, -0.5, 15.5);
  h17_leadSeed = H3("h17_leadSeed", "selected jets;leading vertex TPC seed p_{T} in the cone [GeV];n cone - n perp (+10);" + cT, 60, 0, 15, 41, -0.5, 40.5, 16, -0.5, 15.5);
  h17_chAxis = H3("h17_chAxis", "selected jets with vertex TPC seeds in the cone;#DeltaR(calo axis, charged axis);#Sigma p_{T} cone / raw p_{T};" + cT, 40, 0, 0.4, 50, 0, 2, 16, -0.5, 15.5);
  h17_fchTruth = H3("h17_fchTruth", "selected jets (sim);truth charged #Sigma p_{T} (> 0.5) in the cone / raw p_{T};reco (#Sigma p_{T} cone - perp) / raw p_{T};" + cT, 50, 0, 2, 125, -0.5, 2, 16, -0.5, 15.5);
  h17_tCont = H3("h17_tCont", "selected jets (sim), truth visible p_{T} > 0.2 in the cone;photon p_{T} fraction;neutral-hadron p_{T} fraction;" + cT, 20, 0, 1.0001, 20, 0, 1.0001, 16, -0.5, 15.5);
  h17_xj = H3("h17_xj", "selected jets;raw p_{T}^{partner} / raw p_{T} (-0.05: none);partner has d1;" + cT, 42, -0.1, 2, 2, -0.5, 1.5, 16, -0.5, 15.5);
  h17_recoil = H3("h17_recoil", "selected jets;-#Sigma p_{T} cos#Delta#phi (vertex TPC seeds outside the cone) / raw p_{T};n those seeds;" + cT, 60, -1, 2, 50, 0, 100, 16, -0.5, 15.5);
  h17_trg = H3("h17_trg", "selected jets;own patch E_{T} (scaled) [GeV];own / event max patch;" + cT, 80, 0, 40, 22, 0, 1.1, 16, -0.5, 15.5);
  h17_clN = H3("h17_clN", "selected jets;EMCal clusters E > 0.5 in the cone;leading cluster E / raw E;" + cT, 21, -0.5, 20.5, 50, 0, 1.25, 16, -0.5, 15.5);
  h17_clLead = H3("h17_clLead", "selected jets with a cluster;leading cluster prob;log_{10} #chi^{2};" + cT, 50, 0, 1, 40, -2, 6, 16, -0.5, 15.5);
  h17_deep = H3("h17_deep", "selected jets;E(OHCal towers > 0.3 with < 0.2 GeV EM+IH in front) / raw E;IH / OH E in the 3#times3 of the hottest OHCal tower;" + cT, 50, 0, 1.25, 50, 0, 2.5, 16, -0.5, 15.5);
  h17_tRms = H3("h17_tRms", "selected jets;E-weighted tower time RMS [samples];calo (0 EM, 1 IH, 2 OH);" + cT, 60, 0, 3, 3, -0.5, 2.5, 16, -0.5, 15.5);
  h17_tLead = H3("h17_tLead", "selected jets;t_{lead} - <t>_{other towers} [samples];lead calo;" + cT, 80, -4, 4, 3, -0.5, 2.5, 16, -0.5, 15.5);
  h17_flag = H3("h17_flag", "selected jets;E share of towers with the status bit;bit (0 any, 1 hot, 2 bad #chi^{2}, 3 not instr, 4 no calib, 5 ZS, 6 recovered, 7 saturated);" + cT, 41, -0.0125, 1.0125, 8, -0.5, 7.5, 16, -0.5, 15.5);
  h17_nTwr = H3("h17_nTwr", "selected jets;constituent towers above threshold;calo * 3 + threshold (0.1, 0.5, 1 GeV);" + cT, 61, -0.5, 60.5, 9, -0.5, 8.5, 16, -0.5, 15.5);
  h17_top = H3("h17_top", "selected jets;E_{1} / raw E;(E_{1} + E_{2}) / raw E;" + cT, 50, 0, 1.25, 50, 0, 1.25, 16, -0.5, 15.5);
  h17_truthSpec = H2("h17_truthSpec", "truth jets (sim, |#eta| < jet #eta max);truth p_{T} [GeV];0 every event after the sample cuts, 1 selected events", 160, 0, 80, 2, -0.5, 1.5);
  h17_recoSpec = H3("h17_recoSpec", "selected jets;p_{T} [GeV];0 raw, 1 calibrated;0 all, 1-4 having d1..d4", 160, 0, 80, 2, -0.5, 1.5, 5, -0.5, 4.5);
  h17_matchSpec = H3("h17_matchSpec", "selected jets matched to a truth jet (sim);truth p_{T} [GeV];0 all, 1-4 having d1..d4;spare (0)", 160, 0, 80, 5, -0.5, 4.5, 1, -0.5, 0.5);
  // per-jet tree (written to the output file as it fills)
  outfile->cd();
  m_t17 = new TTree("jet17", "v17 selected jets (macros/v17_plan.md); w = fill weight (cross section in sim)");
  auto &v = m_v17;
  m_t17->Branch("run", &v.run);
  m_t17->Branch("evt", &v.evt);
  m_t17->Branch("bunch", &v.bunch);
  m_t17->Branch("siDef", &v.siDef);
  m_t17->Branch("nJ", &v.nJ);
  m_t17->Branch("lead", &v.lead);
  m_t17->Branch("w", &v.w);
  m_t17->Branch("rate", &v.rate);
  m_t17->Branch("zMbd", &v.zMbd);
  m_t17->Branch("zVtx", &v.zVtx);
  m_t17->Branch("mbdQS", &v.mbdQS);
  m_t17->Branch("mbdQN", &v.mbdQN);
  m_t17->Branch("vtxNtrk", &v.vtxNtrk);
  m_t17->Branch("rawPt", &v.rawPt);
  m_t17->Branch("calPt", &v.calPt);
  m_t17->Branch("eta", &v.eta);
  m_t17->Branch("phi", &v.phi);
  m_t17->Branch("emF", &v.emF);
  m_t17->Branch("ihF", &v.ihF);
  m_t17->Branch("ohF", &v.ohF);
  m_t17->Branch("jetT", &v.jetT);
  m_t17->Branch("leadCal", &v.leadCal);
  m_t17->Branch("leadIe", &v.leadIe);
  m_t17->Branch("leadIp", &v.leadIp);
  m_t17->Branch("nTwr03", v.nTwr03, "nTwr03[3]/I");
  m_t17->Branch("nCl", &v.nCl);
  m_t17->Branch("leadFrac", &v.leadFrac);
  m_t17->Branch("leadT", &v.leadT);
  m_t17->Branch("leadChi2", &v.leadChi2);
  m_t17->Branch("lead3x3", &v.lead3x3);
  m_t17->Branch("front", &v.front);
  m_t17->Branch("top2", &v.top2);
  m_t17->Branch("etaRms", &v.etaRms);
  m_t17->Branch("phiRms", &v.phiRms);
  m_t17->Branch("width", &v.width);
  m_t17->Branch("tRms", v.tRms, "tRms[3]/F");
  m_t17->Branch("tLead", &v.tLead);
  m_t17->Branch("deep", &v.deep);
  m_t17->Branch("ihoh", &v.ihoh);
  m_t17->Branch("flagShare", &v.flagShare);
  m_t17->Branch("clLead", &v.clLead);
  m_t17->Branch("clProb", &v.clProb);
  m_t17->Branch("clChi2", &v.clChi2);
  m_t17->Branch("clSum", &v.clSum);
  m_t17->Branch("trgOwn", &v.trgOwn);
  m_t17->Branch("trgOther", &v.trgOther);
  m_t17->Branch("trgMax", &v.trgMax);
  m_t17->Branch("nSt", v.nSt, "nSt[3]/I");
  m_t17->Branch("nStP", v.nStP, "nStP[3]/I");
  m_t17->Branch("nTrk", &v.nTrk);
  m_t17->Branch("fch", &v.fch);
  m_t17->Branch("sumPerp", &v.sumPerp);
  m_t17->Branch("leadSeed", &v.leadSeed);
  m_t17->Branch("chAxis", &v.chAxis);
  m_t17->Branch("sumTrk", &v.sumTrk);
  m_t17->Branch("xj", &v.xj);
  m_t17->Branch("recoil", &v.recoil);
  m_t17->Branch("spOwnX0", &v.spOwnX0);
  m_t17->Branch("spLowPt", &v.spLowPt);
  m_t17->Branch("spOut", &v.spOut);
  m_t17->Branch("tPt", &v.tPt);
  m_t17->Branch("tCh", &v.tCh);
  m_t17->Branch("tPh", &v.tPh);
  m_t17->Branch("tNh", &v.tNh);
}

void trackCaloQA::bookV18()
{
  const std::string cT = "c17 = raw p_{T} bin (10-15, 15-20, 20-30, #geq 30) * 4 + d1 + 2 d2";
  h18_lvlSum = H2("h18_lvlSum", "selected jets, tracks p_{T} > 0.5 (weight n);cut level (0 all, 1 xing 0, 2 lead vtx, 3 DCA, 4 n_{INTT}, 5 n_{MVTX}, 6 n_{TPC}, 7 quality) * 2 + region (0 cone, 1 perp);" + cT, 16, -0.5, 15.5, 16, -0.5, 15.5);
  h18_lvlSum2 = H2("h18_lvlSum2", "as h18_lvlSum, weight n^{2};level * 2 + region;" + cT, 16, -0.5, 15.5, 16, -0.5, 15.5);
  h18_nm1Sum = H2("h18_nm1Sum", "selected jets, crossing-0 tracks p_{T} > 0.5 passing all cuts but one (weight n);cut left out (0 lead vtx, 1 DCA, 2 n_{INTT}, 3 n_{MVTX}, 4 n_{TPC}, 5 quality) * 2 + region;" + cT, 12, -0.5, 11.5, 16, -0.5, 15.5);
  h18_nm1Sum2 = H2("h18_nm1Sum2", "as h18_nm1Sum, weight n^{2};cut * 2 + region;" + cT, 12, -0.5, 11.5, 16, -0.5, 15.5);
  h18_firstFail = H3("h18_firstFail", "in-cone crossing-0 tracks p_{T} > 0.5;first failed cut (1 lead vtx, 2 DCA, 3 n_{INTT}, 4 n_{MVTX}, 5 n_{TPC}, 6 quality, 7 passes all);p_{T} bin (0.5-1, 1-2, 2-4, > 4);" + cT, 7, 0.5, 7.5, 4, -0.5, 3.5, 16, -0.5, 15.5);
  h18_siA = H3("h18_siA", "in-cone crossing-0 tracks p_{T} > 0.5;Si seed n_{INTT} (0, 1, 2+) * 4 + Si seed own crossing (0, #neq 0, unset, no Si seed);passes all cuts * 4 + p_{T} bin;" + cT, 12, -0.5, 11.5, 8, -0.5, 7.5, 16, -0.5, 15.5);
  h18_siB = H3("h18_siB", "in-cone crossing-0 tracks p_{T} > 0.5;pair crossing from (0 Si = TPC, 1 Si only, 2 TPC only, 3 unset, 4 other);Si seed n_{MVTX} (0-2, 3, 4+) * 2 + passes all cuts;" + cT, 5, -0.5, 4.5, 6, -0.5, 5.5, 16, -0.5, 15.5);
  h18_siPt = H3("h18_siPt", "in-cone crossing-0 tracks p_{T} > 0.5 with a Si seed;Si seed p_{T} / track p_{T};passes all cuts;" + cT, 60, 0, 3, 2, -0.5, 1.5, 16, -0.5, 15.5);
  const double ptB[10] = {0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 10, 20};
  const std::string cat = "category (0 all, 1 track n_{INTT} = 0, 2 Si crossing #neq 0, 3 Si crossing unset / no Si seed, 4 DCA ok, 5 + n_{INTT} ok, 6 + n_{MVTX} ok, 7 all cuts)";
  h18_trkCat = H2("h18_trkCat", ("selected events, crossing-0 lead-vertex tracks p_{T} > 0.5;p_{T} [GeV];" + cat).c_str(), 9, ptB, 8, -0.5, 7.5);
  h18_trkMap = H3("h18_trkMap", ("selected events, crossing-0 lead-vertex tracks p_{T} > 0.5;#eta;#phi;" + cat).c_str(), 22, -1.1, 1.1, 64, -M_PI, M_PI, 8, -0.5, 7.5);
  h18_trkRun = H2("h18_trkRun", ("selected events, crossing-0 lead-vertex tracks p_{T} > 0.5;run;" + cat).c_str(), 5000, 77999.5, 82999.5, 8, -0.5, 7.5);
  if (m_t17)
  {
    auto &v = m_v17;
    m_t17->Branch("nLvl", v.nLvl, "nLvl[8]/I");
    m_t17->Branch("nLvlP", v.nLvlP, "nLvlP[8]/I");
    m_t17->Branch("nNm1", v.nNm1, "nNm1[6]/I");
    m_t17->Branch("nNm1P", v.nNm1P, "nNm1P[6]/I");
    m_t17->Branch("nI0", &v.nI0);
    m_t17->Branch("nSiX", &v.nSiX);
    m_t17->Branch("x1", &v.x1);
    m_t17->Branch("x2", &v.x2);
    m_t17->Branch("qPdf", &v.qPdf);
    m_t17->Branch("qEvt", &v.qEvt);
    m_t17->Branch("proc", &v.proc);
    m_t17->Branch("pFl", &v.pFl);
    m_t17->Branch("pPt", &v.pPt);
    m_t17->Branch("pDR", &v.pDR);
    m_t17->Branch("tLeadPt", &v.tLeadPt);
    m_t17->Branch("tLeadPid", &v.tLeadPid);
    m_t17->Branch("partPt", &v.partPt);
    m_t17->Branch("partEta", &v.partEta);
  }
}

void trackCaloQA::readGl1(PHCompositeNode *topNode)
{
  m_bunch = -1;
  for (double &r : m_rate) r = -1;
  auto *gl1 = findNode::getClass<Gl1Packet>(topNode, m_gl1Node);
  if (!gl1)
  {
    if (!m_gl1Warned && !m_doTruth) std::cout << "trackCaloQA: no Gl1Packet " << m_gl1Node << ", no bunch number / rates" << std::endl;
    m_gl1Warned = true;
    return;
  }
  m_bunch = gl1->getBunchNumber();
  std::array<uint64_t, 64> s{};
  for (int b = 0; b < 64; b++) s[b] = gl1->getScaler(b, 0);
  const uint64_t bco = gl1->getBCO();
  if (!m_gl1Hist.empty() && (bco <= m_gl1Hist.back().first || bco - m_gl1Hist.back().first > 94000000ULL)) m_gl1Hist.clear();  // new run / file gap
  m_gl1Hist.emplace_back(bco, s);
  while (m_gl1Hist.size() > 32) m_gl1Hist.pop_front();
  if (m_gl1Hist.size() < 2) return;
  const auto &o = m_gl1Hist.front();
  const double dt = (bco - o.first) / 9.3831e6;  // s, BCO = beam crossing clock
  if (!(dt > 0)) return;
  for (int b = 0; b < 64; b++)
  {
    if (s[b] < o.second[b]) continue;
    m_rate[b] = (s[b] - o.second[b]) / dt / 1e3;
    h16_rateBits->Fill(b, std::min(m_rate[b], 1999.9), m_w);
  }
}

void trackCaloQA::fillV16Low(PHCompositeNode *topNode, const std::vector<Cand> &si, const std::vector<Cand> &tpc, const std::vector<float> &tpcZ0,
                             float zv, const std::vector<TrueP16> &tAll)
{
  auto *rawJ = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
  if (!rawJ) return;
  const double R = 1.8;  // m, mid-calo radius for the eta seen from the event vertex
  auto etaDet = [&](double z0cm, double eta) { return std::asinh((z0cm / 100.0 + R * std::sinh(eta) - zv / 100.0) / R); };
  // truth vertices (sim): z, t of each vertex id, and the signal one
  std::map<int, std::pair<float, float>> vzt;
  int sigVtx = -1;
  float sigT = 0;
  if (m_doTruth)
  {
    if (auto *ti = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo"))
    {
      sigVtx = ti->GetPrimaryVertexIndex();
      if (auto *pv = ti->GetPrimaryVtx(sigVtx)) sigT = pv->get_t();
      for (const auto &p : tAll)
      {
        if (vzt.count(p.vtx)) continue;
        if (auto *v = ti->GetPrimaryVtx(p.vtx)) vzt[p.vtx] = {v->get_z(), v->get_t()};
      }
    }
  }
  for (auto *j : *rawJ)
  {
    if (!j || j->get_pt() < 4 || std::abs(j->get_eta()) > m_jetEtaMax) continue;
    const double je = j->get_eta(), jp = j->get_phi();
    auto inC = [&](double e, double p) { return std::hypot(e - je, dphi(p, jp)) < m_coneR; };
    int s = 0;
    for (const auto &c : si)
      if (c.level >= kLvlXing0 && c.pt > 0.5 && inC(c.eta, c.phi))
      {
        s = 1;
        break;
      }
    std::vector<float> zs;
    for (int k = 0; k < (int) tpc.size(); k++)
    {
      const auto &c = tpc[k];
      if (c.pt <= 0.5 || !std::isfinite(tpcZ0[k])) continue;
      if (inC(etaDet(tpcZ0[k], c.eta), c.phi)) zs.push_back(tpcZ0[k] - zv);
    }
    int tc = 0;
    if (!zs.empty())
    {
      std::nth_element(zs.begin(), zs.begin() + zs.size() / 2, zs.end());
      tc = std::abs(zs[zs.size() / 2]) < 10 ? 1 : 2;
    }
    int org = 5;
    if (m_doTruth)
    {
      std::map<int, double> sumV;
      for (const auto &p : tAll)
      {
        const auto it = vzt.find(p.vtx);
        if (it == vzt.end()) continue;
        if (inC(etaDet(it->second.first, p.eta), p.phi)) sumV[p.vtx] += p.pt;
      }
      int best = -1;
      double bs = 0;
      for (const auto &[v, sp] : sumV)
        if (sp > bs)
        {
          bs = sp;
          best = v;
        }
      if (best < 0)
        org = 4;
      else if (best == sigVtx)
        org = 0;
      else if (std::abs(vzt[best].second - sigT) > 50)
        org = 3;
      else
        org = std::abs(vzt[best].first - zv) < 25 ? 1 : 2;
    }
    h16_lowJet->Fill(std::min<double>(j->get_pt(), 39.99), org, s * 3 + tc, m_w);
  }
}

void trackCaloQA::bookTruth()
{
  const std::vector<double> lvlB = lin(kNLvl, -0.5, kNLvl - 0.5);

  h_truthEvtCutflow = H1("h_truthEvtCutflow", "truth event selection;;events", 3, -0.5, 2.5);
  const char *labels[3] = {"all", "truth vtx |z|", "truth jet"};
  for (int i = 0; i < 3; i++) h_truthEvtCutflow->GetXaxis()->SetBinLabel(i + 1, labels[i]);
  h_tNJets = H1("h_tNJets", "selected truth jets;;jets", 1, -0.5, 0.5);
  h_tJetPt = H1("h_tJetPt", "selected truth jets;p_{T}^{jet} [GeV];jets", 70, 0, 70);
  h_tJetEtaPhi = H2("h_tJetEtaPhi", "selected truth jets;#eta;#phi", 28, -0.7, 0.7, 64, -M_PI, M_PI);
  for (int c = 0; c < kNPt; c++)
  {
    const std::string cn = kPtName[c];
    const std::string ct = kPtTitle[c];
    for (int r = 0; r < 2; r++)
    {
      const std::string rt = r == 0 ? "truth jet cone" : "perp cone";
      h_tNCone[c][r] = H2("h_t_n_" + cn + "_" + kConeName[r], "charged primaries " + ct + ", " + rt + ";p_{T}^{truth jet} [GeV];count", kNJetPt, kJetPtLo, kJetPtHi, 61, -0.5, 60.5);
      h_tSumPtCone[c][r] = H2("h_t_sumPt_" + cn + "_" + kConeName[r], "charged primaries " + ct + ", " + rt + ";p_{T}^{truth jet} [GeV];#Sigma p_{T} [GeV]", kNJetPt, kJetPtLo, kJetPtHi, 120, 0, 60);
    }
    h_tChFrac[c] = H2("h_t_chFrac_" + cn, "charged primaries " + ct + ", truth jet cone;p_{T}^{truth jet} [GeV];#Sigma p_{T} / p_{T}^{jet}", kNJetPt, kJetPtLo, kJetPtHi, 50, 0, 2);
    for (int g = 0; g < 3; g++)
    {
      h_tNRegion[c][g] = H2("h_t_nRegion_" + cn + "_" + kRegName[g], "charged primaries " + ct + " |#eta|<1.1, " + kRegName[g] + " region of leading truth jet;p_{T}^{lead truth jet} [GeV];count",
                            kNJetPt, kJetPtLo, kJetPtHi, 101, -0.5, 100.5);
    }
  }
  h_tNVtx = H1("h_tNVtx", "truth primary vertices, truth-selected events;vertices;events", 11, -0.5, 10.5);
  for (int v = 0; v < 2; v++)
  {
    h_tNInVtx[v] = H2(std::string("h_t_nInVtx_") + kVtxName[v], std::string("charged primaries |#eta|<1.1 from the ") + kVtxName[v] + " truth vertex;p_{T} cut;count", kNPt, -0.5, kNPt - 0.5, 101, -0.5, 100.5);
    for (int c = 0; c < kNPt; c++) h_tNInVtx[v]->GetXaxis()->SetBinLabel(c + 1, kPtTitle[c]);
  }
  h_tDEtaDPhi = H2("h_t_dEtaDPhi", "charged primaries p_{T} > 0.5 GeV, truth jets;#phi - #phi_{jet};#eta - #eta_{jet}", 80, -1, 1, 80, -1, 1);
  for (int q = 0; q < 2; q++)
  {
    h_tDPhi_pt[q] = H2(Form("h_t_dPhi_pt_%s", q ? "pos" : "neg"), Form("charged primaries charge %s, truth jets, |#Delta#eta| < 0.4;#phi - #phi_{jet};p_{T} [GeV]", q ? "+" : "-"), 80, -0.8, 0.8, kNPtBins, 0, 1);
    h_tDPhi_pt[q]->GetYaxis()->Set(kNPtBins, kPtBins.data());
    h_tcDPhi_pt[q] = H2(Form("h_tc_dPhi_pt_%s", q ? "pos" : "neg"), Form("charged primaries charge %s vs reco calo jet axis, |#Delta#eta| < 0.4;#phi - #phi_{calo jet};p_{T} [GeV]", q ? "+" : "-"), 80, -0.8, 0.8, kNPtBins, 0, 1);
    h_tcDPhi_pt[q]->GetYaxis()->Set(kNPtBins, kPtBins.data());
  }
  h_tDR_pt = H2("h_t_dR_pt", "charged primaries, truth jets;#DeltaR to jet axis;p_{T} [GeV]", 50, 0, 1, kNPtBins, 0, 1);
  h_tDR_pt->GetYaxis()->Set(kNPtBins, kPtBins.data());
  h_tcDEta_vtxZ = H2("h_tc_dEta_vtxZ", "charged primaries p_{T} > 0.5 GeV vs reco calo jet axis, |#Delta#phi| < 0.4;lead vertex z [cm];#eta - #eta_{calo jet}", 20, -10, 10, 80, -0.8, 0.8);
  h_tcDR_pt = H2("h_tc_dR_pt", "charged primaries vs reco calo jet axis;#DeltaR to calo jet axis;p_{T} [GeV]", 50, 0, 1, kNPtBins, 0, 1);
  h_tcDR_pt->GetYaxis()->Set(kNPtBins, kPtBins.data());

  h_jetMatchDR = H1("h_jetMatchDR", "selected calo jet to closest truth jet (2 = none);#DeltaR;jets", 100, 0, 2);
  h_jetResp = H2("h_jetResp", "calo jets matched to truth jets #DeltaR < 0.3;p_{T}^{truth} [GeV];p_{T}^{reco} / p_{T}^{truth}", kNJetPt, kJetPtLo, kJetPtHi, 100, 0, 2);
  h_jetDEta_tVtxZ = H2("h_jetDEta_tVtxZ", "calo jets matched to truth jets;truth vertex z [cm];#eta_{reco} - #eta_{truth}", 20, -10, 10, 100, -0.3, 0.3);
  h_jetDPhi_tPt = H2("h_jetDPhi_tPt", "calo jets matched to truth jets;p_{T}^{truth} [GeV];#phi_{reco} - #phi_{truth}", kNJetPt, kJetPtLo, kJetPtHi, 100, -0.3, 0.3);
  h_vtxDZ_truth = H2("h_vtxDZ_truth", "lead crossing-0 vertex;truth z [cm];z_{reco} - z_{truth} [cm]", 40, -20, 20, 200, -2, 2);
  h_vtxDX_truth = H1("h_vtxDX_truth", "lead crossing-0 vertex;x_{reco} - x_{truth} [cm];events", 200, -0.5, 0.5);
  h_vtxDY_truth = H1("h_vtxDY_truth", "lead crossing-0 vertex;y_{reco} - y_{truth} [cm];events", 200, -0.5, 0.5);

  const std::vector<double> nB = lin(41, -0.5, 40.5);
  for (int o = 0; o < kNObj; o++)
  {
    const std::string on = kObjName[o];
    const std::string ot = kObjTitle[o];
    for (int c = 0; c < kNPt; c++)
    {
      h_nTruth_nReco[o][c] = H3(std::string("h_nTruth_nReco_") + on + "_" + kPtName[c],
                                ot + " " + kPtTitle[c] + ", matched jets;charged primaries in truth jet cone;" + ot + " in calo jet cone;cut level",
                                41, nB.data(), 41, nB.data(), kNLvl, lvlB.data());
      labelLevels(h_nTruth_nReco[o][c], o, 'z');
    }
  }

  std::vector<std::vector<double>> effB(kNEffVar);
  effB[0] = kPtBins;
  effB[1] = lin(22, -1.1, 1.1);
  effB[2] = lin(64, -M_PI, M_PI);
  effB[3] = lin(20, -10, 10);
  effB[4] = lin(40, 0, 2);
  const std::vector<double> inJ = lin(2, -0.5, 1.5);
  for (int k = 0; k < kNEffVar; k++)
  {
    const int nb = effB[k].size() - 1;
    h_effDen[k] = H2(std::string("h_effDen_") + kEffVarName[k], std::string("charged primaries |#eta|<1.1 p_{T}>0.2, vertex-selected events;") + kEffVarTitle[k] + ";0 = all, 1 = in truth jet cone",
                     nb, effB[k].data(), 2, -0.5, 1.5);
    for (int o = 0; o < kNObj; o++)
    {
      h_effNum[o][k] = H3(std::string("h_effNum_") + kObjName[o] + "_" + kEffVarName[k], std::string("charged primaries matched to ") + kObjTitle[o] + ";" + kEffVarTitle[k] + ";0 = all, 1 = in truth jet cone;cut level",
                          nb, effB[k].data(), 2, inJ.data(), kNLvl, lvlB.data());
      labelLevels(h_effNum[o][k], o, 'z');
    }
  }
  const std::vector<double> dupB = lin(6, -0.5, 5.5);
  for (int o = 0; o < kNObj; o++)
  {
    h_dupl[o] = H3(std::string("h_dupl_") + kObjName[o], std::string("charged primaries;truth p_{T} [GeV];") + kObjTitle[o] + " matched to the particle;cut level",
                   kNPtBins, kPtBins.data(), 6, dupB.data(), kNLvl, lvlB.data());
    labelLevels(h_dupl[o], o, 'z');
  }
  const std::vector<double> orB = lin(4, -0.5, 3.5);
  h_trkOrigin = H3("h_trkOrigin", "tracks, selected events;p_{T} [GeV];0 signal primary, 1 signal secondary, 2 not in signal truth (pileup), 3 no truth match;cut level",
                   kNPtBins, kPtBins.data(), 4, orB.data(), kNLvl, lvlB.data());
  h_trkOrigin_jet = H3("h_trkOrigin_jet", "tracks in calo jet cones;p_{T} [GeV];0 signal primary, 1 signal secondary, 2 not in signal truth (pileup), 3 no truth match;cut level",
                       kNPtBins, kPtBins.data(), 4, orB.data(), kNLvl, lvlB.data());
  labelLevels(h_trkOrigin, kTrk, 'z');
  labelLevels(h_trkOrigin_jet, kTrk, 'z');
}

//____________________________________________________________________________..
void trackCaloQA::countCones(const std::vector<Cand> &cands, int nLvl, const std::vector<JetAxis> &jets,
                             std::vector<double> &n, std::vector<double> &s, std::vector<double> &reg) const
{
  const int nJ = jets.size();
  n.assign(kNPt * 2 * nJ * nLvl, 0);
  s.assign(kNPt * 2 * nJ * nLvl, 0);
  reg.assign(kNPt * 3 * nLvl, 0);
  const double R2 = m_coneR * m_coneR;
  for (const auto &cd : cands)
  {
    if (cd.level < 0) continue;
    int cone = -1;
    int jIdx = -1;
    for (int ij = 0; ij < nJ && cone < 0; ij++)
    {
      const double dp = dphi(cd.phi, jets[ij].phi);
      const double de = cd.eta - jets[ij].eta;
      if (dp * dp + de * de < R2)
      {
        cone = 0;
        jIdx = ij;
      }
    }
    for (int ij = 0; ij < nJ && cone < 0; ij++)
    {
      const double dp = dphi(cd.phi, jets[ij].phi + M_PI / 2);
      const double de = cd.eta - jets[ij].eta;
      if (dp * dp + de * de < R2)
      {
        cone = 1;
        jIdx = ij;
      }
    }
    int region = -1;
    if (nJ > 0 && std::abs(cd.eta) < m_partEtaMax)
    {
      const double adp = std::abs(dphi(cd.phi, jets[0].phi));
      region = adp < M_PI / 3 ? 0 : (adp < 2 * M_PI / 3 ? 1 : 2);
    }
    const int top = std::min(cd.level, nLvl - 1);
    for (int c = 0; c < kNPt; c++)
    {
      if (cd.pt <= kPtCut[c]) continue;
      for (int L = 0; L <= top; L++)
      {
        if (cone >= 0)
        {
          const int idx = ((c * 2 + cone) * nJ + jIdx) * nLvl + L;
          n[idx] += 1;
          s[idx] += cd.pt;
        }
        if (region >= 0) reg[(c * 3 + region) * nLvl + L] += 1;
      }
    }
  }
}

//____________________________________________________________________________..
int trackCaloQA::process_event(PHCompositeNode *topNode)
{
  auto *trackmap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  auto *vertexmap = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto *mbdVtxMap = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  auto *jets = findNode::getClass<JetContainer>(topNode, m_jetNodeName);
  if (!trackmap || !vertexmap || !mbdVtxMap || !jets)
  {
    if (Verbosity()) std::cout << "trackCaloQA: missing track, vertex, MBD vertex or jet node. Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  // every fill below is weighted by the sample cross section (1 if none is set), so jet samples
  // with equal statistics can be hadd-ed directly; divide by the events per sample afterwards
  m_w = m_xsec > 0 ? m_xsec : 1.0;

  // ---------------- jet-sample stitching cuts, before anything else is filled
  h_sampleNorm->Fill(1);
  h_sampleNorm->Fill(2, m_xsec);
  {
    float leadTruth = -1;
    if (m_leadTruthLo > 0 || m_leadTruthHi > 0)
    {
      auto *tjets = findNode::getClass<JetContainer>(topNode, m_truthJetNode);
      if (!tjets)
      {
        std::cout << "trackCaloQA: truth-jet window set but no " << m_truthJetNode << " node. Aborting" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      for (auto *j : *tjets)
      {
        if (j) leadTruth = std::max(leadTruth, j->get_pt());
      }
      h_leadTruthJetPt->Fill(leadTruth, m_w);
      if ((m_leadTruthLo > 0 && leadTruth < m_leadTruthLo) || (m_leadTruthHi > 0 && leadTruth >= m_leadTruthHi))
      {
        h_sampleNorm->Fill(4);
        return Fun4AllReturnCodes::EVENT_OK;
      }
    }
    float leadRaw = -1;
    if (auto *rjets = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode))
    {
      for (auto *j : *rjets)
      {
        if (j) leadRaw = std::max(leadRaw, j->get_pt());
      }
    }
    else if (m_leadRecoMax > 0)
    {
      std::cout << "trackCaloQA: reco-jet maximum set but no " << m_rawRecoJetNode << " node. Aborting" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (m_leadRecoMax > 0 && leadRaw > m_leadRecoMax)
    {
      h_sampleNorm->Fill(5);
      return Fun4AllReturnCodes::EVENT_OK;
    }
    h_sampleNorm->Fill(3);
    if (leadTruth >= 0) h_leadTruthJetPt_acc->Fill(leadTruth, m_w);
    h_leadRawRecoJetPt_acc->Fill(leadRaw, m_w);
  }
  readGl1(topNode);  // v16: bunch number and scaler rates (data)

  // optional: seeds (left out of some data passes), MBD charge, truth
  auto *tpcSeeds = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  auto *siSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  auto *svtxSeeds = findNode::getClass<TrackSeedContainer>(topNode, "SvtxTrackSeedContainer");
  const bool haveSeeds = tpcSeeds && siSeeds && svtxSeeds;
  auto *mbdOut = findNode::getClass<MbdOut>(topNode, "MbdOut");
  PHG4TruthInfoContainer *truthinfo = m_doTruth ? findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo") : nullptr;
  SvtxPHG4ParticleMap *trk2truth = m_doTruth ? findNode::getClass<SvtxPHG4ParticleMap>(topNode, "SvtxPHG4ParticleMap") : nullptr;

  // =====================================================================================
  // truth: charged primaries and anti-kT R = 0.4 jets from all visible primaries
  std::vector<TruthPart> tCharged;  // |eta| < 1.1, pT > lowest cut
  std::vector<TrueP16> tAll16;      // v16: visible primaries pT > 0.2, |eta| < 2, every collision, with their vertex
  std::vector<TrueV17> tVis17;      // v17: visible primaries pT > 0.2, |eta| < m_partEtaMax, with their type
  std::vector<JetAxis> tJets;       // selected (pT, |eta|) truth jets, pT ordered
  std::vector<JetAxis> tJetsAll;    // all truth jets pT > 3 GeV, |eta| < 1.1, for matching
  float tVtxX = NAN;
  float tVtxY = NAN;
  float tVtxZ = NAN;
  if (truthinfo)
  {
    h_truthEvtCutflow->Fill(0.0, m_w);
    if (PHG4VtxPoint *pv = truthinfo->GetPrimaryVtx(truthinfo->GetPrimaryVertexIndex()))
    {
      tVtxX = pv->get_x();
      tVtxY = pv->get_y();
      tVtxZ = pv->get_z();
    }
    std::vector<fastjet::PseudoJet> inputs;
    std::map<int, std::array<int, kNPt>> chPerVtx;
    std::set<int> vtxIds;
    const auto range = truthinfo->GetPrimaryParticleRange();
    for (auto it = range.first; it != range.second; ++it)
    {
      const PHG4Particle *p = it->second;
      if (!p || isNeutrino(p->get_pid())) continue;
      const double px = p->get_px();
      const double py = p->get_py();
      const double pz = p->get_pz();
      const double ppt = std::hypot(px, py);
      if (!(ppt > 0)) continue;
      vtxIds.insert(p->get_vtx_id());
      const double peta = std::asinh(pz / ppt);
      if (ppt > 0.2 && std::abs(peta) < 2) tAll16.push_back({(float) ppt, (float) peta, (float) std::atan2(py, px), p->get_vtx_id()});
      if (std::abs(peta) > m_partEtaMax) continue;
      inputs.emplace_back(px, py, pz, p->get_e());
      if (ppt > 0.2) tVis17.push_back({(float) ppt, (float) peta, (float) std::atan2(py, px), pdgCharge(p->get_pid()) != 0 ? 0 : (p->get_pid() == 22 ? 1 : 2), p->get_pid()});
      const int q = pdgCharge(p->get_pid());
      if (q == 0 || ppt <= kPtCut[0]) continue;
      tCharged.push_back({p->get_track_id(), (float) ppt, (float) peta, (float) std::atan2(py, px), q, p->get_vtx_id()});
      auto &cnt = chPerVtx[p->get_vtx_id()];
      for (int c = 0; c < kNPt; c++)
      {
        if (ppt > kPtCut[c]) cnt[c]++;
      }
    }
    fastjet::ClusterSequence cs(inputs, fastjet::JetDefinition(fastjet::antikt_algorithm, 0.4));
    for (const auto &j : fastjet::sorted_by_pt(cs.inclusive_jets(3.0)))
    {
      if (std::abs(j.eta()) > m_partEtaMax) continue;
      const JetAxis ax{(float) j.perp(), (float) j.eta(), (float) j.phi_std()};
      tJetsAll.push_back(ax);
      if (ax.pt >= m_jetPtMin && std::abs(ax.eta) <= m_jetEtaMax) tJets.push_back(ax);
    }

    if (std::isfinite(tVtxZ) && std::abs(tVtxZ) < m_vtxZCut)
    {
      h_truthEvtCutflow->Fill(1.0, m_w);
      h_tNVtx->Fill(vtxIds.size(), m_w);
      // truth vertices ordered by charged multiplicity (pT > 0.2)
      std::vector<std::array<int, kNPt>> vc;
      for (const auto &[vid, cnt] : chPerVtx) vc.push_back(cnt);
      std::sort(vc.begin(), vc.end(), [](const auto &a, const auto &b) { return a[0] > b[0]; });
      for (int v = 0; v < 2 && v < (int) vc.size(); v++)
      {
        for (int c = 0; c < kNPt; c++) h_tNInVtx[v]->Fill(c, vc[v][c], m_w);
      }

      if (!tJets.empty())
      {
        h_truthEvtCutflow->Fill(2.0, m_w);
        std::vector<Cand> tc;
        for (const auto &tp : tCharged) tc.push_back({tp.pt, tp.eta, tp.phi, tp.charge, 0, {-1, -1}});
        std::vector<double> n, s, reg;
        countCones(tc, 1, tJets, n, s, reg);
        const int nJ = tJets.size();
        for (int ij = 0; ij < nJ; ij++)
        {
          h_tNJets->Fill(0.0, m_w);
          h_tJetPt->Fill(tJets[ij].pt, m_w);
          h_tJetEtaPhi->Fill(tJets[ij].eta, tJets[ij].phi, m_w);
          for (int c = 0; c < kNPt; c++)
          {
            for (int r = 0; r < 2; r++)
            {
              const int idx = (c * 2 + r) * nJ + ij;
              h_tNCone[c][r]->Fill(tJets[ij].pt, n[idx], m_w);
              h_tSumPtCone[c][r]->Fill(tJets[ij].pt, s[idx], m_w);
            }
            h_tChFrac[c]->Fill(tJets[ij].pt, s[(c * 2) * nJ + ij] / tJets[ij].pt, m_w);
          }
          for (const auto &tp : tCharged)
          {
            const double dp = dphi(tp.phi, tJets[ij].phi);
            const double de = tp.eta - tJets[ij].eta;
            const double dr = std::hypot(dp, de);
            if (tp.pt > 0.5 && std::abs(dp) < 1 && std::abs(de) < 1) h_tDEtaDPhi->Fill(dp, de, m_w);
            if (std::abs(de) < m_coneR) h_tDPhi_pt[tp.charge > 0]->Fill(dp, tp.pt, m_w);
            if (dr < 1) h_tDR_pt->Fill(dr, tp.pt, m_w);
          }
        }
        for (int c = 0; c < kNPt; c++)
        {
          for (int g = 0; g < 3; g++) h_tNRegion[c][g]->Fill(tJets[0].pt, reg[c * 3 + g], m_w);
        }
      }
    }
  }

  // v17: truth jet spectrum in every event passing the sample cuts
  for (const auto &tj : tJetsAll)
    if (std::abs(tj.eta) <= m_jetEtaMax) h17_truthSpec->Fill(std::min(tj.pt, 79.99f), 0.0, m_w);

  // =====================================================================================
  // reco event selection, same as trackEEC / seedJetQA
  // GEM load current of this event (luminosity proxy), if TpcConditionsReco ran and has conditions
  m_gemOk = false;
  m_gem = -1;
  if (auto *cond = findNode::getClass<TpcConditions>(topNode, m_tpcCondNode); cond && cond->get_ConditionsAvailable())
  {
    m_gem = cond->get_LoadCurrent();
    m_gemOk = std::isfinite(m_gem);
  }
  const double gx = m_gem;
  auto gemStep = [&](int step)
  {
    if (m_gemOk) h_gem_cutflow->Fill(gx, step, m_w);
  };
  h_gem_avail->Fill(m_gemOk ? 1.0 : 0.0, m_w);
  // v16: Si class of every raw jet >= 10 GeV in every triggered event, by how far the event gets in the vertex selection
  std::vector<std::pair<float, float>> si16;  // crossing-0 Si seeds pT > 0.5: eta, phi
  if (siSeeds)
  {
    for (const auto *sd : *siSeeds)
      if (sd && sd->get_crossing() == 0 && sd->get_pt() > 0.5 && std::isfinite(sd->get_eta())) si16.emplace_back(sd->get_eta(), sd->get_phi());
  }
  auto pre16 = [&](int status, double zM)
  {
    auto *rj = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
    if (!rj || !siSeeds) return;
    for (auto *j : *rj)
    {
      if (!j || j->get_pt() < m_jetPtMin || std::abs(j->get_eta()) > m_jetEtaMax) continue;
      int s = 0;
      for (const auto &[e, p] : si16)
        if (std::hypot(e - j->get_eta(), dphi(p, j->get_phi())) < m_coneR) s = 1;
      const double pt = j->get_pt();
      h16_preSel->Fill(std::min(pt, 39.99), status, s, m_w);
      h16_preMbdZ->Fill(std::isfinite(zM) ? std::clamp(zM, -247.5, 249.9) : -249.0, pt < 15 ? 0 : (pt < 20 ? 1 : (pt < 30 ? 2 : 3)), s, m_w);
    }
  };
  h_evtCutflow->Fill(0.0, m_w);
  gemStep(0);
  const MbdVertex *mbdvtx = nullptr;
  for (const auto &[mkey, mvtx] : *mbdVtxMap)
  {
    if (mvtx && mvtx->get_beam_crossing() == 0 && std::isfinite(mvtx->get_z()))
    {
      mbdvtx = mvtx;
      break;
    }
  }
  if (!mbdvtx || std::abs(mbdvtx->get_z()) > m_mbdZCut)
  {
    pre16(mbdvtx ? 1 : 0, mbdvtx ? mbdvtx->get_z() : NAN);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  h_evtCutflow->Fill(1.0, m_w);
  gemStep(1);

  // ---------------- crossing-0 track vertices: merge those closer than m_vtxMergeDz in z, then choose
  struct VtxGroup
  {
    double x{0};
    double y{0};
    double z{0};
    double w{0};
    unsigned int ntrk{0};
    std::vector<unsigned int> ids;  // SvtxVertex ids merged into this one
    double get_x() const { return x; }
    double get_y() const { return y; }
    double get_z() const { return z; }
    unsigned int size_tracks() const { return ntrk; }
  };
  std::vector<const SvtxVertex *> raw0;
  for (const auto &[vkey, vtx] : *vertexmap)
  {
    if (vtx && vtx->get_beam_crossing() == 0 && std::isfinite(vtx->get_z())) raw0.push_back(vtx);
  }
  const int nXing0 = raw0.size();
  std::sort(raw0.begin(), raw0.end(), [](const SvtxVertex *a, const SvtxVertex *b) { return a->get_z() < b->get_z(); });
  std::vector<VtxGroup> groups;
  double lastZ = NAN;
  for (const auto *vtx : raw0)
  {
    if (groups.empty() || vtx->get_z() - lastZ >= m_vtxMergeDz) groups.emplace_back();
    lastZ = vtx->get_z();
    auto &g = groups.back();
    const double w = std::max<double>(1.0, vtx->size_tracks());
    g.x += w * vtx->get_x();
    g.y += w * vtx->get_y();
    g.z += w * vtx->get_z();
    g.w += w;
    g.ntrk += vtx->size_tracks();
    g.ids.push_back(vtx->get_id());
  }
  for (auto &g : groups)
  {
    g.x /= g.w;
    g.y /= g.w;
    g.z /= g.w;
  }

  const double zMbd = mbdvtx->get_z();
  int iClosest = -1;
  int i2nd = -1;
  int iMost = -1;
  for (int i = 0; i < (int) groups.size(); i++)
  {
    const double d = std::abs(groups[i].z - zMbd);
    if (iClosest < 0 || d < std::abs(groups[iClosest].z - zMbd))
    {
      i2nd = iClosest;
      iClosest = i;
    }
    else if (i2nd < 0 || d < std::abs(groups[i2nd].z - zMbd))
    {
      i2nd = i;
    }
    if (iMost < 0 || groups[i].ntrk > groups[iMost].ntrk) iMost = i;
  }
  h_vtxGrp_nRaw_nMerged->Fill(nXing0, groups.size(), m_w);
  if (!groups.empty())
  {
    h_vtxGrp_choice->Fill(groups.size() == 1 ? 0.0 : (iClosest == iMost ? 1.0 : 2.0), m_w);
    if (i2nd >= 0) h_vtxGrp_mbdDz_12->Fill(std::abs(groups[iClosest].z - zMbd), std::abs(groups[i2nd].z - zMbd), m_w);
  }
  int iSel = m_vtxChoice == kVtxMostTracks ? iMost : iClosest;
  if (m_vtxChoice == kVtxBusiestNearMbd)  // v13: busiest among the vertices within the MBD match window
  {
    for (int i = 0; i < (int) groups.size(); i++)
      if (std::abs(groups[i].z - zMbd) <= m_vtxMbdMatchDz && groups[i].ntrk > groups[iSel].ntrk) iSel = i;
  }
  if (iSel < 0 || groups[iSel].ntrk == 0)
  {
    pre16(2, zMbd);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  h_vtxSel_mbdDz->Fill(groups[iSel].z - zMbd, m_w);
  if (((m_vtxChoice == kVtxMbdMatch || m_vtxChoice == kVtxBusiestNearMbd) && std::abs(groups[iSel].z - zMbd) > m_vtxMbdMatchDz) || (m_requireSingleVtx && groups.size() != 1))
  {
    pre16(3, zMbd);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int iSub = -1;
  for (int i = 0; i < (int) groups.size(); i++)
  {
    if (i != iSel && (iSub < 0 || groups[i].ntrk > groups[iSub].ntrk)) iSub = i;
  }
  const VtxGroup *pvtx = &groups[iSel];
  const VtxGroup *svtx = iSub >= 0 ? &groups[iSub] : nullptr;
  h_evtCutflow->Fill(2.0, m_w);
  gemStep(2);
  if (!std::isfinite(pvtx->get_z()) || std::abs(pvtx->get_z()) > m_vtxZCut)
  {
    pre16(4, zMbd);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  pre16(5, zMbd);
  h_evtCutflow->Fill(3.0, m_w);
  gemStep(3);

  std::vector<Acts::Vector3> gpos;
  for (const auto &g : groups) gpos.emplace_back(g.x, g.y, g.z);
  const int grpRef[2] = {iSel, iSub};
  const VtxGroup *vtxRef[2] = {pvtx, svtx};
  Acts::Vector3 vpos[2];
  for (int v = 0; v < 2; v++)
  {
    if (vtxRef[v]) vpos[v] = Acts::Vector3(vtxRef[v]->get_x(), vtxRef[v]->get_y(), vtxRef[v]->get_z());
  }
  Acts::Vector3 beamPos(0, 0, pvtx->get_z());
  const float zv = pvtx->get_z();

  // v12: track -> vertex group from the SvtxVertex track lists (SvtxTrack::get_vertex_id() is 0 in ana581)
  std::map<unsigned int, int> trkGrp;
  {
    std::map<unsigned int, int> vidGrp;
    for (int g = 0; g < (int) groups.size(); g++)
      for (const unsigned int id : groups[g].ids) vidGrp[id] = g;
    for (const auto *vtx : raw0)
    {
      const auto itg = vidGrp.find(vtx->get_id());
      if (itg == vidGrp.end()) continue;
      for (auto it = vtx->begin_tracks(); it != vtx->end_tracks(); ++it) trkGrp[*it] = itg->second;
    }
  }
  // v12 vertex diagnostics: nearest other crossing-0 vertex; A = lead (MBD-closest), B = busiest other
  const bool bBusiest = svtx && svtx->size_tracks() > pvtx->size_tracks();
  if (svtx)
  {
    double near = 1e9;
    for (int i = 0; i < (int) groups.size(); i++)
      if (i != iSel && std::abs(groups[i].z - zv) < std::abs(near)) near = zv - groups[i].z;
    h12_vtxNearDz->Fill(std::clamp(near, -9.99, 9.99), m_w);
    const double c = bBusiest ? 1.0 : 0.0;
    h_xVtx_mbdDz->Fill(std::min(std::abs(zv - zMbd), 11.99), std::min(std::abs(svtx->get_z() - zMbd), 11.99), c, m_w);
    h_xVtx_ntrk->Fill(std::min<int>(pvtx->size_tracks(), 60), std::min<int>(svtx->size_tracks(), 60), c, m_w);
    h_xVtx_dz->Fill(std::clamp(svtx->get_z() - zv, -24.99, 24.99), c, m_w);
  }

  // v12 TPC dE/dx inputs: seed clusters and the TPC layer geometry
  TrkrClusterContainer *clusMap = findNode::getClass<TrkrClusterContainer>(topNode, m_clusterNode);
  if (!clusMap) clusMap = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER");
  auto *tpcGeo = findNode::getClass<PHG4TpcGeomContainer>(topNode, "TPCGEOMCONTAINER");
  if ((!clusMap || !tpcGeo) && !m_dedxWarned)
  {
    std::cout << "trackCaloQA: no TPC clusters (" << m_clusterNode << " / TRKR_CLUSTER) or TPCGEOMCONTAINER, no dE/dx" << std::endl;
    m_dedxWarned = true;
  }
  // truncated mean (lowest 70%) of TPC cluster ADC / layer thickness, corrected for the crossing angles (TpcSeedsQA::calc_dedx)
  auto calcDedx = [&](const TrackSeed *ts) -> float
  {
    if (!ts || !clusMap || !tpcGeo) return NAN;
    std::vector<float> v;
    const float qOverR = ts->get_qOverR();
    if (!std::isfinite(qOverR) || qOverR == 0) return NAN;
    const float bc = std::cos(std::atan(ts->get_slope()));
    for (auto it = ts->begin_cluster_keys(); it != ts->end_cluster_keys(); ++it)
    {
      if (TrkrDefs::getTrkrId(*it) != TrkrDefs::tpcId) continue;
      auto *cl = clusMap->findCluster(*it);
      auto *g = tpcGeo->GetLayerCellGeom(TrkrDefs::getLayer(*it));
      if (!cl || !g || g->get_thickness() <= 0) continue;
      float ac = std::cos(g->get_radius() * std::abs(qOverR) / 2);
      if (ac < 0 || ac > 4) ac = 4;
      v.push_back(cl->getAdc() / g->get_thickness() * ac * ((bc < 0 || bc > 4) ? 4 : bc));
    }
    if (v.size() < 20) return NAN;
    std::sort(v.begin(), v.end());
    const int n = v.size() * 0.7;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += v[i];
    return n > 0 ? sum / n : NAN;
  };

  // ---------------- tracks with their cut levels
  struct TrkExtra
  {
    unsigned int key{0};
    short int xing{0};
    int nMvtx{0};
    int nIntt{0};
    int nTpc{0};
    int nTpot{0};
    float chi2{0};
    float quality{0};
    float dcaXY{0};
    float dcaZ{0};
    float dcaXY0{0};
    float dcaXY1{NAN};  // to the sub-lead (busiest other) vertex, crossing-0 tracks in its list
    float dcaZ1{NAN};
    // v12
    int seedType{-1};   // 0 TPC+Si, 1 TPC only, 2 Si only
    float ptTpc{NAN};
    float ptSi{NAN};
    float qptTpc{NAN};  // seed charge / seed pT
    float qptSi{NAN};
    float dedx{NAN};
    // v18
    int pass18{0};             // crossing-0 tracks: bit 0 crossing 0, bits 1-6 pass lead vtx, DCA, n_INTT, n_MVTX, n_TPC, quality (each on its own)
    bool hasSi{false};
    short int siX{SHRT_MAX};   // Si seed own crossing
    short int tpcX{SHRT_MAX};  // TPC seed crossing
    int siNIntt{0}, siNMvtx{0};
    // v19
    unsigned int tpcId{UINT_MAX}, siId{UINT_MAX};
  };
  std::vector<Cand> cands[kNObj];
  std::vector<TrkExtra> trkX;
  for (const auto &[key, track] : *trackmap)
  {
    if (!track) continue;
    const double px = track->get_px();
    const double py = track->get_py();
    const double pz = track->get_pz();
    const double tpt = std::hypot(px, py);
    if (!std::isfinite(tpt) || tpt <= 0) continue;
    Cand cd;
    cd.pt = tpt;
    cd.eta = std::asinh(pz / tpt);
    cd.phi = std::atan2(py, px);
    cd.charge = track->get_charge();
    TrkExtra ex;
    ex.key = key;
    ex.xing = track->get_crossing();
    cd.xing = ex.xing;
    countClusters(track, ex.nMvtx, ex.nIntt, ex.nTpc, ex.nTpot);
    ex.chi2 = track->get_ndf() > 0 ? track->get_chisq() / track->get_ndf() : 999;
    ex.quality = track->get_quality();
    {
      // v12: seeds of the track by their stored indices (the seed pointers are not restored from the DST)
      const unsigned int tid = track->get_tpc_seed_id(), sid = track->get_silicon_seed_id();
      ex.tpcId = tid;
      ex.siId = sid;
      const TrackSeed *ts = tpcSeeds && tid < tpcSeeds->size() ? tpcSeeds->get(tid) : nullptr;
      const TrackSeed *ss = siSeeds && sid < siSeeds->size() ? siSeeds->get(sid) : nullptr;
      if (!ts) ts = track->get_tpc_seed();
      if (!ss) ss = track->get_silicon_seed();
      ex.seedType = ts && ss ? 0 : (ts ? 1 : (ss ? 2 : -1));
      if (ts && ts->get_pt() > 0)
      {
        ex.ptTpc = ts->get_pt();
        ex.qptTpc = ts->get_charge() / ex.ptTpc;
      }
      if (ss && ss->get_pt() > 0)
      {
        ex.ptSi = ss->get_pt();
        ex.qptSi = ss->get_charge() / ex.ptSi;
      }
      ex.dedx = calcDedx(ts);
      // v18: Si seed crossing and clusters, TPC seed crossing
      if (ss)
      {
        ex.hasSi = true;
        ex.siX = ss->get_crossing();
        for (auto ck = ss->begin_cluster_keys(); ck != ss->end_cluster_keys(); ++ck)
        {
          const auto id = TrkrDefs::getTrkrId(*ck);
          if (id == TrkrDefs::inttId) ex.siNIntt++;
          if (id == TrkrDefs::mvtxId) ex.siNMvtx++;
        }
      }
      if (ts) ex.tpcX = ts->get_crossing();
    }

    // levels from the vertex requirement on, with vertex v as the reference
    auto chainFrom = [&](int v, bool &dcaSet) -> int
    {
      int lvl = kLvlLeadVtx;
      auto dca = TrackAnalysisUtils::get_dca(track, vpos[v]);
      if (v == 0)
      {
        ex.dcaXY = dca.first.first;
        ex.dcaZ = dca.second.first;
        dcaSet = true;
      }
      if (std::abs(dca.first.first) > m_dcaXYCut || std::abs(dca.second.first) > m_dcaZCut) return lvl;
      lvl = kLvlDCA;
      if (ex.nIntt < m_minInttHits) return lvl;
      lvl = kLvlNIntt;
      if (ex.nMvtx < m_minMvtxHits) return lvl;
      lvl = kLvlNMvtx;
      if (ex.nTpc < m_minTPCHits) return lvl;
      lvl = kLvlNTPC;
      if (!(ex.quality < m_qualityCut)) return lvl;  // NaN quality fails
      return kLvlQuality;
    };
    bool dcaSet = false;
    cd.level = kLvlAll;
    if (ex.xing == 0)
    {
      cd.level = kLvlXing0;
      // the merged vertex this track belongs to: by vertex id, and by smallest |DCA_z| within m_vtxAssocDz
      int grpById = -1;
      int grpByDca = -1;
      float bestDz = std::numeric_limits<float>::max();
      if (!m_vidCache && !m_vidWarned)
      {
        std::cout << "trackCaloQA: no TrackVertexIdCache set, using SvtxTrack::get_vertex_id(), which GlobalVertexReco"
                  << " overwrites (h_trkAssoc_id_dca and kAssocId are then wrong)" << std::endl;
        m_vidWarned = true;
      }
      const unsigned int tvid = m_vidCache ? m_vidCache->get(key) : track->get_vertex_id();
      for (int g = 0; g < (int) groups.size(); g++)
      {
        if (std::find(groups[g].ids.begin(), groups[g].ids.end(), tvid) != groups[g].ids.end()) grpById = g;
        const float dz = std::abs(TrackAnalysisUtils::get_dca(track, gpos[g]).second.first);
        if (dz < bestDz)
        {
          bestDz = dz;
          grpByDca = g;
        }
      }
      if (!(bestDz < m_vtxAssocDz)) grpByDca = -1;
      h_trkAssoc_id_dca->Fill(grpById == iSel ? 1.0 : 0.0, grpByDca == iSel ? 1.0 : 0.0, m_w);
      const auto itl = trkGrp.find(key);
      const int grpByList = itl == trkGrp.end() ? -1 : itl->second;
      // tracks that pass every cut by DCA to the lead vertex: are they in its list?
      if (std::abs(TrackAnalysisUtils::get_dca(track, vpos[0]).second.first) < m_dcaZCut)
      {
        bool dummy = false;
        if (chainFrom(0, dummy) == kLvlQuality)
        {
          h12_assoc->Fill(grpByList == iSel ? 1.0 : 0.0, 0.0, m_w);
          if (grpByList != iSel) h12_assocMiss->Fill(std::min(ex.nMvtx, 7), std::min(ex.nIntt, 5), m_w);
        }
      }
      const int myGrp = m_vtxAssoc == kAssocId ? grpById : (m_vtxAssoc == kAssocList ? grpByList : grpByDca);
      if (svtx && myGrp == iSub)
      {
        const auto d1 = TrackAnalysisUtils::get_dca(track, vpos[1]);
        ex.dcaXY1 = d1.first.first;
        ex.dcaZ1 = d1.second.first;
      }
      for (int v = 0; v < 2; v++)
      {
        if (!vtxRef[v] || myGrp != grpRef[v]) continue;
        cd.vtxLevel[v] = chainFrom(v, dcaSet);
      }
      cd.level = std::max(cd.level, cd.vtxLevel[0]);
      if (!dcaSet)
      {
        auto dca = TrackAnalysisUtils::get_dca(track, vpos[0]);
        ex.dcaXY = dca.first.first;
        ex.dcaZ = dca.second.first;
      }
      ex.dcaXY0 = TrackAnalysisUtils::get_dca(track, beamPos).first.first;
      // v18: each cut on its own (lead vertex, DCA to the lead vertex, n_INTT, n_MVTX, n_TPC, quality)
      ex.pass18 = 1;
      if (vtxRef[0] && myGrp == grpRef[0]) ex.pass18 |= 1 << 1;
      if (std::abs(ex.dcaXY) <= m_dcaXYCut && std::abs(ex.dcaZ) <= m_dcaZCut) ex.pass18 |= 1 << 2;
      if (ex.nIntt >= m_minInttHits) ex.pass18 |= 1 << 3;
      if (ex.nMvtx >= m_minMvtxHits) ex.pass18 |= 1 << 4;
      if (ex.nTpc >= m_minTPCHits) ex.pass18 |= 1 << 5;
      if (ex.quality < m_qualityCut) ex.pass18 |= 1 << 6;
    }
    cands[kTrk].push_back(cd);
    trkX.push_back(ex);
  }

  // ---------------- seeds
  std::vector<int> tpcMatchStat;  // per TPC seed in cands[kTpc] order
  std::vector<float> tpcZ0;       // v16: z0 of the same TPC seeds (crossing 0 assumed)
  std::vector<SiP17> tpcSiP;      // v17: first crossing-0 Si partner of the same TPC seeds
  // one record per TPC-Si pair, filled into h_pairXingCat once the calo jets are known
  struct PairRec
  {
    float pt{0};
    float eta{0};
    float phi{0};
    int cat{4};
  };
  std::vector<PairRec> pairRecs;
  std::vector<Probe19> probes19;  // v19 probe seeds
  int nSiX19[3] = {0, 0, 0};       // v19: Si seeds per event by own crossing (0, non-zero, unset)
  if (haveSeeds)
  {
    // silicon candidates of each TPC seed: one entry per TPC-Si pair in SvtxTrackSeedContainer,
    // with the pair crossing chosen by the matching and its geometric (z-mismatch) estimate
    struct PairCand
    {
      unsigned int siIdx{0};
      short int xing{SHRT_MAX};
      short int est{SHRT_MAX};
    };
    std::map<unsigned int, std::vector<PairCand>> candOf;
    for (const auto *seed : *svtxSeeds)
    {
      if (!seed) continue;
      const unsigned int siIdx = seed->get_silicon_seed_index();
      if (siIdx == UINT_MAX) continue;
      candOf[seed->get_tpc_seed_index()].push_back({siIdx, seed->get_crossing(), seed->get_crossing_estimate()});
    }
    auto inVtxZ = [&](float z, int v) { return vtxRef[v] && std::isfinite(z) && std::abs(z - vpos[v].z()) < m_seedDzCut; };

    for (unsigned int tpcIdx = 0; tpcIdx < tpcSeeds->size(); tpcIdx++)
    {
      const auto *seed = tpcSeeds->get(tpcIdx);
      if (!seed) continue;
      Cand cd;
      cd.pt = seed->get_pt();
      cd.eta = seed->get_eta();
      cd.phi = seed->get_phi();
      cd.charge = seed->get_charge();
      if (!std::isfinite(cd.pt) || !std::isfinite(cd.eta) || !std::isfinite(cd.phi)) continue;
      const float zTpc = TrackSeedHelper::get_z(seed);
      const short int tpcX = seed->get_crossing();

      bool anyXing0 = false;
      SiP17 sp17;
      bool matchInVtx[2] = {false, false};
      short int matchX = SHRT_MAX;  // matched seed: a crossing-0 pair if any, else the first pair
      // closest-in-z candidate
      bool haveBest = false;
      float bestAbsDz = std::numeric_limits<float>::max();
      short int bestX = SHRT_MAX;
      float bestZSi = NAN;
      const auto it = candOf.find(tpcIdx);
      const int nCand = it == candOf.end() ? 0 : it->second.size();
      if (nCand > 0)
      {
        for (const auto &pc : it->second)
        {
          const auto *si = siSeeds->get(pc.siIdx);
          if (!si) continue;
          h_candDEta_pt->Fill(cd.pt, cd.eta - si->get_eta(), m_w);
          h_candDPhi_pt->Fill(cd.pt, dphi(cd.phi, si->get_phi()), m_w);
          h12_candDPhi->Fill(cd.pt, std::clamp(dphi(cd.phi, si->get_phi()), -0.1999, 0.1999), cd.charge > 0 ? 1 : 0, m_w);
          const float zSi = TrackSeedHelper::get_z(si);
          const bool zOk = std::isfinite(zSi) && std::isfinite(zTpc);
          if (zOk)
          {
            const double nc = std::min(nCand, 20);
            h_candDZ_nCand->Fill(nc, zTpc - zSi, 0.0, m_w);
            if (pc.xing == 0) h_candDZ_nCand->Fill(nc, zTpc - zSi, 1.0, m_w);
            if (std::abs(zTpc - zSi) < bestAbsDz)
            {
              haveBest = true;
              bestAbsDz = std::abs(zTpc - zSi);
              bestX = pc.xing;
              bestZSi = zSi;
            }
          }
          // how the pair crossing was decided
          const short int siX = si->get_crossing();
          int cat = 4;
          if (pc.xing == SHRT_MAX)
            cat = 3;
          else if (pc.xing == siX && siX == tpcX)
            cat = 0;
          else if (pc.xing == siX)
            cat = 1;
          else if (pc.xing == tpcX)
            cat = 2;
          pairRecs.push_back({cd.pt, cd.eta, cd.phi, cat});
          h_pairXing_siTpc->Fill(xingBin(siX), xingBin(tpcX), m_w);
          if (pc.xing != SHRT_MAX && pc.est != SHRT_MAX) h_pairXing_estDiff->Fill(cd.pt, std::clamp(pc.xing - pc.est, -50, 50), m_w);
          if (matchX == SHRT_MAX) matchX = pc.xing;

          if (pc.xing != 0) continue;
          anyXing0 = true;
          if (!sp17.has)
          {
            sp17.has = true;
            sp17.ownX = si->get_crossing();
            for (auto ck = si->begin_cluster_keys(); ck != si->end_cluster_keys(); ++ck)
            {
              const auto id = TrkrDefs::getTrkrId(*ck);
              if (id == TrkrDefs::inttId) sp17.nIntt++;
              if (id == TrkrDefs::mvtxId) sp17.nMvtx++;
            }
            sp17.pt = si->get_pt();
            sp17.eta = si->get_eta();
            sp17.phi = si->get_phi();
          }
          matchX = 0;
          if (zOk) h_candDZ_pt->Fill(cd.pt, zTpc - zSi, m_w);
          for (int v = 0; v < 2; v++) matchInVtx[v] = matchInVtx[v] || inVtxZ(zSi, v);
        }
      }
      h_tpcNCand_pt->Fill(cd.pt, nCand, m_w);
      {
        std::set<unsigned int> distinctSi;
        if (nCand > 0)
        {
          for (const auto &pc : it->second) distinctSi.insert(pc.siIdx);
        }
        h_tpcNCandUnique_pt->Fill(cd.pt, distinctSi.size(), m_w);
        if (nCand > 0) h_tpcNCand_rawUnique->Fill(std::min(nCand, 20), std::min<int>(distinctSi.size(), 20), m_w);
      }
      tpcMatchStat.push_back(nCand == 0 ? 0 : (anyXing0 ? 2 : 1));
      // v19 probe seed: pT > 0.5, |eta| < 1.1, >= 20 TPC clusters, |z0 - z_lead| < 2 cm, DCA_xy to the lead vertex < 1 cm
      if (vtxRef[0] && cd.pt > 0.5 && std::abs(cd.eta) < 1.1 && seed->size_cluster_keys() >= 20 && std::isfinite(zTpc) &&
          std::abs(zTpc - vpos[0].z()) < 2)
      {
        const float xs = TrackSeedHelper::get_x(seed), ys = TrackSeedHelper::get_y(seed);
        if (std::isfinite(xs) && std::isfinite(ys) && std::hypot(xs - vpos[0].x(), ys - vpos[0].y()) < 1)
        {
          Probe19 pr;
          pr.tpcIdx = tpcIdx;
          pr.pt = cd.pt;
          pr.eta = cd.eta;
          pr.phi = cd.phi;
          pr.z0 = zTpc;
          pr.q = cd.charge;
          pr.anyX0 = anyXing0;
          if (nCand > 0)
          {
            std::set<unsigned int> ds;
            for (const auto &pc : it->second)
            {
              ds.insert(pc.siIdx);
              pr.nCandX[pc.xing == 0 ? 0 : (pc.xing == SHRT_MAX ? 2 : 1)]++;
            }
            pr.si.assign(ds.begin(), ds.end());
          }
          probes19.push_back(pr);
        }
      }
      tpcZ0.push_back(zTpc);
      tpcSiP.push_back(sp17);

      // TPC seed: crossing 0 = its own crossing, or a crossing-0 Si candidate; vertex by its own z
      const bool tpcXing0 = tpcX == 0 || anyXing0;
      cd.xing = tpcX;
      cd.level = tpcXing0 ? (inVtxZ(zTpc, 0) ? 2 : 1) : 0;
      for (int v = 0; v < 2; v++) cd.vtxLevel[v] = (tpcXing0 && inVtxZ(zTpc, v)) ? 2 : -1;
      cands[kTpc].push_back(cd);

      // matched seed, one per TPC seed with at least one Si candidate; vertex by the Si z
      if (nCand > 0)
      {
        Cand cm = cd;
        cm.xing = matchX;
        cm.level = anyXing0 ? (matchInVtx[0] ? 2 : 1) : 0;
        for (int v = 0; v < 2; v++) cm.vtxLevel[v] = matchInVtx[v] ? 2 : -1;
        cands[kMatch].push_back(cm);
      }
      // closest-dz matched seed: only the candidate closest in z, with that pair's crossing
      if (haveBest)
      {
        Cand cb = cd;
        cb.xing = bestX;
        const bool bx0 = bestX == 0;
        cb.level = bx0 ? (inVtxZ(bestZSi, 0) ? 2 : 1) : 0;
        for (int v = 0; v < 2; v++) cb.vtxLevel[v] = (bx0 && inVtxZ(bestZSi, v)) ? 2 : -1;
        cands[kMatchBest].push_back(cb);
      }
    }

    // v19: fitted track of each probe seed (by the track's TPC seed index; the highest cut level if several), stage reached
    {
      std::map<unsigned int, int> trkOfTpc;
      for (int k = 0; k < (int) trkX.size() && k < (int) cands[kTrk].size(); k++)
      {
        const unsigned int t = trkX[k].tpcId;
        if (t == UINT_MAX) continue;
        auto f = trkOfTpc.find(t);
        if (f == trkOfTpc.end() || cands[kTrk][k].level > cands[kTrk][f->second].level) trkOfTpc[t] = k;
      }
      for (auto &pr : probes19)
      {
        const auto f = trkOfTpc.find(pr.tpcIdx);
        if (f != trkOfTpc.end())
        {
          pr.trk = f->second;
          pr.trkSi = trkX[pr.trk].siId;
        }
        int st = 0;
        if (!pr.si.empty())
        {
          st = 1;
          if (pr.trk >= 0)
          {
            st = 2;
            const int L = cands[kTrk][pr.trk].level;
            if (L >= kLvlDCA) st = 3;
            if (L >= kLvlNTPC) st = 4;
            if (L >= kLvlQuality) st = 5;
          }
        }
        pr.stage = st;
      }
      for (const auto *seed : *siSeeds)
      {
        if (!seed) continue;
        const short int x = seed->get_crossing();
        nSiX19[x == 0 ? 0 : (x == SHRT_MAX ? 2 : 1)]++;
      }
    }
    for (unsigned int siIdx = 0; siIdx < siSeeds->size(); siIdx++)
    {
      const auto *seed = siSeeds->get(siIdx);
      if (!seed) continue;
      Cand cd;
      cd.pt = seed->get_pt();
      cd.eta = seed->get_eta();
      cd.phi = seed->get_phi();
      cd.charge = seed->get_charge();
      if (!std::isfinite(cd.pt) || !std::isfinite(cd.eta) || !std::isfinite(cd.phi)) continue;
      const float zSi = TrackSeedHelper::get_z(seed);
      cd.xing = seed->get_crossing();
      const bool x0 = cd.xing == 0;
      // where the Si crossing comes from: INTT timing, so look at it vs the INTT / MVTX clusters
      int nIn = 0;
      int nMv = 0;
      for (auto ck = seed->begin_cluster_keys(); ck != seed->end_cluster_keys(); ++ck)
      {
        const auto id = TrkrDefs::getTrkrId(*ck);
        if (id == TrkrDefs::inttId) nIn++;
        if (id == TrkrDefs::mvtxId) nMv++;
      }
      h_siXing_nIntt->Fill(xingBin(cd.xing), std::min(nIn, 5), m_w);
      h_siXingStat_nIntt_nMvtx->Fill(x0 ? 0 : (cd.xing == SHRT_MAX ? 2 : 1), std::min(nIn, 5), std::min(nMv, 5), m_w);
      {
        const int xc = x0 ? 0 : (cd.xing == SHRT_MAX ? 2 : 1);
        h20_siSeed->Fill(std::min(nMv, 4), std::min(nIn, 3), xc, m_w);
        h20_siSeedPtZ->Fill(std::min<double>(cd.pt, 4.999), std::isfinite(zSi) ? std::clamp<double>(zSi, -29.99, 29.99) : 29.99, xc, m_w);
      }
      cd.level = x0 ? (inVtxZ(zSi, 0) ? 2 : 1) : 0;
      for (int v = 0; v < 2; v++) cd.vtxLevel[v] = (x0 && inVtxZ(zSi, v)) ? 2 : -1;
      cands[kSi].push_back(cd);
    }
  }

  // =====================================================================================
  // efficiency and track origin: vertex-selected events with truth
  std::vector<int> trkOrigin(cands[kTrk].size(), -1);
  std::vector<int> kin20T, kin20N, oo20T;  // v20: per track, tCharged index of the closest kinematic match, matches in the box, one-to-one
  std::vector<int> kin19, oo19;  // v19: per truth charged particle, cut level of the matched track (many-to-one kinematic / one-to-one)
  if (truthinfo)
  {
    std::map<int, int> tIndex;
    for (int i = 0; i < (int) tCharged.size(); i++) tIndex[tCharged[i].id] = i;
    const int nT = tCharged.size();
    // highest level reached and objects matched, per truth particle: [obj][particle][level]
    std::vector<int> found[kNObj];
    std::vector<std::vector<int>> nMatched[kNObj];
    for (int o = 0; o < kNObj; o++)
    {
      found[o].assign(nT, -1);
      nMatched[o].assign(nT, std::vector<int>(kNLvl, 0));
    }
    auto credit = [&](int o, int ti, int lvl)
    {
      found[o][ti] = std::max(found[o][ti], lvl);
      for (int L = 0; L <= std::min(lvl, kNLvl - 1); L++) nMatched[o][ti][L]++;
    };

    // tracks: truth association from SvtxPHG4ParticleMap when present, origin of every track
    for (int k = 0; k < (int) cands[kTrk].size(); k++)
    {
      int best = INT_MIN;
      if (trk2truth)
      {
        auto it = trk2truth->find(trkX[k].key);
        if (it != trk2truth->end() && !it->second.empty() && !it->second.rbegin()->second.empty()) best = *it->second.rbegin()->second.begin();
      }
      if (best == INT_MIN)
      {
        trkOrigin[k] = trk2truth ? 3 : -1;
        continue;
      }
      const PHG4Particle *p = truthinfo->GetParticle(best);
      trkOrigin[k] = !p ? 2 : (truthinfo->is_primary(p) ? 0 : 1);
      if (auto ti = tIndex.find(best); ti != tIndex.end()) credit(kTrk, ti->second, cands[kTrk][k].level);
    }
    // seeds (and tracks without the truth map): kinematic match. TPC-only seeds have no z0
    // constraint, so their eta is off by up to ~0.07 at large |eta| and phi by a few 0.01 at
    // low pT; silicon seed angles are precise but their pT is not
    auto kinMatch = [&](int o)
    {
      const bool tpcLike = o == kTpc || o == kMatch || o == kMatchBest;  // TPC-seed kinematics
      const double maxDEta = tpcLike ? 0.1 : 0.01;
      const double maxDPhi = tpcLike ? 0.05 : 0.02;
      const double maxDPt = o == kSi ? 1e9 : 0.2;
      for (int ti = 0; ti < nT; ti++)
      {
        const auto &tp = tCharged[ti];
        for (const auto &cd : cands[o])
        {
          if (std::abs(cd.eta - tp.eta) > maxDEta) continue;
          if (std::abs(dphi(cd.phi, tp.phi)) > maxDPhi) continue;
          if (std::abs(cd.pt / tp.pt - 1) > maxDPt) continue;
          credit(o, ti, cd.level);
        }
      }
    };
    if (!trk2truth) kinMatch(kTrk);
    if (haveSeeds)
    {
      kinMatch(kTpc);
      kinMatch(kSi);
      kinMatch(kMatch);
      kinMatch(kMatchBest);
    }
    // v19: one-to-one kinematic matching (same box as kinMatch for tracks; smallest normalised distance first),
    // so two close truth particles cannot both be credited with one track
    kin19 = found[kTrk];
    oo19.assign(nT, -1);
    {
      struct M19
      {
        float d;
        int t, k;
      };
      std::vector<M19> ms;
      for (int ti = 0; ti < nT; ti++)
      {
        const auto &tp = tCharged[ti];
        for (int k = 0; k < (int) cands[kTrk].size(); k++)
        {
          const auto &cd = cands[kTrk][k];
          const double de = cd.eta - tp.eta, dp = dphi(cd.phi, tp.phi), dr = cd.pt / tp.pt - 1;
          if (std::abs(de) > 0.01 || std::abs(dp) > 0.02 || std::abs(dr) > 0.2) continue;
          ms.push_back({(float) (de * de / 1e-4 + dp * dp / 4e-4 + dr * dr / 0.04), ti, k});
        }
      }
      std::sort(ms.begin(), ms.end(), [](const M19 &a, const M19 &b) { return a.d < b.d; });
      std::vector<char> usedK(cands[kTrk].size(), 0);
      kin20T.assign(cands[kTrk].size(), -1);
      kin20N.assign(cands[kTrk].size(), 0);
      oo20T.assign(cands[kTrk].size(), -1);
      for (const auto &m : ms)
      {
        kin20N[m.k]++;
        if (kin20T[m.k] < 0) kin20T[m.k] = m.t;  // ms is sorted by distance: the first is the closest
      }
      for (const auto &m : ms)
      {
        if (oo19[m.t] >= 0 || usedK[m.k]) continue;
        usedK[m.k] = 1;
        oo19[m.t] = cands[kTrk][m.k].level;
        oo20T[m.k] = m.t;
      }
    }

    for (int ti = 0; ti < nT; ti++)
    {
      const auto &tp = tCharged[ti];
      double dRj = 1.999;
      for (const auto &j : tJets) dRj = std::min(dRj, std::hypot(tp.eta - j.eta, dphi(tp.phi, j.phi)));
      const double var[kNEffVar] = {tp.pt, tp.eta, tp.phi, tVtxZ, std::min(dRj, 1.999)};
      const bool inJet = dRj < m_coneR;
      {
        // v12: efficiency vs the distance to the nearest other charged primary (two-track separation)
        double nn = 0.2499;
        for (int tk = 0; tk < nT; tk++)
          if (tk != ti) nn = std::min(nn, std::hypot(tCharged[tk].eta - tp.eta, dphi(tCharged[tk].phi, tp.phi)));
        h12_effNN->Fill(nn, tp.pt, inJet ? 1.0 : 0.0, m_w);
        if (found[kTrk][ti] >= kLvlQuality) h12_effNN->Fill(nn, tp.pt, 2.0 + (inJet ? 1.0 : 0.0), m_w);
      }
      for (int k = 0; k < kNEffVar; k++)
      {
        h_effDen[k]->Fill(var[k], 0.0, m_w);
        if (inJet) h_effDen[k]->Fill(var[k], 1.0, m_w);
      }
      for (int o = 0; o < kNObj; o++)
      {
        if (o != kTrk && !haveSeeds) continue;
        for (int L = 0; L <= std::min(found[o][ti], kNLvl - 1); L++)
        {
          for (int k = 0; k < kNEffVar; k++)
          {
            h_effNum[o][k]->Fill(var[k], 0.0, (double) L, m_w);
            if (inJet) h_effNum[o][k]->Fill(var[k], 1.0, (double) L, m_w);
          }
        }
        for (int L = 0; L < nLevels(o); L++) h_dupl[o]->Fill(tp.pt, (double) std::min(nMatched[o][ti][L], 5), (double) L, m_w);
      }
    }

    h_vtxDZ_truth->Fill(tVtxZ, zv - tVtxZ, m_w);
    h_vtxDX_truth->Fill(pvtx->get_x() - tVtxX, m_w);
    h_vtxDY_truth->Fill(pvtx->get_y() - tVtxY, m_w);
  }

  // =====================================================================================
  // calo jets
  std::vector<JetAxis> cJets;
  // jet time and OHCal fraction as FastJetAlgoSub stores them on the raw jets; JetCalib makes one
  // calibrated jet per raw jet in order and sets its id to the raw-jet index, but copies neither
  auto *rawJets = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
  prepV15(topNode);
  if (m_leadOhCutMode > 0 && !m_v15Ok)
  {
    std::cout << "trackCaloQA: setLeadOh3x3Cut needs " << m_towerPrefix << "_CEMC_RETOWER / _HCALIN / _HCALOUT. Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  // tower method (TimingCut / jetTimingCalib): constituent tower energies of the raw jet over the raw jet E
  TowerInfoContainer *towOH = nullptr, *towIH = nullptr, *towEM = nullptr;
  if (m_jetFracFromTowers)
  {
    towOH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
    towIH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
    towEM = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER");
    if (!towOH || !towIH || !towEM)
    {
      std::cout << "trackCaloQA: setJetFracFromTowers(true) needs TOWERINFO_CALIB_HCALOUT / _HCALIN / _CEMC_RETOWER. Aborting" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }
  // v13: calibrated pT per raw-jet index from the cross-check node (sim: data JES), else from the selection node
  std::map<unsigned int, float> calPt;
  if (!m_calJetNode.empty())
  {
    if (auto *cj = findNode::getClass<JetContainer>(topNode, m_calJetNode))
    {
      for (auto *j : *cj)
        if (j) calPt[j->get_id()] = j->get_pt();
    }
    else if (!m_calWarned)
    {
      std::cout << "trackCaloQA: no " << m_calJetNode << " node, calibrated pT from " << m_jetNodeName << std::endl;
      m_calWarned = true;
    }
  }
  for (auto *jet : *jets)
  {
    if (!jet) continue;
    Jet *raw = rawJets && jet->get_id() < rawJets->size() ? rawJets->get_jet(jet->get_id()) : nullptr;
    if (m_selectRaw && !raw) continue;
    const float selPt = m_selectRaw ? raw->get_pt() : jet->get_pt();
    if (!(selPt >= m_jetPtMin && std::abs(jet->get_eta()) <= m_jetEtaMax)) continue;
    JetAxis ja{selPt, jet->get_eta(), jet->get_phi()};
    {
      const auto itc = calPt.find(jet->get_id());
      ja.ptCal = itc != calPt.end() ? itc->second : jet->get_pt();
    }
    if (raw) ja.rawId = jet->get_id();
    if (raw)
    {
      if (raw->size_properties() > Jet::PROPERTY::prop_t) ja.t = raw->get_property(Jet::PROPERTY::prop_t);
      if (!m_jetFracFromTowers)
      {
        ja.ohFrac = raw->get_ohcal_frac();
        ja.emFrac = raw->get_emcal_frac();
      }
      else
      {
        double eOH = 0, eIH = 0, eEM = 0;
        for (const auto &comp : raw->get_comp_vec())
        {
          if (comp.first == Jet::HCALOUT_TOWER || comp.first == Jet::HCALOUT_TOWERINFO)  // 7 or 27, as TimingCut
          {
            if (auto *tw = towOH->get_tower_at_channel(comp.second)) eOH += tw->get_energy();
          }
          else if (comp.first == Jet::HCALIN_TOWERINFO)
          {
            if (auto *tw = towIH->get_tower_at_channel(comp.second)) eIH += tw->get_energy();
          }
          else if (comp.first == Jet::CEMC_TOWERINFO_RETOWER)
          {
            if (auto *tw = towEM->get_tower_at_channel(comp.second)) eEM += tw->get_energy();
          }
        }
        const double e = raw->get_e();
        if (e != 0)
        {
          ja.ohFrac = eOH / e;
          ja.ihFrac = eIH / e;
          ja.emFrac = eEM / e;
        }
      }
    }
    const bool ihCutOn = m_jetIhFracMax >= 0;
    const bool cutOn = m_jetOhFracMin >= 0 || m_jetOhFracMax >= 0 || ihCutOn || m_jetEmFracMin >= 0 || m_jetEmFracMax >= 0;
    bool pass = true;
    if (cutOn)
    {
      pass = std::isfinite(ja.ohFrac) && std::isfinite(ja.emFrac) && (!ihCutOn || std::isfinite(ja.ihFrac));
      if (pass && m_jetOhFracMin >= 0 && !(ja.ohFrac > m_jetOhFracMin)) pass = false;
      if (pass && m_jetOhFracMax >= 0 && !(ja.ohFrac < m_jetOhFracMax)) pass = false;
      if (pass && ihCutOn && !(ja.ihFrac < m_jetIhFracMax)) pass = false;
      if (pass && m_jetEmFracMin >= 0 && !(ja.emFrac > m_jetEmFracMin)) pass = false;
      if (pass && m_jetEmFracMax >= 0 && !(ja.emFrac < m_jetEmFracMax)) pass = false;
    }
    if (h_jetFrac && std::isfinite(ja.ohFrac) && std::isfinite(ja.emFrac)) h_jetFrac->Fill(ja.ohFrac, ja.emFrac, pass ? 1 : 0, m_w);
    if (h_jetIhFrac && std::isfinite(ja.ihFrac)) h_jetIhFrac->Fill(std::clamp(ja.ihFrac, -0.049f, 1.049f), ja.pt, pass ? 1 : 0, m_w);
    // v15: OHCal single-tower cut
    if (pass && m_v15Ok && raw)
    {
      const LeadOH L = leadOH(raw);
      const bool fail = L.cal == 2 && m_leadOh3x3Max > 0 && L.frac >= m_leadOh3x3Max;
      const bool keep = m_leadOhCutMode == 0 || (m_leadOhCutMode == 1 ? !fail : fail);
      h15_selFrac->Fill(std::min(selPt, 59.99f), L.cal == 2 ? std::min(L.frac, 1.0) : -0.5, keep ? 1 : 0, m_w);
      if (!keep) pass = false;
    }
    if (pass) cJets.push_back(ja);
  }
  if (m_requireJetSiSeed)
  {
    if (!haveSeeds)
    {
      std::cout << "trackCaloQA: setRequireJetSiSeed(true) needs the seed containers, none found. Aborting" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const double R2 = m_coneR * m_coneR;
    auto noSi = [&](const JetAxis &ja)
    {
      for (const auto &cd : cands[kSi])
      {
        if (cd.level < kLvlXing0 || cd.pt <= kPtCut[1]) continue;
        const double dp = dphi(cd.phi, ja.phi);
        const double de = cd.eta - ja.eta;
        if (dp * dp + de * de < R2) return false;
      }
      return true;
    };
    cJets.erase(std::remove_if(cJets.begin(), cJets.end(), noSi), cJets.end());
  }
  fillV15(topNode, cands[kTrk], zv);  // v15: every raw jet > 4 GeV, also in events without a selected jet
  fillV16Low(topNode, cands[kSi], cands[kTpc], tpcZ0, zv, tAll16);
  if (cJets.empty())
  {
    // v19: events without a selected jet still give the event-wide probe-seed quantities (Si occupancy, candidates,
    // nearest-neighbour efficiency away from jets); MB and pile-up sim rely on these
    std::map<unsigned int, int> siUse;
    for (const auto &x : trkX)
      if (x.siId != UINT_MAX) siUse[x.siId]++;
    fillV19(probes19, std::vector<Jet19>(), zv, siUse, nSiX19);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  std::sort(cJets.begin(), cJets.end(), [](const JetAxis &a, const JetAxis &b) { return a.pt > b.pt; });

  // TimingCut decision for this event, if the module ran
  m_tcFlags = 8;
  if (auto *tcp = findNode::getClass<PdbParameterMap>(topNode, m_timingCutNode))
  {
    std::map<std::string, double> dp;
    std::map<std::string, int> ip;
    for (auto it = tcp->get_dparam_iters().first; it != tcp->get_dparam_iters().second; ++it) dp[it->first] = it->second;
    for (auto it = tcp->get_iparam_iters().first; it != tcp->get_iparam_iters().second; ++it) ip[it->first] = it->second;
    m_tcFlags = (ip["passLeadtCut"] ? 1 : 0) | (ip["passDeltatCut"] ? 2 : 0) | (ip["passMbdDtCut"] ? 4 : 0);
    if (h_tcut_t) h_tcut_t->Fill(std::clamp(dp["maxJett"], -29.99, 29.99), std::clamp(dp["corrMaxJett"], -29.99, 29.99), std::clamp(dp["leadOhFrac"], -0.04, 1.04), m_w);
    if (h_tcut_dtMbd && std::isfinite(dp["corrMaxJett"]) && std::isfinite(dp["mbd_time"]) && dp["mbd_time"] < 9000)
      h_tcut_dtMbd->Fill(cJets.front().pt, dp["corrMaxJett"] - dp["mbd_time"], m_w);
    const bool tcFail = (m_timingCutMode == kTcLeadMbd) ? !(ip["passLeadtCut"] && ip["passMbdDtCut"]) : ip["failAnyTimeCut"] != 0;
    if (m_applyTimingCut && tcFail) return Fun4AllReturnCodes::EVENT_OK;
  }
  else if (m_applyTimingCut)
  {
    std::cout << "trackCaloQA: TimingCut requested but no " << m_timingCutNode << " node. Aborting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  h_evtCutflow->Fill(4.0, m_w);
  gemStep(4);
  const int nJ = cJets.size();
  if (m_gemOk)
  {
    h_gem_run->Fill(recoConsts::instance()->get_IntFlag("RUNNUMBER"), gx, m_w);
    h_gem_nVtx->Fill(gx, std::min<int>(vertexmap->size(), 25), 0.0, m_w);
    h_gem_nVtx->Fill(gx, std::min(nXing0, 25), 1.0, m_w);
    h_gem_nVtx->Fill(gx, std::min<int>(vertexmap->size() - nXing0, 25), 2.0, m_w);
    h_gem_nVtx->Fill(gx, std::min<int>(groups.size(), 25), 3.0, m_w);
    for (const auto &j : cJets) h_gem_jetPt->Fill(gx, j.pt, m_w);
  }

  h_nVtx_all->Fill(vertexmap->size(), m_w);
  h_nVtx_xing0->Fill(nXing0, m_w);
  h_vtxNtrk_lead_sub->Fill(pvtx->size_tracks(), svtx ? svtx->size_tracks() : 0, m_w);
  if (svtx) h_vtx_dz_lead_sub->Fill(pvtx->get_z() - svtx->get_z(), m_w);
  h_vtxZ->Fill(zv, m_w);
  h_vtxXY->Fill(pvtx->get_x(), pvtx->get_y(), m_w);
  h_vtxZ_mbdZ->Fill(zv, mbdvtx->get_z(), m_w);
  const double mbdQ = mbdOut ? mbdOut->get_q(0) + mbdOut->get_q(1) : -1;
  if (mbdOut) h_mbdQsum->Fill(mbdQ, m_w);
  if (mbdOut && m_gemOk) h_gem_mbdQ->Fill(gx, mbdQ, m_w);
  // the vertex the tower jets were actually built with: TowerJetInput stores it on the jet container
  double jetVtxDz = NAN;
  if (auto *rjets = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode))
  {
    const bool has = rjets->has_zvertex() && std::isfinite(rjets->get_vertex_z());
    h_jetVtx_has->Fill(has ? 1.0 : 0.0, m_w);
    if (has)
    {
      jetVtxDz = rjets->get_vertex_z() - zv;
      h_jetVtx_dz->Fill(jetVtxDz, m_w);
      h_jetVtx_dzMbd->Fill(rjets->get_vertex_z() - mbdvtx->get_z(), m_w);
    }
  }
  for (const auto &j : cJets)
  {
    h_nJets->Fill(0.0, m_w);
    h_jetPt->Fill(j.pt, m_w);
    h_jetEtaPhi->Fill(j.eta, j.phi, m_w);
    h_jetEta_vtxZ->Fill(zv, j.eta, m_w);
    h_jetEta_mbdZ->Fill(mbdvtx->get_z(), j.eta, m_w);
  }

  // per-jet counts (the requested numbers), regions, vertices
  std::vector<double> nC[kNObj], sC[kNObj], regC[kNObj];
  for (int o = 0; o < kNObj; o++)
  {
    if (o != kTrk && !haveSeeds) continue;
    const int nL = nLevels(o);
    countCones(cands[o], nL, cJets, nC[o], sC[o], regC[o]);
    for (int c = 0; c < kNPt; c++)
    {
      for (int ij = 0; ij < nJ; ij++)
      {
        for (int L = 0; L < nL; L++)
        {
          for (int r = 0; r < 2; r++)
          {
            const int idx = ((c * 2 + r) * nJ + ij) * nL + L;
            h_nCone[o][c][r]->Fill(cJets[ij].pt, nC[o][idx], L, m_w);
            h_sumPtCone[o][c][r]->Fill(cJets[ij].pt, sC[o][idx], L, m_w);
            if (m_gemOk) h_gem_nCone[o][c][r]->Fill(gx, nC[o][idx], L, m_w);
          }
          h_chFrac[o][c]->Fill(cJets[ij].pt, sC[o][((c * 2) * nJ + ij) * nL + L] / cJets[ij].pt, L, m_w);
        }
      }
      if (c == 1 && (o == kSi || o == kTrk))
      {
        // calo jet time vs the MBD time and the crossing-0 content of the jet
        const double tMbd = mbdOut ? mbdOut->get_t0() : NAN;
        const int Lsel = o == kSi ? (int) kLvlXing0 : (int) kLvlQuality;
        for (int ij = 0; ij < nJ; ij++)
        {
          const double n = nC[o][((c * 2) * nJ + ij) * nL + Lsel];
          const double tj = cJets[ij].t;
          const double dt = std::isfinite(tj) && std::isfinite(tMbd) ? tj - tMbd : -999;
          (o == kSi ? h_tc_nSi : h_tc_nTrk)->Fill(cJets[ij].pt, std::min(n, 30.0), dt, m_w);
          if (m_gemOk)
          {
            (o == kSi ? h_gem_nSiJet : h_gem_nTrkJet)->Fill(gx, cJets[ij].pt, std::min(n, 30.0), m_w);
            if (o == kSi && std::isfinite(cJets[ij].ohFrac)) h_gem_ohFrac->Fill(gx, cJets[ij].ohFrac, n > 0 ? 1 : 0, m_w);
          }
          if (o == kSi)
          {
            h_jetEtaPhi_si->Fill(cJets[ij].eta, cJets[ij].phi, (n > 0 ? 1 : 0) + (cJets[ij].pt >= 20 ? 2 : 0), m_w);
            if (std::isfinite(tj)) h_tc_leadT->Fill(cJets[ij].pt, tj, n > 0 ? 1 : 0, m_w);
            if (dt > -999) h_tc_dtMbd->Fill(cJets[ij].pt, dt, n > 0 ? 1 : 0, m_w);
            // OHCal fraction vs the jet's crossing-0 content and a ~1 GeV track sitting at the jet's OHCal impact point
            const JetAxis &ja = cJets[ij];
            bool bentPos = false;
            bool bentNeg = false;
            for (const auto &cd : cands[kTrk])
            {
              if (cd.level < kLvlXing0 || cd.pt < 0.75 || cd.pt > 2.0 || std::abs(cd.eta - ja.eta) > 0.4) continue;
              const double x = dphi(cd.phi, ja.phi) * cd.pt;
              if (cd.charge > 0 && x > 0.3 && x < 0.65) bentPos = true;
              if (cd.charge < 0 && x < -0.3 && x > -0.65) bentNeg = true;
              if (ja.pt > 15 && ja.pt < 30 && std::isfinite(ja.ohFrac)) h_oh_dphiPt->Fill(std::clamp(x, -0.999, 0.999), ja.ohFrac, cd.charge > 0 ? 1 : 0, m_w);
            }
            const int cls = n <= 0 ? 0 : (bentPos ? 1 : (bentNeg ? 2 : 3));
            if (std::isfinite(ja.ohFrac)) h_oh_cls->Fill(ja.pt, ja.ohFrac, cls, m_w);
            if (ij == 0 && h_tcut_flags) h_tcut_flags->Fill(ja.pt, m_tcFlags, n > 0 ? 1 : 0, m_w);
          }
        }
      }
      for (int L = 0; L < nL; L++)
      {
        for (int g = 0; g < 3; g++) h_nRegion[o][c][g]->Fill(cJets[0].pt, regC[o][(c * 3 + g) * nL + L], L, m_w);
        for (int v = 0; v < 2; v++)
        {
          if (!vtxRef[v]) continue;
          int cnt = 0;
          for (const auto &cd : cands[o])
          {
            if (cd.pt > kPtCut[c] && cd.vtxLevel[v] >= L) cnt++;
          }
          h_nInVtx[o][c][v]->Fill(L, cnt, m_w);
        }
      }
    }

    // wrong-crossing fraction sums, pT > 0.2: per jet x = jet - perp (all), y = x(all) - x(crossing 0)
    for (int ij = 0; ij < nJ; ij++)
    {
      auto N = [&](int r, int L) { return nC[o][((0 * 2 + r) * nJ + ij) * nL + L]; };
      const double x = N(0, 0) - N(1, 0);
      const double y = (N(0, 0) - N(0, 1)) - (N(1, 0) - N(1, 1));
      const double pt = cJets[ij].pt;
      const double w = m_w;
      h_lostSums[o]->Fill(pt, 0.0, w * x);
      h_lostSums[o]->Fill(pt, 1.0, w * y);
      h_lostSums[o]->Fill(pt, 2.0, w * w * x * x);
      h_lostSums[o]->Fill(pt, 3.0, w * w * y * y);
      h_lostSums[o]->Fill(pt, 4.0, w * w * x * y);
      h_lostSums[o]->Fill(pt, 5.0, w);
      if (pt >= 15 && pt < 70)
      {
        const double nv = std::min<int>(vertexmap->size() - nXing0, 25);
        h_lostSumsVtx[o]->Fill(nv, 0.0, w * x);
        h_lostSumsVtx[o]->Fill(nv, 1.0, w * y);
        h_lostSumsVtx[o]->Fill(nv, 2.0, w * w * x * x);
        h_lostSumsVtx[o]->Fill(nv, 3.0, w * w * y * y);
        h_lostSumsVtx[o]->Fill(nv, 4.0, w * w * x * y);
        h_lostSumsVtx[o]->Fill(nv, 5.0, w);
        if (m_gemOk)
        {
          h_gem_lostSums[o]->Fill(gx, 0.0, w * x);
          h_gem_lostSums[o]->Fill(gx, 1.0, w * y);
          h_gem_lostSums[o]->Fill(gx, 2.0, w * w * x * x);
          h_gem_lostSums[o]->Fill(gx, 3.0, w * w * y * y);
          h_gem_lostSums[o]->Fill(gx, 4.0, w * w * x * y);
          h_gem_lostSums[o]->Fill(gx, 5.0, w);
        }
      }
    }
    for (const auto &cd : cands[o])
    {
      if (cd.pt > kPtCut[0]) h_xingAll[o]->Fill(xingBin(cd.xing), m_w);
    }

    // crossing of objects pT > 0.2 in the jet cone / perpendicular cone (same cone choice as countCones)
    for (const auto &cd : cands[o])
    {
      if (cd.pt <= kPtCut[0]) continue;
      const double R2 = m_coneR * m_coneR;
      int cone = -1;
      int jIdx = -1;
      for (int ij = 0; ij < nJ && cone < 0; ij++)
      {
        const double dp = dphi(cd.phi, cJets[ij].phi);
        const double de = cd.eta - cJets[ij].eta;
        if (dp * dp + de * de < R2)
        {
          cone = 0;
          jIdx = ij;
        }
      }
      for (int ij = 0; ij < nJ && cone < 0; ij++)
      {
        const double dp = dphi(cd.phi, cJets[ij].phi + M_PI / 2);
        const double de = cd.eta - cJets[ij].eta;
        if (dp * dp + de * de < R2)
        {
          cone = 1;
          jIdx = ij;
        }
      }
      if (cone >= 0) h_xingCone[o]->Fill(xingBin(cd.xing), cone, cJets[jIdx].pt, m_w);
    }

    // geometry relative to the jet axis, inclusive kinematics
    for (const auto &cd : cands[o])
    {
      const int top = std::min(cd.level, nL - 1);
      for (int L = 0; L <= top; L++)
      {
        h_etaPhi[o]->Fill(cd.eta, cd.phi, L, m_w);
        h_pt_lvl[o]->Fill(cd.pt, L, m_w);
      }
      for (const auto &j : cJets)
      {
        const double dp = dphi(cd.phi, j.phi);
        const double de = cd.eta - j.eta;
        const double dr = std::hypot(dp, de);
        if (dr > 1.5) continue;
        for (int L = 0; L <= top; L++)
        {
          if (cd.pt > 0.5 && std::abs(dp) < 1 && std::abs(de) < 1) h_dEtaDPhi[o]->Fill(dp, de, L, m_w);
          if (cd.pt > 0.5 && std::abs(dp) < m_coneR) h_dEta_vtxZ[o]->Fill(zv, de, L, m_w);
          if (o == kTrk && L == kLvlLeadVtx && std::isfinite(jetVtxDz) && cd.pt > 0.5 && std::abs(dp) < m_coneR) h_dEta_jetVtxDz->Fill(jetVtxDz, de, m_w);
          if (std::abs(de) < m_coneR) h_dPhi_pt[o][cd.charge > 0]->Fill(dp, cd.pt, L, m_w);
          if (dr < 1) h_dR_pt[o]->Fill(dr, cd.pt, L, m_w);
        }
      }
    }
  }

  // v12 per-jet info filled by the blocks below: Si class, lead tower (calo, ieta, iphi, E), raw pT, trigger patches
  struct LeadTwr
  {
    int cal{-1};
    int ie{-1};
    int ip{-1};
    double e{0};
    float t{NAN};     // v14: lead tower time, chi2; OHCal towers > 0.3 GeV and raw E of the jet
    float chi2{NAN};
    int nOH{0};
    double eRaw{0};
  };
  std::vector<int> jetSi(nJ, -1);
  std::vector<LeadTwr> jLead(nJ);
  std::vector<double> jRawPt(nJ, NAN), jOwn(nJ, -1), jOther(nJ, -1);
  double evMax17 = -1;  // v17: event max trigger patch E_T (unscaled)
  static double gEv12[3][24][64];  // good-tower grid for the track projections (v12)
  bool gridOk = false;

  // QA of jets without a crossing-0 Si seed (see the header, h_ns_*)
  if (haveSeeds)
  {
    const int nLs = nLevels(kSi);
    const double R2 = m_coneR * m_coneR;
    auto inCone = [&](const Cand &cd, const JetAxis &j)
    {
      const double dp = dphi(cd.phi, j.phi), de = cd.eta - j.eta;
      return dp * dp + de * de < R2;
    };
    auto *rawJ = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
    TowerInfoContainer *tcN[3] = {findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_CEMC_RETOWER"),
                                  findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALIN"),
                                  findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALOUT")};
    auto *geoN = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    const bool towOk = rawJ && tcN[0] && tcN[1] && tcN[2] && geoN;
    const int run = recoConsts::instance()->get_IntFlag("RUNNUMBER");
    // full tower grid (good towers), for the halo strips
    static double gE[3][24][64];
    if (towOk)
    {
      for (int k = 0; k < 3; k++)
      {
        for (int a = 0; a < 24; a++)
          for (int b = 0; b < 64; b++) gE[k][a][b] = 0;
        for (unsigned int ch = 0; ch < tcN[k]->size(); ch++)
        {
          auto *tw = tcN[k]->get_tower_at_channel(ch);
          if (!tw || !tw->get_isGood()) continue;
          const unsigned int key = tcN[k]->encode_key(ch);
          const int ie = tcN[k]->getTowerEtaBin(key), ip = tcN[k]->getTowerPhiBin(key);
          if (ie >= 0 && ie < 24 && ip >= 0 && ip < 64) gE[k][ie][ip] = tw->get_energy();
        }
      }
      std::copy(&gE[0][0][0], &gE[0][0][0] + 3 * 24 * 64, &gEv12[0][0][0]);
      gridOk = true;
    }
    for (int ij = 0; ij < nJ; ij++)
    {
      const JetAxis &j = cJets[ij];
      const double n = nC[kSi][((1 * 2) * nJ + ij) * nLs + kLvlXing0];
      jetSi[ij] = n > 0 ? 1 : 0;
      const int hi = j.pt >= 20 ? 1 : 0;
      const int cls = (n > 0 ? 1 : 0) + 2 * hi;
      // tower structure of the raw jet
      if (towOk && j.rawId >= 0 && j.rawId < (int) rawJ->size())
      {
        Jet *raw = rawJ->get_jet(j.rawId);
        double eSum = 0, e1 = 0, e2 = 0, wdr = 0;
        int nT = 0, nOH = 0, cal1 = -1, ie1 = -1, ip1 = -1;
        TowerInfo *t1 = nullptr;
        for (const auto &comp : raw->get_comp_vec())
        {
          int k = -1;
          if (comp.first == Jet::CEMC_TOWERINFO_RETOWER) k = 0;
          else if (comp.first == Jet::HCALIN_TOWERINFO) k = 1;
          else if (comp.first == Jet::HCALOUT_TOWERINFO || comp.first == Jet::HCALOUT_TOWER) k = 2;
          if (k < 0) continue;
          auto *tw = tcN[k]->get_tower_at_channel(comp.second);
          if (!tw) continue;
          const double e = tw->get_energy();
          const unsigned int key = tcN[k]->encode_key(comp.second);
          const int ie = tcN[k]->getTowerEtaBin(key), ip = tcN[k]->getTowerPhiBin(key);
          eSum += e;
          if (e > 0.1) nT++;
          if (k == 2 && e > 0.3) nOH++;
          if (ie >= 0 && ie < 24 && ip >= 0 && ip < 64)
            wdr += e * std::hypot(geoN->get_etacenter(ie) - j.eta, dphi(geoN->get_phicenter(ip), j.phi));
          if (e > e1)
          {
            e2 = e1;
            e1 = e;
            t1 = tw;
            cal1 = k;
            ie1 = ie;
            ip1 = ip;
          }
          else if (e > e2) e2 = e;
        }
        const double eRaw = raw->get_e();
        if (t1)
        {
          jLead[ij] = {cal1, ie1, ip1, e1, t1->get_time(), t1->get_chi2(), nOH, eRaw};
          jRawPt[ij] = raw->get_pt();
        }
        if (t1 && eRaw > 0)
        {
          h_ns_leadFrac->Fill(std::min(e1 / eRaw, 0.999), cal1, cls, m_w);
          h_ns_lead2->Fill(std::min(e1 / eRaw, 0.999), std::min(e2 / e1, 0.999), cls, m_w);
          h_ns_leadMap->Fill(ie1, ip1, cls * 3 + cal1, m_w);
          const float tt = t1->get_time();
          if (std::isfinite(tt)) h_ns_leadTime->Fill(std::clamp<double>(tt, -4.999, 4.999), cal1, cls, m_w);
          const float c2 = t1->get_chi2();
          h_ns_leadChi2->Fill(std::isfinite(c2) && c2 > 0 ? std::clamp(std::log10(c2), -0.99f, 7.99f) : -0.99, cal1, cls, m_w);
          const bool st[9] = {true, t1->get_isHot(), t1->get_isBadChi2(), t1->get_isNotInstr(), t1->get_isNoCalib(), t1->get_isZS(), t1->get_isRecovered(), t1->get_isSaturated(), !t1->get_isGood()};
          for (int b = 0; b < 9; b++)
            if (st[b]) h_ns_leadStatus->Fill(b, cls, m_w);
        }
        h_ns_nTwr->Fill(std::min(nT, 100), cls, m_w);
        if (eSum > 0) h_ns_width->Fill(std::min(wdr / eSum, 0.499), cls, m_w);
        // halo test: shape around the lead tower, single-phi-column share, OHCal time gradient, strips outside the jet
        if (t1 && eSum > 0 && ie1 >= 0 && ip1 >= 0)
        {
          double sw = 0, se = 0, se2 = 0, sp = 0, sp2 = 0;
          double col[64] = {};
          double tw0 = 0, tx = 0, ty = 0, txx = 0, txy = 0;
          int nTt = 0, ieMin = 99, ieMax = -1;
          for (const auto &comp : raw->get_comp_vec())
          {
            int k = -1;
            if (comp.first == Jet::CEMC_TOWERINFO_RETOWER) k = 0;
            else if (comp.first == Jet::HCALIN_TOWERINFO) k = 1;
            else if (comp.first == Jet::HCALOUT_TOWERINFO || comp.first == Jet::HCALOUT_TOWER) k = 2;
            if (k < 0) continue;
            auto *tw = tcN[k]->get_tower_at_channel(comp.second);
            if (!tw) continue;
            const double e = tw->get_energy();
            const unsigned int key = tcN[k]->encode_key(comp.second);
            const int ie = tcN[k]->getTowerEtaBin(key), ip = tcN[k]->getTowerPhiBin(key);
            if (ie < 0 || ie >= 24 || ip < 0 || ip >= 64 || e <= 0) continue;
            int dpI = ip - ip1;
            if (dpI > 32) dpI -= 64;
            if (dpI < -32) dpI += 64;
            sw += e;
            se += e * ie;
            se2 += e * ie * ie;
            sp += e * dpI;
            sp2 += e * dpI * dpI;
            col[ip] += e;
            const float tt = tw->get_time();
            if (k == 2 && e > 0.3 && std::isfinite(tt))
            {
              tw0 += e;
              tx += e * ie;
              ty += e * tt;
              txx += e * ie * ie;
              txy += e * ie * tt;
              nTt++;
              ieMin = std::min(ieMin, ie);
              ieMax = std::max(ieMax, ie);
            }
          }
          if (sw > 0)
          {
            const double rE = std::sqrt(std::max(0.0, se2 / sw - (se / sw) * (se / sw)));
            const double rP = std::sqrt(std::max(0.0, sp2 / sw - (sp / sw) * (sp / sw)));
            h_ns_shape->Fill(std::min(rE, 3.99), std::min(rP, 3.99), cls, m_w);
            h_ns_colFrac->Fill(std::min(*std::max_element(col, col + 64) / sw, 0.999), cls, m_w);
          }
          if (nTt >= 3 && ieMax > ieMin)
          {
            const double den = tw0 * txx - tx * tx;
            if (den > 0) h_ns_tGrad->Fill(std::clamp((tw0 * txy - tx * ty) / den, -0.399, 0.399), j.eta >= 0 ? 1 : 0, cls, m_w);
          }
          int nS = 0, nC2 = 0, nSi2 = 0, nCi = 0;
          double eS = 0, eC = 0;
          for (int a = 0; a < 24; a++)
          {
            if (std::abs(a - ie1) <= 4) continue;
            for (int d = -1; d <= 1; d++)
            {
              const int ps = (ip1 + d + 64) % 64, pc = (ip1 + 16 + d + 64) % 64;
              if (gE[2][a][ps] > 0.2) nS++;
              if (gE[2][a][pc] > 0.2) nC2++;
              if (gE[1][a][ps] > 0.1) nSi2++;
              if (gE[1][a][pc] > 0.1) nCi++;
              eS += std::max(0.0, gE[2][a][ps]);
              eC += std::max(0.0, gE[2][a][pc]);
            }
          }
          h_ns_stripN->Fill(std::min(nS, 30), std::min(nC2, 30), cls, m_w);
          h_ns_stripIH->Fill(std::min(nSi2, 30), std::min(nCi, 30), cls, m_w);
          h_ns_stripE->Fill(std::min(eS, 9.99), std::min(eC, 9.99), cls, m_w);
        }
      }
      if (std::isfinite(j.ohFrac) && std::isfinite(j.emFrac)) h_ns_frac->Fill(std::clamp(j.ohFrac, -0.04f, 1.04f), std::clamp(j.emFrac, -0.04f, 1.04f), cls, m_w);
      // MBD
      if (mbdOut)
      {
        h_ns_mbdQ_nSi->Fill(std::min(mbdOut->get_q(0) + mbdOut->get_q(1), 399.9f), std::min(n, 30.0), hi, m_w);
        h_ns_mbdQNS->Fill(std::min(mbdOut->get_q(0), 199.9f), std::min(mbdOut->get_q(1), 199.9f), cls, m_w);
        h_ns_mbdNpmt->Fill(mbdOut->get_npmt(0), mbdOut->get_npmt(1), cls, m_w);
      }
      // silicon / tracks in the event and the cone
      int nSiOut = 0, nSiAny = 0, nTrkOut = 0;
      for (const auto &cd : cands[kSi])
      {
        if (cd.pt <= 0.5) continue;
        const bool in = inCone(cd, j);
        if (in)
        {
          nSiAny++;
          h_ns_siXing->Fill(xingBin(cd.xing), cls, m_w);
        }
        else if (cd.level >= kLvlXing0) nSiOut++;
      }
      for (const auto &cd : cands[kTrk])
      {
        if (cd.pt > 0.5 && cd.level >= kLvlQuality && !inCone(cd, j)) nTrkOut++;
      }
      h_ns_nSiEvt->Fill(std::min(nSiOut, 100), std::min(n, 30.0), hi, m_w);
      h_ns_nSiAnyX->Fill(std::min(nSiAny, 30), cls, m_w);
      h_ns_nTrkEvt->Fill(std::min(nTrkOut, 100), cls, m_w);
      // vertex
      h_ns_vtxNtrk->Fill(std::min<int>(pvtx->size_tracks(), 100), cls, m_w);
      h_ns_nVtx0->Fill(std::min(nXing0, 10), cls, m_w);
      h_ns_vtxMbdDz->Fill(std::clamp<double>(zv - mbdvtx->get_z(), -9.99, 9.99), cls, m_w);
      h_ns_vtxZ->Fill(std::clamp<double>(zv, -29.9, 29.9), cls, m_w);
      // event topology
      h_ns_lead->Fill(ij == 0 ? 0 : 1, std::min(nJ, 8), cls, m_w);
      int io = -1;
      for (int k = 0; k < nJ; k++)
        if (k != ij && (io < 0 || cJets[k].pt > cJets[io].pt)) io = k;
      if (io < 0) h_ns_dijet->Fill(-0.1, 0.01, cls, m_w);
      else h_ns_dijet->Fill(std::abs(dphi(cJets[io].phi, j.phi)), std::min(cJets[io].pt / j.pt, 2.999f), cls, m_w);
      h_ns_run->Fill(run, cls, m_w);
    }
  }

  // jet-trigger emulation (see the header): 8 x 8 tower E_T windows, stride 2, on the 24 x 64 HCal grid
  {
    const char *tn[3] = {"_CEMC_RETOWER", "_HCALIN", "_HCALOUT"};
    auto *geo = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    TowerInfoContainer *tc[3];
    bool ok = geo != nullptr;
    for (int k = 0; k < 3; k++)
    {
      tc[k] = findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + tn[k]);
      ok = ok && tc[k];
    }
    if (!ok)
    {
      if (!m_trgWarned) std::cout << "trackCaloQA: tower or TOWERGEOM_HCALIN nodes missing, no trigger-patch histograms" << std::endl;
      m_trgWarned = true;
    }
    else
    {
      constexpr int NE = 24, NP = 64, W = 8;
      double et[NE][NP] = {};
      for (auto *c : tc)
      {
        for (unsigned int ch = 0; ch < c->size(); ch++)
        {
          auto *tw = c->get_tower_at_channel(ch);
          if (!tw || !tw->get_isGood()) continue;
          const unsigned int key = c->encode_key(ch);
          const int ie = c->getTowerEtaBin(key), ip = c->getTowerPhiBin(key);
          if (ie < 0 || ie >= NE || ip < 0 || ip >= NP) continue;
          et[ie][ip] += tw->get_energy() / std::cosh(geo->get_etacenter(ie));
        }
      }
      struct Patch
      {
        double et, eta, phi;
      };
      std::vector<Patch> patches;
      for (int se = 0; se + W <= NE; se += 2)
      {
        const double eta = 0.5 * (geo->get_etacenter(se + W / 2 - 1) + geo->get_etacenter(se + W / 2));
        for (int sp = 0; sp < NP; sp += 2)
        {
          double s = 0;
          for (int a = 0; a < W; a++)
          {
            for (int b = 0; b < W; b++) s += et[se + a][(sp + b) % NP];
          }
          const double p1 = geo->get_phicenter((sp + W / 2 - 1) % NP), p2 = geo->get_phicenter((sp + W / 2) % NP);
          patches.push_back({s, eta, std::atan2(std::sin(p1) + std::sin(p2), std::cos(p1) + std::cos(p2))});
        }
      }
      double evMax = 0;
      for (const auto &p : patches) evMax = std::max(evMax, p.et);
      evMax17 = evMax;
      h_trg_evtPatch->Fill(cJets.front().pt, evMax, m_w);
      const int nLt = nLevels(kTrk), nLs = nLevels(kSi);
      for (int ij = 0; ij < nJ; ij++)
      {
        const JetAxis &j = cJets[ij];
        double own = 0, other = 0;
        for (const auto &p : patches)
        {
          const double de = std::abs(p.eta - j.eta), dp = std::abs(dphi(p.phi, j.phi));
          if (de < 0.4 && dp < 0.4) own = std::max(own, p.et);
          if (de > 0.8 || dp > 0.8) other = std::max(other, p.et);
        }
        jOwn[ij] = own * m_patchScale;
        jOther[ij] = other * m_patchScale;
        const double v[3] = {own, other, evMax};
        const double nt = nC[kTrk][((1 * 2 + 0) * nJ + ij) * nLt + kLvlQuality];
        const double ns = haveSeeds ? nC[kSi][((1 * 2 + 0) * nJ + ij) * nLs + kLvlXing0] : -1;
        for (int k = 0; k < 3; k++)
        {
          h_trg_nTrk[k]->Fill(j.pt, std::min(nt, 30.0), v[k], m_w);
          if (ns >= 0) h_trg_nSi[k]->Fill(j.pt, std::min(ns, 30.0), v[k], m_w);
        }
        h_trg_ownOther->Fill(j.pt, own, other, m_w);
        if (std::isfinite(j.emFrac))
        {
          h_trg_emFrac->Fill(j.pt, j.emFrac, own, m_w);
          h_trg_nTrkEm->Fill(j.pt, std::min(nt, 30.0), j.emFrac, m_w);
        }
      }
    }
  }

  // track-only QA
  std::vector<int> nTrkLvl(kNLvl, 0);
  for (int k = 0; k < (int) cands[kTrk].size(); k++)
  {
    const auto &cd = cands[kTrk][k];
    const auto &ex = trkX[k];
    double dRj = 1.999;
    for (const auto &j : cJets) dRj = std::min(dRj, std::hypot(cd.eta - j.eta, dphi(cd.phi, j.phi)));
    dRj = std::min(dRj, 1.999);
    const int nSil = ex.nMvtx + ex.nIntt;

    h_xing_nIntt->Fill(xingBin(ex.xing), ex.nIntt, m_w);
    const int xs = ex.xing == 0 ? 0 : (ex.xing == SHRT_MAX ? 2 : 1);
    h_xingStat_pt_eta->Fill(cd.pt, cd.eta, xs, m_w);
    h_xingStat_nSil->Fill(nSil, xs, m_w);
    if (m_gemOk) h_gem_xingStat->Fill(gx, cd.pt, xs, m_w);

    for (int L = 0; L <= cd.level; L++)
    {
      h_nMvtx_lvl->Fill(ex.nMvtx, L, m_w);
      h_nIntt_lvl->Fill(ex.nIntt, L, m_w);
      h_nTpc_lvl->Fill(ex.nTpc, L, m_w);
      h_nTpot_lvl->Fill(ex.nTpot, L, m_w);
      h_chi2_lvl->Fill(ex.chi2, L, m_w);
      h_quality_lvl->Fill(ex.quality, L, m_w);
      h_quality_dRjet->Fill(dRj, ex.quality, L, m_w);
      h_nTpc_dRjet->Fill(dRj, ex.nTpc, L, m_w);
      h_nSil_dRjet->Fill(dRj, nSil, L, m_w);
      h_chi2_dRjet->Fill(dRj, ex.chi2, L, m_w);
      if (m_gemOk)
      {
        h_gem_nTpc->Fill(gx, ex.nTpc, L, m_w);
        h_gem_nSil->Fill(gx, nSil, L, m_w);
      }
      if (L >= kLvlXing0)
      {
        h_dcaXY_phi->Fill(cd.phi, ex.dcaXY, L, m_w);
        h_dcaXY0_phi->Fill(cd.phi, ex.dcaXY0, L, m_w);
        h_dcaXY_pt->Fill(cd.pt, ex.dcaXY, L, m_w);
        h_dcaZ_eta->Fill(cd.eta, ex.dcaZ, L, m_w);
      }
      if (cd.pt > kPtCut[0]) nTrkLvl[L]++;
      if (h_trkOrigin && trkOrigin[k] >= 0)
      {
        h_trkOrigin->Fill(cd.pt, trkOrigin[k], L, m_w);
        if (dRj < m_coneR) h_trkOrigin_jet->Fill(cd.pt, trkOrigin[k], L, m_w);
      }
    }
  }
  if (mbdOut)
  {
    for (int L = 0; L < kNLvl; L++) h_nTrk_mbdQ->Fill(mbdQ, nTrkLvl[L], L, m_w);
  }
  if (m_gemOk)
  {
    for (int L = 0; L < kNLvl; L++) h_gem_nTrk->Fill(gx, nTrkLvl[L], L, m_w);
  }

  // =====================================================================================
  // v12 QA (macros/v12_plan.md)
  {
    const int run = recoConsts::instance()->get_IntFlag("RUNNUMBER");
    const double R2 = m_coneR * m_coneR;
    const auto &tr = cands[kTrk];
    std::vector<int> good;  // tracks passing all cuts with the lead vertex
    for (int k = 0; k < (int) tr.size(); k++)
      if (tr[k].level >= kLvlQuality) good.push_back(k);
    auto inAnyCone = [&](const Cand &cd)
    {
      for (const auto &j : cJets)
      {
        const double dp = dphi(cd.phi, j.phi), de = cd.eta - j.eta;
        if (dp * dp + de * de < R2) return true;
      }
      return false;
    };
    auto qi = [](const Cand &cd) { return cd.charge > 0 ? 1 : 0; };
    const double jTop = m_selectRaw ? 54.9 : 59.9;   // top of the 45 x 1 GeV jet-pT axes (jb5 axes keep > 60 in the last bin)
    const double hiCut = m_selectRaw ? 15.0 : 25.0;  // "high" jet pT split (raw 15 ~ calibrated 20)
    auto ptJ = [jTop](double pt) { return std::min(pt, jTop); };

    // jet categories
    std::vector<int> jS(nJ), jTag(nJ), jPrb(nJ);
    for (int ij = 0; ij < nJ; ij++)
    {
      jS[ij] = jetSi[ij] > 0 ? 1 : 0;
      jTag[ij] = jOwn[ij] > m_tagOwnMin ? 1 : 0;
      jPrb[ij] = jOther[ij] > m_probeOtherMin ? 1 : 0;
    }
    auto cats = [&](int ij)
    {
      std::vector<int> c = {jS[ij]};
      if (jTag[ij]) c.push_back(jS[ij] + 2);
      if (jPrb[ij]) c.push_back(jS[ij] + 4);
      if (!jTag[ij] && !jPrb[ij]) c.push_back(jS[ij] + 6);
      return c;
    };

    // ---- v16: TPC seeds, MBD hit times, GL1 bunch / rate, sim truth of the selected jets
    {
      // MBD per-arm hit-time RMS and largest gap between consecutive hit times (two collisions -> two time groups)
      double mRms[2] = {-1, -1}, mGap[2] = {-1, -1};
      if (auto *pmts = findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer"))
      {
        std::vector<float> ts[2];
        for (int i = 0; i < pmts->get_npmt(); i++)
        {
          const auto *h = pmts->get_pmt(i);
          if (!h || !(h->get_q() > 0.4) || !std::isfinite(h->get_time()) || std::abs(h->get_time()) > 30) continue;
          ts[i < 64 ? 0 : 1].push_back(h->get_time());
        }
        for (int a = 0; a < 2; a++)
        {
          if (ts[a].size() < 2) continue;
          std::sort(ts[a].begin(), ts[a].end());
          double s = 0, s2 = 0, g = 0;
          for (size_t k = 0; k < ts[a].size(); k++)
          {
            s += ts[a][k];
            s2 += ts[a][k] * ts[a][k];
            if (k) g = std::max<double>(g, ts[a][k] - ts[a][k - 1]);
          }
          const double n = ts[a].size();
          mRms[a] = std::sqrt(std::max(0.0, s2 / n - (s / n) * (s / n)));
          mGap[a] = g;
        }
      }
      const double rate = m_rateBit >= 0 && m_rateBit < 64 ? m_rate[m_rateBit] : -1;
      if (m_bunch >= 0) h16_evBunch->Fill(m_bunch, m_w);
      if (rate >= 0) h16_evRate->Fill(std::min(rate, 999.9), m_w);
      const auto &tpc = cands[kTpc];
      const auto &sis = cands[kSi];
      for (int ij = 0; ij < nJ; ij++)
      {
        const JetAxis &j = cJets[ij];
        const int pb = j.pt < 15 ? 0 : (j.pt < 20 ? 1 : (j.pt < 30 ? 2 : 3));
        std::vector<int> c16 = {pb * 2 + jS[ij]};
        if (jPrb[ij]) c16.push_back((4 + pb) * 2 + jS[ij]);
        // energy-weighted calo radius of this jet [m], as the v13 axis code
        const double fe = std::isfinite(j.emFrac) ? j.emFrac : 0.5, fo = std::isfinite(j.ohFrac) ? j.ohFrac : 0.5;
        const double fi = std::isfinite(j.ihFrac) ? j.ihFrac : std::max(0.0, 1 - fe - fo);
        const double fs = fe + fi + fo > 0 ? fe + fi + fo : 1;
        const double kR16[3] = {1.0, 1.27, 2.25};  // as kRad in the v13 block below [m]
        const double Rj = (fe * kR16[0] + fi * kR16[1] + fo * kR16[2]) / fs;
        auto etaDet = [&](double z0cm, double eta) { return std::asinh((z0cm / 100.0 + Rj * std::sinh(eta) - zv / 100.0) / Rj); };
        int nReg[2][4] = {{0}};
        std::vector<float> zIn;
        double sPt[2] = {0, 0}, sEta = 0;
        for (int k = 0; k < (int) tpc.size(); k++)
        {
          const Cand &cd = tpc[k];
          if (cd.pt <= 0.5 || !std::isfinite(tpcZ0[k])) continue;
          const double ed = etaDet(tpcZ0[k], cd.eta);
          const int st = tpcMatchStat[k];
          for (int r = 0; r < 2; r++)
          {
            if (std::hypot(ed - j.eta, dphi(cd.phi, j.phi + r * M_PI / 2)) >= m_coneR) continue;
            nReg[r][st]++;
            nReg[r][3]++;
            for (int c : c16) h16_tpcDz->Fill(std::clamp<double>(tpcZ0[k] - zv, -149.9, 149.9), r * 3 + st, c, m_w);
            if (r == 0)
            {
              zIn.push_back(tpcZ0[k]);
              sPt[0] += cd.pt;
              if (st == 0) sPt[1] += cd.pt;
              sEta += cd.pt * cd.eta;
            }
          }
        }
        for (int c : c16)
        {
          for (int r = 0; r < 2; r++)
            for (int st = 0; st < 4; st++) h16_tpcN->Fill(std::min(nReg[r][st], 40), r * 4 + st, c, m_w);
          for (int y = 0; y < 2; y++) h16_tpcFrac->Fill(std::min(sPt[y] / j.pt, 1.999), y, c, m_w);
          if (mRms[0] >= 0 && mRms[1] >= 0)
          {
            h16_mbdRms->Fill(std::min(mRms[0], 9.99), std::min(mRms[1], 9.99), c, m_w);
            h16_mbdGap->Fill(std::min(mGap[0], 9.99), std::min(mGap[1], 9.99), c, m_w);
          }
          if (m_bunch >= 0) h16_bunch->Fill(m_bunch, c, m_w);
          if (rate >= 0) h16_rate->Fill(std::min(rate, 999.9), c, m_w);
        }
        if (zIn.size() >= 2)
        {
          std::sort(zIn.begin(), zIn.end());
          const int n = zIn.size();
          const double med = n % 2 ? zIn[n / 2] : 0.5 * (zIn[n / 2 - 1] + zIn[n / 2]);
          const double hiqr = 0.5 * (zIn[(3 * n) / 4] - zIn[n / 4]);
          const double eT = sEta / sPt[0];
          const double eSeen = std::asinh((Rj * std::sinh(j.eta) + zv / 100.0 - med / 100.0) / Rj);  // calo eta seen from the median z0
          for (int c : c16)
          {
            h16_tpcMed->Fill(std::clamp(med - zv, -149.9, 149.9), std::min(hiqr, 29.9), c, m_w);
            h16_tpcEta->Fill(std::clamp(eT - j.eta, -0.999, 0.999), std::clamp(eT - eSeen, -0.999, 0.999), c, m_w);
          }
        }
        // sim truth: did the charged primaries in the cone leave a TPC seed / a crossing-0 Si seed?
        if (truthinfo)
        {
          int nT = 0, nTpc = 0, nSi = 0;
          for (const auto &tp : tCharged)
          {
            if (tp.pt <= 0.5 || std::hypot(tp.eta - j.eta, dphi(tp.phi, j.phi)) >= m_coneR) continue;
            nT++;
            bool hT = false, hS = false;
            for (const auto &cd : tpc)
              if (!hT && std::abs(cd.eta - tp.eta) < 0.1 && std::abs(dphi(cd.phi, tp.phi)) < 0.05 && std::abs(cd.pt / tp.pt - 1) < 0.2) hT = true;
            for (const auto &cd : sis)
              if (!hS && cd.level >= kLvlXing0 && std::abs(cd.eta - tp.eta) < 0.01 && std::abs(dphi(cd.phi, tp.phi)) < 0.02) hS = true;
            nTpc += hT;
            nSi += hS;
          }
          for (int c : c16)
          {
            h16_tTruth->Fill(std::min(nT, 20), std::min(nTpc, 20), c, m_w);
            h16_tTruthSi->Fill(std::min(nT, 20), std::min(nSi, 20), c, m_w);
          }
        }
      }
    }

    // ---- v17 (macros/v17_plan.md): Si definitions, Si partner, charged content, balance, trigger, calo quantities, spectra, tree
    {
      auto *rawJ17 = findNode::getClass<JetContainer>(topNode, m_rawRecoJetNode);
      TowerInfoContainer *tc17[3] = {findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_CEMC_RETOWER"),
                                     findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALIN"),
                                     findNode::getClass<TowerInfoContainer>(topNode, m_towerPrefix + "_HCALOUT")};
      const bool tow17 = rawJ17 && tc17[0] && tc17[1] && tc17[2];
      auto *geo17 = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
      static double g17[3][24][64];  // good-tower energies
      if (tow17)
      {
        for (int k = 0; k < 3; k++)
        {
          for (int a = 0; a < 24; a++)
            for (int b = 0; b < 64; b++) g17[k][a][b] = 0;
          for (unsigned int ch = 0; ch < tc17[k]->size(); ch++)
          {
            auto *tw = tc17[k]->get_tower_at_channel(ch);
            if (!tw || !tw->get_isGood()) continue;
            const unsigned int key = tc17[k]->encode_key(ch);
            const int ie = tc17[k]->getTowerEtaBin(key), ip = tc17[k]->getTowerPhiBin(key);
            if (ie >= 0 && ie < 24 && ip >= 0 && ip < 64) g17[k][ie][ip] = tw->get_energy();
          }
        }
      }
      auto g3x3 = [&](int k, int ie, int ip)
      {
        double s = 0;
        for (int a = ie - 1; a <= ie + 1; a++)
        {
          if (a < 0 || a >= 24) continue;
          for (int b = ip - 1; b <= ip + 1; b++) s += g17[k][a][(b + 64) % 64];
        }
        return s;
      };
      auto *clus = findNode::getClass<RawClusterContainer>(topNode, "CLUSTERINFO_CEMC");
      auto *evtHdr = findNode::getClass<EventHeader>(topNode, "EventHeader");
      const CLHEP::Hep3Vector vtx17(0, 0, zv);
      struct Cl17
      {
        float e, eta, phi, prob, chi2;
      };
      std::vector<Cl17> cl17;
      if (clus)
      {
        for (const auto &[ck, cl] : clus->getClustersMap())
        {
          if (!cl || !(cl->get_energy() > 0.5)) continue;
          cl17.push_back({(float) cl->get_energy(), (float) RawClusterUtility::GetPseudorapidity(*cl, vtx17), (float) cl->get_phi(), cl->get_prob(), cl->get_chi2()});
        }
      }
      // selected events: truth jet spectrum
      for (const auto &tj : tJetsAll)
        if (std::abs(tj.eta) <= m_jetEtaMax) h17_truthSpec->Fill(std::min(tj.pt, 79.99f), 1.0, m_w);
      const auto &tpc = cands[kTpc];
      const auto &sis = cands[kSi];
      const double rate = m_rateBit >= 0 && m_rateBit < 64 ? m_rate[m_rateBit] : -1;
      // v18: hard process of the sim event: PDF info and the outgoing hard partons (Pythia8 status 23; HepMC2 status 3 as fallback)
      struct Parton18
      {
        float pt, eta, phi;
        int pdg;
      };
      std::vector<Parton18> partons18;
      float x1_18 = NAN, x2_18 = NAN, qPdf18 = NAN, qEvt18 = NAN;
      int proc18 = -1;
      if (m_doTruth)
      {
        auto *gm = findNode::getClass<PHHepMCGenEventMap>(topNode, "PHHepMCGenEventMap");
        if (gm && gm->size() > 0)
        {
          HepMC::GenEvent *ev = gm->begin()->second ? gm->begin()->second->getEvent() : nullptr;
          if (ev)
          {
            if (const auto *pdf = ev->pdf_info())
            {
              x1_18 = pdf->x1();
              x2_18 = pdf->x2();
              qPdf18 = pdf->scalePDF();
            }
            qEvt18 = ev->event_scale();
            proc18 = ev->signal_process_id();
            std::map<int, int> stCount;
            std::vector<Parton18> st3;
            for (auto ip = ev->particles_begin(); ip != ev->particles_end(); ++ip)
            {
              const HepMC::GenParticle *gp = *ip;
              const int ap = std::abs(gp->pdg_id());
              if (!(ap <= 6 || ap == 21)) continue;
              stCount[gp->status()]++;
              const auto &m = gp->momentum();
              const double ppt = m.perp();
              if (!(ppt > 0)) continue;
              const Parton18 pr{(float) ppt, (float) m.eta(), (float) m.phi(), gp->pdg_id()};
              if (gp->status() == 23) partons18.push_back(pr);
              if (gp->status() == 3) st3.push_back(pr);
            }
            if (partons18.empty()) partons18 = st3;
            if (m_v18Dump < 3)
            {
              m_v18Dump++;
              std::cout << "trackCaloQA v18 HepMC: x1 " << x1_18 << " x2 " << x2_18 << " Q " << qPdf18 << " scale " << qEvt18 << " proc " << proc18 << ", parton status counts:";
              for (const auto &[st, n] : stCount) std::cout << " " << st << ":" << n;
              std::cout << ", hard partons:";
              for (const auto &pr : partons18) std::cout << " (" << pr.pdg << ", pT " << pr.pt << ", eta " << pr.eta << ")";
              std::cout << std::endl;
            }
          }
        }
      }
      // v18 C: crossing-0 lead-vertex tracks of the selected event
      auto ownX18 = [](const TrkExtra &x) { return !x.hasSi ? 3 : (x.siX == 0 ? 0 : (x.siX == SHRT_MAX ? 2 : 1)); };
      auto passAll18 = [](const TrkExtra &x) { return (x.pass18 & 0x7f) == 0x7f; };
      for (int k = 0; k < (int) cands[kTrk].size() && k < (int) trkX.size(); k++)
      {
        const auto &c = cands[kTrk][k];
        const auto &x = trkX[k];
        if (c.pt <= 0.5 || !(x.pass18 & 1) || !(x.pass18 & 2)) continue;
        std::vector<int> cs = {0};
        if (x.nIntt == 0) cs.push_back(1);
        const int ox = ownX18(x);
        if (ox == 1) cs.push_back(2);
        if (ox >= 2) cs.push_back(3);
        if (x.pass18 & 4)
        {
          cs.push_back(4);
          if (x.pass18 & 8)
          {
            cs.push_back(5);
            if (x.pass18 & 16) cs.push_back(6);
          }
        }
        if (passAll18(x)) cs.push_back(7);
        for (int q : cs)
        {
          h18_trkCat->Fill(std::min<double>(c.pt, 19.99), q, m_w);
          h18_trkMap->Fill(c.eta, c.phi, q, m_w);
          h18_trkRun->Fill(run, q, m_w);
        }
      }
      std::vector<Jet19> jets19;  // v19: selected jets with their class, filled below
      for (int ij = 0; ij < nJ; ij++)
      {
        const JetAxis &j = cJets[ij];
        Jet *raw = (rawJ17 && j.rawId >= 0 && j.rawId < (int) rawJ17->size()) ? rawJ17->get_jet(j.rawId) : nullptr;
        const double rawPt = m_selectRaw ? j.pt : (raw ? raw->get_pt() : j.pt);
        const int pb = rawPt < 15 ? 0 : (rawPt < 20 ? 1 : (rawPt < 30 ? 2 : 3));
        const double fe = std::isfinite(j.emFrac) ? j.emFrac : 0.5, fo = std::isfinite(j.ohFrac) ? j.ohFrac : 0.5;
        const double fi = std::isfinite(j.ihFrac) ? j.ihFrac : std::max(0.0, 1 - fe - fo);
        const double fs = fe + fi + fo > 0 ? fe + fi + fo : 1;
        const double Rj = (fe * 1.0 + fi * 1.27 + fo * 2.25) / fs;
        auto etaDet = [&](double z0cm, double eta) { return std::asinh((z0cm / 100.0 + Rj * std::sinh(eta) - zv / 100.0) / Rj); };
        auto inR = [&](double e, double p, double ax) { return std::hypot(e - j.eta, dphi(p, ax)) < m_coneR; };
        // d1, d3, d4
        const int d1 = jS[ij];
        int d3 = 0, d4 = 0;
        for (const auto &c : sis)
          if (c.level >= kLvlXing0 && inR(c.eta, c.phi, j.phi)) d4 = 1;
        int nTrk = 0;
        double sumTrk = 0;
        for (int k = 0; k < (int) cands[kTrk].size(); k++)
        {
          const auto &c = cands[kTrk][k];
          if (c.pt <= 0.5 || !inR(c.eta, c.phi, j.phi)) continue;
          if (c.level >= kLvlXing0 && trkX[k].nMvtx >= 1) d3 = 1;
          if (c.level >= kLvlQuality)
          {
            nTrk++;
            sumTrk += c.pt;
          }
        }
        // vertex TPC seeds in the cone (r = 0) and the perp cone (r = 1)
        struct VS
        {
          int k, r;
          double ed;
        };
        std::vector<VS> vs;
        int nSt[2][3] = {{0}}, d2 = 0;
        double sumR[2] = {0, 0}, lead = 0, ax = 0, ay = 0, aeta = 0, sumOut = 0;
        int nOut = 0;
        for (int k = 0; k < (int) tpc.size() && k < (int) tpcZ0.size(); k++)
        {
          const Cand &cd = tpc[k];
          if (cd.pt <= 0.5 || !std::isfinite(tpcZ0[k]) || std::abs(tpcZ0[k] - zv) >= 10) continue;
          const double ed = etaDet(tpcZ0[k], cd.eta);
          const int st = tpcMatchStat[k];
          bool inAny = false;
          for (int r = 0; r < 2; r++)
          {
            if (!inR(ed, cd.phi, j.phi + r * M_PI / 2)) continue;
            inAny = inAny || r == 0;
            vs.push_back({k, r, ed});
            nSt[r][st]++;
            sumR[r] += cd.pt;
            if (r == 0)
            {
              if (st == 2) d2 = 1;
              lead = std::max<double>(lead, cd.pt);
              ax += cd.pt * std::cos(cd.phi);
              ay += cd.pt * std::sin(cd.phi);
              aeta += cd.pt * ed;
            }
          }
          if (!inAny)
          {
            sumOut += cd.pt * std::cos(dphi(cd.phi, j.phi));
            nOut++;
          }
        }
        const int cls4 = d1 + 2 * d2, c17 = pb * 4 + cls4;
        jets19.push_back({j.eta, j.phi, (float) rawPt, (float) Rj, pb, cls4 != 0, cls4});
        const int pat = d1 | (d2 << 1) | (d3 << 2) | (d4 << 3);
        h17_siDef->Fill(std::min(rawPt, 39.99), pat, m_w);
        // v18 A, B: tracks pT > 0.5 in the cone / perp cone by cut level, N-1, first failed cut, Si seed
        int nLvl18[2][8] = {{0}}, nNm18[2][6] = {{0}}, nI0_18 = 0, nSiX18 = 0;
        for (int k = 0; k < (int) cands[kTrk].size() && k < (int) trkX.size(); k++)
        {
          const auto &c = cands[kTrk][k];
          const auto &x = trkX[k];
          if (c.pt <= 0.5) continue;
          for (int r = 0; r < 2; r++)
          {
            if (!inR(c.eta, c.phi, j.phi + r * M_PI / 2)) continue;
            for (int L = 0; L < 8; L++)
              if (c.level >= L) nLvl18[r][L]++;
            if (!(x.pass18 & 1)) continue;
            for (int i = 1; i <= 6; i++)
              if ((x.pass18 | (1 << i)) == 0x7f) nNm18[r][i - 1]++;
            if (passAll18(x) != (c.level >= kLvlQuality)) m_v18Mismatch++;
            if (r != 0) continue;
            int ff = 7;
            for (int i = 1; i <= 6; i++)
              if (!(x.pass18 & (1 << i)))
              {
                ff = i;
                break;
              }
            const int pt4 = c.pt < 1 ? 0 : (c.pt < 2 ? 1 : (c.pt < 4 ? 2 : 3));
            const int pa = passAll18(x) ? 1 : 0;
            h18_firstFail->Fill(ff, pt4, c17, m_w);
            const int ox = ownX18(x);
            h18_siA->Fill(std::min(x.siNIntt, 2) * 4 + ox, pa * 4 + pt4, c17, m_w);
            int pc = 4;
            if (x.xing == SHRT_MAX)
              pc = 3;
            else if (x.xing == x.siX && x.siX == x.tpcX)
              pc = 0;
            else if (x.xing == x.siX)
              pc = 1;
            else if (x.xing == x.tpcX)
              pc = 2;
            h18_siB->Fill(pc, (x.siNMvtx <= 2 ? 0 : (x.siNMvtx == 3 ? 1 : 2)) * 2 + pa, c17, m_w);
            if (x.hasSi && std::isfinite(x.ptSi)) h18_siPt->Fill(std::min<double>(x.ptSi / c.pt, 2.999), pa, c17, m_w);
            if (x.nIntt == 0) nI0_18++;
            if (ox == 1) nSiX18++;
          }
        }
        for (int r = 0; r < 2; r++)
        {
          for (int L = 0; L < 8; L++)
          {
            h18_lvlSum->Fill(L * 2 + r, c17, m_w * nLvl18[r][L]);
            h18_lvlSum2->Fill(L * 2 + r, c17, m_w * nLvl18[r][L] * nLvl18[r][L]);
          }
          for (int i = 0; i < 6; i++)
          {
            h18_nm1Sum->Fill(i * 2 + r, c17, m_w * nNm18[r][i]);
            h18_nm1Sum2->Fill(i * 2 + r, c17, m_w * nNm18[r][i] * nNm18[r][i]);
          }
        }
        // A: Si partner of the vertex TPC seeds paired at crossing 0
        double spOwn = 0, spLow = 0, spOut = 0;
        for (const auto &v : vs)
        {
          const int st = tpcMatchStat[v.k];
          if (st != 2 || v.k >= (int) tpcSiP.size() || !tpcSiP[v.k].has) continue;
          const SiP17 &sp = tpcSiP[v.k];
          const Cand &cd = tpc[v.k];
          const int z = c17 * 2 + v.r;
          const int xc = sp.ownX == 0 ? 0 : (sp.ownX == SHRT_MAX ? 2 : 1);
          h17_spXing->Fill(xc * 6 + std::min(sp.nIntt, 5), std::min(sp.nMvtx, 5), z, m_w);
          if (std::isfinite(sp.pt)) h17_spPt->Fill(std::min<double>(sp.pt / cd.pt, 2.999), std::min<double>(sp.pt, 4.999), z, m_w);
          const bool dirOk = std::isfinite(sp.eta) && std::isfinite(sp.phi);
          if (dirOk) h17_spDir->Fill(std::clamp<double>(sp.eta - cd.eta, -0.1999, 0.1999), std::clamp<double>(dphi(sp.phi, cd.phi), -0.1999, 0.1999), z, m_w);
          const double axPhi = j.phi + v.r * M_PI / 2;
          const double dRs = dirOk ? std::hypot(sp.eta - j.eta, dphi(sp.phi, axPhi)) : 1.199;
          h17_spDR->Fill(std::min(dRs, 1.199), z, m_w);
          const int fail = (sp.ownX != 0 ? 1 : 0) | (!(sp.pt > 0.5) ? 2 : 0) | (!(dRs < m_coneR) ? 4 : 0);
          h17_spFail->Fill(fail, z, m_w);
          if (v.r == 0)
          {
            if (fail & 1) spOwn++;
            if (fail & 2) spLow++;
            if (fail & 4) spOut++;
          }
        }
        // B1: charged content
        const double fch = (sumR[0] - sumR[1]) / rawPt;
        h17_fch->Fill(std::clamp(fch, -0.499, 1.999), std::min(sumR[1] / rawPt, 0.999), c17, m_w);
        const int nCo17 = nSt[0][0] + nSt[0][1] + nSt[0][2], nPe17 = nSt[1][0] + nSt[1][1] + nSt[1][2];
        h17_leadSeed->Fill(std::min(lead, 14.99), std::clamp(nCo17 - nPe17 + 10, 0, 40), c17, m_w);
        double chAx = NAN;
        if (sumR[0] > 0)
        {
          const double ceta = aeta / sumR[0], cphi = std::atan2(ay, ax);
          chAx = std::hypot(ceta - j.eta, dphi(cphi, j.phi));
          h17_chAxis->Fill(std::min(chAx, 0.399), std::min(sumR[0] / rawPt, 1.999), c17, m_w);
        }
        // sim truth content of the cone, matched truth jet
        double tPt = -1, tCh = NAN, tPh = NAN, tNh = NAN, tLead18 = -1;
        int tLeadPid18 = 0;
        if (truthinfo)
        {
          double sAll = 0, sT[3] = {0, 0, 0}, sCh05 = 0;
          for (const auto &tp : tVis17)
          {
            if (!inR(tp.eta, tp.phi, j.phi)) continue;
            sAll += tp.pt;
            if (tp.pt > tLead18)
            {
              tLead18 = tp.pt;
              tLeadPid18 = tp.pid;
            }
            sT[tp.type] += tp.pt;
            if (tp.type == 0 && tp.pt > 0.5) sCh05 += tp.pt;
          }
          if (sAll > 0)
          {
            tCh = sT[0] / sAll;
            tPh = sT[1] / sAll;
            tNh = sT[2] / sAll;
            h17_tCont->Fill(tPh, tNh, c17, m_w);
          }
          h17_fchTruth->Fill(std::min(sCh05 / rawPt, 1.999), std::clamp(fch, -0.499, 1.999), c17, m_w);
          double best = 0.3;
          for (const auto &tj : tJetsAll)
          {
            const double d = std::hypot(tj.eta - j.eta, dphi(tj.phi, j.phi));
            if (d < best)
            {
              best = d;
              tPt = tj.pt;
            }
          }
        }
        // B2: dijet partner among raw jets, charged recoil
        double xj = -0.05, partPt18 = -1, partEta18 = NAN;
        int partSi = 0;
        if (rawJ17)
        {
          double bestPt = 0;
          const Jet *part = nullptr;
          for (auto *o : *rawJ17)
          {
            if (!o || o == raw || o->get_pt() < 5 || std::abs(o->get_eta()) > 1.1) continue;
            if (std::abs(dphi(o->get_phi(), j.phi)) < 2.7) continue;
            if (o->get_pt() > bestPt)
            {
              bestPt = o->get_pt();
              part = o;
            }
          }
          if (part)
          {
            xj = bestPt / rawPt;
            partPt18 = bestPt;
            partEta18 = part->get_eta();
            for (const auto &c : sis)
              if (c.level >= kLvlXing0 && c.pt > 0.5 && std::hypot(c.eta - part->get_eta(), dphi(c.phi, part->get_phi())) < m_coneR) partSi = 1;
          }
        }
        h17_xj->Fill(std::min(xj, 1.999), partSi, c17, m_w);
        const double recoil = -sumOut / rawPt;
        h17_recoil->Fill(std::clamp(recoil, -0.999, 1.999), std::min(nOut, 99), c17, m_w);
        // B3: trigger patches
        const double trgMax = evMax17 >= 0 ? evMax17 * m_patchScale : -1;
        if (jOwn[ij] >= 0 && trgMax > 0) h17_trg->Fill(std::min(jOwn[ij], 39.99), std::min(jOwn[ij] / trgMax, 1.099), c17, m_w);
        // B4: calo quantities from the raw jet's constituent towers
        Tree17 &T = m_v17;
        T = Tree17();
        int cl = 0;
        double clLead = 0, clProb = NAN, clChi2 = NAN, clSum = 0;
        for (const auto &c : cl17)
        {
          if (!inR(c.eta, c.phi, j.phi)) continue;
          cl++;
          clSum += c.e;
          if (c.e > clLead)
          {
            clLead = c.e;
            clProb = c.prob;
            clChi2 = c.chi2;
          }
        }
        if (tow17 && raw)
        {
          const double eRaw = raw->get_e();
          double eSum = 0, e1 = 0, e2 = 0, deep = 0, flagE[8] = {0}, wdr = 0;
          int cal1 = -1, ie1 = -1, ip1 = -1, nT[3][3] = {{0}};
          float t1 = NAN, c21 = NAN;
          double tw[3] = {0, 0, 0}, tw1[3] = {0, 0, 0}, tw2[3] = {0, 0, 0};
          int tn[3] = {0, 0, 0};
          double hotOH = 0;
          int hie = -1, hip = -1;
          struct TT
          {
            int k, ie, ip;
            double e;
            float t;
          };
          std::vector<TT> tt;
          for (const auto &comp : raw->get_comp_vec())
          {
            int k = -1;
            if (comp.first == Jet::CEMC_TOWERINFO_RETOWER) k = 0;
            else if (comp.first == Jet::HCALIN_TOWERINFO) k = 1;
            else if (comp.first == Jet::HCALOUT_TOWERINFO || comp.first == Jet::HCALOUT_TOWER) k = 2;
            if (k < 0) continue;
            auto *tow = tc17[k]->get_tower_at_channel(comp.second);
            if (!tow) continue;
            const double e = tow->get_energy();
            const unsigned int key = tc17[k]->encode_key(comp.second);
            const int ie = tc17[k]->getTowerEtaBin(key), ip = tc17[k]->getTowerPhiBin(key);
            const float t = tow->get_time();
            eSum += e;
            const double thr[3] = {0.1, 0.5, 1.0};
            for (int h = 0; h < 3; h++)
              if (e > thr[h]) nT[k][h]++;
            const bool fl[7] = {tow->get_isHot(), tow->get_isBadChi2(), tow->get_isNotInstr(), tow->get_isNoCalib(), tow->get_isZS(), tow->get_isRecovered(), tow->get_isSaturated()};
            bool any = false;
            for (int b = 0; b < 7; b++)
              if (fl[b])
              {
                flagE[b + 1] += std::max(0.0, e);
                any = true;
              }
            if (any) flagE[0] += std::max(0.0, e);
            if (e > e1)
            {
              e2 = e1;
              e1 = e;
              cal1 = k;
              ie1 = ie;
              ip1 = ip;
              t1 = t;
              c21 = tow->get_chi2();
            }
            else if (e > e2)
              e2 = e;
            if (e > 0.3 && std::isfinite(t))
            {
              tw[k] += e;
              tw1[k] += e * t;
              tw2[k] += e * t * t;
              tn[k]++;
            }
            if (ie >= 0 && ie < 24 && ip >= 0 && ip < 64)
            {
              tt.push_back({k, ie, ip, e, t});
              if (geo17) wdr += e * std::hypot(geo17->get_etacenter(ie) - j.eta, dphi(geo17->get_phicenter(ip), j.phi));
              if (k == 2 && e > 0.3 && g3x3(0, ie, ip) + g3x3(1, ie, ip) < 0.2) deep += e;
              if (k == 2 && e > hotOH)
              {
                hotOH = e;
                hie = ie;
                hip = ip;
              }
            }
          }
          if (eRaw > 0)
          {
            for (int k = 0; k < 3; k++)
              for (int h = 0; h < 3; h++) h17_nTwr->Fill(std::min(nT[k][h], 60), k * 3 + h, c17, m_w);
            h17_top->Fill(std::min(e1 / eRaw, 1.249), std::min((e1 + e2) / eRaw, 1.249), c17, m_w);
            for (int b = 0; b < 8; b++) h17_flag->Fill(std::min(flagE[b] / std::max(eSum, 1e-9), 1.0), b, c17, m_w);
            double ihoh = NAN;
            if (hie >= 0)
            {
              const double oh = g3x3(2, hie, hip);
              if (oh > 0) ihoh = g3x3(1, hie, hip) / oh;
            }
            h17_deep->Fill(std::min(deep / eRaw, 1.249), std::isfinite(ihoh) ? std::min(ihoh, 2.499) : 0.0, c17, m_w);
            T.deep = deep / eRaw;
            T.ihoh = ihoh;
            T.top2 = (e1 + e2) / eRaw;
            T.leadFrac = e1 / eRaw;
            T.flagShare = flagE[0] / std::max(eSum, 1e-9);
            if (eSum > 0 && geo17) T.width = wdr / eSum;
          }
          for (int k = 0; k < 3; k++)
          {
            T.nTwr03[k] = 0;
            if (tn[k] >= 2 && tw[k] > 0)
            {
              const double m = tw1[k] / tw[k];
              T.tRms[k] = std::sqrt(std::max(0.0, tw2[k] / tw[k] - m * m));
              h17_tRms->Fill(std::min<double>(T.tRms[k], 2.999), k, c17, m_w);
            }
          }
          for (const auto &x : tt)
            if (x.e > 0.3) T.nTwr03[x.k]++;
          // lead tower time vs the other towers of the same calo
          if (cal1 >= 0 && std::isfinite(t1))
          {
            double so = 0, sto = 0;
            for (const auto &x : tt)
              if (x.k == cal1 && x.e > 0.3 && std::isfinite(x.t) && !(x.ie == ie1 && x.ip == ip1))
              {
                so += x.e;
                sto += x.e * x.t;
              }
            if (so > 0)
            {
              T.tLead = t1 - sto / so;
              h17_tLead->Fill(std::clamp<double>(T.tLead, -3.999, 3.999), cal1, c17, m_w);
            }
          }
          // shape around the lead tower and width
          if (ie1 >= 0 && ip1 >= 0)
          {
            double sw = 0, se = 0, se2 = 0, sp = 0, sp2 = 0;
            for (const auto &x : tt)
            {
              if (x.e <= 0) continue;
              int d = x.ip - ip1;
              if (d > 32) d -= 64;
              if (d < -32) d += 64;
              sw += x.e;
              se += x.e * x.ie;
              se2 += x.e * x.ie * x.ie;
              sp += x.e * d;
              sp2 += x.e * d * d;
            }
            if (sw > 0)
            {
              T.etaRms = std::sqrt(std::max(0.0, se2 / sw - (se / sw) * (se / sw)));
              T.phiRms = std::sqrt(std::max(0.0, sp2 / sw - (sp / sw) * (sp / sw)));
            }
          }
          if (cal1 == 2 && m_v15Ok)
          {
            const LeadOH L = leadOH(raw);
            T.lead3x3 = L.frac;
            if (e1 > 0 && ie1 >= 0) T.front = (g3x3(0, ie1, ip1) + g3x3(1, ie1, ip1)) / e1;
          }
          T.leadCal = cal1;
          T.leadIe = ie1;
          T.leadIp = ip1;
          T.leadT = t1;
          T.leadChi2 = c21;
        }
        h17_clN->Fill(std::min(cl, 20), raw && raw->get_e() > 0 ? std::min(clLead / raw->get_e(), 1.249) : 0.0, c17, m_w);
        if (cl > 0) h17_clLead->Fill(std::clamp<double>(clProb, 0, 0.9999), clChi2 > 0 ? std::clamp(std::log10(clChi2), -1.999, 5.999) : -1.999, c17, m_w);
        // B6: spectra
        const int has[4] = {d1, d2, d3, d4};
        for (int y = 0; y < 2; y++)
        {
          const double pt = y == 0 ? rawPt : j.ptCal;
          if (!std::isfinite(pt)) continue;
          h17_recoSpec->Fill(std::min(pt, 79.99), y, 0.0, m_w);
          for (int d = 0; d < 4; d++)
            if (has[d]) h17_recoSpec->Fill(std::min(pt, 79.99), y, d + 1, m_w);
        }
        if (tPt > 0)
        {
          h17_matchSpec->Fill(std::min(tPt, 79.99), 0.0, 0.0, m_w);
          for (int d = 0; d < 4; d++)
            if (has[d]) h17_matchSpec->Fill(std::min(tPt, 79.99), d + 1, 0.0, m_w);
        }
        // B5: tree
        T.run = run;
        T.evt = evtHdr ? evtHdr->get_EvtSequence() : -1;
        T.bunch = m_bunch;
        T.siDef = pat;
        T.nJ = nJ;
        T.lead = ij == 0 ? 1 : 0;
        T.w = m_w;
        T.rate = rate;
        T.zMbd = mbdvtx->get_z();
        T.zVtx = zv;
        T.mbdQS = mbdOut ? mbdOut->get_q(0) : NAN;
        T.mbdQN = mbdOut ? mbdOut->get_q(1) : NAN;
        T.vtxNtrk = pvtx->size_tracks();
        T.rawPt = rawPt;
        T.calPt = j.ptCal;
        T.eta = j.eta;
        T.phi = j.phi;
        T.emF = j.emFrac;
        T.ihF = j.ihFrac;
        T.ohF = j.ohFrac;
        T.jetT = j.t;
        T.nCl = cl;
        T.clLead = raw && raw->get_e() > 0 ? clLead / raw->get_e() : 0;
        T.clProb = clProb;
        T.clChi2 = clChi2;
        T.clSum = raw && raw->get_e() > 0 ? clSum / raw->get_e() : 0;
        T.trgOwn = jOwn[ij];
        T.trgOther = jOther[ij];
        T.trgMax = trgMax;
        for (int s3 = 0; s3 < 3; s3++)
        {
          T.nSt[s3] = nSt[0][s3];
          T.nStP[s3] = nSt[1][s3];
        }
        T.nTrk = nTrk;
        T.fch = fch;
        T.sumPerp = sumR[1];
        T.leadSeed = lead;
        T.chAxis = chAx;
        T.sumTrk = sumTrk;
        T.xj = xj;
        T.recoil = recoil;
        T.spOwnX0 = spOwn;
        T.spLowPt = spLow;
        T.spOut = spOut;
        T.tPt = tPt;
        T.tCh = tCh;
        T.tPh = tPh;
        T.tNh = tNh;
        for (int L = 0; L < 8; L++)
        {
          T.nLvl[L] = nLvl18[0][L];
          T.nLvlP[L] = nLvl18[1][L];
        }
        for (int i = 0; i < 6; i++)
        {
          T.nNm1[i] = nNm18[0][i];
          T.nNm1P[i] = nNm18[1][i];
        }
        T.nI0 = nI0_18;
        T.nSiX = nSiX18;
        T.x1 = x1_18;
        T.x2 = x2_18;
        T.qPdf = qPdf18;
        T.qEvt = qEvt18;
        T.proc = proc18;
        {
          double best = 1e9;
          for (const auto &pr : partons18)
          {
            const double d = std::hypot(pr.eta - j.eta, dphi(pr.phi, j.phi));
            if (d < best)
            {
              best = d;
              T.pFl = pr.pdg;
              T.pPt = pr.pt;
              T.pDR = d;
            }
          }
        }
        T.tLeadPt = tLead18;
        T.tLeadPid = tLeadPid18;
        T.partPt = partPt18;
        T.partEta = partEta18;
        if (m_t17) m_t17->Fill();
      }
      // v19: close-pair stage scan, nearest-neighbour seed efficiency, EEC-level bias; sim: truth pair efficiency
      {
        std::map<unsigned int, int> siUse;
        for (const auto &x : trkX)
          if (x.siId != UINT_MAX) siUse[x.siId]++;
        fillV19(probes19, jets19, zv, siUse, nSiX19);
        if (truthinfo && !oo19.empty()) fillV19Truth(tCharged, tJetsAll, jets19, oo19, kin19);
      }
      // v20: per-track record (seeds, cluster keys, Si-seed sharing, truth match), then pair categories, cleanups, t20
      {
        const int nTrk = std::min(trkX.size(), cands[kTrk].size());
        std::vector<Trk20> tr20(nTrk);
        std::map<unsigned int, std::vector<int>> bySi;
        for (int k = 0; k < nTrk; k++)
        {
          const auto &ex = trkX[k];
          const auto &cd = cands[kTrk][k];
          auto &t = tr20[k];
          t.pt = cd.pt;
          t.eta = cd.eta;
          t.phi = cd.phi;
          t.q = cd.charge;
          t.level = cd.level;
          if (const SvtxTrack *trk = trackmap->get(ex.key))
          {
            t.px = trk->get_px();
            t.py = trk->get_py();
            t.pz = trk->get_pz();
            t.z0 = trk->get_z();
            t.ndf = trk->get_ndf();
          }
          t.quality = ex.quality;
          t.nMv = ex.nMvtx;
          t.nIn = ex.nIntt;
          t.nTp = ex.nTpc;
          t.dedx = ex.dedx;
          t.dcaXY = ex.dcaXY;
          t.dcaZ = ex.dcaZ;
          t.xTrk = ex.xing;
          t.xSi = ex.siX;
          t.xTpc = ex.tpcX;
          t.tpcId = ex.tpcId;
          t.siId = ex.siId;
          const TrackSeed *ts = tpcSeeds && ex.tpcId < tpcSeeds->size() ? tpcSeeds->get(ex.tpcId) : nullptr;
          const TrackSeed *ss = siSeeds && ex.siId < siSeeds->size() ? siSeeds->get(ex.siId) : nullptr;
          if (ts)
          {
            t.ptT = ts->get_pt();
            t.etaT = ts->get_eta();
            t.phiT = ts->get_phi();
            t.qT = ts->get_charge();
            for (auto ck = ts->begin_cluster_keys(); ck != ts->end_cluster_keys(); ++ck)
            {
              if (TrkrDefs::getTrkrId(*ck) != TrkrDefs::tpcId) continue;
              t.kTpc.push_back(*ck);
              const int L = TrkrDefs::getLayer(*ck);
              if (t.layLo < 0 || L < t.layLo) t.layLo = L;
              if (L > t.layHi)
              {
                t.layHi = L;
                t.side = TpcDefs::getSide(*ck);
                t.sector = TpcDefs::getSectorId(*ck);
              }
            }
            std::sort(t.kTpc.begin(), t.kTpc.end());
          }
          if (ss)
          {
            t.ptS = ss->get_pt();
            t.etaS = ss->get_eta();
            t.phiS = ss->get_phi();
            t.qS = ss->get_charge();
            for (auto ck = ss->begin_cluster_keys(); ck != ss->end_cluster_keys(); ++ck) t.kSi.push_back(*ck);
            std::sort(t.kSi.begin(), t.kSi.end());
          }
          if (ex.siId != UINT_MAX) bySi[ex.siId].push_back(k);
          if (k < (int) kin20T.size())
          {
            t.tKin = kin20T[k];
            t.nKin = kin20N[k];
            t.tOO = oo20T[k];
          }
        }
        for (const auto &[sid, v] : bySi)
        {
          int best = v[0];
          for (int k : v)
            if (tr20[k].quality < tr20[best].quality) best = k;
          for (int k : v)
          {
            tr20[k].siUsers = v.size();
            tr20[k].siRank = v.size() < 2 ? 0 : (k == best ? 1 : 2);
          }
        }
        std::map<unsigned int, int> probeOf;
        for (int i = 0; i < (int) probes19.size(); i++) probeOf[probes19[i].tpcIdx] = i;
        for (auto &t : tr20)
        {
          const auto f = probeOf.find(t.tpcId);
          if (f == probeOf.end()) continue;
          t.nCand = probes19[f->second].si.size();
          t.stage = probes19[f->second].stage;
        }
        auto *eh20 = findNode::getClass<EventHeader>(topNode, "EventHeader");
        fillV21(tr20, jets19, recoConsts::instance()->get_IntFlag("RUNNUMBER"), truthinfo != nullptr, tCharged, tJetsAll, zv);
        fillV20(tr20, probes19, jets19, zv, recoConsts::instance()->get_IntFlag("RUNNUMBER"), eh20 ? eh20->get_EvtSequence() : -1,
                truthinfo, tCharged, tJetsAll);
      }
    }

    // track projection to radius R [m]: azimuthal shift (inside the coil: helix; beyond: straight line) and detector eta
    auto bendShift = [&](double pt, double R)
    {
      const double rho = pt / (0.3 * m_bField);
      if (R <= m_coilR) return std::asin(std::min(1.0, R / (2 * rho)));
      const double a = std::asin(std::min(1.0, m_coilR / (2 * rho)));
      return 2 * a - std::asin(m_coilR * std::sin(a) / R);
    };
    auto trackDir = [&](double pt, double R)  // angle of the track direction to radial at R beyond the coil
    {
      const double rho = pt / (0.3 * m_bField);
      const double a = std::asin(std::min(1.0, m_coilR / (2 * rho)));
      return std::asin(m_coilR * std::sin(a) / R);
    };
    auto *geoIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    auto *geoOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
    if (!geoOH) geoOH = geoIH;
    const double kRad[3] = {1.0, 1.27, 2.25};  // EMCal (retowered), IHCal, OHCal mid-depth [m]
    struct Proj
    {
      int ie{-1};
      int ip{-1};
      double phi{0};
    };
    auto project = [&](const Cand &cd, int k) -> Proj
    {
      Proj p;
      RawTowerGeomContainer *g = k == 2 ? geoOH : geoIH;
      if (!g) return p;
      const double R = kRad[k];
      p.phi = TVector2::Phi_mpi_pi(cd.phi - (cd.charge > 0 ? 1 : -1) * bendShift(cd.pt, R));
      const double zHit = zv / 100.0 + R * std::sinh(cd.eta);
      p.ie = g->get_etabin(std::asinh(zHit / R));
      p.ip = g->get_phibin(p.phi);
      if (p.ie < 0 || p.ie >= 24 || p.ip < 0 || p.ip >= 64) p.ie = p.ip = -1;
      return p;
    };
    auto e3x3 = [&](int k, const Proj &p)
    {
      double e = 0;
      for (int a = p.ie - 1; a <= p.ie + 1; a++)
      {
        if (a < 0 || a >= 24) continue;
        for (int b = -1; b <= 1; b++) e += std::max(0.0, gEv12[k][a][(p.ip + b + 64) % 64]);
      }
      return e;
    };

    // ---- v13: corrected axis, Si-class definitions, event Si class
    std::vector<double> jPhiC(nJ), jRad(nJ);
    std::vector<int> jSiD1(nJ, 0), jSiD2(nJ, 0);
    int evSi = 0;
    for (int ij = 0; ij < nJ; ij++)
    {
      const JetAxis &j = cJets[ij];
      const double fe = std::isfinite(j.emFrac) ? j.emFrac : 0.5, fo = std::isfinite(j.ohFrac) ? j.ohFrac : 0.5;
      const double fi = std::isfinite(j.ihFrac) ? j.ihFrac : std::max(0.0, 1 - fe - fo);
      const double fs = fe + fi + fo > 0 ? fe + fi + fo : 1;
      jPhiC[ij] = TVector2::Phi_mpi_pi(j.phi + (fe * m_phiOff[0] + fi * m_phiOff[1] + fo * m_phiOff[2]) / fs);
      jRad[ij] = (fe * kRad[0] + fi * kRad[1] + fo * kRad[2]) / fs;  // energy-weighted calo radius [m]
    }
    if (haveSeeds)
    {
      for (const auto &sd : cands[kSi])
      {
        if (sd.level < kLvlXing0 || sd.pt <= kPtCut[1]) continue;
        evSi = 1;
        for (int ij = 0; ij < nJ; ij++)
        {
          const JetAxis &j = cJets[ij];
          const double de = sd.eta - j.eta;
          if (std::hypot(dphi(sd.phi, j.phi), de) < 0.6) jSiD1[ij] = 1;
          const double phiCalo = sd.phi - (sd.charge > 0 ? 1 : -1) * bendShift(sd.pt, jRad[ij]);
          if (std::hypot(dphi(phiCalo, jPhiC[ij]), de) < m_coneR) jSiD2[ij] = 1;
        }
      }
    }

    // ---- section 1, 4, 5, B, C, E: per jet
    for (int ij = 0; ij < nJ; ij++)
    {
      const JetAxis &j = cJets[ij];
      const std::vector<int> cs = cats(ij);
      const int si = jS[ij];
      const double jp = ptJ(j.pt);
      const int hiJ = j.pt >= hiCut ? 1 : 0;
      for (int c : cs)
      {
        h12_jetPt->Fill(std::min<double>(j.pt, 99.9), c, m_w);
        h12_jetEtaPhi->Fill(j.eta, j.phi, c, m_w);
        if (std::isfinite(j.ohFrac)) h12_ohFrac->Fill(std::clamp(j.ohFrac, -0.049f, 1.049f), jp, c, m_w);
        if (std::isfinite(j.emFrac)) h12_emFrac->Fill(std::clamp(j.emFrac, -0.049f, 1.049f), jp, c, m_w);
      }
      double sumPt = 0, sPt = 0, sDp = 0, sDe = 0;
      int nIn05 = 0, netQ = 0;
      for (int k : good)
      {
        const Cand &cd = tr[k];
        const double dp = dphi(cd.phi, j.phi), de = cd.eta - j.eta, dr = std::hypot(dp, de);
        const int q = qi(cd);
        const bool inC = dr < m_coneR;
        const bool inP = std::hypot(dphi(cd.phi, j.phi + M_PI / 2), de) < m_coneR;
        if (inC)
        {
          sumPt += cd.pt;
          netQ += cd.charge > 0 ? 1 : -1;
          if (cd.pt > 0.5)
          {
            nIn05++;
            sPt += cd.pt;
            sDp += cd.pt * dp;
            sDe += cd.pt * de;
          }
        }
        for (int c : cs)
        {
          if (inC) h12_trkPt->Fill(cd.pt, jp, ((c * 2 + q) * 2 + 0), m_w);
          if (inP) h12_trkPt->Fill(cd.pt, jp, ((c * 2 + q) * 2 + 1), m_w);
          if (std::abs(de) < m_coneR) h12_dPhi->Fill(std::clamp(dp, -1.199, 1.199), cd.pt, (c * 2 + q) * 2 + hiJ, m_w);
          if (std::abs(dp) < m_coneR) h12_dEta->Fill(std::clamp(de, -1.199, 1.199), cd.pt, (c * 2 + q) * 2 + hiJ, m_w);
          if (dr < 1) h12_dR->Fill(dr, cd.pt, c * 2 + q, m_w);
        }
        // section 4: bending variable, jets 15-30 GeV
        if (j.pt < (m_selectRaw ? 22 : 30) && std::abs(de) < m_coneR && cd.pt > 0.5 && cd.pt < 5)
        {
          const double x = std::clamp(dp * cd.pt, -1.199, 1.199);
          h12_bend->Fill(x, cd.pt, q * 17 + std::clamp((int) ((j.eta + 0.7) / 0.35), 0, 3), m_w);
          h12_bend->Fill(x, cd.pt, q * 17 + 4 + std::clamp((int) ((j.phi + M_PI) / (M_PI / 4)), 0, 7), m_w);
          if (std::isfinite(j.ohFrac)) h12_bend->Fill(x, cd.pt, q * 17 + 12 + std::clamp((int) (j.ohFrac / 0.2), 0, 4), m_w);
        }
      }
      for (int c : cs) h12_chFrac->Fill(std::min(sumPt / j.pt, 1.999), jp, c, m_w);
      // v13 per-jet
      {
        const int sd[3] = {si, jSiD1[ij], jSiD2[ij]};
        const double of = std::isfinite(j.ohFrac) ? std::clamp(j.ohFrac, 0.0f, 0.999f) : 0.0;
        for (int d = 0; d < 3; d++)
        {
          h13_siDef->Fill(ptJ(j.pt), of, d * 2 + sd[d], m_w);
          h13_siDefCh->Fill(std::min(sumPt / j.pt, 1.999), jp, d * 2 + sd[d], m_w);
          h13_noSiPhi->Fill(j.phi, d * 2 + sd[d], m_w);
        }
        if (std::isfinite(j.ptCal)) h13_calRaw->Fill(ptJ(j.pt), std::min<double>(j.ptCal, 79.9), si, m_w);
        h13_jetEvSi->Fill(ptJ(j.pt), si, evSi, m_w);
        const int ob = std::isfinite(j.ohFrac) ? std::clamp((int) (j.ohFrac / 0.2), 0, 4) : -1;
        for (int k : good)
        {
          const Cand &cd = tr[k];
          const double dpc = dphi(cd.phi, jPhiC[ij]), de = cd.eta - j.eta, drc = std::hypot(dpc, de);
          const int q = qi(cd);
          if (std::abs(de) < m_coneR) h13_dPhiC->Fill(std::clamp(dpc, -1.199, 1.199), cd.pt, (si * 2 + q) * 2 + hiJ, m_w);
          if (drc < 1) h13_dRC->Fill(drc, cd.pt, si * 2 + q, m_w);
          if (ob >= 0 && j.pt < (m_selectRaw ? 22 : 30) && std::abs(de) < m_coneR && cd.pt > 0.5 && cd.pt < 5)
            h13_bendC->Fill(std::clamp(dpc * cd.pt, -1.199, 1.199), cd.pt, q * 5 + ob, m_w);
        }
      }
      // charged-track axis
      if (nIn05 >= 2 && sPt > 0)
      {
        const double cEta = j.eta + sDe / sPt, cPhi = j.phi + sDp / sPt;
        h12_axisOff->Fill(std::clamp(-sDp / sPt, -0.399, 0.399), std::clamp(netQ, -6, 6), si + 2 * hiJ, m_w);
        h12_axisOffEta->Fill(std::clamp(-sDe / sPt, -0.399, 0.399), std::clamp(netQ, -6, 6), si + 2 * hiJ, m_w);
        for (int k : good)
        {
          const Cand &cd = tr[k];
          const double dr = std::hypot(dphi(cd.phi, cPhi), cd.eta - cEta);
          if (dr < 1)
            for (int c : cs) h12_dRch->Fill(dr, cd.pt, c * 2 + qi(cd), m_w);
        }
      }
      // E: raw jet pT
      Jet *rj = rawJets && j.rawId >= 0 && j.rawId < (int) rawJets->size() ? rawJets->get_jet(j.rawId) : nullptr;
      if (rj)
      {
        const double rp = std::min<double>(rj->get_pt(), 39.9);
        h12_rawSi->Fill(rp, std::isfinite(j.ohFrac) ? std::clamp(j.ohFrac, 0.0f, 0.999f) : 0.0, si, m_w);
        h12_rawNTrk->Fill(rp, std::min(nIn05, 30), si, m_w);
        for (int k : good)
        {
          const Cand &cd = tr[k];
          if (cd.pt < 0.75 || cd.pt > 2 || std::abs(cd.eta - j.eta) > m_coneR) continue;
          const double x = dphi(cd.phi, j.phi) * cd.pt * (cd.charge > 0 ? 1 : -1);
          h12_rawQ->Fill(rp, (x > 0.3 && x < 0.65) ? 0 : ((x < -0.3 && x > -0.65) ? 1 : 2), qi(cd), m_w);
        }
      }
      // B: OHCal lead tower near one track's projected OHCal impact
      int spY = 0;
      bool spFlag = false;
      if (jLead[ij].cal == 2 && gridOk)
      {
        spY = 1;
        double bestE = -1;
        int bestK = -1;
        for (int k : good)
        {
          const Cand &cd = tr[k];
          if (cd.pt < 0.5 || cd.pt > 3) continue;
          const Proj p = project(cd, 2);
          if (p.ie < 0) continue;
          int dpI = std::abs(p.ip - jLead[ij].ip);
          dpI = std::min(dpI, 64 - dpI);
          if (std::abs(p.ie - jLead[ij].ie) > 1 || dpI > 1) continue;
          if (cd.pt > bestE)
          {
            bestE = cd.pt;
            bestK = k;
          }
        }
        if (bestK >= 0)
        {
          const Cand &cd = tr[bestK];
          const double ep = jLead[ij].e / (cd.pt * std::cosh(cd.eta));
          spY = 2 + qi(cd);
          spFlag = ep > 2;
          h12_spEp->Fill(std::min(ep, 9.99), cd.pt, si * 2 + qi(cd), m_w);
        }
        // ---- v14: the OHCal lead tower of low-pT jets, the matched track and the other tracks in the cone
        if (j.pt < (m_selectRaw ? 22 : 30))
        {
          const LeadTwr &L = jLead[ij];
          const int z6 = (spY - 1) * 2 + si;
          if (j.pt < hiCut) h14_leadMap->Fill(L.ie, L.ip, z6, m_w);
          const double eL = std::min(L.e, 39.9);
          if (std::isfinite(L.t)) h14_leadTime->Fill(std::clamp<double>(L.t, -5.999, 5.999), eL, z6, m_w);
          h14_leadChi2->Fill(std::isfinite(L.chi2) && L.chi2 > 0 ? std::clamp(std::log10(L.chi2), -0.99f, 7.99f) : -0.99, eL, z6, m_w);
          double eOH = 0, eFr = 0;
          for (int a = L.ie - 1; a <= L.ie + 1; a++)
          {
            if (a < 0 || a >= 24) continue;
            for (int b = -1; b <= 1; b++)
            {
              const int ib = (L.ip + b + 64) % 64;
              eOH += std::max(0.0, gEv12[2][a][ib]);
              eFr += std::max(0.0, gEv12[0][a][ib]) + std::max(0.0, gEv12[1][a][ib]);
            }
          }
          if (L.e > 0)
          {
            h14_leadShape->Fill(eOH > 0 ? std::min(L.e / eOH, 0.999) : 0.999, std::min(eFr / L.e, 2.999), z6, m_w);
            if (L.eRaw > 0) h14_leadFrac->Fill(std::min(L.e / L.eRaw, 0.999), std::min(L.nOH, 30), z6, m_w);
          }
          if (bestK >= 0 && geoOH)
          {
            const Cand &cd = tr[bestK];
            const int q = qi(cd);
            h14_leadE->Fill(std::min(L.e, 19.99), std::min<double>(cd.pt * std::cosh(cd.eta), 4.99), q * 2 + si, m_w);
            const Proj pr = project(cd, 2);
            const double zHit = zv / 100.0 + kRad[2] * std::sinh(cd.eta);
            const double wP = 2 * M_PI / 64, wE = 2.2 / 24;
            const double xP = (cd.charge > 0 ? 1 : -1) * dphi(pr.phi, geoOH->get_phicenter(L.ip)) / wP;
            const double xE = (std::asinh(zHit / kRad[2]) - geoOH->get_etacenter(L.ie)) / wE;
            h14_mPos->Fill(std::clamp(xP, -1.499, 1.499), std::clamp(xE, -1.499, 1.499), q * 2 + si, m_w);
          }
          for (int k : good)
          {
            const Cand &cd = tr[k];
            if (cd.pt < 0.5 || cd.pt > 3) continue;
            const bool matched = k == bestK;
            if (!matched && std::hypot(dphi(cd.phi, j.phi), cd.eta - j.eta) > m_coneR) continue;
            const auto &ex = trkX[k];
            const int zq = qi(cd) * 2 + (matched ? 1 : 0);
            h14_mCl->Fill(std::min(ex.nTpc, 60), std::min(ex.nMvtx, 7) * 5 + std::min(ex.nIntt, 4), zq, m_w);
            h14_mDca->Fill(std::clamp<double>(ex.dcaXY, -0.4999, 0.4999), std::clamp<double>(ex.dcaZ, -0.1999, 0.1999), zq, m_w);
            h14_mQual->Fill(std::min<double>(ex.quality, 9.999), cd.eta, zq, m_w);
            if (std::isfinite(ex.dedx)) h14_mDedx->Fill(cd.pt * std::cosh(cd.eta), std::min<double>(ex.dedx, 1999), zq, m_w);
            h14_mAng->Fill(std::clamp(-(cd.charge > 0 ? 1 : -1) * trackDir(cd.pt, kRad[2]) * 180 / M_PI, -44.9, 44.9), cd.pt, zq, m_w);
          }
        }
      }
      else if (jLead[ij].cal < 0)
      {
        spY = -1;
      }
      if (spY >= 0)
        for (int c : cs) h12_spFrac->Fill(jp, spY, c, m_w);
      if (spY >= 0 && j.pt < hiCut) h14_run->Fill(run, spY, si, m_w);
      h12_spNTrk->Fill(ptJ(j.pt), std::min(nIn05, 30), si * 2 + (spFlag ? 1 : 0), m_w);
    }

    // ---- section 2: tag-probe pairs
    for (int it = 0; it < nJ; it++)
    {
      if (!jTag[it]) continue;
      for (int ip = 0; ip < nJ; ip++)
      {
        if (ip == it || !jPrb[ip]) continue;
        const double adp = std::abs(dphi(cJets[it].phi, cJets[ip].phi));
        if (adp < 3 * M_PI / 4) continue;
        const int pc = jS[it] + 2 * jS[ip];
        h12_tpPair->Fill(ptJ(cJets[it].pt), ptJ(cJets[ip].pt), pc, m_w);
        h12_tpBal->Fill(std::min(cJets[ip].pt / cJets[it].pt, 2.999f), ptJ(cJets[it].pt), pc, m_w);
        h12_tpDphi->Fill(adp, pc, m_w);
        h13_tpPairEv->Fill(ptJ(cJets[it].pt), pc, evSi, m_w);
      }
    }

    // ---- section 3 and F: tracks
    for (int k = 0; k < (int) tr.size(); k++)
    {
      const Cand &cd = tr[k];
      const auto &ex = trkX[k];
      const int q = qi(cd);
      const bool inC = inAnyCone(cd);
      for (int L = 0; L <= std::min(cd.level, kNLvl - 1); L++) h12_qLvl->Fill(L, cd.pt, q * 2 + (inC ? 1 : 0), m_w);
      if (ex.seedType >= 0) h12_qSeed->Fill(cd.pt, ex.seedType, q * 2 + (inC ? 1 : 0), m_w);
      if (cd.level < kLvlQuality) continue;
      const double adL = std::abs(dphi(cd.phi, cJets.front().phi));
      const bool trans = adL > M_PI / 3 && adL < 2 * M_PI / 3;
      for (int g = 0; g < 3; g++)
      {
        if ((g == 1 && !inC) || (g == 2 && !trans)) continue;
        h12_qPtEta->Fill(cd.pt, cd.eta, q * 3 + g, m_w);
        h12_qPhi->Fill(cd.phi, cd.pt, q * 3 + g, m_w);
      }
      h12_qVz->Fill(std::clamp<double>(zv, -19.9, 19.9), cd.pt, q, m_w);
      h12_qRun->Fill(run, cd.pt, q, m_w);
      if (m_gemOk) h12_qGem->Fill(gx, cd.pt, q, m_w);
      if (std::isfinite(ex.ptTpc)) h12_ratTpc->Fill(std::min<double>(cd.pt / ex.ptTpc, 1.999), cd.pt, q * 2 + (inC ? 1 : 0), m_w);
      if (std::isfinite(ex.ptSi)) h12_ratSi->Fill(std::min<double>(cd.pt / ex.ptSi, 1.999), cd.pt, q * 2 + (inC ? 1 : 0), m_w);
      const double qpt = cd.charge / cd.pt;
      if (std::isfinite(ex.qptTpc)) h12_dqpt->Fill(std::clamp(qpt - ex.qptTpc, -0.1999, 0.1999), cd.pt, q * 2 + 0, m_w);
      if (std::isfinite(ex.qptSi)) h12_dqpt->Fill(std::clamp(qpt - ex.qptSi, -0.1999, 0.1999), cd.pt, q * 2 + 1, m_w);
      // F: dE/dx
      if (std::isfinite(ex.dedx))
      {
        const double p = cd.pt * std::cosh(cd.eta);
        const double dd = std::min<double>(ex.dedx, 2999);
        bool bent = false;
        for (const auto &j : cJets)
        {
          if (std::abs(cd.eta - j.eta) > m_coneR) continue;
          const double x = dphi(cd.phi, j.phi) * cd.pt * (cd.charge > 0 ? 1 : -1);
          bent = bent || (x > 0.3 && x < 0.65);
        }
        h12_dedx->Fill(p, dd, q * 4 + 0, m_w);
        if (inC) h12_dedx->Fill(p, dd, q * 4 + 1, m_w);
        if (bent && cd.pt > 0.75 && cd.pt < 2) h12_dedx->Fill(p, dd, q * 4 + 2, m_w);
        if (std::abs(ex.dcaXY) > 0.1) h12_dedx->Fill(p, dd, q * 4 + 3, m_w);
        if (q == 0 && p > 0.4 && p < 0.6) h12_dedxRun->Fill(run, std::min(dd, 999.0), m_w);
      }
      // A / G: isolated tracks projected to the calorimeters
      if (gridOk && cd.pt > 0.5 && cd.pt < 8)  // v12 fills keep pT < 5; v13 centroids use pT 1-8
      {
        const bool v12pt = cd.pt < 5;
        bool iso = true;
        for (const auto &j : cJets) iso = iso && std::hypot(cd.eta - j.eta, dphi(cd.phi, j.phi)) > 2 * m_coneR;
        for (int k2 : good)
        {
          if (!iso) break;
          if (k2 != k && tr[k2].pt > 0.2 && std::hypot(tr[k2].eta - cd.eta, dphi(tr[k2].phi, cd.phi)) < 0.4) iso = false;
        }
        if (iso)
        {
          const double p = cd.pt * std::cosh(cd.eta);
          double eSum = 0;
          bool ok = true;
          double eOH = 0;
          Proj pOH;
          for (int c = 0; c < 3; c++)
          {
            const Proj pr = project(cd, c);
            if (pr.ie < 0)
            {
              ok = false;
              break;
            }
            const double e = e3x3(c, pr);
            eSum += e;
            if (v12pt) h12_isoE->Fill(std::min(e / p, 2.999), cd.pt, c * 2 + q, m_w);
            // v13: E-weighted 5x5 centroid around the projected point, relative to the projected phi / detector eta
            RawTowerGeomContainer *gC = c == 2 ? geoOH : geoIH;
            if (cd.pt > 1 && gC)
            {
              RawTowerGeomContainer *g = gC;
              double sE = 0, sP = 0, sEt = 0;
              for (int a = pr.ie - 2; a <= pr.ie + 2; a++)
              {
                if (a < 0 || a >= 24) continue;
                for (int b = -2; b <= 2; b++)
                {
                  const int ib = (pr.ip + b + 64) % 64;
                  const double et = gEv12[c][a][ib];
                  if (et <= 0) continue;
                  sE += et;
                  sP += et * dphi(g->get_phicenter(ib), pr.phi);
                  sEt += et * g->get_etacenter(a);
                }
              }
              if (sE > 0.1)
              {
                const double dPc = std::clamp(sP / sE, -0.1499, 0.1499);
                const double etaDet = std::asinh((zv / 100.0 + kRad[c] * std::sinh(cd.eta)) / kRad[c]);
                h13_isoCen->Fill(dPc, cd.pt, c * 2 + q, m_w);
                h13_isoCenDEta->Fill(std::clamp(sEt / sE - etaDet, -0.1499, 0.1499), cd.pt, c * 2 + q, m_w);
                if (cd.pt > 2)
                {
                  h13_isoCenPhi->Fill(dPc, pr.ip, c * 2 + q, m_w);
                  h13_isoCenEta->Fill(dPc, cd.eta, c * 2 + q, m_w);
                }
              }
            }
            if (c == 2)
            {
              eOH = e;
              pOH = pr;
            }
          }
          if (ok && v12pt)
          {
            h12_isoE->Fill(std::min(eSum / p, 2.999), cd.pt, 3 * 2 + q, m_w);
            const int pb = cd.pt < 0.8 ? 0 : (cd.pt < 1.1 ? 1 : (cd.pt < 1.5 ? 2 : (cd.pt < 3 ? 3 : -1)));
            if (pb >= 0)
            {
              const double ep = std::min(eOH / p, 2.999);
              // signed direction of the track to radial at OHCal mid-depth, sign of the azimuthal shift (phi decreases for +)
              const double ang = -(cd.charge > 0 ? 1 : -1) * trackDir(cd.pt, kRad[2]) * 180 / M_PI;
              h12_isoAng->Fill(ep, std::clamp(ang, -44.9, 44.9), q * 4 + pb, m_w);
              h12_isoEta->Fill(ep, cd.eta, q * 4 + pb, m_w);
              const auto bnd = geoOH->get_phibounds(pOH.ip);
              const double w = bnd.second - bnd.first;
              if (w > 0) h12_isoPos->Fill(ep, std::clamp(TVector2::Phi_0_2pi(pOH.phi - bnd.first) / w, 0.0, 0.999), q * 4 + pb, m_w);
            }
          }
        }
      }
    }

    // ---- D: charged-only jets
    {
      auto chJets = [&](const std::vector<fastjet::PseudoJet> &in, int z)
      {
        if (in.empty()) return;
        fastjet::ClusterSequence csq(in, fastjet::JetDefinition(fastjet::antikt_algorithm, 0.4));
        for (const auto &cj : csq.inclusive_jets(3.0))
          if (std::abs(cj.eta()) < 0.7) h12_chJet->Fill(std::min(cj.perp(), 59.9), cj.eta(), z, m_w);
      };
      std::vector<fastjet::PseudoJet> in0, in1, inT;
      for (const auto &cd : tr)
      {
        if (cd.pt <= 0.2 || std::abs(cd.eta) > 1.1) continue;
        const double px = cd.pt * std::cos(cd.phi), py = cd.pt * std::sin(cd.phi), pz = cd.pt * std::sinh(cd.eta);
        const fastjet::PseudoJet pj(px, py, pz, std::sqrt(px * px + py * py + pz * pz));
        if (cd.level >= kLvlXing0) in0.push_back(pj);
        if (cd.level >= kLvlQuality) in1.push_back(pj);
      }
      for (const auto &tp : tCharged)
      {
        const double px = tp.pt * std::cos(tp.phi), py = tp.pt * std::sin(tp.phi), pz = tp.pt * std::sinh(tp.eta);
        inT.emplace_back(px, py, pz, std::sqrt(px * px + py * py + pz * pz));
      }
      chJets(in0, 0);
      chJets(in1, 1);
      if (truthinfo) chJets(inT, 2);
    }

    // ---- I: events where the busiest crossing-0 vertex is not the MBD-closest one
    if (bBusiest)
    {
      auto inV = [&](const Cand &cd, int v) { return cd.vtxLevel[v] >= kLvlQuality; };
      for (int v = 0; v < 2; v++)
      {
        for (int k = 0; k < (int) tr.size(); k++)
        {
          const Cand &cd = tr[k];
          if (cd.vtxLevel[v] >= kLvlLeadVtx)
          {
            const double dxy = v == 0 ? trkX[k].dcaXY : trkX[k].dcaXY1, dz = v == 0 ? trkX[k].dcaZ : trkX[k].dcaZ1;
            if (std::isfinite(dxy) && std::isfinite(dz)) h_xVtx_dca->Fill(std::clamp(dxy, -0.999, 0.999), std::clamp(dz, -1.999, 1.999), v, m_w);
          }
          if (inV(cd, v)) h_xVtx_trkPt->Fill(cd.pt, qi(cd), v, m_w);
        }
        for (int ij = 0; ij < nJ; ij++)
        {
          const JetAxis &j = cJets[ij];
          int nIn = 0, nPerp = 0;
          double sPt = 0;
          for (const auto &cd : tr)
          {
            if (!inV(cd, v)) continue;
            const double dp = dphi(cd.phi, j.phi), de = cd.eta - j.eta, dr = std::hypot(dp, de);
            if (dr < m_coneR) sPt += cd.pt;
            if (cd.pt > 0.5 && dr < m_coneR) nIn++;
            if (cd.pt > 0.5 && std::hypot(dphi(cd.phi, j.phi + M_PI / 2), de) < m_coneR) nPerp++;
            if (cd.pt > 0.5 && std::abs(dp) < 1 && std::abs(de) < 1) h_xVtx_dEtaDPhi->Fill(dp, de, v, m_w);
            if (std::abs(de) < m_coneR) h_xVtx_dPhi->Fill(std::clamp(dp, -1.199, 1.199), cd.pt, qi(cd) * 2 + v, m_w);
            if (dr < 1) h_xVtx_dR->Fill(dr, cd.pt, v, m_w);
          }
          const double jpt = std::clamp<double>(j.pt, jTop - 44.9, jTop);
          h_xVtx_nCone->Fill(jpt, std::min(nIn, 39), jS[ij] * 2 + v, m_w);
          h_xVtx_nCone->Fill(jpt, 40 + std::min(nPerp, 39), jS[ij] * 2 + v, m_w);
          h_xVtx_chFrac->Fill(jpt, std::min(sPt / j.pt, 1.999), jS[ij] * 2 + v, m_w);
        }
      }
    }
  }

  // silicon-TPC matching vs position
  for (int k = 0; k < (int) cands[kTpc].size() && k < (int) tpcMatchStat.size(); k++)
  {
    const auto &cd = cands[kTpc][k];
    h_tpcMatch_pt_eta->Fill(cd.pt, cd.eta, tpcMatchStat[k], m_w);
    if (cd.pt <= 0.5) continue;
    h_tpcMatch_phi->Fill(cd.phi, tpcMatchStat[k], m_w);
    if (m_gemOk) h_gem_tpcMatch->Fill(gx, tpcMatchStat[k], m_w);
    double dRj = 1.999;
    for (const auto &j : cJets) dRj = std::min(dRj, std::hypot(cd.eta - j.eta, dphi(cd.phi, j.phi)));
    h_tpcMatch_dRjet->Fill(std::min(dRj, 1.999), tpcMatchStat[k], m_w);
  }
  // how each pair's crossing was decided, all pairs and pairs whose TPC seed is in a jet cone
  for (const auto &pr : pairRecs)
  {
    double dRj = 1.999;
    for (const auto &j : cJets) dRj = std::min(dRj, std::hypot(pr.eta - j.eta, dphi(pr.phi, j.phi)));
    h_pairXingCat->Fill(pr.pt, pr.cat, 0.0, m_w);
    if (dRj < m_coneR) h_pairXingCat->Fill(pr.pt, pr.cat, 1.0, m_w);
  }

  // =====================================================================================
  // truth vs reco in reco-selected events
  if (truthinfo)
  {
    for (const auto &tp : tCharged)
    {
      bool inC = false;
      for (const auto &j : cJets) inC = inC || std::hypot(tp.eta - j.eta, dphi(tp.phi, j.phi)) < m_coneR;
      h12_tQ->Fill(tp.pt, tp.eta, (tp.charge > 0 ? 2.0 : 0.0) + (inC ? 1.0 : 0.0), m_w);
      for (const auto &j : cJets)
      {
        const double dp = dphi(tp.phi, j.phi);
        const double de = tp.eta - j.eta;
        const double dr = std::hypot(dp, de);
        if (tp.pt > 0.5 && std::abs(dp) < m_coneR) h_tcDEta_vtxZ->Fill(zv, de, m_w);
        if (std::abs(de) < m_coneR) h_tcDPhi_pt[tp.charge > 0]->Fill(dp, tp.pt, m_w);
        if (dr < 1) h_tcDR_pt->Fill(dr, tp.pt, m_w);
      }
    }
    for (int ij = 0; ij < nJ; ij++)
    {
      const auto &j = cJets[ij];
      double best = 1.999;
      const JetAxis *tj = nullptr;
      for (const auto &t : tJetsAll)
      {
        const double dr = std::hypot(j.eta - t.eta, dphi(j.phi, t.phi));
        if (dr < best)
        {
          best = dr;
          tj = &t;
        }
      }
      h_jetMatchDR->Fill(best, m_w);
      if (!tj || best >= 0.3) continue;
      h_jetResp->Fill(tj->pt, j.pt / tj->pt, m_w);
      h_jetDEta_tVtxZ->Fill(tVtxZ, j.eta - tj->eta, m_w);
      h_jetDPhi_tPt->Fill(tj->pt, dphi(j.phi, tj->phi), m_w);
      int nTruth[kNPt] = {0};
      for (const auto &tp : tCharged)
      {
        if (std::hypot(tp.eta - tj->eta, dphi(tp.phi, tj->phi)) >= m_coneR) continue;
        for (int c = 0; c < kNPt; c++)
        {
          if (tp.pt > kPtCut[c]) nTruth[c]++;
        }
      }
      for (int o = 0; o < kNObj; o++)
      {
        if (o != kTrk && !haveSeeds) continue;
        const int nL = nLevels(o);
        for (int c = 0; c < kNPt; c++)
        {
          for (int L = 0; L < nL; L++) h_nTruth_nReco[o][c]->Fill(nTruth[c], nC[o][((c * 2) * nJ + ij) * nL + L], L, m_w);
        }
      }
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
int trackCaloQA::End(PHCompositeNode * /*topNode*/)
{
  outfile->cd();
  for (TH1 *h : m_hists) h->Write();
  if (m_t17) m_t17->Write();
  if (m_t20) m_t20->Write();
  std::cout << "trackCaloQA v18: tracks whose per-cut bits disagree with the cumulative level: " << m_v18Mismatch << std::endl;
  std::cout << "trackCaloQA v19: probe seeds " << m_v19Probe << ", jet-strip probe pairs " << m_v19Pair << std::endl;
  std::cout << "trackCaloQA v20: C0 cone pairs " << m_v20Pair << ", t20 entries " << m_v20Tree << std::endl;
  std::cout << "trackCaloQA v21: C0 tracks removed by T1-T5:";
  for (int v = 1; v < kNVar21; v++) std::cout << " " << m_v21Rm[v];
  std::cout << std::endl;
  // job provenance: CDB payloads used (incl. local ones from ReadCalibrationsFromFile) and input files
  outfile->cd();
  if (TTree *prov = MetaDataTree::Make())
  {
    prov->Write();
  }
  else
  {
    std::cout << "trackCaloQA: MetaDataTree::Make() failed, no provenance tree" << std::endl;
  }
  outfile->Close();
  delete outfile;
  outfile = nullptr;
  return Fun4AllReturnCodes::EVENT_OK;
}

// =====================================================================================
// v19 (macros/v19_plan.md): close-pair losses in jet cores
void trackCaloQA::bookV19()
{
  const std::string zP = "(stage (0 probe, 1 Si cand, 2 fitted, 3 xing0+vtx+DCA, 4 +hits, 5 +quality) * 3 + pair p_{T} class (min 0.5-1, 1-2, >2)) * 4 + jet raw p_{T} bin (10-15, 15-20, 20-30, #geq 30)";
  h19_pair = H3("h19_pair", "probe-seed pairs in good-jet strips (|#Delta#eta_{jet}| < 0.4, |#Delta#phi_{jet}| < 1), both at #geq stage;|#Delta#phi|;|#Delta#eta|;" + zP, 40, 0, 2, 8, 0, 0.8, 72, -0.5, 71.5);
  h19_pairPerp = H3("h19_pairPerp", "probe-seed pairs in the perpendicular strip (|#Delta#phi to #phi_{jet}+#pi/2| < 0.5);|#Delta#phi|;|#Delta#eta|;" + zP, 40, 0, 2, 8, 0, 0.8, 72, -0.5, 71.5);
  h19_pairQ = H3("h19_pairQ", "probe-seed pairs in jet strips;|#Delta#phi|;|#Delta#eta|;(like-sign * 2 + at stage 5) * 4 + jet bin", 40, 0, 2, 8, 0, 0.8, 16, -0.5, 15.5);
  const std::string zS = "((share a Si candidate) * 3 + outcome (0 both kept, 1 one lost, 2 both lost)) * 3 + p_{T} class) * 4 + jet bin";
  h19_pairShare = H3("h19_pairShare", "probe-seed pairs in jet strips, outcome at stage 5 (all cuts);|#Delta#phi|;|#Delta#eta|;" + zS, 40, 0, 2, 8, 0, 0.8, 72, -0.5, 71.5);
  h19_pairShareFit = H3("h19_pairShareFit", "probe-seed pairs in jet strips, outcome at stage 2 (fitted track);|#Delta#phi|;|#Delta#eta|;" + zS, 40, 0, 2, 8, 0, 0.8, 72, -0.5, 71.5);
  h19_siUse = H3("h19_siUse", "fitted probe seeds in jet strips;p_{T} class;flags (bit 0: its Si seed is a candidate of another strip probe, bit 1: Si seed used by #geq 2 tracks);jet bin * 2 + all cuts", 3, -0.5, 2.5, 4, -0.5, 3.5, 8, -0.5, 7.5);
  h19_lost = H3("h19_lost", "probe seeds in jet strips;stage reached;0-3: kept neighbour in |#Delta#phi|<0.3,|#Delta#eta|<0.9: (its Si seed among my candidates) + 2 (I am fitted with it); 4: no kept neighbour;p_{T} class * 4 + jet bin", 6, -0.5, 5.5, 5, -0.5, 4.5, 12, -0.5, 11.5);
  h19_siOcc = H2("h19_siOcc", "events (v17 selection);Si seeds;own crossing (0 zero, 1 non-zero, 2 unset)", 100, 0, 1000, 3, -0.5, 2.5);
  h19_candX = H2("h19_candX", "probe seeds;Si candidates;0 crossing-0 pairs, 1 non-zero, 2 unset, 3 distinct Si seeds", 21, -0.5, 20.5, 4, -0.5, 3.5);
  const std::string zN = "p_{T} class * 5 + region (jet bin of the strip, 4 = #DeltaR > 1 from every selected jet)";
  h19_seedNN = H3("h19_seedNN", "probe seeds;#DeltaR to the nearest other probe seed;stage reached;" + zN, 50, 0, 0.5, 6, -0.5, 5.5, 15, -0.5, 14.5);
  h19_seedNNphi = H3("h19_seedNNphi", "probe seeds;|#Delta#phi| to the nearest other probe seed with |#Delta#eta| < 0.9;stage reached;" + zN, 50, 0, 1.0, 6, -0.5, 5.5, 15, -0.5, 14.5);
  std::vector<double> rlB(31);
  for (int i = 0; i <= 30; i++) rlB[i] = 0.01 * std::pow(80.0, i / 30.0);
  const std::vector<double> stB = lin(6, -0.5, 5.5), wJB = lin(8, -0.5, 7.5), stTB = lin(6, -0.5, 5.5), tzB = lin(10, -0.5, 9.5);
  h19_pairRL = H3("h19_pairRL", "probe-seed pairs within R 0.4 of a good jet axis, both at #geq stage;R_{L};stage;weight (0 none, 1 p_{T,1}p_{T,2}/p_{T,jet}^{2}) * 4 + jet bin", 30, rlB.data(), 6, stB.data(), 8, wJB.data());
  h19_truthRL = H3("h19_truthRL", "sim: truth charged pairs p_{T} > 0.5 within R 0.4 of a truth jet (|#eta| < 0.7);truth R_{L};status (0 all, 1 both one-to-one matched at all cuts, 2 both kinematic many-to-one) * 2 + weighted;side (0 truth jet p_{T} 10-15, 15-20, 20-30, 30-40, #geq 40; 1 matched reco jet raw bin 0-3, 4 none) * 5 + bin", 30, rlB.data(), 6, stTB.data(), 10, tzB.data());
  h19_nJet = H1("h19_nJet", "bins 0-3: good jets per raw p_{T} bin; 4-8: truth jets (|#eta| < 0.7) per truth bin;bin;jets", 9, -0.5, 8.5);
}

void trackCaloQA::fillV19(const std::vector<Probe19> &pr, const std::vector<Jet19> &jets, float zv, const std::map<unsigned int, int> &siUse,
                          const int nSiX[3])
{
  m_v19Probe += pr.size();
  for (int c = 0; c < 3; c++) h19_siOcc->Fill(std::min(nSiX[c], 999), c, m_w);
  auto ptc = [](float pt) { return pt < 1 ? 0 : (pt < 2 ? 1 : 2); };
  const int nP = pr.size();
  for (const auto &p : pr)
  {
    const int ns = p.si.size();
    for (int c = 0; c < 3; c++) h19_candX->Fill(std::min(p.nCandX[c], 20), c, m_w);
    h19_candX->Fill(std::min(ns, 20), 3, m_w);
  }
  // detector eta of a probe seen from the jet's calorimeter radius (as the v16/v17 cone selection)
  auto etaDet = [&](const Probe19 &p, const Jet19 &j)
  { return std::asinh((p.z0 / 100.0 + j.Rj * std::sinh(p.eta) - zv / 100.0) / j.Rj); };
  auto shares = [](const Probe19 &a, const Probe19 &b)
  {
    for (unsigned int x : a.si)
      if (std::binary_search(b.si.begin(), b.si.end(), x)) return true;
    return false;
  };
  // C. nearest-neighbour efficiency, event-wide
  for (int a = 0; a < nP; a++)
  {
    double nn = 0.4999, nnPhi = 0.9999;
    for (int b = 0; b < nP; b++)
    {
      if (b == a) continue;
      const double dp = std::abs(dphi(pr[a].phi, pr[b].phi)), de = std::abs(pr[a].eta - pr[b].eta);
      nn = std::min(nn, std::hypot(dp, de));
      if (de < 0.9) nnPhi = std::min(nnPhi, dp);
    }
    int reg = -1;
    bool far = true;
    for (const auto &j : jets)
    {
      const double ed = etaDet(pr[a], j), dp = std::abs(dphi(pr[a].phi, j.phi));
      if (std::hypot(ed - j.eta, dp) < 1.0) far = false;
      if (reg < 0 && j.good && std::abs(ed - j.eta) < 0.4 && dp < 1.0) reg = j.pb;
    }
    if (reg < 0 && far) reg = 4;
    if (reg < 0) continue;
    const int z = ptc(pr[a].pt) * 5 + reg;
    h19_seedNN->Fill(nn, pr[a].stage, z, m_w);
    h19_seedNNphi->Fill(nnPhi, pr[a].stage, z, m_w);
  }
  // A, B, D per good jet
  for (const auto &j : jets)
  {
    if (!j.good) continue;
    const int jb = j.pb;
    h19_nJet->Fill(jb, m_w);
    std::vector<int> strip, perp, cone;
    for (int a = 0; a < nP; a++)
    {
      const double ed = etaDet(pr[a], j);
      if (std::abs(ed - j.eta) >= 0.4) continue;
      const double dp = dphi(pr[a].phi, j.phi);
      if (std::abs(dp) < 1.0) strip.push_back(a);
      if (std::abs(dphi(pr[a].phi, j.phi + M_PI / 2)) < 0.5) perp.push_back(a);
      if (std::hypot(ed - j.eta, dp) < m_coneR) cone.push_back(a);
    }
    auto pairs = [&](const std::vector<int> &v, TH3D *h, bool full)
    {
      for (size_t i = 0; i < v.size(); i++)
        for (size_t k = i + 1; k < v.size(); k++)
        {
          const Probe19 &a = pr[v[i]], &b = pr[v[k]];
          const double dp = std::min(1.999, std::abs(dphi(a.phi, b.phi))), de = std::min(0.799, (double) std::abs(a.eta - b.eta));
          const int pc = ptc(std::min(a.pt, b.pt)), sMin = std::min(a.stage, b.stage);
          for (int s = 0; s <= sMin; s++) h->Fill(dp, de, (s * 3 + pc) * 4 + jb, m_w);
          if (!full) continue;
          m_v19Pair++;
          const int like = a.q * b.q > 0 ? 1 : 0;
          h19_pairQ->Fill(dp, de, (like * 2 + 0) * 4 + jb, m_w);
          if (sMin >= 5) h19_pairQ->Fill(dp, de, (like * 2 + 1) * 4 + jb, m_w);
          const int sh = shares(a, b) ? 1 : 0;
          const int out5 = (a.stage >= 5) + (b.stage >= 5) == 2 ? 0 : ((a.stage >= 5) + (b.stage >= 5) == 1 ? 1 : 2);
          const int out2 = (a.stage >= 2) + (b.stage >= 2) == 2 ? 0 : ((a.stage >= 2) + (b.stage >= 2) == 1 ? 1 : 2);
          h19_pairShare->Fill(dp, de, ((sh * 3 + out5) * 3 + pc) * 4 + jb, m_w);
          h19_pairShareFit->Fill(dp, de, ((sh * 3 + out2) * 3 + pc) * 4 + jb, m_w);
        }
    };
    pairs(strip, h19_pair, true);
    pairs(perp, h19_pairPerp, false);
    // B: Si-seed use of fitted strip probes; lost seeds next to a kept neighbour
    for (int ia : strip)
    {
      const Probe19 &a = pr[ia];
      if (a.trk >= 0 && a.trkSi != UINT_MAX)
      {
        int fl = 0;
        for (int ib : strip)
          if (ib != ia && std::binary_search(pr[ib].si.begin(), pr[ib].si.end(), a.trkSi)) fl |= 1;
        const auto f = siUse.find(a.trkSi);
        if (f != siUse.end() && f->second >= 2) fl |= 2;
        h19_siUse->Fill(ptc(a.pt), fl, jb * 2 + (a.stage >= 5 ? 1 : 0), m_w);
      }
      int code = 4;
      for (int ib : strip)
      {
        if (ib == ia) continue;
        const Probe19 &b = pr[ib];
        if (b.stage < 5 || b.trkSi == UINT_MAX) continue;
        if (std::abs(dphi(a.phi, b.phi)) >= 0.3 || std::abs(a.eta - b.eta) >= 0.9) continue;
        const int inC = std::binary_search(a.si.begin(), a.si.end(), b.trkSi) ? 1 : 0;
        const int fit = (a.trkSi == b.trkSi) ? 2 : 0;
        code = code == 4 ? inC + fit : std::max(code, inC + fit);
      }
      h19_lost->Fill(a.stage, code, ptc(a.pt) * 4 + jb, m_w);
    }
    // D: pairs within the cone vs R_L, unweighted and with the EEC weight
    for (size_t i = 0; i < cone.size(); i++)
      for (size_t k = i + 1; k < cone.size(); k++)
      {
        const Probe19 &a = pr[cone[i]], &b = pr[cone[k]];
        const double rl = std::clamp(std::hypot(dphi(a.phi, b.phi), a.eta - b.eta), 0.01001, 0.7999);
        const double we = a.pt * b.pt / (j.rawPt * j.rawPt);
        for (int s = 0; s <= std::min(a.stage, b.stage); s++)
        {
          h19_pairRL->Fill(rl, s, jb, m_w);
          h19_pairRL->Fill(rl, s, 4 + jb, m_w * we);
        }
      }
  }
}

void trackCaloQA::fillV19Truth(const std::vector<TruthPart> &tc, const std::vector<JetAxis> &tj, const std::vector<Jet19> &jets,
                               const std::vector<int> &lvlOO, const std::vector<int> &lvlKin)
{
  for (const auto &t : tj)
  {
    if (t.pt < 10 || std::abs(t.eta) > 0.7) continue;
    const int tb = t.pt < 15 ? 0 : (t.pt < 20 ? 1 : (t.pt < 30 ? 2 : (t.pt < 40 ? 3 : 4)));
    int rb = 4;
    double best = 0.3;
    for (const auto &j : jets)
    {
      const double d = std::hypot(j.eta - t.eta, dphi(j.phi, t.phi));
      if (d < best)
      {
        best = d;
        rb = j.pb;
      }
    }
    h19_nJet->Fill(4 + tb, m_w);
    std::vector<int> in;
    for (int i = 0; i < (int) tc.size() && i < (int) lvlOO.size(); i++)
      if (tc[i].pt > 0.5 && std::hypot(tc[i].eta - t.eta, dphi(tc[i].phi, t.phi)) < m_coneR) in.push_back(i);
    for (size_t i = 0; i < in.size(); i++)
      for (size_t k = i + 1; k < in.size(); k++)
      {
        const auto &a = tc[in[i]], &b = tc[in[k]];
        const double rl = std::clamp(std::hypot(dphi(a.phi, b.phi), a.eta - b.eta), 0.01001, 0.7999);
        const double we = a.pt * b.pt / (t.pt * t.pt);
        int st[3] = {1, 0, 0};
        st[1] = lvlOO[in[i]] >= kLvlQuality && lvlOO[in[k]] >= kLvlQuality;
        st[2] = lvlKin[in[i]] >= kLvlQuality && lvlKin[in[k]] >= kLvlQuality;
        for (int s = 0; s < 3; s++)
        {
          if (!st[s]) continue;
          for (int side = 0; side < 2; side++)
          {
            const int z = side * 5 + (side ? rb : tb);
            h19_truthRL->Fill(rl, s * 2, z, m_w);
            h19_truthRL->Fill(rl, s * 2 + 1, z, m_w * we);
          }
        }
      }
  }
}

// =====================================================================================
// v20 (macros/v20_plan.md): what are the extra close all-cut track pairs in data
void trackCaloQA::bookV20()
{
  std::vector<double> rlB(31);
  for (int i = 0; i <= 30; i++) rlB[i] = 0.01 * std::pow(80.0, i / 30.0);
  const std::vector<double> vB = lin(12, -0.5, 11.5), jB = lin(4, -0.5, 3.5), cB = lin(5, -0.5, 4.5), zB = lin(16, -0.5, 15.5);
  h20_eecRL = H3("h20_eecRL", "pairs in good-jet cones (R < 0.4);R_{L};variant (0 all cuts, 1 one per Si seed (#chi^{2}), 2 one per Si seed (TPC-Si mismatch), 3 1 + no shared TPC clusters, 4 1 + conversion veto, 5 sim truth) * 2 + EEC-weighted;jet raw p_{T} bin (10-15, 15-20, 20-30, #geq 30)",
                 30, rlB.data(), 12, vB.data(), 4, jB.data());
  h20_pairCat = H3("h20_pairCat", "all-cut track pairs in good-jet cones;R_{L};category (0 same TPC seed, 1 same Si seed, 2 shared Si clusters, 3 #geq 3 shared TPC clusters, 4 disjoint);(jet bin * 2 + like-sign) * 2 + EEC-weighted",
                   30, rlB.data(), 5, cB.data(), 16, zB.data());
  h20_siMatch = H3("h20_siMatch", "tracks p_{T} > 0.5, crossing 0, TPC and Si seed;q (#phi_{TPC seed} - #phi_{Si seed});#eta_{TPC seed} - #eta_{Si seed};((region (0 elsewhere, 1 good-jet cone) * 3 + Si rank (0 unique, 1 shared best #chi^{2}, 2 shared other)) * 2 + all cuts) * 3 + p_{T} class",
                   80, -0.1, 0.1, 80, -0.1, 0.1, 36, -0.5, 35.5);
  h20_siMatchQ = H3("h20_siMatchQ", "tracks p_{T} > 0.5, crossing 0, TPC and Si seed;(q/p_{T,Si} - q/p_{T,TPC}) / |q/p_{T,TPC}|;p_{T} class;(region * 3 + Si rank) * 2 + all cuts", 80, -2, 2, 3, -0.5, 2.5, 12, -0.5, 11.5);
  h20_siSeed = H3("h20_siSeed", "Si seeds;n_{MVTX};n_{INTT};own crossing (0 zero, 1 non-zero, 2 unset)", 5, -0.5, 4.5, 4, -0.5, 3.5, 3, -0.5, 2.5);
  h20_siSeedPtZ = H3("h20_siSeedPtZ", "Si seeds;p_{T} [GeV];z_{0} [cm];own crossing (0 zero, 1 non-zero, 2 unset)", 50, 0, 5, 60, -30, 30, 3, -0.5, 2.5);
  h20_nJet = H1("h20_nJet", "good jets in the v20 cone loop;jet raw p_{T} bin;jets", 4, -0.5, 3.5);

  outfile->cd();
  m_t20 = new TTree("t20", "v20 close pairs in good-jet cones: type 0 all-cut track pairs R_L < 0.1, 1 all-cut pairs R_L 0.1-0.4 (1 in 10, w x 10), 2 probe-seed pairs R_L < 0.05");
  auto &v = m_v20;
  for (auto [n, p] : std::vector<std::pair<const char *, int *>>{{"run", &v.run}, {"evt", &v.evt}, {"type", &v.type}, {"jb", &v.jb}, {"jcls", &v.jcls}, {"cat", &v.cat}, {"nShSi", &v.nShSi}, {"nShTpc", &v.nShTpc}, {"layOv", &v.layOv}, {"like", &v.like}, {"keep", &v.keep}, {"sameT", &v.sameT}})
    m_t20->Branch(n, p);
  for (auto [n, p] : std::vector<std::pair<const char *, float *>>{{"w", &v.w}, {"jetPt", &v.jetPt}, {"jetEta", &v.jetEta}, {"jetPhi", &v.jetPhi}, {"RL", &v.RL}, {"dphi", &v.dphi}, {"deta", &v.deta}, {"dz0", &v.dz0}, {"mee", &v.mee}, {"ang", &v.ang}, {"eecW", &v.eecW}})
    m_t20->Branch(n, p);
  for (auto [n, p] : std::vector<std::pair<const char *, float *>>{{"pt", v.pt}, {"eta", v.eta}, {"phi", v.phi}, {"z0", v.z0}, {"ptT", v.ptT}, {"etaT", v.etaT}, {"phiT", v.phiT}, {"ptS", v.ptS}, {"etaS", v.etaS}, {"phiS", v.phiS}, {"chi2", v.chi2}, {"dedx", v.dedx}, {"dcaXY", v.dcaXY}, {"dcaZ", v.dcaZ}, {"tPt", v.tPt}, {"tDist", v.tDist}})
    m_t20->Branch(n, p, Form("%s[2]/F", n));
  for (auto [n, p] : std::vector<std::pair<const char *, int *>>{{"q", v.q}, {"ndf", v.ndf}, {"nMv", v.nMv}, {"nIn", v.nIn}, {"nTp", v.nTp}, {"layLo", v.layLo}, {"layHi", v.layHi}, {"side", v.side}, {"sector", v.sector}, {"xTrk", v.xTrk}, {"xSi", v.xSi}, {"xTpc", v.xTpc}, {"siUsers", v.siUsers}, {"siRank", v.siRank}, {"nCand", v.nCand}, {"stage", v.stage}, {"level", v.level}, {"hasTrk", v.hasTrk}, {"tId", v.tId}, {"nKin", v.nKin}, {"tOO", v.tOO}, {"tPid", v.tPid}, {"tPrim", v.tPrim}, {"tParPid", v.tParPid}, {"keep21", v.keep21}, {"grp21", v.grp21}})
    m_t20->Branch(n, p, Form("%s[2]/I", n));
}

void trackCaloQA::fillV20(const std::vector<Trk20> &tr, const std::vector<Probe19> &pr, const std::vector<Jet19> &jets, float zv, int run, int evt,
                          PHG4TruthInfoContainer *truthinfo, const std::vector<TruthPart> &tc, const std::vector<JetAxis> &tj)
{
  const int n = tr.size();
  auto ptc = [](float pt) { return pt < 1 ? 0 : (pt < 2 ? 1 : 2); };
  auto etaDetZ = [&](float z0, float eta, const Jet19 &j) { return std::asinh((z0 / 100.0 + j.Rj * std::sinh(eta) - zv / 100.0) / j.Rj); };
  auto nShared = [](const std::vector<uint64_t> &a, const std::vector<uint64_t> &b)
  {
    int c = 0;
    size_t i = 0, k = 0;
    while (i < a.size() && k < b.size())
    {
      if (a[i] < b[k])
        i++;
      else if (b[k] < a[i])
        k++;
      else
      {
        c++;
        i++;
        k++;
      }
    }
    return c;
  };
  // e+e- hypothesis: invariant mass and 3D opening angle from the momenta at the DCA
  auto pairKin = [](const Trk20 &a, const Trk20 &b, float &mee, float &ang)
  {
    const double me2 = 0.000511 * 0.000511;
    const double p1 = std::sqrt(a.px * a.px + a.py * a.py + a.pz * a.pz), p2 = std::sqrt(b.px * b.px + b.py * b.py + b.pz * b.pz);
    const double dot = a.px * b.px + a.py * b.py + a.pz * b.pz;
    if (p1 <= 0 || p2 <= 0)
    {
      mee = ang = NAN;
      return;
    }
    const double e1 = std::sqrt(p1 * p1 + me2), e2 = std::sqrt(p2 * p2 + me2);
    mee = std::sqrt(std::max(0.0, 2 * me2 + 2 * (e1 * e2 - dot)));
    ang = std::acos(std::clamp(dot / (p1 * p2), -1.0, 1.0));
  };
  auto mism = [&](const Trk20 &t) { return std::isfinite(t.phiT) && std::isfinite(t.phiS) ? std::hypot(dphi(t.phiT, t.phiS), t.etaT - t.etaS) : 1e9; };

  // D: TPC-Si match of every crossing-0 track pT > 0.5 with both seeds
  for (int k = 0; k < n; k++)
  {
    const auto &t = tr[k];
    if (t.pt <= 0.5 || t.xTrk != 0 || !std::isfinite(t.phiT) || !std::isfinite(t.phiS)) continue;
    bool inJet = false;
    for (const auto &j : jets)
      if (j.good && std::hypot(etaDetZ(t.z0, t.eta, j) - j.eta, dphi(t.phi, j.phi)) < m_coneR) inJet = true;
    const int all = t.level >= kLvlQuality ? 1 : 0;
    const int r = inJet ? 1 : 0;
    h20_siMatch->Fill(std::clamp(t.q * dphi(t.phiT, t.phiS), -0.0999, 0.0999), std::clamp<double>(t.etaT - t.etaS, -0.0999, 0.0999),
                      ((r * 3 + t.siRank) * 2 + all) * 3 + ptc(t.pt), m_w);
    if (std::isfinite(t.ptT) && std::isfinite(t.ptS) && t.ptT > 0 && t.ptS > 0 && t.qT != 0 && t.qS != 0)
    {
      const double qT = t.qT / t.ptT, qS = t.qS / t.ptS;
      h20_siMatchQ->Fill(std::clamp((qS - qT) / std::abs(qT), -1.999, 1.999), ptc(t.pt), (r * 3 + t.siRank) * 2 + all, m_w);
    }
  }
  if (jets.empty()) return;

  // C: nominal all-cut tracks pT > 0.5 and the cleanup variants (event-wide)
  std::vector<int> c0;
  for (int k = 0; k < n; k++)
    if (tr[k].level >= kLvlQuality && tr[k].pt > 0.5) c0.push_back(k);
  std::vector<std::array<char, 5>> keep(n, {0, 0, 0, 0, 0});
  for (int k : c0) keep[k] = {1, 1, 1, 1, 1};
  {
    std::map<unsigned int, std::vector<int>> g;
    for (int k : c0)
      if (tr[k].siId != UINT_MAX) g[tr[k].siId].push_back(k);
    for (const auto &[s, v] : g)
    {
      if (v.size() < 2) continue;
      int b1 = v[0], b2 = v[0];
      for (int k : v)
      {
        if (tr[k].quality < tr[b1].quality) b1 = k;
        if (mism(tr[k]) < mism(tr[b2])) b2 = k;
      }
      for (int k : v)
      {
        if (k != b1) keep[k][1] = keep[k][3] = keep[k][4] = 0;
        if (k != b2) keep[k][2] = 0;
      }
    }
  }
  for (size_t i = 0; i < c0.size(); i++)
    for (size_t k = i + 1; k < c0.size(); k++)
    {
      const int a = c0[i], b = c0[k];
      if (std::abs(dphi(tr[a].phi, tr[b].phi)) > 0.3 || std::abs(tr[a].eta - tr[b].eta) > 0.3) continue;
      if (keep[a][3] && keep[b][3])
      {
        const int ns = nShared(tr[a].kTpc, tr[b].kTpc);
        const int m = std::min(tr[a].kTpc.size(), tr[b].kTpc.size());
        if (m > 0 && ns >= 0.3 * m)
        {
          const bool dropA = tr[a].kTpc.size() < tr[b].kTpc.size() || (tr[a].kTpc.size() == tr[b].kTpc.size() && tr[a].quality > tr[b].quality);
          keep[dropA ? a : b][3] = 0;
        }
      }
      if (keep[a][1] && keep[b][1] && tr[a].q * tr[b].q < 0)
      {
        float mee, ang;
        pairKin(tr[a], tr[b], mee, ang);
        if (mee < 0.05 && ang < 0.05) keep[a][4] = keep[b][4] = 0;
      }
    }

  // sim: all charged truth particles (for tracks without a primary match: conversions, decays)
  struct TAll
  {
    int id, pid, prim, parPid;
    float pt, eta, phi;
  };
  std::vector<TAll> tAll;
  bool tAllBuilt = false;
  auto buildTAll = [&]()
  {
    tAllBuilt = true;
    if (!truthinfo) return;
    const auto range = truthinfo->GetParticleRange();
    for (auto it = range.first; it != range.second; ++it)
    {
      const PHG4Particle *p = it->second;
      if (!p || pdgCharge(p->get_pid()) == 0) continue;
      const double pt = std::hypot(p->get_px(), p->get_py());
      if (pt < 0.3) continue;
      const double eta = std::asinh(p->get_pz() / pt);
      if (std::abs(eta) > 1.5) continue;
      const PHG4Particle *par = p->get_parent_id() != 0 ? truthinfo->GetParticle(p->get_parent_id()) : nullptr;
      tAll.push_back({p->get_track_id(), p->get_pid(), truthinfo->is_primary(p) ? 1 : 0, par ? par->get_pid() : 0, (float) pt, (float) eta,
                      (float) std::atan2(p->get_py(), p->get_px())});
    }
  };

  auto &V = m_v20;
  auto fillMember = [&](int m, const Trk20 *t, const Probe19 *p)
  {
    V.hasTrk[m] = t ? 1 : 0;
    V.pt[m] = t ? t->pt : p->pt;
    V.eta[m] = t ? t->eta : p->eta;
    V.phi[m] = t ? t->phi : p->phi;
    V.q[m] = t ? t->q : p->q;
    V.z0[m] = t ? t->z0 : p->z0;
    V.stage[m] = p ? p->stage : (t ? t->stage : -1);
    V.nCand[m] = p ? (int) p->si.size() : (t ? t->nCand : -1);
    V.ptT[m] = t ? t->ptT : p->pt;
    V.etaT[m] = t ? t->etaT : p->eta;
    V.phiT[m] = t ? t->phiT : p->phi;
    V.ptS[m] = t ? t->ptS : NAN;
    V.etaS[m] = t ? t->etaS : NAN;
    V.phiS[m] = t ? t->phiS : NAN;
    V.chi2[m] = t ? t->quality : NAN;
    V.dedx[m] = t ? t->dedx : NAN;
    V.dcaXY[m] = t ? t->dcaXY : NAN;
    V.dcaZ[m] = t ? t->dcaZ : NAN;
    V.ndf[m] = t ? t->ndf : -1;
    V.nMv[m] = t ? t->nMv : -1;
    V.nIn[m] = t ? t->nIn : -1;
    V.nTp[m] = t ? t->nTp : -1;
    V.layLo[m] = t ? t->layLo : -1;
    V.layHi[m] = t ? t->layHi : -1;
    V.side[m] = t ? t->side : -1;
    V.sector[m] = t ? t->sector : -1;
    V.xTrk[m] = t ? t->xTrk : SHRT_MAX;
    V.xSi[m] = t ? t->xSi : SHRT_MAX;
    V.xTpc[m] = t ? t->xTpc : SHRT_MAX;
    V.siUsers[m] = t ? t->siUsers : -1;
    V.siRank[m] = t ? t->siRank : -1;
    V.level[m] = t ? t->level : -1;
    V.keep21[m] = t ? t->keep21 : 0;
    V.grp21[m] = t ? t->grp21 : -1;
    V.tId[m] = -1;
    V.tPt[m] = -1;
    V.tDist[m] = -1;
    V.nKin[m] = 0;
    V.tOO[m] = -1;
    V.tPid[m] = 0;
    V.tPrim[m] = -1;
    V.tParPid[m] = 0;
    if (!truthinfo || !t) return;
    V.nKin[m] = t->nKin;
    V.tOO[m] = t->tOO >= 0 && t->tOO < (int) tc.size() ? tc[t->tOO].id : -1;
    if (t->tKin >= 0 && t->tKin < (int) tc.size())
    {
      const auto &tp = tc[t->tKin];
      V.tId[m] = tp.id;
      V.tPt[m] = tp.pt;
      V.tPrim[m] = 1;
      V.tDist[m] = 0;
      if (const PHG4Particle *pp = truthinfo->GetParticle(tp.id)) V.tPid[m] = pp->get_pid();
      return;
    }
    if (!tAllBuilt) buildTAll();
    double best = 1e9;
    for (const auto &ta : tAll)
    {
      const double de = t->eta - ta.eta, dp = dphi(t->phi, ta.phi), dr = t->pt / ta.pt - 1;
      if (std::abs(de) > 0.01 || std::abs(dp) > 0.02 || std::abs(dr) > 0.2) continue;
      const double d = de * de / 1e-4 + dp * dp / 4e-4 + dr * dr / 0.04;
      if (d >= best) continue;
      best = d;
      V.tId[m] = ta.id;
      V.tPt[m] = ta.pt;
      V.tPrim[m] = ta.prim;
      V.tPid[m] = ta.pid;
      V.tParPid[m] = ta.parPid;
      V.tDist[m] = d;
    }
  };
  auto fillPair = [&](const Jet19 &j, int type, float w, const Trk20 *ta, const Trk20 *tb, const Probe19 *pa, const Probe19 *pb, int keepBits)
  {
    V.run = run;
    V.evt = evt;
    V.type = type;
    V.w = w;
    V.jetPt = j.rawPt;
    V.jetEta = j.eta;
    V.jetPhi = j.phi;
    V.jb = j.pb;
    V.jcls = j.cls;
    V.keep = keepBits;
    fillMember(0, ta, pa);
    fillMember(1, tb, pb);
    V.dphi = dphi(V.phi[0], V.phi[1]);
    V.deta = V.eta[0] - V.eta[1];
    V.RL = std::hypot(V.dphi, V.deta);
    V.dz0 = V.z0[0] - V.z0[1];
    V.like = V.q[0] * V.q[1] > 0 ? 1 : 0;
    V.eecW = V.pt[0] * V.pt[1] / (j.rawPt * j.rawPt);
    V.sameT = (V.tId[0] >= 0 && V.tId[1] >= 0) ? (V.tId[0] == V.tId[1] ? 1 : 2) : 0;
    if (ta && tb)
    {
      V.nShSi = nShared(ta->kSi, tb->kSi);
      V.nShTpc = nShared(ta->kTpc, tb->kTpc);
      V.layOv = (ta->layLo >= 0 && tb->layLo >= 0) ? std::max(0, std::min(ta->layHi, tb->layHi) - std::max(ta->layLo, tb->layLo) + 1) : 0;
      V.cat = (ta->tpcId != UINT_MAX && ta->tpcId == tb->tpcId) ? 0 : ((ta->siId != UINT_MAX && ta->siId == tb->siId) ? 1 : (V.nShSi > 0 ? 2 : (V.nShTpc >= 3 ? 3 : 4)));
      pairKin(*ta, *tb, V.mee, V.ang);
    }
    else
    {
      // probe pair with at most one fitted track: 5 shares a Si candidate, 6 does not
      bool sh = false;
      for (unsigned int x : pa->si)
        if (std::binary_search(pb->si.begin(), pb->si.end(), x)) sh = true;
      V.nShSi = V.nShTpc = V.layOv = -1;
      V.cat = sh ? 5 : 6;
      V.mee = V.ang = NAN;
    }
    m_t20->Fill();
    m_v20Tree++;
  };

  for (const auto &j : jets)
  {
    if (!j.good) continue;
    const int jb = j.pb;
    h20_nJet->Fill(jb, m_w);
    const double pt2 = j.rawPt * j.rawPt;
    std::vector<int> cone;
    for (int k : c0)
      if (std::hypot(etaDetZ(tr[k].z0, tr[k].eta, j) - j.eta, dphi(tr[k].phi, j.phi)) < m_coneR) cone.push_back(k);
    for (size_t i = 0; i < cone.size(); i++)
      for (size_t k = i + 1; k < cone.size(); k++)
      {
        const int a = cone[i], b = cone[k];
        const Trk20 &A = tr[a], &B = tr[b];
        const double rl0 = std::hypot(dphi(A.phi, B.phi), A.eta - B.eta);
        const double rl = std::clamp(rl0, 0.01001, 0.7999);
        const double we = A.pt * B.pt / pt2;
        int bits = 0;
        for (int v = 0; v < 5; v++)
        {
          if (!keep[a][v] || !keep[b][v]) continue;
          bits |= 1 << v;
          h20_eecRL->Fill(rl, v * 2, jb, m_w);
          h20_eecRL->Fill(rl, v * 2 + 1, jb, m_w * we);
        }
        m_v20Pair++;
        const int sSi = nShared(A.kSi, B.kSi), sTpc = nShared(A.kTpc, B.kTpc);
        const int cat = (A.tpcId != UINT_MAX && A.tpcId == B.tpcId) ? 0 : ((A.siId != UINT_MAX && A.siId == B.siId) ? 1 : (sSi > 0 ? 2 : (sTpc >= 3 ? 3 : 4)));
        const int like = A.q * B.q > 0 ? 1 : 0;
        h20_pairCat->Fill(rl, cat, (jb * 2 + like) * 2, m_w);
        h20_pairCat->Fill(rl, cat, (jb * 2 + like) * 2 + 1, m_w * we);
        if (rl0 < 0.1)
          fillPair(j, 0, m_w, &A, &B, nullptr, nullptr, bits);
        else if (rl0 < 0.4 && ((unsigned int) (evt * 7919 + a * 31 + b * 17)) % 10 == 0)
          fillPair(j, 1, 10 * m_w, &A, &B, nullptr, nullptr, bits);
      }
    // sim truth EEC around the matched truth jet, weighted with the reco jet raw pT
    if (truthinfo)
    {
      const JetAxis *tm = nullptr;
      double best = 0.3;
      for (const auto &t : tj)
      {
        const double d = std::hypot(t.eta - j.eta, dphi(t.phi, j.phi));
        if (d < best)
        {
          best = d;
          tm = &t;
        }
      }
      if (tm)
      {
        std::vector<int> in;
        for (int i = 0; i < (int) tc.size(); i++)
          if (tc[i].pt > 0.5 && std::hypot(tc[i].eta - tm->eta, dphi(tc[i].phi, tm->phi)) < m_coneR) in.push_back(i);
        for (size_t i = 0; i < in.size(); i++)
          for (size_t k = i + 1; k < in.size(); k++)
          {
            const auto &a = tc[in[i]], &b = tc[in[k]];
            const double rl = std::clamp(std::hypot(dphi(a.phi, b.phi), a.eta - b.eta), 0.01001, 0.7999);
            h20_eecRL->Fill(rl, 10, jb, m_w);
            h20_eecRL->Fill(rl, 11, jb, m_w * a.pt * b.pt / pt2);
          }
      }
    }
    // probe-seed pairs R_L < 0.05 in the cone, whatever stage they reach
    std::vector<int> pc;
    for (int i = 0; i < (int) pr.size(); i++)
      if (std::hypot(etaDetZ(pr[i].z0, pr[i].eta, j) - j.eta, dphi(pr[i].phi, j.phi)) < m_coneR) pc.push_back(i);
    for (size_t i = 0; i < pc.size(); i++)
      for (size_t k = i + 1; k < pc.size(); k++)
      {
        const Probe19 &a = pr[pc[i]], &b = pr[pc[k]];
        if (std::hypot(dphi(a.phi, b.phi), a.eta - b.eta) >= 0.05) continue;
        const Trk20 *ta = a.trk >= 0 && a.trk < n ? &tr[a.trk] : nullptr;
        const Trk20 *tb = b.trk >= 0 && b.trk < n ? &tr[b.trk] : nullptr;
        fillPair(j, 2, m_w, ta, tb, &a, &b, -1);
      }
  }
}

//____________________________________________________________________________.. v21 (macros/v21_plan.md)
void trackCaloQA::bookV21()
{
  std::vector<double> rlB(31);
  for (int i = 0; i <= 30; i++) rlB[i] = 0.01 * std::pow(80.0, i / 30.0);
  std::vector<double> ptB(25);
  for (int i = 0; i <= 24; i++) ptB[i] = 0.5 * std::pow(60.0, i / 24.0);  // 0.5 - 30 GeV
  std::vector<double> nnB(25);
  for (int i = 0; i <= 24; i++) nnB[i] = 0.002 * std::pow(250.0, i / 24.0);  // 0.002 - 0.5
  const std::vector<double> v14 = lin(14, -0.5, 13.5), v6 = lin(6, -0.5, 5.5), j4 = lin(4, -0.5, 3.5), z7 = lin(7, -0.5, 6.5), z2 = lin(2, -0.5, 1.5);
  const std::vector<double> rB = lin(16, 0, 0.4);
  const std::string vt = "variant (0 T0 all, 1 T1 #geq2 #chi^{2}, 2 T2 #geq2 mismatch, 3 T3 #geq2 n_{TPC}, 4 T4 #geq1 #chi^{2}, 5 T5 #geq2 drop group)";
  h21_eecRL = H3("h21_eecRL", ("C0-based tracks in good-jet cones;R_{L};" + vt + ", 6 sim truth; * 2 + EEC-weighted;jet raw p_{T} bin").c_str(), 30, rlB.data(), 14, v14.data(), 4, j4.data());
  h21_trkPt = H3("h21_trkPt", ("tracks in good-jet cones;p_{T} [GeV];" + vt + ";jet raw p_{T} bin").c_str(), 24, ptB.data(), 6, v6.data(), 4, j4.data());
  h21_trkR = H3("h21_trkR", ("tracks in good-jet cones;distance to the jet axis;" + vt + ";jet raw p_{T} bin").c_str(), 16, rB.data(), 6, v6.data(), 4, j4.data());
  h21_grp = H3("h21_grp", "C0 tracks in good-jet cones;p_{T} [GeV];Si sharing (0 none, 1 max 1 cluster, 2 in a #geq2 group);jet raw p_{T} bin", 24, 0.5, 12.5, 3, -0.5, 2.5, 4, -0.5, 3.5);
  h21_grpN = H2("h21_grpN", "C0 tracks in good-jet cones;C0 tracks in the cone;Si sharing (0, 1, 2)", 40, -0.5, 39.5, 3, -0.5, 2.5);
  h21_rmClass = H3("h21_rmClass", "sim: removed C0 tracks in good-jet cones;variant (1-5);class (0 same truth as a kept / other member, 1 other primary, 2 no primary match);p_{T} bin (0.5-1, 1-2, 2-4, > 4)", 5, 0.5, 5.5, 3, -0.5, 2.5, 4, -0.5, 3.5);
  h21_eff = H3("h21_eff", "sim: truth charged primaries p_{T} > 0.5 in R < 0.4 of the matched truth jet;truth p_{T} [GeV];distance to the nearest truth charged primary p_{T} > 0.5;0 all, 1 + v one-to-one matched and kept by Tv", 24, ptB.data(), 24, nnB.data(), 7, z7.data());
  h21_truthRL = H3("h21_truthRL", "sim: truth pairs as h21_eff;truth R_{L};0 all, 1 + v both matched and kept by Tv;EEC-weighted (truth p_{T} / reco jet raw p_{T})", 30, rlB.data(), 7, z7.data(), 2, z2.data());
  h21_resp = H3("h21_resp", ("sim: kept C0 tracks in good-jet cones with a primary match;reco p_{T} / truth p_{T};" + vt + ";Si sharing (0, 1, 2)").c_str(), 80, 0, 2, 6, -0.5, 5.5, 3, -0.5, 2.5);
  h21_resSec = H3("h21_resSec", "crossing-0 all-cut tracks p_{T} > 0.5, both seeds;residual (TPC seed - Si seed);TPC side * 12 + sector;quantity (0 q#Delta#phi, 1 #Delta#eta) * 2 + in good-jet cone", 80, -0.1, 0.1, 24, -0.5, 23.5, 4, -0.5, 3.5);
  h21_resZ = H3("h21_resZ", "same;residual;z_{0} [cm];quantity * 2 + cone", 80, -0.1, 0.1, 24, -30, 30, 4, -0.5, 3.5);
  h21_resPt = H3("h21_resPt", "same;residual;p_{T} bin (0.5-1, 1-2, 2-4, > 4);quantity * 2 + cone", 80, -0.1, 0.1, 4, -0.5, 3.5, 4, -0.5, 3.5);
  h21_resEta = H3("h21_resEta", "same;residual;#eta;quantity * 2 + cone", 80, -0.1, 0.1, 22, -1.1, 1.1, 4, -0.5, 3.5);
  h21_run = H2("h21_run", "per run sums;run;0 n, 1 #Sigma q#Delta#phi, 2 #Sigma (q#Delta#phi)^{2}, 3 #Sigma #Delta#eta, 4 #Sigma #Delta#eta^{2}, 5 n |q#Delta#phi| > 0.02, 6 n |#Delta#eta| > 0.02, 7 n TPC-seeded, 8 n layLo #geq 20", 5000, 77999.5, 82999.5, 9, -0.5, 8.5);
  h21_layLo = H3("h21_layLo", "all-cut tracks p_{T} > 0.5 with a TPC seed;first TPC layer;TPC side * 12 + sector;in good-jet cone", 56, -0.5, 55.5, 24, -0.5, 23.5, 2, -0.5, 1.5);
  h21_layZ = H2("h21_layZ", "same;z_{0} [cm];first TPC layer", 30, -30, 30, 56, -0.5, 55.5);
  h21_layRes = H3("h21_layRes", "same with both seeds;residual;layLo #geq 20;quantity * 3 + Si sharing", 80, -0.1, 0.1, 2, -0.5, 1.5, 6, -0.5, 5.5);
}

void trackCaloQA::fillV21(std::vector<Trk20> &tr, const std::vector<Jet19> &jets, int run, bool sim, const std::vector<TruthPart> &tc,
                          const std::vector<JetAxis> &tj, float zv)
{
  const int n = tr.size();
  auto nShared = [](const std::vector<uint64_t> &a, const std::vector<uint64_t> &b)
  {
    int c = 0;
    size_t i = 0, k = 0;
    while (i < a.size() && k < b.size())
    {
      if (a[i] < b[k])
        i++;
      else if (b[k] < a[i])
        k++;
      else
      {
        c++;
        i++;
        k++;
      }
    }
    return c;
  };
  auto mism = [&](const Trk20 &t) { return std::isfinite(t.phiT) && std::isfinite(t.phiS) ? std::hypot(dphi(t.phiT, t.phiS), t.etaT - t.etaS) : 1e9; };
  auto etaDetZ = [&](float z0, float eta, const Jet19 &j) { return std::asinh((z0 / 100.0 + j.Rj * std::sinh(eta) - zv / 100.0) / j.Rj); };
  auto ptc4 = [](float pt) { return pt < 1 ? 0 : (pt < 2 ? 1 : (pt < 4 ? 2 : 3)); };
  auto secIdx = [](const Trk20 &t) { return t.side >= 0 && t.sector >= 0 ? std::clamp(t.side * 12 + t.sector, 0, 23) : -1; };

  // C0 set and Si-sharing links
  std::vector<int> c0;
  for (int k = 0; k < n; k++)
  {
    tr[k].keep21 = 0;
    tr[k].grp21 = 0;
    if (tr[k].level >= kLvlQuality && tr[k].pt > 0.5) c0.push_back(k);
  }
  std::vector<int> par1(n), par2(n);
  for (int k = 0; k < n; k++) par1[k] = par2[k] = k;
  std::function<int(std::vector<int> &, int)> root = [&](std::vector<int> &p, int x) { return p[x] == x ? x : (p[x] = root(p, p[x])); };
  auto unite = [&](std::vector<int> &p, int a, int b) { p[root(p, a)] = root(p, b); };
  for (size_t i = 0; i < c0.size(); i++)
    for (size_t k = i + 1; k < c0.size(); k++)
    {
      const Trk20 &A = tr[c0[i]], &B = tr[c0[k]];
      int ns;
      if (A.siId != UINT_MAX && A.siId == B.siId)
        ns = 99;
      else
      {
        if (A.kSi.empty() || B.kSi.empty()) continue;
        ns = nShared(A.kSi, B.kSi);
      }
      if (ns >= 1) unite(par1, c0[i], c0[k]);
      if (ns >= 2) unite(par2, c0[i], c0[k]);
      if (ns == 1)
      {
        tr[c0[i]].grp21 = std::max(tr[c0[i]].grp21, 1);
        tr[c0[k]].grp21 = std::max(tr[c0[k]].grp21, 1);
      }
    }
  std::map<int, std::vector<int>> g1, g2;
  for (int k : c0)
  {
    g1[root(par1, k)].push_back(k);
    g2[root(par2, k)].push_back(k);
  }
  for (int k : c0) tr[k].keep21 = (1 << kNVar21) - 1;
  // keeper of a track's group per variant (-1: none kept), for the sim classification
  std::vector<std::array<int, kNVar21>> keeper(n);
  for (int k : c0) keeper[k].fill(k);
  auto pick = [&](const std::vector<int> &v, int mode)
  {
    int b = v[0];
    for (int k : v)
    {
      const Trk20 &x = tr[k], &y = tr[b];
      bool better = false;
      if (mode == 0) better = x.quality < y.quality;
      if (mode == 1) better = mism(x) < mism(y);
      if (mode == 2) better = x.kTpc.size() > y.kTpc.size() || (x.kTpc.size() == y.kTpc.size() && x.quality < y.quality);
      if (better) b = k;
    }
    return b;
  };
  for (const auto &[r, v] : g2)
  {
    if (v.size() < 2) continue;
    const int b1 = pick(v, 0), b2 = pick(v, 1), b3 = pick(v, 2);
    for (int k : v)
    {
      tr[k].grp21 = 2;
      if (k != b1) tr[k].keep21 &= ~(1 << 1);
      if (k != b2) tr[k].keep21 &= ~(1 << 2);
      if (k != b3) tr[k].keep21 &= ~(1 << 3);
      tr[k].keep21 &= ~(1 << 5);
      keeper[k][1] = b1;
      keeper[k][2] = b2;
      keeper[k][3] = b3;
      keeper[k][5] = -1;
    }
  }
  for (const auto &[r, v] : g1)
  {
    if (v.size() < 2) continue;
    const int b = pick(v, 0);
    for (int k : v)
    {
      if (k != b) tr[k].keep21 &= ~(1 << 4);
      keeper[k][4] = b;
    }
  }
  for (int k : c0)
    for (int v = 1; v < kNVar21; v++)
      if (!(tr[k].keep21 & (1 << v))) m_v21Rm[v]++;

  // D, E: residuals and first TPC layer (all-cut tracks, everywhere; cone flag from good jets)
  auto inGoodCone = [&](const Trk20 &t)
  {
    for (const auto &j : jets)
      if (j.good && std::hypot(etaDetZ(t.z0, t.eta, j) - j.eta, dphi(t.phi, j.phi)) < m_coneR) return true;
    return false;
  };
  for (int k : c0)
  {
    const Trk20 &t = tr[k];
    const int cone = inGoodCone(t) ? 1 : 0;
    const int sec = secIdx(t);
    const bool hasT = !t.kTpc.empty() && t.layLo >= 0;
    if (hasT)
    {
      h21_layLo->Fill(t.layLo, sec, cone, m_w);
      h21_layZ->Fill(std::clamp<double>(t.z0, -29.99, 29.99), t.layLo, m_w);
      h21_run->Fill(run, 7, m_w);
      if (t.layLo >= 20) h21_run->Fill(run, 8, m_w);
    }
    if (t.xTrk != 0 || !std::isfinite(t.phiT) || !std::isfinite(t.phiS)) continue;
    const double r[2] = {t.q * dphi(t.phiT, t.phiS), t.etaT - t.etaS};
    for (int qn = 0; qn < 2; qn++)
    {
      const double x = std::clamp(r[qn], -0.0999, 0.0999);
      const int z = qn * 2 + cone;
      if (sec >= 0) h21_resSec->Fill(x, sec, z, m_w);
      h21_resZ->Fill(x, std::clamp<double>(t.z0, -29.99, 29.99), z, m_w);
      h21_resPt->Fill(x, ptc4(t.pt), z, m_w);
      h21_resEta->Fill(x, std::clamp<double>(t.eta, -1.099, 1.099), z, m_w);
      if (hasT) h21_layRes->Fill(x, t.layLo >= 20 ? 1 : 0, qn * 3 + t.grp21, m_w);
    }
    if (std::abs(r[0]) < 0.1 && std::abs(r[1]) < 0.1)
    {
      h21_run->Fill(run, 0., m_w);
      h21_run->Fill(run, 1, m_w * r[0]);
      h21_run->Fill(run, 2, m_w * r[0] * r[0]);
      h21_run->Fill(run, 3, m_w * r[1]);
      h21_run->Fill(run, 4, m_w * r[1] * r[1]);
      if (std::abs(r[0]) > 0.02) h21_run->Fill(run, 5, m_w);
      if (std::abs(r[1]) > 0.02) h21_run->Fill(run, 6, m_w);
    }
  }

  // A-C per good jet
  for (const auto &j : jets)
  {
    if (!j.good) continue;
    const int jb = j.pb;
    const double pt2 = j.rawPt * j.rawPt;
    std::vector<int> cone;
    std::vector<double> dax;
    for (int k : c0)
    {
      const double d = std::hypot(etaDetZ(tr[k].z0, tr[k].eta, j) - j.eta, dphi(tr[k].phi, j.phi));
      if (d < m_coneR)
      {
        cone.push_back(k);
        dax.push_back(d);
      }
    }
    for (size_t i = 0; i < cone.size(); i++)
    {
      const Trk20 &t = tr[cone[i]];
      h21_grp->Fill(std::min<double>(t.pt, 12.49), t.grp21, jb, m_w);
      h21_grpN->Fill(std::min<int>(cone.size(), 39), t.grp21, m_w);
      for (int v = 0; v < kNVar21; v++)
        if (t.keep21 & (1 << v))
        {
          h21_trkPt->Fill(std::min<double>(t.pt, 29.9), v, jb, m_w);
          h21_trkR->Fill(std::min(dax[i], 0.3999), v, jb, m_w);
        }
      if (sim)
      {
        const int ti = t.tKin;
        for (int v = 1; v < kNVar21; v++)
        {
          if (t.keep21 & (1 << v)) continue;
          int cls = 2;
          if (ti >= 0)
          {
            cls = 1;
            const int kp = keeper[cone[i]][v];
            if (kp >= 0 && kp != cone[i] && tr[kp].tKin == ti) cls = 0;
            if (v == 5)  // no keeper: any other member of its >= 2 group with the same truth particle
              for (int o : c0)
                if (o != cone[i] && tr[o].grp21 == 2 && root(par2, o) == root(par2, cone[i]) && tr[o].tKin == ti) cls = 0;
          }
          h21_rmClass->Fill(v, cls, ptc4(t.pt), m_w);
        }
        if (ti >= 0 && ti < (int) tc.size() && tc[ti].pt > 0)
          for (int v = 0; v < kNVar21; v++)
            if (t.keep21 & (1 << v)) h21_resp->Fill(std::min<double>(t.pt / tc[ti].pt, 1.999), v, t.grp21, m_w);
      }
    }
    for (size_t i = 0; i < cone.size(); i++)
      for (size_t k = i + 1; k < cone.size(); k++)
      {
        const Trk20 &A = tr[cone[i]], &B = tr[cone[k]];
        const double rl = std::clamp(std::hypot(dphi(A.phi, B.phi), A.eta - B.eta), 0.01001, 0.7999);
        const double we = A.pt * B.pt / pt2;
        for (int v = 0; v < kNVar21; v++)
          if ((A.keep21 & B.keep21) & (1 << v))
          {
            h21_eecRL->Fill(rl, v * 2, jb, m_w);
            h21_eecRL->Fill(rl, v * 2 + 1, jb, m_w * we);
          }
      }

    if (!sim) continue;
    // truth side: charged primaries pT > 0.5 around the matched truth jet
    const JetAxis *tm = nullptr;
    double best = 0.3;
    for (const auto &t : tj)
    {
      const double d = std::hypot(t.eta - j.eta, dphi(t.phi, j.phi));
      if (d < best)
      {
        best = d;
        tm = &t;
      }
    }
    if (!tm) continue;
    // which truth particles have a one-to-one matched C0 track, and its keep bits
    std::map<int, int> keepOf;  // tc index -> keep21 bits of its one-to-one track
    for (int k : c0)
      if (tr[k].tOO >= 0) keepOf[tr[k].tOO] |= tr[k].keep21;
    std::vector<int> in;
    for (int i = 0; i < (int) tc.size(); i++)
      if (tc[i].pt > 0.5 && std::hypot(tc[i].eta - tm->eta, dphi(tc[i].phi, tm->phi)) < m_coneR) in.push_back(i);
    for (int i : in)
    {
      double nn = 0.4999;
      for (int o = 0; o < (int) tc.size(); o++)
        if (o != i && tc[o].pt > 0.5) nn = std::min(nn, std::hypot(tc[o].eta - tc[i].eta, dphi(tc[o].phi, tc[i].phi)));
      nn = std::max(nn, 0.002001);
      const double pt = std::min<double>(tc[i].pt, 29.9);
      h21_eff->Fill(pt, nn, 0., m_w);
      const auto f = keepOf.find(i);
      if (f != keepOf.end())
        for (int v = 0; v < kNVar21; v++)
          if (f->second & (1 << v)) h21_eff->Fill(pt, nn, 1 + v, m_w);
    }
    for (size_t a = 0; a < in.size(); a++)
      for (size_t b = a + 1; b < in.size(); b++)
      {
        const auto &A = tc[in[a]], &B = tc[in[b]];
        const double rl = std::clamp(std::hypot(dphi(A.phi, B.phi), A.eta - B.eta), 0.01001, 0.7999);
        const double we = A.pt * B.pt / pt2;
        h21_eecRL->Fill(rl, 12, jb, m_w);
        h21_eecRL->Fill(rl, 13, jb, m_w * we);
        h21_truthRL->Fill(rl, 0., 0., m_w);
        h21_truthRL->Fill(rl, 0., 1., m_w * we);
        const auto fa = keepOf.find(in[a]), fb = keepOf.find(in[b]);
        if (fa == keepOf.end() || fb == keepOf.end()) continue;
        for (int v = 0; v < kNVar21; v++)
          if ((fa->second & fb->second) & (1 << v))
          {
            h21_truthRL->Fill(rl, 1 + v, 0., m_w);
            h21_truthRL->Fill(rl, 1 + v, 1, m_w * we);
          }
      }
  }
}
