// [emb-pyall] per-event quantities for the PYTHIA samples (one tree "pe" per input file):
//   embedding (pairf given): PYTHIA event embedded into an empty crossing c of a run-79516 event (shift_py{det,cra}{MB,V0});
//                            reco from the embedded DST, truth from the paired sim DST.
//   simulation only (pairf ""): pure PYTHIA inelastic DST (inel/<card>/DST), crossing c = 0, reco and truth from the same DST.
// Per event: truth z, nch10/nch05 (charged stable primary hadrons |eta|<1/<0.5, as emb_nss.C), nprim; MBD emulation mbdN/mbdS (charged
// primaries in 3.51<eta<4.61 / -4.61<eta<-3.51); V0 content nK/nL/nA (primary K0S / Lambda / Lambdabar, pT > env PYEV_V0PT [unset = 0.3], |eta|<1);
// vertex: found = SvtxVertex in crossing c within 1 cm of z_true (most tracks), ntrk = its tracks, vdd = nSiSeeds (DD nominal count at it);
// tracking: charged primaries (e, mu, pi, K, p; pT>0.2, |eta|<1) per pT bin, tden / tnum (matched track in crossing c: same charge,
// |dphi|,|deta|<0.02, |pT/pT_true-1|<0.1; as vtxeff.C).
// usage: root -l -b -q 'pyev.C("emb.root","sim.root","pairs.root","out.root",sid)'   (sid: 0 Detroit, 1 CR2ALICE)
#include <cstdlib>
#include "SiSeedCount.h"
#include <TDatabasePDG.h>
#include <TLorentzVector.h>
#include <TVector2.h>
R__LOAD_LIBRARY(libg4dst.so)
void pyev(const char* embf, const char* simf, const char* pairf, const char* outf, int sid)
{
  // [lfv0-v0ev] V0-event definition: pT threshold of the set (V0EVPT -> PYEV_V0PT, scripts/env.sh)
  const double V0PT = getenv("PYEV_V0PT") && *getenv("PYEV_V0PT") ? atof(getenv("PYEV_V0PT")) : 0.3; printf("PYEV V0 event: primary K0S / Lambda / Lambdabar with pT > %.2f GeV/c, |eta| < 1\n", V0PT);
  const bool emb = pairf && strlen(pairf) > 0;
  std::map<int, std::pair<int, int>> pm;
  if (emb) { TFile* pf = TFile::Open(pairf); TTree* P = (TTree*) pf->Get("pairs"); int sq, is, xg = 0; P->SetBranchAddress("seq", &sq); P->SetBranchAddress("isim", &is); P->SetBranchAddress("xing", &xg);
    for (Long64_t i = 0; i < P->GetEntries(); i++) { P->GetEntry(i); pm[sq] = {is, xg}; } }
  TFile* ef = TFile::Open(embf); TTree* T = (TTree*) ef->Get("T"); TObject *ot = nullptr, *ov = nullptr, *oh = nullptr, *os = nullptr, *og = nullptr;
  T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot); T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &ov); const bool hasEH = T->GetBranch("DST#EventHeader"); if (hasEH) T->SetBranchAddress("DST#EventHeader", &oh); T->SetBranchAddress("DST#SVTX#SiliconTrackSeedContainer", &os);
  TTree* TS = nullptr; if (emb) { TFile* sf = TFile::Open(simf); TS = (TTree*) sf->Get("T"); TS->SetBranchAddress("DST#G4TruthInfo", &og); } else T->SetBranchAddress("DST#G4TruthInfo", &og);
  const int NPB = 11; const double pb[NPB + 1] = {0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2, 3, 5};
  TFile* fo = new TFile(outf, "RECREATE"); TTree* o = new TTree("pe", "PYTHIA events");
  int s_ = sid, seq_, c_, nch10, nch05, nprim, mbdN, mbdS, nK, nL, nA, found, ntrk, vdd, tdd, vid_, nvc, tden[NPB], tnum[NPB]; float zt, vz;
  o->Branch("sid", &s_); o->Branch("seq", &seq_); o->Branch("xing", &c_); o->Branch("zt", &zt); o->Branch("nch10", &nch10); o->Branch("nch05", &nch05); o->Branch("nprim", &nprim);
  o->Branch("mbdN", &mbdN); o->Branch("mbdS", &mbdS); o->Branch("nK", &nK); o->Branch("nL", &nL); o->Branch("nA", &nA);
  o->Branch("found", &found); o->Branch("ntrk", &ntrk); o->Branch("vz", &vz); o->Branch("vdd", &vdd); o->Branch("tdd", &tdd); o->Branch("vid", &vid_); o->Branch("nvc", &nvc);
  o->Branch("tden", tden, Form("tden[%d]/I", NPB)); o->Branch("tnum", tnum, Form("tnum[%d]/I", NPB));
  auto* db = TDatabasePDG::Instance(); long n = 0;
  for (Long64_t ie = 0; ie < T->GetEntries(); ie++) {
    T->GetEntry(ie); seq_ = hasEH ? ((EventHeader*) oh)->get_EvtSequence() : (int) ie;
    if (emb) { auto it = pm.find(seq_); if (it == pm.end() || it->second.second == 0) continue; c_ = it->second.second; TS->GetEntry(it->second.first); } else c_ = 0;
    auto* ti = (PHG4TruthInfoContainer*) og; if (!ti) continue; auto* pv = ti->GetPrimaryVtx(ti->GetPrimaryVertexIndex()); if (!pv) continue;
    zt = pv->get_z(); const double xt = pv->get_x(), yt = pv->get_y();
    nch10 = nch05 = nprim = mbdN = mbdS = nK = nL = nA = 0; for (int b = 0; b < NPB; b++) tden[b] = tnum[b] = 0;
    auto count = [&](PHG4Particle* p) { if (!p) return; nprim++; TParticlePDG* pdg = db->GetParticle(p->get_pid()); if (!pdg || pdg->Charge() == 0 || pdg->Stable() != 1) return;
      TString cl = pdg->ParticleClass(); if (!(cl.Contains("Baryon") || cl.Contains("Meson"))) return; TLorentzVector lv(p->get_px(), p->get_py(), p->get_pz(), p->get_e()); if (lv.Pt() <= 0) return;
      const double a = std::fabs(lv.Eta()); if (a < 1.0) nch10++; if (a < 0.5) nch05++; };
    if (ti->GetSPHENIXPrimaryParticleMap().size() > 0) { auto r = ti->GetSPHENIXPrimaryParticleRange(); for (auto q = r.first; q != r.second; ++q) count(ti->GetParticle(q->second->get_track_id())); }
    else { auto r = ti->GetPrimaryParticleRange(); for (auto q = r.first; q != r.second; ++q) if (q->second->get_parent_id() == 0) count(q->second); }
    std::vector<PHG4Particle*> ch;
    { auto r = ti->GetPrimaryParticleRange();
      for (auto q = r.first; q != r.second; ++q) { PHG4Particle* p = q->second; int pid = p->get_pid(), a = abs(pid); double pt = std::hypot(p->get_px(), p->get_py()); if (pt < 1e-3) continue; double eta = asinh(p->get_pz() / pt);
        if ((pid == 310 || a == 3122) && pt > V0PT && fabs(eta) < 1) { if (pid == 310) nK++; else if (pid == 3122) nL++; else nA++; }
        auto* pp = db->GetParticle(pid); if (pp && pp->Charge() != 0) { if (eta > 3.51 && eta < 4.61) mbdN++; else if (eta < -3.51 && eta > -4.61) mbdS++; }
        if ((a == 211 || a == 321 || a == 2212 || a == 11 || a == 13) && pt > 0.2 && fabs(eta) < 1) ch.push_back(p); } }
    auto* sc = (TrackSeedContainer*) os; auto* tm = (SvtxTrackMap*) ot; auto* vmap = (SvtxVertexMap*) ov;
    for (auto* p : ch) { double pt = std::hypot(p->get_px(), p->get_py()), eta = asinh(p->get_pz() / pt), phi = atan2(p->get_py(), p->get_px()); int pid = p->get_pid();
      int q = (pid > 0) == (abs(pid) == 11 || abs(pid) == 13) ? -1 : 1; int b = -1; for (int k = 0; k < NPB; k++) if (pt >= pb[k] && pt < pb[k + 1]) b = k; if (b < 0) continue; tden[b]++;
      for (auto& [k, t] : *tm) if (t->get_crossing() == c_ && t->get_charge() == q && fabs(TVector2::Phi_mpi_pi(t->get_phi() - phi)) < 0.02 && fabs(t->get_eta() - eta) < 0.02 && fabs(t->get_pt() / pt - 1) < 0.1) { tnum[b]++; break; } }
    const auto seeds = nss::load_seeds(sc); const auto keys = nss::load_keys(sc); const auto lk = nss::build_lookup(sc);
    std::vector<std::pair<int, int>> trkseed; for (auto& [tid, t] : *tm) { int si = nss::seed_index(t, sc, lk); if (si >= 0 && si < (int) seeds.size()) trkseed.push_back({(int) tid, si}); }
    auto ta = nss::vertex_assoc(seeds, keys, trkseed, c_, xt, yt, zt); tdd = ta.n_dd;
    SvtxVertex* vf = nullptr; nvc = 0;
    for (auto& [k, v] : *vmap) { if (v->get_beam_crossing() != c_) continue; nvc++; if (fabs(v->get_z() - zt) < 1. && (!vf || v->size_tracks() > vf->size_tracks())) vf = v; }
    found = vf != nullptr; vid_ = vf ? (int) vf->get_id() : -1; ntrk = vf ? vf->size_tracks() : -1; vz = vf ? vf->get_z() : -999; vdd = -1;
    if (vf) { auto va = nss::vertex_assoc(seeds, keys, trkseed, c_, vf->get_x(), vf->get_y(), vf->get_z()); vdd = va.n_dd; }
    o->Fill(); n++; }
  printf("PYEV %s events %ld\n", embf, n); fo->Write(); fo->Close(); }
