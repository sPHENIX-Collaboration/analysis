// [hf-p007 ks] kvm4.C (2026-12-27; user "add K0S and daughter y distribution comparison plots") = kvm3.C with one more branch tp[2] = pT of track 1 and track 2.
// [hf-p007 ks] kvm3.C (2026-12-27; user "add comparison plots for the number of MVTX, INTT and TPC hits") = kvm2.C with two more branches, the hit counts of the
// two daughter tracks: ha[3] = MVTX, INTT, TPC hits of track 1, hb[3] = of track 2. Selection, counters and printed lines unchanged (they must equal those of
// kvm2.C). NOTE: the description of the input below ("official MDC2 ... minimum-bias G4Hits") is WRONG: the sample is a private simulation with the MDC2
// conditions, PYTHIA8 generated in the job with a strange-hadron trigger (session log 2026-12-27 00:46 EST; note Sec. p7kv).
// [hf-p007 ks] kvm2.C (2026-12-26) = kvm.C plus (3): both daughters with at least two MVTX hits. Reason: the first pass (kvm.C, output kvm1 / kv6) showed
// MDC2 K0S at much larger decay length than data and embedding. In MDC2 a track without silicon hits also sits in crossing 0, so "both tracks in crossing 0"
// keeps TPC-only tracks, while in data and embedding a crossing 1-359 exists only for silicon-matched tracks: in all 17,968 selected candidates of the four
// K0S embedding samples both daughters have >= 2 MVTX hits (kvh.C, output kvh1). The hit counts are filled in the MDC2 trees. Extra line KMCS (smaller MVTX hit
// count of the candidates passing the production cuts).
// [hf-p007 ks] kvm.C (2026-12-26; user "yes": add the MDC2 K0S as a fourth sample of the variable comparison) = kvd.C for the MDC2 simulation: one entry per
// selected K0S candidate with the variables of kvb.h. Input: KFParticle K0S -> pi pi trees of the LightFlavorRatios project, made from the official MDC2 run-29
// PYTHIA8 Detroit minimum-bias G4Hits (.../Hadronization/SIM/pp/kfp_production_sim_slim_pvsvx/pipi_reco, sample (d) of its kfp_align README: build new.3,
// data-like primary vertexing, extrapolateTracksToSV(true), KFParticle cuts all open). All candidates, no truth matching (treated like data).
// Selection = that of kscb.h with two changes, both forced by the sample:
//  (1) crossing: both tracks in crossing 0 (every MDC2 track is in crossing 0), instead of one crossing 1-359;
//  (2) the cuts of X. Dong's K0S production that the data and embedding trees carry from KFParticle (macros/kfp/Fun4All_run3pp_KFP.C, makeKshort, prod) and
//      that are open in the MDC2 trees are applied here on the stored values: daughter pT > 0.1 GeV/c, TPC hits >= 20, vertex chi2/ndf < 20,
//      vertex volume < 0.1, daughter 3D DCA to the primary vertex > 0.05 cm (pair DCA < 0.5 cm, DIRA > 0.9 and the mass window are implied by kscb.h).
// Usage: kvm("<list of files>", "<out>.root"). Lines KMC (counts), KMCH (mass histogram of the selected candidates, 2 MeV bins).
#include "kvb.h"
#include <TFile.h>
#include <TH1D.h>
#include <fstream>
#include <string>
void kvm4(const char* list, const char* out) {
  TFile O(out, "recreate"); TTree* T = new TTree("kv", "selected K0S candidates, MDC2"); float m, pt, a[kv::NV], b[kv::NV], ha[3], hb[3]; T->Branch("ha", ha, "ha[3]/F"); T->Branch("hb", hb, "hb[3]/F"); float tp[2]; T->Branch("tp", tp, "tp[2]/F");
  T->Branch("m", &m, "m/F"); T->Branch("pt", &pt, "pt/F"); T->Branch("a", a, Form("a[%d]/F", kv::NV)); T->Branch("b", b, Form("b[%d]/F", kv::NV));
  TH1D hm("hm", "", 40, 0.46, 0.54); const int NE = 9; const char* EL[NE] = {"K_S0_vertex_volume", "track_1_PV_DCA", "track_2_PV_DCA", "track_1_TPC_nHits", "track_2_TPC_nHits", "track_1_MVTX_nHits", "track_2_MVTX_nHits", "track_1_INTT_nHits", "track_2_INTT_nHits"};
  Long64_t nfile = 0, nbad = 0, nent = 0, n0 = 0, n1 = 0, n2 = 0, n3 = 0, n4 = 0, n5 = 0, nx = 0, nmv[4] = {0, 0, 0, 0}; std::ifstream L(list); std::string f;
  while (L >> f) { TFile* F = TFile::Open(f.c_str()); TTree* t = (F && !F->IsZombie()) ? (TTree*) F->Get("DecayTree") : nullptr; if (!t) { nbad++; printf("KMCBAD %s\n", f.c_str()); if (F) F->Close(); continue; }
    kc::Rd r; if (!r.init(t)) return; kv::Rx x; if (!x.init(t)) return; TLeaf* e[NE]; for (int i = 0; i < NE; i++) { e[i] = t->GetLeaf(EL[i]); if (!e[i]) { printf("KMC STOP no leaf %s\n", EL[i]); return; } t->SetBranchStatus(e[i]->GetBranch()->GetName(), 1); }
    nfile++; TBranch* bm = r.l[0]->GetBranch(); const Long64_t N = t->GetEntries(); nent += N;
    for (Long64_t i = 0; i < N; i++) { bm->GetEntry(i); const double mm = r.v(0); if (!(mm >= 0.40 && mm < 0.60)) continue; t->GetEntry(i); const kc::KV k = kc::eval(r);
      if (!(k.pt >= 0.5 && k.pt < 3)) continue; n0++; const int x1 = (int) r.v(13), x2 = (int) r.v(14); if (x1 != 0 || x2 != 0) { if (x1 != x2) nx++; continue; } n1++;
      if (!(fabs(r.v(10)) < 10)) continue; n2++; if (!(r.v(6) > 0.995 && r.v(2) > 0.5 && r.v(3) < 0.2 && fabs(r.v(7)) > 0.02 && fabs(r.v(8)) > 0.02)) continue; n3++;
      if (!(r.v(11) > 0.1 && r.v(12) > 0.1 && e[3]->GetValue() >= 20 && e[4]->GetValue() >= 20 && r.v(4) / std::max(r.v(5), 1.) < 20 && e[0]->GetValue() < 0.1 && fabs(e[1]->GetValue()) > 0.05 && fabs(e[2]->GetValue()) > 0.05)) continue; n4++;
      const int mv = std::min(3, (int) std::min(e[5]->GetValue(), e[6]->GetValue())); nmv[mv]++; if (mv < 2) continue; n5++;
      m = k.m; pt = k.pt; kv::vals(r, x, a, b); ha[0] = e[5]->GetValue(); ha[1] = e[7]->GetValue(); ha[2] = e[3]->GetValue(); hb[0] = e[6]->GetValue(); hb[1] = e[8]->GetValue(); hb[2] = e[4]->GetValue(); tp[0] = r.v(11); tp[1] = r.v(12); T->Fill(); hm.Fill(k.m); }
    F->Close(); }
  O.cd(); T->Write(); hm.Write(); O.Close();
  printf("KMC files %lld unreadable %lld | candidates %lld | mass 0.40-0.60 and pT 0.5-3 %lld | both tracks in crossing 0 %lld (tracks in different crossings %lld) | |z_PV| < 10 cm %lld | skim cuts %lld | production cuts %lld | both daughters with >= 2 MVTX hits %lld\n", nfile, nbad, nent, n0, n1, nx, n2, n3, n4, n5);
  printf("KMCS %s after the production cuts, smaller MVTX hit count of the two daughters 0 / 1 / 2 / 3: %lld %lld %lld %lld\n", list, nmv[0], nmv[1], nmv[2], nmv[3]);
  for (int i = 1; i <= hm.GetNbinsX(); i++) printf("KMCH %s %.3f %.3f %.0f\n", list, hm.GetBinLowEdge(i), hm.GetBinLowEdge(i + 1), hm.GetBinContent(i)); }
