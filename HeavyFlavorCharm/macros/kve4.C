// [hf-p007 ks] kve4.C (2026-12-27; user "add K0S and daughter y distribution comparison plots") = kve3.C with one more branch tp[2] = pT of track 1 and track 2.
// Usage: kve4("l_<mode>_<run>.txt", "<mode><run>", "e_<mode>_<run>.root")
// [hf-p007 ks] kve3.C (2026-12-27; user "add comparison plots for the number of MVTX, INTT and TPC hits") = kve.C with two more branches, the hit counts of the
// two daughter tracks: ha[3] = MVTX, INTT, TPC hits of track 1, hb[3] = of track 2 (leaves track_<i>_{MVTX,INTT,TPC}_nHits). Selection and all other branches
// unchanged, so the entries must equal those of kve.C. Usage: kve3("l_<mode>_<run>.txt", "<mode><run>", "e_<mode>_<run>.root")
// [hf-p007 ks] kve.C (2026-12-26) = ksce.C writing a tree instead of histograms: one entry per truth-matched K0S candidate of the K0S embedding chunks that is
// embedded in crossings 1-359 (cand.mmode == 1) and passes the data selection (kscb.h), with the variables of kvb.h and g = 1 if the generated K0S is in the
// efficiency denominator of kseff.C. Usage: kve("l_<mode>_<run>.txt", "<mode><run>", "e_<mode>_<run>.root")
#include "kvb.h"
#include <TFile.h>
#include <fstream>
#include <string>
#include <vector>
void kve4(const char* list, const char* tag, const char* out) {
  const char* HL[6] = {"track_1_MVTX_nHits", "track_2_MVTX_nHits", "track_1_INTT_nHits", "track_2_INTT_nHits", "track_1_TPC_nHits", "track_2_TPC_nHits"};
  TFile O(out, "recreate"); TTree* T = new TTree("kv", "selected matched K0S candidates"); float m, pt, a[kv::NV], b[kv::NV], ha[3], hb[3]; int gin;
  T->Branch("m", &m, "m/F"); T->Branch("pt", &pt, "pt/F"); T->Branch("a", a, Form("a[%d]/F", kv::NV)); T->Branch("b", b, Form("b[%d]/F", kv::NV)); T->Branch("g", &gin, "g/I"); T->Branch("ha", ha, "ha[3]/F"); T->Branch("hb", hb, "hb[3]/F"); float tp[2]; T->Branch("tp", tp, "tp[2]/F");
  Long64_t nch = 0, nbad = 0, ngen = 0, den = 0, ncand = 0, nmat = 0, nsel = 0, nselg = 0; std::ifstream in(list); std::string d;
  while (in >> d) { const std::string TG = d.substr(d.find_last_of('/') + 1), md = TG.substr(0, TG.find('8'));
    TFile* fm = TFile::Open((d + "/dmatchP_" + TG + ".root").c_str()); if (!fm || fm->IsZombie()) { nbad++; continue; } TTree* g = (TTree*) fm->Get("gen"); TTree* c = (TTree*) fm->Get("cand"); if (!g || !c) { nbad++; fm->Close(); continue; }
    int gm, gv; double gpt, gy, gz; g->SetBranchAddress("mode", &gm); g->SetBranchAddress("vok", &gv); g->SetBranchAddress("pt", &gpt); g->SetBranchAddress("y", &gy); g->SetBranchAddress("z", &gz);
    const Long64_t NG = g->GetEntries(); std::vector<char> gok(NG, 0); for (Long64_t i = 0; i < NG; i++) { g->GetEntry(i); gok[i] = gm != 0 && gv == 1 && fabs(gz) < 10 && fabs(gy) < 1 && gpt >= 0.5 && gpt < 3; den += gok[i]; }
    TFile* fk = TFile::Open((d + "/kfpP_" + md + "_" + TG + ".root").c_str()); TTree* K = (fk && !fk->IsZombie()) ? (TTree*) fk->Get("DecayTree") : nullptr;
    if (!K || K->GetEntries() != c->GetEntries()) { nbad++; if (fk) fk->Close(); fm->Close(); continue; } nch++; ngen += NG;
    kc::Rd r; if (!r.init(K)) return; kv::Rx x; if (!x.init(K)) return; TLeaf* hl[6]; for (int i = 0; i < 6; i++) { hl[i] = K->GetLeaf(HL[i]); if (!hl[i]) { printf("KVE STOP no leaf %s\n", HL[i]); return; } K->SetBranchStatus(hl[i]->GetBranch()->GetName(), 1); } int matched, mgen, mmode; c->SetBranchAddress("matched", &matched); c->SetBranchAddress("mgen", &mgen); c->SetBranchAddress("mmode", &mmode);
    for (Long64_t i = 0; i < K->GetEntries(); i++) { c->GetEntry(i); ncand++; if (!matched || mgen < 0 || mgen >= NG || mmode != 1) continue; K->GetEntry(i); nmat++; const kc::KV k = kc::eval(r); if (!k.sel) continue;
      nsel++; gin = gok[mgen]; nselg += gin; m = k.m; pt = k.pt; kv::vals(r, x, a, b); for (int j = 0; j < 3; j++) { ha[j] = hl[2 * j]->GetValue(); hb[j] = hl[2 * j + 1]->GetValue(); } tp[0] = r.v(11); tp[1] = r.v(12); T->Fill(); }
    fk->Close(); fm->Close(); }
  O.cd(); T->Write(); O.Close();
  printf("KVE %s chunks %lld unreadable-or-misaligned %lld | generated %lld | denominator %lld | KFP candidates %lld | matched, crossing 1-359 %lld | selected %lld | with the generated K0S in the denominator %lld\n",
         tag, nch, nbad, ngen, den, ncand, nmat, nsel, nselg); }
