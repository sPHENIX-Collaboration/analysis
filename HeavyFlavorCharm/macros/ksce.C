// [hf-p007 ks] ksce.C (2026-12-26; user "compare K0S data and embedding from the two runs"): the histograms of kscd.C for the truth-matched K0S
// candidates of the K0S embedding chunks (job_emb9ks.sh; dmatchP_<tag>.root = gen + cand trees of effKs.C, kfpP_<mode>_<tag>.root = KFParticle tree).
// Only K0S embedded in crossings 1-359 (cand.mmode == 1); same reco selection as the data (kscb.h).
//   h_* : every matched candidate passing the selection (mass peak and shapes)
//   g_* : those whose generated K0S is in the efficiency denominator of kseff.C (crossing 1-359, target vertex, |z| < 10 cm, |y| < 1, true pT 0.5-3)
//   den : that denominator. Usage: ksce("l_<mode>_<run>.txt", "<mode><run>", "e_<mode>_<run>.root")
#include "kscb.h"
#include <TFile.h>
#include <TParameter.h>
#include <fstream>
#include <set>
#include <string>
#include <vector>
void ksce(const char* list, const char* tag, const char* out) {
  TFile O(out, "recreate"); kc::Hs H, G; H.book("h"); G.book("g"); Long64_t nch = 0, nbad = 0, ngen = 0, den = 0, ncand = 0, nmat = 0, nsel = 0, nselg = 0, nuq = 0; std::ifstream in(list); std::string d;
  while (in >> d) { const std::string T = d.substr(d.find_last_of('/') + 1), md = T.substr(0, T.find('8'));
    TFile* fm = TFile::Open((d + "/dmatchP_" + T + ".root").c_str()); if (!fm || fm->IsZombie()) { nbad++; continue; } TTree* g = (TTree*) fm->Get("gen"); TTree* c = (TTree*) fm->Get("cand"); if (!g || !c) { nbad++; fm->Close(); continue; }
    int gm, gv; double gpt, gy, gz; g->SetBranchAddress("mode", &gm); g->SetBranchAddress("vok", &gv); g->SetBranchAddress("pt", &gpt); g->SetBranchAddress("y", &gy); g->SetBranchAddress("z", &gz);
    const Long64_t NG = g->GetEntries(); std::vector<char> gok(NG, 0); for (Long64_t i = 0; i < NG; i++) { g->GetEntry(i); gok[i] = gm != 0 && gv == 1 && fabs(gz) < 10 && fabs(gy) < 1 && gpt >= 0.5 && gpt < 3; den += gok[i]; }
    TFile* fk = TFile::Open((d + "/kfpP_" + md + "_" + T + ".root").c_str()); TTree* K = (fk && !fk->IsZombie()) ? (TTree*) fk->Get("DecayTree") : nullptr;
    if (!K || K->GetEntries() != c->GetEntries()) { nbad++; if (fk) fk->Close(); fm->Close(); continue; } nch++; ngen += NG;
    kc::Rd r; if (!r.init(K)) return; int matched, mgen, mmode; c->SetBranchAddress("matched", &matched); c->SetBranchAddress("mgen", &mgen); c->SetBranchAddress("mmode", &mmode); std::set<int> uq;
    for (Long64_t i = 0; i < K->GetEntries(); i++) { c->GetEntry(i); ncand++; if (!matched || mgen < 0 || mgen >= NG || mmode != 1) continue; K->GetEntry(i); nmat++; const kc::KV k = kc::eval(r); if (!k.sel) continue;
      nsel++; H.fill(k); if (gok[mgen]) { nselg++; G.fill(k); uq.insert(mgen); } }
    nuq += uq.size(); fk->Close(); fm->Close(); }
  O.cd(); TParameter<Long64_t>("den", den).Write(); TParameter<Long64_t>("nsel", nsel).Write(); TParameter<Long64_t>("nselg", nselg).Write(); TParameter<Long64_t>("nuq", nuq).Write(); O.Write();
  printf("KSCE %s chunks %lld unreadable-or-misaligned %lld | generated %lld | denominator (crossing 1-359, target vertex, |z| < 10, |y| < 1, pT 0.5-3) %lld | KFP candidates %lld | matched, crossing 1-359 %lld | selected %lld | with the generated K0S in the denominator %lld (distinct generated K0S %lld)\n",
         tag, nch, nbad, ngen, den, ncand, nmat, nsel, nselg, nuq); }
