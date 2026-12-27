// [hf-p007 ks] kvd4.C (2026-12-27; user "add K0S and daughter y distribution comparison plots") = kvd.C with one more branch tp[2] = pT of track 1 and track 2
// (kvb.h stores only the lower and the higher daughter pT, so a daughter rapidity cannot be formed from the kvd.C trees). Selection and other branches unchanged.
// Usage: kvd4("s_<run>.txt", "f_<run>.txt", "d_<run>.root")
// [hf-p007 ks] kvd.C (2026-12-26) = kscd.C writing a tree instead of histograms: one entry per selected K0S candidate (class E1 + cut set L of kscb.h) of one data
// run, with the variables of kvb.h. Same input as kscd.C: X. Dong's merged ana.591 / 2026p007 KFP_Ks trees, only events of the 200 sample segments.
// Usage: kvd("s_<run>.txt", "f_<run>.txt", "d_<run>.root")
#include "kvb.h"
#include <TFile.h>
#include <fstream>
#include <set>
#include <string>
void kvd4(const char* seglist, const char* files, const char* out) {
  std::set<long> segs; int run = 0; { std::ifstream in(seglist); int r, s; while (in >> r >> s) { segs.insert(s); run = r; } }
  TFile O(out, "recreate"); TTree* T = new TTree("kv", "selected K0S candidates"); float m, pt, a[kv::NV], b[kv::NV], tp[2]; T->Branch("tp", tp, "tp[2]/F");
  T->Branch("m", &m, "m/F"); T->Branch("pt", &pt, "pt/F"); T->Branch("a", a, Form("a[%d]/F", kv::NV)); T->Branch("b", b, Form("b[%d]/F", kv::NV));
  Long64_t nread = 0, nsel = 0, nfile = 0; std::ifstream L(files); std::string f;
  while (L >> f) { TFile* F = TFile::Open(f.c_str()); TTree* t = F ? (TTree*) F->Get("DecayTree") : nullptr; if (!t) { printf("KVD STOP no DecayTree in %s\n", f.c_str()); return; }
    kc::Rd r; if (!r.init(t)) return; kv::Rx x; if (!x.init(t)) return; nfile++; TBranch* be = r.l[16]->GetBranch(); const Long64_t N = t->GetEntries();
    for (Long64_t i = 0; i < N; i++) { be->GetEntry(i); if (!segs.count((long) r.v(16) / 1000)) continue; t->GetEntry(i); nread++; const kc::KV k = kc::eval(r); if (!k.sel) continue;
      nsel++; m = k.m; pt = k.pt; kv::vals(r, x, a, b); tp[0] = r.v(11); tp[1] = r.v(12); T->Fill(); }
    printf("KVDFILE %s entries %lld | in the segments so far %lld | selected so far %lld\n", f.c_str(), N, nread, nsel); fflush(stdout); F->Close(); }
  O.cd(); T->Write(); O.Close();
  printf("KVD run %d segments %zu files %lld | candidates in the segments %lld | selected (class E1, cut set L) %lld\n", run, segs.size(), nfile, nread, nsel); }
