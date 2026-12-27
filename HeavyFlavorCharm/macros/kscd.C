// [hf-p007 ks] kscd.C (2026-12-26; user "compare K0S data and embedding from the two runs"): K0S mass histograms of one data run in bins of the
// K0S and cut variables (kscb.h), from X. Dong's merged ana.591 / 2026p007 KFP_Ks trees, only events of the vertex-count sample segments
// (seg = eventNumber / 1000; the 200 segments of output/dvs/lists/s_<run>.txt, as ksrate2.C). Usage: kscd("s_<run>.txt", "f_<run>.txt", "d_<run>.root")
#include "kscb.h"
#include <TFile.h>
#include <TParameter.h>
#include <fstream>
#include <set>
#include <string>
void kscd(const char* seglist, const char* files, const char* out) {
  std::set<long> segs; int run = 0; { std::ifstream in(seglist); int r, s; while (in >> r >> s) { segs.insert(s); run = r; } }
  TFile O(out, "recreate"); kc::Hs H; H.book("h"); Long64_t nread = 0, nsel = 0, nfile = 0; std::ifstream L(files); std::string f;
  while (L >> f) { TFile* F = TFile::Open(f.c_str()); TTree* t = F ? (TTree*) F->Get("DecayTree") : nullptr; if (!t) { printf("KSCD STOP no DecayTree in %s\n", f.c_str()); return; }
    kc::Rd r; if (!r.init(t)) return; nfile++; TBranch* be = r.l[16]->GetBranch(); const Long64_t N = t->GetEntries();
    for (Long64_t i = 0; i < N; i++) { be->GetEntry(i); if (!segs.count((long) r.v(16) / 1000)) continue; t->GetEntry(i); nread++; const kc::KV k = kc::eval(r); if (!k.sel) continue; nsel++; H.fill(k); }
    printf("KSCDFILE %s entries %lld | in the segments so far %lld | selected so far %lld\n", f.c_str(), N, nread, nsel); fflush(stdout); F->Close(); }
  O.cd(); TParameter<Long64_t>("nsel", nsel).Write(); TParameter<Long64_t>("nread", nread).Write(); O.Write();
  printf("KSCD run %d segments %zu files %lld | candidates in the segments %lld | selected (class E1, cut set L) %lld\n", run, segs.size(), nfile, nread, nsel); }
