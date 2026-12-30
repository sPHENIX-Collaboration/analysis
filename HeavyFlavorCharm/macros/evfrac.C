// evfrac.C: events of the sample segments (eventNumber / 1000 in the segment list) in an EventInfoLite file, all and with eventNumber % 10 == 0
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TKey.h>
#include <fstream>
#include <set>
void evfrac(const char* seglist, const char* f) {
  std::set<long> segs; int run = 0; { std::ifstream in(seglist); int r, s; while (in >> r >> s) { segs.insert(s); run = r; } }
  TFile F(f); TTree* t = nullptr; for (auto k : *F.GetListOfKeys()) { auto* o = ((TKey*) k)->ReadObj(); if (o->InheritsFrom("TTree")) { t = (TTree*) o; break; } }
  if (!t) { printf("EVF %d NO TREE\n", run); return; } t->SetBranchStatus("*", 0); t->SetBranchStatus("eventNumber", 1); TLeaf* lf = t->GetLeaf("eventNumber");
  long na = 0, n10 = 0; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); const long e = (long) lf->GetValue(); if (!segs.count(e / 1000)) continue; na++; if (e % 10 == 0) n10++; }
  printf("EVF %d tree %s entries %lld | in sample segments %ld | eventNumber%%10==0 %ld | fraction %.5f\n", run, t->GetName(), t->GetEntries(), na, n10, na ? double(n10) / na : 0); }
