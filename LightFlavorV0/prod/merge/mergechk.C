// Check of a merged file (prod/merge/job_merge.sh): every tree of the merged file must have the summed number of entries of the
// input files of the list. Prints one line "MERGECHK ok files N trees N entries N" or "MERGECHK FAIL ...".
#include <TChain.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TKey.h>
#include <TTree.h>
#include <cstdio>
#include <fstream>
#include <set>
#include <string>
#include <vector>
static void mc_scan(TDirectory* d, const std::string& path, const std::vector<std::string>& in, int& nt, int& bad, Long64_t& tot, std::string& why) {
  std::set<std::string> seen; TIter it(d->GetListOfKeys());
  while (TKey* k = (TKey*) it()) { std::string n = k->GetName(); if (!seen.insert(n).second) continue; TObject* o = d->Get(n.c_str()); if (!o) continue;
    if (o->InheritsFrom("TDirectory")) { mc_scan((TDirectory*) o, path + n + "/", in, nt, bad, tot, why); continue; }
    if (!o->InheritsFrom("TTree")) continue;
    TChain c((path + n).c_str()); for (auto& f : in) c.Add(f.c_str()); Long64_t a = ((TTree*) o)->GetEntries(), b = c.GetEntries(); nt++; tot += a;
    if (a != b) { bad++; why += Form(" %s merged %lld inputs %lld;", (path + n).c_str(), a, b); } } }
void mergechk(const char* list, const char* out) {
  std::vector<std::string> in; std::ifstream f(list); std::string s; while (std::getline(f, s)) if (!s.empty()) in.push_back(s);
  TFile* fo = TFile::Open(out); if (!fo || fo->IsZombie() || fo->TestBit(TFile::kRecovered)) { printf("MERGECHK FAIL cannot open %s (or recovered file)\n", out); return; }
  int nt = 0, bad = 0; Long64_t tot = 0; std::string why; mc_scan(fo, "", in, nt, bad, tot, why);
  if (bad || nt == 0) printf("MERGECHK FAIL files %zu trees %d different %d:%s\n", in.size(), nt, bad, why.c_str()); else printf("MERGECHK ok files %zu trees %d entries %lld\n", in.size(), nt, tot); }
