// [emb-xs0] number of crossing-0 events with GL1 scaled bit 12 (MBD N&S>=1, |z|<10 cm) in the nss tables used for the
// multiplicity classes (same event set as effcls4_nss).  One table = one segment; ev tree = one entry per event (evt = GL1 seq).
// Output histogram hnb (bins): 1 all events, 2 bit 12 fired, 3 no GL1 entry, 4 bit 12 and a crossing-0 vertex (any ntrk, as nn_0),
//   5 tables read, 6 tables without ev tree.
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <fstream>
#include <string>
#include <vector>
#include <set>
void nb12(const char* tlist, const char* gl1f, const char* out) {
  std::vector<char> B; { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Int_t seq; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("seq", 1); g->SetBranchStatus("scaled", 1); g->SetBranchAddress("seq", &seq); g->SetBranchAddress("scaled", &sc);
    for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); if (seq < 0) continue; if ((size_t) seq >= B.size()) B.resize(seq + 1000000, -1); B[seq] = (sc >> 12) & 1; } }
  TH1D* h = new TH1D("hnb", "all, bit12, noGL1, bit12+x0 vertex, tables, no ev", 6, 0.5, 6.5); h->SetDirectory(nullptr);
  std::ifstream in(tlist); std::string f;
  while (in >> f) { TFile F(f.c_str()); h->Fill(5); TTree* e = (TTree*) F.Get("ev"); if (!e) { h->Fill(6); continue; } Int_t evt; e->SetBranchStatus("*", 0); e->SetBranchStatus("evt", 1); e->SetBranchAddress("evt", &evt);
    std::set<int> b12;
    for (Long64_t i = 0; i < e->GetEntries(); i++) { e->GetEntry(i); h->Fill(1); int b = (evt >= 0 && (size_t) evt < B.size()) ? B[evt] : -1; if (b < 0) h->Fill(3); else if (b == 1) { h->Fill(2); b12.insert(evt); } }
    TTree* v = (TTree*) F.Get("vtx"); if (!v) continue; Int_t ve, cr; v->SetBranchStatus("*", 0); v->SetBranchStatus("evt", 1); v->SetBranchStatus("cross", 1); v->SetBranchAddress("evt", &ve); v->SetBranchAddress("cross", &cr);
    std::set<int> done; for (Long64_t i = 0; i < v->GetEntries(); i++) { v->GetEntry(i); if (cr == 0 && b12.count(ve) && !done.count(ve)) { done.insert(ve); h->Fill(4); } } }
  printf("NB12 all %.0f bit12 %.0f noGL1 %.0f bit12+x0vtx %.0f tables %.0f noev %.0f\n", h->GetBinContent(1), h->GetBinContent(2), h->GetBinContent(3), h->GetBinContent(4), h->GetBinContent(5), h->GetBinContent(6));
  TFile O(out, "RECREATE"); h->Write(); O.Close(); }
