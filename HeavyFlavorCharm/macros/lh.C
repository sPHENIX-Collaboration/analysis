// [hf-p007 ks] lh.C (2026-12-27): are the hit-count leaves filled in X. Dong's K0S data trees? All entries of every file of a list, only the six leaves read.
// Line KLH per file: entries, and per leaf the number of entries with a non-zero value and the largest value. Usage: lh("f_<run>.txt")
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <fstream>
#include <string>
void lh(const char* list) { const char* HL[6] = {"track_1_MVTX_nHits", "track_2_MVTX_nHits", "track_1_INTT_nHits", "track_2_INTT_nHits", "track_1_TPC_nHits", "track_2_TPC_nHits"};
  std::ifstream in(list); std::string f;
  while (in >> f) { TFile* F = TFile::Open(f.c_str()); TTree* t = (F && !F->IsZombie()) ? (TTree*) F->Get("DecayTree") : nullptr; if (!t) { printf("KLH STOP no DecayTree in %s\n", f.c_str()); return; }
    t->SetBranchStatus("*", 0); TLeaf* l[6]; for (int i = 0; i < 6; i++) { l[i] = t->GetLeaf(HL[i]); if (!l[i]) { printf("KLH STOP no leaf %s in %s\n", HL[i], f.c_str()); return; } t->SetBranchStatus(l[i]->GetBranch()->GetName(), 1); }
    Long64_t nz[6] = {0}; double mx[6] = {0}; const Long64_t N = t->GetEntries(); for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); for (int k = 0; k < 6; k++) { const double v = l[k]->GetValue(); if (v != 0) nz[k]++; if (v > mx[k]) mx[k] = v; } }
    printf("KLH %s entries %lld | non-zero entries, largest value:", f.substr(f.find_last_of('/') + 1).c_str(), N); for (int k = 0; k < 6; k++) printf(" %s %lld %g |", HL[k], nz[k], mx[k]); printf("\n"); F->Close(); } }
