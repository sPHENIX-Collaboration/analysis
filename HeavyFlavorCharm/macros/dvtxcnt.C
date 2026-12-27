// [hf-dplus-norm] dvtxcnt.C: per-event vertex counts in crossings 1..359 from p006 DST_TRKR_TRACKS (SvtxVertexMap), for the
// single-vertex-crossing normalisation (user 2026-12-15). Per segment prints
//   DVTXCNT run seg events nvx nvx1 nvx1any | m1 m2 m3 m4+
// nvx  = vertices with bc 1..359, >=2 tracks, |z|<10 (as dvtxeff.C, the old N_V)
// nvx1 = those whose crossing contains exactly one vertex of the map (any track count, any z; = nPrimaryVerticesOfBC == 1 of KFP)
// m_k  = number of nvx-type vertices whose crossing has k vertices
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <ffaobjects/EventHeader.h>
#include <TFile.h>
#include <TTree.h>
#include <fstream>
#include <map>
#include <cmath>
void dvtxcnt(const char* lst) {
  std::ifstream in(lst); std::string f;
  while (in >> f) { TFile* F = TFile::Open(f.c_str()); if (!F || F->IsZombie()) { printf("DVTXCNT FAIL %s\n", f.c_str()); continue; } TTree* T = (TTree*) F->Get("T"); if (!T) continue;
    T->SetBranchStatus("*", 0); T->SetBranchStatus("DST#SVTX#SvtxVertexMap*", 1); SvtxVertexMap* vm = nullptr; T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &vm);
    long ev = 0, nvx = 0, nvx1 = 0, m[5] = {0, 0, 0, 0, 0};
    for (Long64_t i = 0; i < T->GetEntries(); i++) { T->GetEntry(i); ev++; if (!vm) continue; std::map<int, int> nbc; for (auto& [k, v] : *vm) if (v) nbc[v->get_beam_crossing()]++;
      for (auto& [k, v] : *vm) { if (!v) continue; const int bc = v->get_beam_crossing(); if (bc < 1 || bc > 359 || v->size_tracks() < 2 || fabs(v->get_z()) >= 10) continue; nvx++; const int n = nbc[bc]; if (n == 1) nvx1++; m[std::min(n, 4)]++; } }
    int run = 0, seg = 0; { const char* p = strstr(f.c_str(), "-000"); if (p) sscanf(p, "-%d-%d", &run, &seg); }
    printf("DVTXCNT %d %d %ld %ld %ld | %ld %ld %ld %ld\n", run, seg, ev, nvx, nvx1, m[1], m[2], m[3], m[4]); F->Close(); } }
