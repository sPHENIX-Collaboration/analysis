// [hf-p007] dvtxsplit.C (user 2026-12-22): split-vertex study on p007 DST_TRKR_TRACKS (SvtxVertexMap), crossings 1..359.
// mode 0 (sample): per segment  DVS run seg ev nvx nvx1 | nvx1m(d) for d = 0.5 1 2 3 cm   and   DZH run seg <100 bins of |dz| 0-10 cm, 0.1 cm> ovf
//   (|dz| of all same-crossing vertex pairs), DZH2 = same for pairs where both vertices have >= 2 tracks
//   nvx  = vertices with >= 2 tracks, |z|<10 (dvtxcnt.C);  nvx1 = those alone in their crossing (= nPrimaryVerticesOfBC == 1)
//   nvx1m(d) = crossings whose vertices form ONE cluster after single-linkage merging |dz| < d, with the max-ntrk vertex >= 2 tracks, |z|<10
// mode 1 (cand): list lines "run evt xing pvz npv m"; per candidate  DVC run evt xing pvz npv m | nbc dzmin ntrk_other | single(d) x4
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <ffaobjects/EventHeader.h>
#include <TFile.h>
#include <TTree.h>
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>
static const int ND = 4; static const double DD[ND] = {0.5, 1, 2, 3};
struct V { double z; int nt; };
static int nclus(std::vector<V> v, double d) { std::sort(v.begin(), v.end(), [](const V& a, const V& b) { return a.z < b.z; }); int n = 1; for (size_t i = 1; i < v.size(); i++) if (v[i].z - v[i - 1].z >= d) n++; return n; }
static std::string dst(int run, int seg) { return Form("/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana591_2026p007_v001/DST_TRKR_TRACKS/%d/DST_TRKR_TRACKS_run3pp_ana591_2026p007_v001-%08d-%05d.root", run, run, seg); }
static bool openseg(int run, int seg, TFile*& F, TTree*& T, SvtxVertexMap*& vm, EventHeader*& eh) {
  F = TFile::Open(dst(run, seg).c_str()); if (!F || F->IsZombie()) { printf("DVS FAIL %d %d\n", run, seg); return false; } T = (TTree*) F->Get("T"); if (!T) return false;
  T->SetBranchStatus("*", 0); T->SetBranchStatus("DST#SVTX#SvtxVertexMap*", 1); T->SetBranchStatus("DST#EventHeader*", 1); vm = nullptr; eh = nullptr;
  T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &vm); T->SetBranchAddress("DST#EventHeader", &eh); return true; }
static std::map<int, std::vector<V>> bycross(SvtxVertexMap* vm) { std::map<int, std::vector<V>> m; if (!vm) return m; for (auto& [k, v] : *vm) if (v) m[v->get_beam_crossing()].push_back({v->get_z(), (int) v->size_tracks()}); return m; }
void dvtxsplit(int mode, const char* lst) {
  std::ifstream in(lst); std::string l;
  if (mode == 0) { while (std::getline(in, l)) { int run, seg; if (sscanf(l.c_str(), "%d %d", &run, &seg) != 2) continue; TFile* F; TTree* T; SvtxVertexMap* vm; EventHeader* eh; if (!openseg(run, seg, F, T, vm, eh)) continue;
      long ev = 0, nvx = 0, nvx1 = 0, nm[ND] = {0}; long h[101] = {0}, h2[101] = {0};
      for (Long64_t i = 0; i < T->GetEntries(); i++) { T->GetEntry(i); ev++; auto M = bycross(vm);
        for (auto& [bc, vs] : M) { if (bc < 1 || bc > 359) continue;
          for (auto& v : vs) if (v.nt >= 2 && fabs(v.z) < 10) { nvx++; if (vs.size() == 1) nvx1++; }
          for (size_t a = 0; a < vs.size(); a++) for (size_t b = a + 1; b < vs.size(); b++) { const int k = std::min(100, (int) (fabs(vs[a].z - vs[b].z) / 0.1)); h[k]++; if (vs[a].nt >= 2 && vs[b].nt >= 2) h2[k]++; }
          const V* top = &vs[0]; for (auto& v : vs) if (v.nt > top->nt) top = &v; if (top->nt < 2 || fabs(top->z) >= 10) continue;
          for (int d = 0; d < ND; d++) if (nclus(vs, DD[d]) == 1) nm[d]++; } }
      printf("DVS %d %d %ld %ld %ld |", run, seg, ev, nvx, nvx1); for (int d = 0; d < ND; d++) printf(" %ld", nm[d]); printf("\n");
      printf("DZH %d %d", run, seg); for (int k = 0; k <= 100; k++) printf(" %ld", h[k]); printf("\n"); printf("DZH2 %d %d", run, seg); for (int k = 0; k <= 100; k++) printf(" %ld", h2[k]); printf("\n");
      fflush(stdout); F->Close(); } return; }
  std::map<std::pair<int, int>, std::vector<std::string>> bs; while (std::getline(in, l)) { std::istringstream ss(l); int run; double evt; if (!(ss >> run >> evt)) continue; bs[{run, (int) (evt / 1000)}].push_back(l); }
  for (auto& [rs, ls] : bs) { TFile* F; TTree* T; SvtxVertexMap* vm; EventHeader* eh; if (!openseg(rs.first, rs.second, F, T, vm, eh)) { for (auto& x : ls) printf("DVC NOSEG %s\n", x.c_str()); continue; }
    std::map<long, Long64_t> idx; TBranch* be = T->GetBranch("DST#EventHeader"); for (Long64_t i = 0; i < T->GetEntries(); i++) { be->GetEntry(i); if (eh) idx[eh->get_EvtSequence()] = i; }
    for (auto& x : ls) { std::istringstream ss(x); int run, xing, npv; double evt, pvz, m; ss >> run >> evt >> xing >> pvz >> npv >> m; if (!idx.count((long) evt)) { printf("DVC NOEVT %s\n", x.c_str()); continue; }
      T->GetEntry(idx[(long) evt]); auto M = bycross(vm); auto& vs = M[xing]; double dzmin = 99; int nto = -1; for (auto& v : vs) { const double dz = fabs(v.z - pvz); if (dz > 1e-3 && dz < dzmin) { dzmin = dz; nto = v.nt; } }
      printf("DVC %s | %d %.3f %d |", x.c_str(), (int) vs.size(), dzmin, nto); for (int d = 0; d < ND; d++) printf(" %d", vs.empty() ? -1 : (int) (nclus(vs, DD[d]) == 1)); printf("\n"); }
    fflush(stdout); F->Close(); } }
