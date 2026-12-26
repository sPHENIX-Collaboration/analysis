// exact comparison of the SvtxTrackMap of two embedding outputs (same chunk, same seed): events and tracks identical in
//   (pT, eta, phi, crossing)
R__LOAD_LIBRARY(libg4dst.so)
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <ffaobjects/EventHeader.h>
std::map<int, std::vector<std::array<long, 4>>> rd(const char* f)
{
  std::map<int, std::vector<std::array<long, 4>>> m;
  TFile* F = TFile::Open(f);
  TTree* T = (TTree*) F->Get("T");
  TObject *ot = nullptr, *oh = nullptr;
  T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot);
  T->SetBranchAddress("DST#EventHeader", &oh);
  for (Long64_t i = 0; i < T->GetEntries(); i++)
  {
    T->GetEntry(i);
    auto& v = m[((EventHeader*) oh)->get_EvtSequence()];
    for (auto& [k, t] : *(SvtxTrackMap*) ot)
      v.push_back({std::lround(t->get_pt() * 1e5), std::lround(t->get_eta() * 1e5), std::lround(t->get_phi() * 1e5),
                   (long) t->get_crossing()});
    std::sort(v.begin(), v.end());
  }
  return m;
}
void trkcmp(const char* a, const char* b)
{
  auto A = rd(a), B = rd(b);
  int ne = 0, same = 0;
  long na = 0, nb = 0, nc = 0;
  for (auto& [s, v] : A)
  {
    if (!B.count(s)) continue;
    ne++;
    auto& w = B[s];
    na += v.size();
    nb += w.size();
    same += (v == w);
    std::vector<std::array<long, 4>> c;
    std::set_intersection(v.begin(), v.end(), w.begin(), w.end(), std::back_inserter(c));
    nc += c.size();
  }
  printf("TRKCMP events common %d identical %d (%.3f) | tracks A %ld B %ld common %ld (%.3f of A)\n", ne, same,
         ne ? double(same) / ne : 0., na, nb, nc, na ? double(nc) / na : 0.);
}
