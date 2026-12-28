// [emb-hf] copy of ana591_p007/code/py/vtxdumppy.C of the heavy-flavour chain (md5 25b2d4d7ead8), formatted; code unchanged.
// [hf-p007 pyD] vtxdumppy.C (2026-12-25): targets for embedding one PYTHIA collision per data event as an EXTRA collision, in DST_COMBINED event
// order, same columns as vtxdump2.C (index seq x y z col6 ok):
//   out0: no crossing-0 target (ok = 0 for every event)
//   outx: position (x, y, z) of a random data vertex of the segment (pool of all vertices in crossings 1..359 with >= 6 tracks, any event) and
//         a crossing col6 drawn uniformly in 1..359 among filled bunches, independent of the data vertices of the event; seed fixed per event.
// Filled bunches: histogram of (GL1 bunch number +- vertex crossing) mod 120 over the data vertices of the segment; the sign whose histogram
// has more bins below 10% of the median is used and those bins are excluded; with fewer than 3 such bins every crossing is allowed.
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libffarawobjects.so)
#include <ffarawobjects/Gl1Packet.h>
#include <ffaobjects/EventHeader.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <TFile.h>
#include <TTree.h>
#include <TRandom3.h>
#include <algorithm>
#include <array>
#include <map>
#include <vector>
void vtxdumppy(const char* fcomb, const char* ftrk, const char* out0, const char* outx)
{
  std::vector<std::pair<int, int>> evs;
  std::map<int, int> bmap;
  int nb = 0;
  {
    TFile* c = TFile::Open(fcomb);
    TTree* C = (TTree*) c->Get("T");
    TObject *oh = nullptr, *og = nullptr;
    C->SetBranchStatus("*", 0);
    C->SetBranchStatus("DST#EventHeader*", 1);
    C->SetBranchStatus("DST#GL1#GL1RAWHIT*", 1);
    C->SetBranchAddress("DST#EventHeader", &oh);
    C->SetBranchAddress("DST#GL1#GL1RAWHIT", &og);
    for (Long64_t i = 0; i < C->GetEntries(); i++)
    {
      C->GetEntry(i);
      const int seq = ((EventHeader*) oh)->get_EvtSequence();
      int b = -1;
      auto* gp = dynamic_cast<Gl1Packet*>(og);
      if (gp)
      {
        const uint64_t x = gp->getBunchNumber();
        if (x < 120) b = (int) x;
      }
      if (b >= 0) nb++;
      evs.push_back({seq, b});
      bmap[seq] = b;
    }
    c->Close();
  }
  std::vector<std::array<double, 3>> pool;
  long hp[120] = {0}, hm[120] = {0}, nv2 = 0;
  int nevt = 0;
  {
    TFile* t = TFile::Open(ftrk);
    TTree* T = (TTree*) t->Get("T");
    TObject *ov = nullptr, *oh = nullptr;
    T->SetBranchStatus("*", 0);
    T->SetBranchStatus("DST#SVTX#SvtxVertexMap*", 1);
    T->SetBranchStatus("DST#EventHeader*", 1);
    T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &ov);
    T->SetBranchAddress("DST#EventHeader", &oh);
    for (Long64_t i = 0; i < T->GetEntries(); i++)
    {
      T->GetEntry(i);
      const int seq = ((EventHeader*) oh)->get_EvtSequence();
      auto ib = bmap.find(seq);
      const int b = ib == bmap.end() ? -1 : ib->second;
      nevt++;
      for (auto& [k, v] : *(SvtxVertexMap*) ov)
      {
        const int bc = v->get_beam_crossing();
        if (bc < 1 || bc > 359 || v->size_tracks() < 2) continue;
        nv2++;
        if (v->size_tracks() >= 6) pool.push_back({v->get_x(), v->get_y(), v->get_z()});
        if (b >= 0)
        {
          hp[(b + bc) % 120]++;
          hm[((b - bc) % 120 + 120) % 120]++;
        }
      }
    }
    t->Close();
  }
  auto nlow = [](const long* h, bool* low)
  {
    std::vector<long> s(h, h + 120);
    std::sort(s.begin(), s.end());
    const double med = 0.5 * (s[59] + s[60]);
    int n = 0;
    for (int b = 0; b < 120; b++)
    {
      low[b] = med > 0 && h[b] < 0.1 * med;
      n += low[b];
    }
    return n;
  };
  bool lp[120], lm[120];
  const int np = nlow(hp, lp), nm = nlow(hm, lm);
  const int sign = (std::max(np, nm) < 3) ? 0 : (np >= nm ? 1 : -1);
  const bool* low = sign > 0 ? lp : lm;
  const long* hh = sign > 0 ? hp : hm;
  long inlow = 0, tot = 0;
  std::string ls;
  if (sign)
    for (int b = 0; b < 120; b++)
    {
      tot += hh[b];
      if (low[b])
      {
        inlow += hh[b];
        ls += " " + std::to_string(b);
      }
    }
  FILE* f0 = fopen(out0, "w");
  FILE* fx = fopen(outx, "w");
  int mx = 0;
  long ntry = 0;
  const int n = evs.size();
  for (int i = 0; i < n; i++)
  {
    const int seq = evs[i].first, b = evs[i].second;
    fprintf(f0, "%d %d -0.068 0.134 -999 0 0\n", i, seq);
    if (pool.empty())
    {
      fprintf(fx, "%d %d -0.068 0.134 -999 0 0\n", i, seq);
      continue;
    }
    TRandom3 r(104729 + seq);
    const auto& p = pool[r.Integer(pool.size())];
    int c = 1 + r.Integer(359);
    if (sign && b >= 0)
      for (int k = 0; k < 1000 && low[sign > 0 ? (b + c) % 120 : ((b - c) % 120 + 120) % 120]; k++)
      {
        c = 1 + r.Integer(359);
        ntry++;
      }
    fprintf(fx, "%d %d %.4f %.4f %.4f %d 1\n", i, seq, p[0], p[1], p[2], c);
    mx++;
  }
  fclose(f0);
  fclose(fx);
  printf(
      "VTXDUMPPY combined events %d (GL1 bunch known %d) | track-DST events %d, pool of data vertices with >= 6 tracks %zu (%.2f per event; >= 2 tracks %ld) | bunch pattern sign %d: bins below 10%% of the median %d (+) %d (-), excluded bunches%s, data vertices in them %ld of %ld | targets %d (redrawn crossings %ld), no crossing-0 target\n",
      n, nb, nevt, pool.size(), nevt ? double(pool.size()) / nevt : 0., nv2, sign, np, nm,
      ls.empty() ? " none" : ls.c_str(), inlow, tot, mx, ntry);
}
