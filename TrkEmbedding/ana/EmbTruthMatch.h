// [emb-truthC] Candidate truth matching by clusters for the V0 and charm macros (EMBTRUTH): reads the truth file of a chunk
// (reco/EmbTruth.h: ptruth = primaries, struth = secondaries with clusters; ana/trkassign.C: tassign = truth particle of
// every fitted track). Plain ROOT, no sPHENIX classes (usable in ACLiC-compiled macros).
//   find(seq, src, pid, px, py, pz): G4 track id of the generated particle with this pid and momentum (relative difference
//     < 1%; primaries first, then secondaries); 0 if none
//   track(seq, track_id): (src, trkid, n, tot) of a fitted track; maj() = more than half of its clusters from that particle
// A candidate is matched by clusters when every daughter track is a majority track of a different daughter of the same
// generated decay (see effemb3t.C, effD2.C, effKs.C).
#ifndef EMBTRUTHMATCH_H
#define EMBTRUTHMATCH_H
#include <TFile.h>
#include <TTree.h>
#include <cmath>
#include <map>
#include <vector>
struct EmbTruthMatch
{
  struct P { int src, trkid, pid; float px, py, pz; };
  struct A { int src = -1, trkid = 0, n = 0, tot = 0; bool maj() const { return n > 0 && 2 * n > tot; } };
  bool ok = false;
  std::map<int, std::vector<P>> prim, sec;    // seq -> particles
  std::map<int, std::map<unsigned, A>> trk;   // seq -> track_id -> truth
  long ntassign = 0;
  bool load(const char* f)
  {
    if (!f || !f[0]) return false;
    TFile* tf = TFile::Open(f);
    if (!tf || tf->IsZombie()) return false;
    TTree* tp = (TTree*) tf->Get("ptruth");
    TTree* ts = (TTree*) tf->Get("struth");
    TTree* ta = (TTree*) tf->Get("tassign");
    if (!tp || !ta)
    {
      tf->Close();
      return false;
    }
    int sq, sr, id, pd;
    float px, py, pz;
    for (TTree* t : {tp, ts})
    {
      if (!t) continue;
      t->SetBranchAddress("seq", &sq);
      t->SetBranchAddress("src", &sr);
      t->SetBranchAddress("trkid", &id);
      t->SetBranchAddress("pid", &pd);
      t->SetBranchAddress("px", &px);
      t->SetBranchAddress("py", &py);
      t->SetBranchAddress("pz", &pz);
      for (Long64_t i = 0; i < t->GetEntries(); i++)
      {
        t->GetEntry(i);
        (t == tp ? prim : sec)[sq].push_back({sr, id, pd, px, py, pz});
      }
    }
    unsigned tid;
    int n, tot;
    ta->SetBranchAddress("seq", &sq);
    ta->SetBranchAddress("track_id", &tid);
    ta->SetBranchAddress("src", &sr);
    ta->SetBranchAddress("trkid", &id);
    ta->SetBranchAddress("n", &n);
    ta->SetBranchAddress("tot", &tot);
    for (Long64_t i = 0; i < ta->GetEntries(); i++)
    {
      ta->GetEntry(i);
      A a;
      a.src = sr;
      a.trkid = id;
      a.n = n;
      a.tot = tot;
      trk[sq][tid] = a;
      ntassign++;
    }
    tf->Close();
    ok = true;
    return true;
  }
  int find(int seq, int src, int pid, double px, double py, double pz) const
  {
    const double p = std::sqrt(px * px + py * py + pz * pz);
    if (p <= 0) return 0;
    for (const auto* m : {&prim, &sec})
    {
      auto e = m->find(seq);
      if (e == m->end()) continue;
      int best = 0;
      double bd = 0.01;
      for (const auto& u : e->second)
      {
        if (u.src != src || u.pid != pid) continue;
        const double d = std::sqrt(std::pow(u.px - px, 2) + std::pow(u.py - py, 2) + std::pow(u.pz - pz, 2)) / p;
        if (d < bd)
        {
          bd = d;
          best = u.trkid;
        }
      }
      if (best) return best;
    }
    return 0;
  }
  A track(int seq, unsigned tid) const
  {
    auto e = trk.find(seq);
    if (e == trk.end()) return A();
    auto t = e->second.find(tid);
    return t == e->second.end() ? A() : t->second;
  }
  // daughters (src, trkid) of one generated decay vs the candidate's track ids: true when every track is a majority track of
  // a different daughter
  bool match(int seq, int src, const std::vector<int>& dtrk, const std::vector<unsigned>& tids) const
  {
    if (dtrk.empty() || dtrk.size() != tids.size()) return false;
    std::vector<bool> used(dtrk.size(), false);
    for (unsigned t : tids)
    {
      const A a = track(seq, t);
      if (!a.maj() || a.src != src) return false;
      bool f = false;
      for (size_t k = 0; k < dtrk.size(); k++)
        if (!used[k] && dtrk[k] != 0 && dtrk[k] == a.trkid)
        {
          used[k] = f = true;
          break;
        }
      if (!f) return false;
    }
    return true;
  }
};
#endif
