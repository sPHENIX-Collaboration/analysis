// [emb-truthC] EMBTRUTH: the truth particle of every fitted track, by clusters (the particle with most clusters on the track's
// silicon and TPC seeds, from the ctruth table of reco/EmbTruth.h). Adds the tree "tassign" to the truth file:
//   tassign: one entry per fitted track with at least one cluster of an embedded particle: seq, track_id (SvtxTrackMap key =
//            KFParticle track_N_track_ID), src, trkid (G4 track id; > 0 primary, < 0 secondary), n (its clusters on the
//            track), tot (clusters of the track)
// Read by ana/EmbTruthMatch.h (V0 and charm candidate matching by clusters). Prints a TASSIGN line.
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libtrack_io.so)
#include <ffaobjects/EventHeader.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
TrackSeed* tseed(SvtxTrack* t, TrackSeedContainer* c, bool tpc)
{
  if (TrackSeed* s = tpc ? t->get_tpc_seed() : t->get_silicon_seed()) return s;
  const unsigned id = tpc ? t->get_tpc_seed_id() : t->get_silicon_seed_id();
  return c && id < c->size() ? c->get(id) : nullptr;
}
void trkassign(const char* embf, const char* truf)
{
  std::map<int, std::map<ULong64_t, std::vector<std::pair<int, int>>>> c2p;  // seq -> cluster -> (src, trkid)
  {
    TFile* tf = TFile::Open(truf);
    TTree* tc = tf ? (TTree*) tf->Get("ctruth") : nullptr;
    if (!tc) { printf("TASSIGN cannot read ctruth in %s\n", truf); return; }
    int sq, sr, id;
    ULong64_t ck;
    tc->SetBranchAddress("seq", &sq);
    tc->SetBranchAddress("src", &sr);
    tc->SetBranchAddress("trkid", &id);
    tc->SetBranchAddress("ckey", &ck);
    for (Long64_t i = 0; i < tc->GetEntries(); i++)
    {
      tc->GetEntry(i);
      c2p[sq][ck].push_back({sr, id});
    }
    tf->Close();
  }
  TFile* F = TFile::Open(embf);
  TTree* T = F ? (TTree*) F->Get("T") : nullptr;
  if (!T) { printf("TASSIGN no tree in %s\n", embf); return; }
  TObject *ot = nullptr, *oh = nullptr, *osi = nullptr, *otp = nullptr;
  T->SetBranchStatus("*", 0);
  for (const char* b : {"DST#EventHeader", "DST#SVTX#SvtxTrackMap", "DST#SVTX#SiliconTrackSeedContainer", "DST#SVTX#TpcTrackSeedContainer"}) T->SetBranchStatus(Form("%s*", b), 1);
  T->SetBranchAddress("DST#EventHeader", &oh);
  T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot);
  T->SetBranchAddress("DST#SVTX#SiliconTrackSeedContainer", &osi);
  T->SetBranchAddress("DST#SVTX#TpcTrackSeedContainer", &otp);
  struct A { int seq; unsigned tid; int src, trkid, n, tot; };
  std::vector<A> out;
  long ntrk = 0, nmaj = 0;
  for (Long64_t ie = 0; ie < T->GetEntries(); ie++)
  {
    T->GetEntry(ie);
    if (!oh || !ot) continue;
    const int seq = ((EventHeader*) oh)->get_EvtSequence();
    auto ce = c2p.find(seq);
    if (ce == c2p.end()) continue;
    for (auto& [k, t] : *(SvtxTrackMap*) ot)
    {
      if (!t) continue;
      ntrk++;
      std::map<std::pair<int, int>, int> cnt;
      int tot = 0;
      for (TrackSeed* s : {tseed(t, (TrackSeedContainer*) osi, false), tseed(t, (TrackSeedContainer*) otp, true)})
        if (s)
          for (auto c = s->begin_cluster_keys(); c != s->end_cluster_keys(); ++c)
          {
            tot++;
            auto f = ce->second.find(*c);
            if (f != ce->second.end())
              for (auto& p : f->second) cnt[p]++;
          }
      if (cnt.empty()) continue;
      auto best = cnt.begin();
      for (auto it = cnt.begin(); it != cnt.end(); ++it)
        if (it->second > best->second) best = it;
      out.push_back({seq, k, best->first.first, best->first.second, best->second, tot});
      if (2 * best->second > tot) nmaj++;
    }
  }
  F->Close();
  TFile* tf = TFile::Open(truf, "UPDATE");
  TTree* ta = new TTree("tassign", "truth particle of the fitted tracks, by clusters");
  A a;
  ta->Branch("seq", &a.seq);
  ta->Branch("track_id", &a.tid);
  ta->Branch("src", &a.src);
  ta->Branch("trkid", &a.trkid);
  ta->Branch("n", &a.n);
  ta->Branch("tot", &a.tot);
  for (auto& x : out) { a = x; ta->Fill(); }
  ta->Write("", TObject::kOverwrite);
  tf->Close();
  printf("TASSIGN %s: fitted tracks %ld | with a cluster of an embedded particle %zu | more than half of the clusters from one particle %ld\n", gSystem->BaseName(truf), ntrk, out.size(), nmaj);
}
