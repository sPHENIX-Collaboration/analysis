// [emb-2v] per-event targets for the two-V0 embedding, in DST_COMBINED event order (columns: index seq x y z col6 ok):
//   out0: crossing-0 vertex with most tracks (col6 = ntrk), as vtxdump.C, ONLY for events with GL1 scaled trigger bit
//     12 (MBD N&S>=1, |z|<10 cm)
//   outx: a RANDOM vertex (uniform) among the vertices of crossings 1..359 with >= 2 tracks (col6 = crossing), seed
//     fixed per event
//   EMBVTXMINTRK=N: a target vertex needs at least N tracks, in both crossing classes (default 2 = every vertex; the
//     count is that of the data vertex)
//         EMBVTXPICK=list (default): entry floor(u*N) of the candidate list, u from the event number. Any vertex added
//           to or dropped from the list can change the pick.
//         EMBVTXPICK=score: every candidate gets a pseudo-random score from (event number, crossing, z in 1 cm bins)
//                           and the highest score wins (equal scores: more tracks). Uniform as well, but the pick
//                           changes only if the winning vertex itself appears or disappears (e.g. another vertex
//                           finder).
//         EMBVTXPICK=weight: as score, but the score u of a vertex with n tracks becomes u^(1/n): the vertex is picked
//           with a probability proportional to its track count within the event.
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libffarawobjects.so)
#include <ffarawobjects/Gl1Packet.h>
void vtxdump2(const char* fcomb, const char* ftrk, const char* out0, const char* outx)
{
  std::map<int, std::array<double, 4>> v0, vx;
  int n0 = 0, nx = 0;
  double sumN = 0, sumNt = 0;
  const bool byscore = getenv("EMBVTXPICK") && std::string(getenv("EMBVTXPICK")) == "score";
  const bool byweight = getenv("EMBVTXPICK") && std::string(getenv("EMBVTXPICK")) == "weight";
  const int mintrk = getenv("EMBVTXMINTRK") ? std::max(2, atoi(getenv("EMBVTXMINTRK"))) : 2;
  auto score = [](int seq, int bc, double z)
  {
    ULong64_t h = (ULong64_t) seq * 1000003ULL + (ULong64_t) bc * 7919ULL +
                  (ULong64_t) (Long64_t) floor(z + 1000.);  // splitmix64 finaliser
    h ^= h >> 30;
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return (double) (h >> 11) / 9007199254740992.;
  };
  {
    TFile* t = TFile::Open(ftrk);
    TTree* T = (TTree*) t->Get("T");
    TObject *ov = nullptr, *oh = nullptr;
    T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &ov);
    T->SetBranchAddress("DST#EventHeader", &oh);
    for (Long64_t i = 0; i < T->GetEntries(); i++)
    {
      T->GetEntry(i);
      int seq = ((EventHeader*) oh)->get_EvtSequence();
      SvtxVertex* best = nullptr;
      std::vector<SvtxVertex*> cand;
      for (auto& [k, v] : *(SvtxVertexMap*) ov)
      {
        int bc = v->get_beam_crossing();
        if (bc == 0)
        {
          if (!best || v->size_tracks() > best->size_tracks()) best = v;
        }
        else if (bc >= 1 && bc <= 359 && (int) v->size_tracks() >= mintrk)
          cand.push_back(v);
      }
      if (best && (int) best->size_tracks() >= mintrk)
      {
        v0[seq] = {best->get_x(), best->get_y(), best->get_z(), (double) best->size_tracks()};
        n0++;
      }
      if (!cand.empty())
      {
        SvtxVertex* v = nullptr;
        if (byscore || byweight)
        {
          double bs = -1;
          for (auto* c : cand)
          {
            double s = score(seq, c->get_beam_crossing(), c->get_z());
            if (byweight) s = std::pow(s, 1. / c->size_tracks());  // probability proportional to the track count
            if (s > bs || (s == bs && c->size_tracks() > v->size_tracks()))
            {
              bs = s;
              v = c;
            }
          }
        }
        else
        {
          TRandom3 r(7919 + seq);
          v = cand[r.Integer(cand.size())];
        }
        vx[seq] = {v->get_x(), v->get_y(), v->get_z(), (double) v->get_beam_crossing()};
        nx++;
        sumN += cand.size();
        sumNt += v->size_tracks();
      }
    }
    t->Close();
  }
  TFile* c = TFile::Open(fcomb);
  TTree* C = (TTree*) c->Get("T");
  TObject* oh = nullptr;
  TObject* og = nullptr;
  C->SetBranchAddress("DST#EventHeader", &oh);
  C->SetBranchAddress("DST#GL1#GL1RAWHIT", &og);
  int nb12 = 0, nogl1 = 0;
  const int tbit =
      getenv("EMBTRIGBIT")
          ? atoi(getenv("EMBTRIGBIT"))
          : 12;  // crossing-0 trigger: GL1 scaled bit (12 = MBD N&S>=1, |z|<10 cm, same index in run3pp and run3oo)
  FILE* f0 = fopen(out0, "w");
  FILE* fx = fopen(outx, "w");
  int m0 = 0, mx = 0, n = C->GetEntries();
  for (int i = 0; i < n; i++)
  {
    C->GetEntry(i);
    int seq = ((EventHeader*) oh)->get_EvtSequence();
    auto* gp = dynamic_cast<Gl1Packet*>(og);
    bool b12 = false;
    if (gp)
      b12 = (((ULong64_t) gp->lValue(0, "ScaledVector")) >> tbit) & 1;
    else
      nogl1++;
    if (b12) nb12++;
    auto a = v0.find(seq);
    if (a != v0.end() && b12)
    {
      fprintf(f0, "%d %d %.4f %.4f %.4f %d 1\n", i, seq, a->second[0], a->second[1], a->second[2], (int) a->second[3]);
      m0++;
    }
    else
      fprintf(f0, "%d %d -0.068 0.134 -999 0 0\n", i, seq);
    auto b = vx.find(seq);
    if (b != vx.end())
    {
      fprintf(fx, "%d %d %.4f %.4f %.4f %d 1\n", i, seq, b->second[0], b->second[1], b->second[2], (int) b->second[3]);
      mx++;
    }
    else
      fprintf(fx, "%d %d -0.068 0.134 -999 0 0\n", i, seq);
  }
  fclose(f0);
  fclose(fx);
  printf(
      "VTXDUMP2 combined events %d | scaled bit %d: %d (no GL1 packet %d) | crossing-0 target (vertex and bit 12) %d | crossing-1..359 target %d (mean candidates per event %.2f, mean tracks of the chosen vertex %.2f, pick by %s, targets with >= %d tracks)\n",
      n, tbit, nb12, nogl1, m0, mx, nx ? sumN / nx : 0., nx ? sumNt / nx : 0.,
      byweight  ? "score weighted by the track count"
      : byscore ? "score"
                : "list position",
      mintrk);
}
