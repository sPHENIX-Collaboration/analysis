// SiSeedCount.h - nsiseeds study: silicon-seed multiplicity helpers (header only), shared by NSiSeedTable and the
// patched ResonanceGeometricAcceptance copy, so that the event value is computed identically everywhere.
//
// Definitions (see $T/nsiseeds/README.txt):
//  V1 "nSiSeedMultiplicity" = KFParticle_Tools::getNchargedSiSeedMultiplicity (coresoftware 11043c58 / new.3 / new.20):
//       seeds of SiliconTrackSeedContainer with get_crossing() == crossing of the V0 (track_1) AND >=1 MVTX AND >=1 INTT cluster.
//  V2 "vertex-associated" (multiplicity-code-like, ChargedHadronMultiplicity-SmallSystem counts the silicon seeds attached by
//       PHSimpleVertexFinder to the single vertex of the crossing): V1 seeds whose helix passes the vertex within
//       |DCA_xy| < dxy_cut and |dz| < dz_cut (dxy: circle distance; dz: Z0 + slope*(V.u) - z_V, u = seed direction).
#ifndef NSISEEDS_SISEEDCOUNT_H
#define NSISEEDS_SISEEDCOUNT_H

#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <vector>

namespace nss
{
  struct SeedInfo
  {
    int crossing = 0;
    int nm = 0, ni = 0;
    float X0 = 0, Y0 = 0, R = 0, Z0 = 0, slope = 0, phi = 0, pt = 0, eta = 0;
    bool circle = false;
  };

  inline std::vector<SeedInfo> load_seeds(TrackSeedContainer* c)
  {
    std::vector<SeedInfo> v;
    if (!c) return v;
    v.reserve(c->size());
    for (unsigned int i = 0; i < c->size(); ++i)
    {
      TrackSeed* s = c->get(i);
      SeedInfo x;
      if (!s) { x.crossing = -99999; v.push_back(x); continue; }  // keep index alignment with the container
      x.crossing = s->get_crossing();
      for (auto it = s->begin_cluster_keys(); it != s->end_cluster_keys(); ++it)
      {
        const auto id = TrkrDefs::getTrkrId(*it);
        if (id == TrkrDefs::TrkrId::mvtxId) x.nm++;
        else if (id == TrkrDefs::TrkrId::inttId) x.ni++;
      }
      const float q = s->get_qOverR();
      x.circle = std::isfinite(q) && q != 0;
      x.R = x.circle ? std::fabs(1.f / q) : 0.f;
      x.X0 = s->get_X0(); x.Y0 = s->get_Y0(); x.Z0 = s->get_Z0(); x.slope = s->get_slope();
      x.phi = s->get_phi(); x.pt = s->get_pt(); x.eta = s->get_eta();
      v.push_back(x);
    }
    return v;
  }

  // V1: exactly the KFParticle_Tools::getNchargedSiSeedMultiplicity selection
  inline bool is_v1(const SeedInfo& s, int crossing) { return s.crossing == crossing && s.nm >= 1 && s.ni >= 1; }

  inline int count_v1(const std::vector<SeedInfo>& v, int crossing)
  {
    int n = 0;
    for (const auto& s : v) if (is_v1(s, crossing)) n++;
    return n;
  }

  // transverse (circle) distance and longitudinal distance of a seed to a point
  inline void seed_vtx_dist(const SeedInfo& s, double xv, double yv, double zv, double& dxy, double& dz)
  {
    dxy = s.circle ? std::fabs(std::hypot(xv - s.X0, yv - s.Y0) - s.R) : 1e9;
    const double zs = s.Z0 + s.slope * (xv * std::cos(s.phi) + yv * std::sin(s.phi));
    dz = zs - zv;
  }

  inline bool is_assoc(const SeedInfo& s, double xv, double yv, double zv, double dxycut, double dzcut)
  {
    double dxy, dz;
    seed_vtx_dist(s, xv, yv, zv, dxy, dz);
    return dxy < dxycut && std::fabs(dz) < dzcut;
  }

  inline int count_v2(const std::vector<SeedInfo>& v, int crossing, double xv, double yv, double zv, double dxycut, double dzcut,
                      int minmvtx = 1)
  {
    int n = 0;
    for (const auto& s : v)
      if (is_v1(s, crossing) && s.nm >= minmvtx && is_assoc(s, xv, yv, zv, dxycut, dzcut)) n++;
    return n;
  }

  // track -> index of its silicon seed in SiliconTrackSeedContainer (data SvtxTrack_v5: stored id; MC SvtxTrack_v4: seed copy,
  // matched by the cluster-key list, as in study_seeds/SeedDump)
  using KeyLookup = std::map<std::vector<TrkrDefs::cluskey>, int>;
  inline std::vector<TrkrDefs::cluskey> seed_keys(TrackSeed* s)
  {
    std::vector<TrkrDefs::cluskey> v;
    for (auto it = s->begin_cluster_keys(); it != s->end_cluster_keys(); ++it) v.push_back(*it);
    return v;
  }
  inline KeyLookup build_lookup(TrackSeedContainer* c)
  {
    KeyLookup m;
    if (!c) return m;
    for (unsigned int i = 0; i < c->size(); i++)
      if (TrackSeed* s = c->get(i)) m[seed_keys(s)] = i;
    return m;
  }
  inline int seed_index(SvtxTrack* t, TrackSeedContainer* c, const KeyLookup& lk)
  {
    if (!t || !c) return -1;
    const unsigned short sid = t->get_silicon_seed_id();
    if (sid != std::numeric_limits<unsigned short>::max() && sid < c->size()) return sid;
    TrackSeed* ss = t->get_silicon_seed();
    if (!ss) return -1;
    auto f = lk.find(seed_keys(ss));
    return f == lk.end() ? -1 : f->second;
  }

  // nominal V2 cuts (chosen from the data/MC dxy, dz distributions, README section 2)
  constexpr double kDxyNom = 0.10;  // cm
  constexpr double kDzNom = 0.30;   // cm

  // ---------------------------------------------------------------- nsiseeds2 additions
  // Duplicate-seed grouping (nsiseeds2 study (c), $T/nsiseeds2/README.txt): two vertex-associated nominal V2 seeds are the
  // same particle if they share >= kDupShared cluster keys; groups = connected components (union-find). In MC this gives
  // 1.002 groups per matched particle and 0.12% of groups with two particles; data seeds come in MVTX-strobe duplicates.
  constexpr int kDupShared = 3;
  inline std::vector<std::vector<TrkrDefs::cluskey>> load_keys(TrackSeedContainer* c)
  {
    std::vector<std::vector<TrkrDefs::cluskey>> v;
    if (!c) return v;
    v.resize(c->size());
    for (unsigned int i = 0; i < c->size(); ++i)
      if (TrackSeed* s = c->get(i)) { v[i] = seed_keys(s); std::sort(v[i].begin(), v[i].end()); }
    return v;
  }
  inline int n_shared(const std::vector<TrkrDefs::cluskey>& a, const std::vector<TrkrDefs::cluskey>& b)
  {
    int n = 0;
    auto i = a.begin(), j = b.begin();
    while (i != a.end() && j != b.end()) { if (*i < *j) ++i; else if (*j < *i) ++j; else { ++n; ++i; ++j; } }
    return n;
  }
  struct VtxAssoc
  {
    int n_t = 0, n_m = 0, n_l = 0, n_dd = 0;
    std::vector<int> atrk_t, atrk_m, atrk_l;  // track ids whose silicon seed is a tight / nominal / loose V2 seed
    std::vector<int> agrp;                    // duplicate-group id of each atrk_m entry
    int n_dd_t = 0, n_dd_l = 0;               // [nsiseeds3] duplicate-grouped tight / loose counts
    std::vector<int> agrp_t, agrp_l;          // [nsiseeds3] duplicate-group id of each atrk_t / atrk_l entry
  };
  // trkseed: (track id, seed index) of all tracks with a silicon seed
  inline VtxAssoc vertex_assoc(const std::vector<SeedInfo>& seeds, const std::vector<std::vector<TrkrDefs::cluskey>>& keys,
                               const std::vector<std::pair<int, int>>& trkseed, int cr, double x, double y, double z)
  {
    VtxAssoc a;
    std::vector<int> nomidx, tidx, lidx;
    std::vector<int> cls(seeds.size(), 0);  // bit0 tight, bit1 nominal, bit2 loose
    for (unsigned int i = 0; i < seeds.size(); i++)
    {
      const auto& s = seeds[i];
      if (!is_v1(s, cr)) continue;
      double dxy, dz;
      seed_vtx_dist(s, x, y, z, dxy, dz);
      if (dxy < 0.05 && std::fabs(dz) < 0.15) { a.n_t++; cls[i] |= 1; tidx.push_back(i); }
      if (dxy < kDxyNom && std::fabs(dz) < kDzNom) { a.n_m++; cls[i] |= 2; nomidx.push_back(i); }
      if (dxy < 0.2 && std::fabs(dz) < 0.6) { a.n_l++; cls[i] |= 4; lidx.push_back(i); }
    }
    // union-find over the nominal seeds
    std::vector<int> par(nomidx.size());
    for (unsigned int k = 0; k < par.size(); k++) par[k] = k;
    std::function<int(int)> fnd = [&](int k) { while (par[k] != k) { par[k] = par[par[k]]; k = par[k]; } return k; };
    for (unsigned int p = 0; p < nomidx.size(); p++)
      for (unsigned int q = p + 1; q < nomidx.size(); q++)
        if (n_shared(keys[nomidx[p]], keys[nomidx[q]]) >= kDupShared) { int ra = fnd(p), rb = fnd(q); if (ra != rb) par[rb] = ra; }
    std::map<int, int> grp_of_seed;
    for (unsigned int k = 0; k < nomidx.size(); k++) { const int r = fnd(k); grp_of_seed[nomidx[k]] = r; if (r == (int) k) a.n_dd++; }
    // [nsiseeds3] same grouping within the tight and the loose sets (groups formed inside each set)
    auto group = [&](const std::vector<int>& idx, int& ngrp) {
      std::vector<int> pr(idx.size());
      for (unsigned int k = 0; k < pr.size(); k++) pr[k] = k;
      std::function<int(int)> fd = [&](int k) { while (pr[k] != k) { pr[k] = pr[pr[k]]; k = pr[k]; } return k; };
      for (unsigned int p = 0; p < idx.size(); p++)
        for (unsigned int q = p + 1; q < idx.size(); q++)
          if (n_shared(keys[idx[p]], keys[idx[q]]) >= kDupShared) { int ra = fd(p), rb = fd(q); if (ra != rb) pr[rb] = ra; }
      std::map<int, int> g; ngrp = 0;
      for (unsigned int k = 0; k < idx.size(); k++) { const int r = fd(k); g[idx[k]] = r; if (r == (int) k) ngrp++; }
      return g; };
    const std::map<int, int> grp_t = group(tidx, a.n_dd_t), grp_l = group(lidx, a.n_dd_l);
    for (auto& [tid, si] : trkseed)
    {
      if (si < 0 || si >= (int) seeds.size()) continue;
      if (cls[si] & 1) { a.atrk_t.push_back(tid); a.agrp_t.push_back(grp_t.at(si)); }
      if (cls[si] & 2) { a.atrk_m.push_back(tid); a.agrp.push_back(grp_of_seed[si]); }
      if (cls[si] & 4) { a.atrk_l.push_back(tid); a.agrp_l.push_back(grp_l.at(si)); }
    }
    return a;
  }
  // number of daughters (track ids) in a list, and number of distinct duplicate groups they occupy
  inline int n_in(const std::vector<int>& l, const std::vector<int>& d)
  {
    int n = 0;
    for (int x : d) n += (std::find(l.begin(), l.end(), x) != l.end());
    return n;
  }
  inline int n_grp(const std::vector<int>& l, const std::vector<int>& g, const std::vector<int>& d)
  {
    std::vector<int> gs;
    for (int x : d)
    {
      auto f = std::find(l.begin(), l.end(), x);
      if (f != l.end()) { const int gg = g[f - l.begin()]; if (std::find(gs.begin(), gs.end(), gg) == gs.end()) gs.push_back(gg); }
    }
    return gs.size();
  }
}  // namespace nss

#endif
