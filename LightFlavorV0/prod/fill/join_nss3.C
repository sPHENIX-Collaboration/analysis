// join_nss3.C - nsiseeds3: entry-aligned friend tree "nss" for one KFParticle candidate file, from the NSiSeedTable (nsiseeds3
// build) output of the SAME segment. Join as join_nss2.C (data: eventNumber, crossing, PV z exact; MC: truth PV z, 1e-4 cm).
// NOMINAL (user decision 2026-11-26): duplicate-grouped (DD) count, daughter-excluded; 7 classes (0..6 = 70-100, 50-70, 30-50,
// 20-30, 10-20, 5-10, 0-5 % of events; 30-40 and 40-50 merged), each sample's OWN event percentiles (data <-> MC by percentile).
// Branches (per candidate):
//   nSiSeeds    NOMINAL: DD nominal-window count minus the daughters' distinct groups
//   nSiSeedsAll DD nominal count without daughter subtraction        ; nSiSeedsT / nSiSeedsL: DD tight / loose minus daughter groups
//   nSiSeedsV2  previous nominal (V2 seeds, no grouping) minus daughters ; nSiSeedsKFP / KFPx as before
//   nSiClass    nSiSeeds    vs thresholds "DD"   (NOMINAL)          nSiClassAll nSiSeedsAll vs "DD"  (all seeds: autocorrelation)
//   nSiClassT   nSiSeedsT   vs "DDT"  nSiClassL nSiSeedsL vs "DDL"  (association)
//   nSiClassV2  nSiSeedsV2  vs "nom"  (V2 vs DD)                    nSiClassDB  nSiSeeds vs DATA "DD" (data boundaries, info only)
//   nch05       MC: primary charged |eta|<0.5 of the event (-1 in data; V0-weighted <dN/deta> cross-check)
// classfile: lines "<variant> t1 .. t6" (variant nom|T|L|DD|DDT|DDL|DB), t_k = lowest count of class k; class -1 if unjoined.
// usage: root -l -b -q 'join_nss3.C("table.root","kfp.root","friend.root",isMC,"classes.txt")'
#include <TFile.h>
#include <TTree.h>
#include <map>
#include <tuple>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

namespace j3
{
  inline int nin(const std::vector<int>& l, int a, int b) { return (std::find(l.begin(), l.end(), a) != l.end()) + (std::find(l.begin(), l.end(), b) != l.end()); }
  inline int ngrp(const std::vector<int>& l, const std::vector<int>& g, int a, int b)
  {
    auto fa = std::find(l.begin(), l.end(), a), fb = std::find(l.begin(), l.end(), b);
    int ga = fa != l.end() ? g[fa - l.begin()] : -1, gb = fb != l.end() ? g[fb - l.begin()] : -1;
    return (ga >= 0) + (gb >= 0 && gb != ga);
  }
  inline int cls(int v, const std::vector<int>& t)
  {
    if (v < 0) return -1;
    int k = 0;
    for (int x : t) if (v >= x) k++;
    return k;
  }
}

void join_nss3(const char* tablefile, const char* kfpfile, const char* outfile, bool isMC, const char* classfile)
{
  std::map<std::string, std::vector<int>> TH;
  {
    std::ifstream in(classfile);
    std::string line;
    while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line); std::string k; is >> k; int x; std::vector<int> v; while (is >> x) v.push_back(x);
      TH[k] = v;
    }
    for (const char* k : {"nom", "DD", "DDT", "DDL", "DB"})
      if (TH[k].size() != 6) { printf("ERROR class file %s: variant %s has %zu thresholds\n", classfile, k, TH[k].size()); return; }
  }
  TFile ft(tablefile);
  TFile fk(kfpfile);
  TTree* tk = (TTree*) fk.Get("DecayTree");
  if (!tk) { printf("ERROR no DecayTree in %s\n", kfpfile); return; }
  struct V { int na_m, na_t, na_l, nv1, nvtxx, na_dd, na_ddt, na_ddl, nch05; std::vector<int> atrk, atrk_t, atrk_l, agrp, agrp_t, agrp_l; };
  std::map<std::tuple<int, int, unsigned int>, V> vmap;
  std::vector<std::pair<float, V>> zlist;
  if (!isMC)
  {
    TTree* tv = (TTree*) ft.Get("vtx");
    if (!tv || !tv->GetBranch("na_ddt")) { printf("ERROR no nsiseeds3 vtx tree in %s\n", tablefile); return; }
    int evt, cross, na_m, na_t, na_l, nv1, nvtxx, na_dd, na_ddt, na_ddl; float z;
    std::vector<int>*atrk = nullptr, *atrk_t = nullptr, *atrk_l = nullptr, *agrp = nullptr, *agrp_t = nullptr, *agrp_l = nullptr;
    tv->SetBranchAddress("evt", &evt); tv->SetBranchAddress("cross", &cross); tv->SetBranchAddress("z", &z);
    tv->SetBranchAddress("na_m", &na_m); tv->SetBranchAddress("na_t", &na_t); tv->SetBranchAddress("na_l", &na_l);
    tv->SetBranchAddress("nv1", &nv1); tv->SetBranchAddress("nvtxx", &nvtxx); tv->SetBranchAddress("atrk", &atrk);
    tv->SetBranchAddress("na_dd", &na_dd); tv->SetBranchAddress("atrk_t", &atrk_t); tv->SetBranchAddress("atrk_l", &atrk_l); tv->SetBranchAddress("agrp", &agrp);
    tv->SetBranchAddress("na_ddt", &na_ddt); tv->SetBranchAddress("na_ddl", &na_ddl); tv->SetBranchAddress("agrp_t", &agrp_t); tv->SetBranchAddress("agrp_l", &agrp_l);
    for (Long64_t i = 0; i < tv->GetEntries(); i++)
    {
      tv->GetEntry(i);
      unsigned int zb; std::memcpy(&zb, &z, 4);
      vmap[{evt, cross, zb}] = V{na_m, na_t, na_l, nv1, nvtxx, na_dd, na_ddt, na_ddl, -1, *atrk, *atrk_t, *atrk_l, *agrp, *agrp_t, *agrp_l};
    }
  }
  else
  {
    TTree* te = (TTree*) ft.Get("ev");
    if (!te || !te->GetBranch("tna_ddt")) { printf("ERROR no nsiseeds3 ev tree in %s\n", tablefile); return; }
    int na_m, na_t, na_l, nv1, na_dd, na_ddt, na_ddl, n05; float tz;
    std::vector<int>*atrk = nullptr, *atrk_t = nullptr, *atrk_l = nullptr, *agrp = nullptr, *agrp_t = nullptr, *agrp_l = nullptr;
    te->SetBranchAddress("tz", &tz); te->SetBranchAddress("tna_m", &na_m); te->SetBranchAddress("tna_t", &na_t);
    te->SetBranchAddress("tna_l", &na_l); te->SetBranchAddress("nv1_0", &nv1); te->SetBranchAddress("tatrk", &atrk);
    te->SetBranchAddress("tna_dd", &na_dd); te->SetBranchAddress("tatrk_t", &atrk_t); te->SetBranchAddress("tatrk_l", &atrk_l); te->SetBranchAddress("tagrp", &agrp);
    te->SetBranchAddress("tna_ddt", &na_ddt); te->SetBranchAddress("tna_ddl", &na_ddl); te->SetBranchAddress("tagrp_t", &agrp_t); te->SetBranchAddress("tagrp_l", &agrp_l); te->SetBranchAddress("nch05", &n05);
    for (Long64_t i = 0; i < te->GetEntries(); i++) { te->GetEntry(i); zlist.push_back({tz, V{na_m, na_t, na_l, nv1, 1, na_dd, na_ddt, na_ddl, n05, *atrk, *atrk_t, *atrk_l, *agrp, *agrp_t, *agrp_l}}); }
    std::sort(zlist.begin(), zlist.end(), [](auto& a, auto& b) { return a.first < b.first; });
  }
  int evn = 0, cr = 0, nsi = 0, id1 = 0, id2 = 0; unsigned int m1 = 0, m2 = 0, i1 = 0, i2 = 0; float pvz = 0, tz1 = 0;
  tk->SetBranchStatus("*", 0);
  for (const char* b : {"eventNumber", "track_1_bunch_crossing", "primary_vertex_z", "nSiSeedMultiplicity", "track_1_MVTX_nHits",
                        "track_2_MVTX_nHits", "track_1_INTT_nHits", "track_2_INTT_nHits", "track_1_track_ID", "track_2_track_ID",
                        "track_1_true_PV_z"})
    if (tk->GetBranch(b)) tk->SetBranchStatus(b, 1);
  tk->SetBranchAddress("eventNumber", &evn); tk->SetBranchAddress("track_1_bunch_crossing", &cr);
  tk->SetBranchAddress("primary_vertex_z", &pvz); tk->SetBranchAddress("nSiSeedMultiplicity", &nsi);
  tk->SetBranchAddress("track_1_MVTX_nHits", &m1); tk->SetBranchAddress("track_2_MVTX_nHits", &m2);
  tk->SetBranchAddress("track_1_INTT_nHits", &i1); tk->SetBranchAddress("track_2_INTT_nHits", &i2);
  tk->SetBranchAddress("track_1_track_ID", &id1); tk->SetBranchAddress("track_2_track_ID", &id2);
  if (isMC) tk->SetBranchAddress("track_1_true_PV_z", &tz1);
  TFile fo(outfile, "RECREATE");
  TTree* to = new TTree("nss", "nsiseeds3 friend (entry-aligned with DecayTree)");
  int o_n, o_all, o_kfp, o_kfpx, o_t, o_l, o_v2, o_nv, o_ok, o_nd, o_nch;
  int c_n, c_all, c_t, c_l, c_v2, c_db;
  to->Branch("nSiSeeds", &o_n); to->Branch("nSiSeedsAll", &o_all); to->Branch("nSiSeedsKFP", &o_kfp); to->Branch("nSiSeedsKFPx", &o_kfpx);
  to->Branch("nSiSeedsT", &o_t); to->Branch("nSiSeedsL", &o_l); to->Branch("nSiSeedsV2", &o_v2); to->Branch("nch05", &o_nch);
  to->Branch("nVtxInXing", &o_nv); to->Branch("nssJoined", &o_ok); to->Branch("nSiDaughtersAssoc", &o_nd);
  to->Branch("nSiClass", &c_n); to->Branch("nSiClassAll", &c_all); to->Branch("nSiClassT", &c_t); to->Branch("nSiClassL", &c_l);
  to->Branch("nSiClassV2", &c_v2); to->Branch("nSiClassDB", &c_db);
  long nj = 0, nn = 0, nv1eq = 0;
  for (Long64_t i = 0; i < tk->GetEntries(); i++)
  {
    tk->GetEntry(i);
    const V* v = nullptr;
    if (!isMC)
    {
      unsigned int zb; std::memcpy(&zb, &pvz, 4);
      auto f = vmap.find({evn, cr, zb});
      if (f != vmap.end()) v = &f->second;
    }
    else
    {
      auto it = std::lower_bound(zlist.begin(), zlist.end(), tz1 - 1e-4f, [](auto& a, float b) { return a.first < b; });
      double bd = 1e9;
      for (; it != zlist.end() && it->first <= tz1 + 1e-4f; ++it)
      {
        const double d = std::fabs(it->first - tz1) + (it->second.nv1 == nsi ? 0. : 1.);
        if (d < bd) { bd = d; v = &it->second; }
      }
    }
    o_kfp = nsi;
    o_kfpx = nsi - ((m1 >= 1 && i1 >= 1) ? 1 : 0) - ((m2 >= 1 && i2 >= 1) ? 1 : 0);
    if (v)
    {
      o_ok = 1; nj++;
      o_nd = j3::nin(v->atrk, id1, id2);
      o_v2 = v->na_m - o_nd;
      o_all = v->na_dd; o_n = v->na_dd - j3::ngrp(v->atrk, v->agrp, id1, id2);
      o_t = v->na_ddt - j3::ngrp(v->atrk_t, v->agrp_t, id1, id2);
      o_l = v->na_ddl - j3::ngrp(v->atrk_l, v->agrp_l, id1, id2);
      o_nch = v->nch05;
      o_nv = v->nvtxx;
      if (v->nv1 == nsi) nv1eq++;
    }
    else { o_ok = 0; nn++; o_nd = -1; o_all = o_n = o_t = o_l = o_v2 = -1; o_nv = -1; o_nch = -1; }
    c_n = j3::cls(o_n, TH["DD"]); c_all = j3::cls(o_all, TH["DD"]); c_t = j3::cls(o_t, TH["DDT"]); c_l = j3::cls(o_l, TH["DDL"]);
    c_v2 = j3::cls(o_v2, TH["nom"]); c_db = j3::cls(o_n, TH["DB"]);
    to->Fill();
  }
  to->Write();
  fo.Close();
  printf("join_nss3: %s  candidates %lld joined %ld unjoined %ld  V1(table)==KFP nSiSeedMultiplicity %ld\n", kfpfile, tk->GetEntries(), nj, nn, nv1eq);
}
