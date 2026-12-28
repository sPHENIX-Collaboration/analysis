// Single-track efficiency of embedded charged particles (pi+-, K+-, p, pbar), one crossing mode per call.
// Truth: the generator side file (one line per particle: iev pid ok x0 y0 z0 px py pz ...; one or several per sim
//   event), paired to data events by the pairs file
// (seq -> sim event); data-vertex flag from the vertex file of the same crossing mode (column 7 = 1: the particle sits
//   at a found data vertex).
// Reco: fitted tracks of the embedded DST (SvtxTrackMap). A generated particle is matched to the closest track (in
// eta-phi) with the same charge, |dphi| < 0.03, |deta| < 0.03, |pT/pT_true - 1| < 0.15. Track quality (data selection
// of V0 daughters): MVTX >= 1, INTT >= 1, TPC >= 20 clusters, counted on the silicon and the TPC seed the track was made
// of (trkseed() below). Only for a track without seed pointers and seed ids: the combined seed closest in eta-phi.
// Denominator: pi+-, K+-, p, pbar with |z_vtx| < 10 cm inside the given pT and y range (for single-particle embedding =
//   the generated range).
// Output: histograms den_/num_/numq_ vs pT, eta, y, phi (true variables), with suffix _vtx for particles at a found
//   data vertex
// (num = matched track, numq = matched track passing the quality cuts), and the tree "gen" (one entry per generated
//   particle).
// args: embedded DST, side file, pairs file, vertex file, output, generated pT range, generated y range; optional
//   [emb-truth]: truth table of EMBTRUTH=1 (reco/EmbTruth.h) and its simulation input (0 = crossing 0, 1 = crossing
//   1..359). With it the "gen" tree also holds, per generated particle, the fitted track with most clusters of the
//   particle (branches tid ... crpt), and a TRKEFFC line is printed.
R__LOAD_LIBRARY(libg4dst.so)
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeed.h>
#include <ffaobjects/EventHeader.h>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
// [emb-seedid] Seed a fitted track was made of: the seed pointer or, for the slim tracks of the production macros
// (TRACKING::use_slim_tracks, SvtxTrack_v5), the seed id = index in the TPC / silicon seed container. nullptr: neither.
TrackSeed* trkseed(SvtxTrack* t, TrackSeedContainer* c, bool tpc)
{
  if (TrackSeed* s = tpc ? t->get_tpc_seed() : t->get_silicon_seed()) return s;
  const unsigned id = tpc ? t->get_tpc_seed_id() : t->get_silicon_seed_id();
  return c && id < c->size() ? c->get(id) : nullptr;
}
void trkeff(const char* embf, const char* sidef, const char* pairf, const char* vtxf, const char* outf, double ptmin,
            double ptmax, double ymin, double ymax, const char* truf = "", int src = 0)
{
  // [emb-truth] optional cluster-based truth table of simulation input src
  struct TruP
  {
    int trkid, pid;
    float px, py, pz;
    int n[3];
  };
  std::map<int, std::vector<TruP>> trup;  // seq -> primaries
  std::map<int, std::map<int, std::set<ULong64_t>>>
      truc;  // seq -> G4 track id -> keys of the clusters with one of its hits
  bool havetru = false;
  if (truf && truf[0])
  {
    TFile* tf = TFile::Open(truf);
    TTree* tp = tf ? (TTree*) tf->Get("ptruth") : nullptr;
    TTree* tc = tf ? (TTree*) tf->Get("ctruth") : nullptr;
    if (tp && tc)
    {
      havetru = true;
      int sq, sr, id, pd, nm, ni, nt;
      float px, py, pz;
      ULong64_t ck;
      tp->SetBranchAddress("seq", &sq);
      tp->SetBranchAddress("src", &sr);
      tp->SetBranchAddress("trkid", &id);
      tp->SetBranchAddress("pid", &pd);
      tp->SetBranchAddress("px", &px);
      tp->SetBranchAddress("py", &py);
      tp->SetBranchAddress("pz", &pz);
      tp->SetBranchAddress("nm", &nm);
      tp->SetBranchAddress("ni", &ni);
      tp->SetBranchAddress("nt", &nt);
      for (Long64_t i = 0; i < tp->GetEntries(); i++)
      {
        tp->GetEntry(i);
        if (sr == src) trup[sq].push_back({id, pd, px, py, pz, {nm, ni, nt}});
      }
      tc->SetBranchAddress("seq", &sq);
      tc->SetBranchAddress("src", &sr);
      tc->SetBranchAddress("trkid", &id);
      tc->SetBranchAddress("ckey", &ck);
      for (Long64_t i = 0; i < tc->GetEntries(); i++)
      {
        tc->GetEntry(i);
        if (sr == src) truc[sq][id].insert(ck);
      }
    }
    else
      printf("TRKEFFC cannot read the truth table %s\n", truf);
    if (tf) tf->Close();
  }
  std::map<int, int> pm;
  {
    TFile* pf = TFile::Open(pairf);
    TTree* P = (TTree*) pf->Get("pairs");
    int sq, is;
    P->SetBranchAddress("seq", &sq);
    P->SetBranchAddress("isim", &is);
    for (Long64_t i = 0; i < P->GetEntries(); i++)
    {
      P->GetEntry(i);
      pm[sq] = is;
    }
    pf->Close();
  }
  std::set<int> vok;
  {
    std::ifstream in(vtxf);
    int i, s, c6, ok;
    double x, y, z;
    while (in >> i >> s >> x >> y >> z >> c6 >> ok)
      if (ok == 1) vok.insert(s);
  }
  std::map<int, std::vector<std::vector<double>>> side;
  {
    std::ifstream in(sidef);
    std::string l;
    while (std::getline(in, l))
    {
      std::istringstream ss(l);
      std::vector<double> v;
      double x;
      while (ss >> x) v.push_back(x);
      if (v.size() >= 9) side[(int) v[0]].push_back(v);
    }
  }
  auto mass = [](int pid)
  {
    int a = abs(pid);
    return a == 211 ? 0.13957039 : a == 321 ? 0.493677 : 0.93827209;
  };
  TFile* fo = new TFile(outf, "RECREATE");
  struct Ax
  {
    const char* n;
    int nb;
    double lo, hi;
  };
  const Ax ax[4] = {{"pT", std::max(1, (int) lround((ptmax - ptmin) / 0.1)), ptmin, ptmax},
                    {"eta", 48, -2.4, 2.4},
                    {"y", std::max(1, (int) lround((ymax - ymin) / 0.1)), ymin, ymax},
                    {"phi", 36, -M_PI, M_PI}};
  std::map<std::string, TH1D*> H;
  for (auto& a : ax)
    for (std::string w : {"den", "num", "numq"})
      for (std::string s : {"", "_vtx"})
      {
        std::string n = w + "_vs" + a.n + s;
        H[n] = new TH1D(n.c_str(), (n + ";" + a.n).c_str(), a.nb, a.lo, a.hi);
        H[n]->Sumw2();
      }
  int seq, pid, vk, matched, q, nmvtx, nintt, ntpc, xing;
  float pt, eta, y, phi, z, rpt, reta, rphi;
  TTree* G = new TTree("gen", "generated particles");
  G->Branch("seq", &seq);
  G->Branch("pid", &pid);
  G->Branch("vok", &vk);
  G->Branch("pt", &pt);
  G->Branch("eta", &eta);
  G->Branch("y", &y);
  G->Branch("phi", &phi);
  G->Branch("z", &z);
  G->Branch("matched", &matched);
  G->Branch("quality", &q);
  G->Branch("rpt", &rpt);
  G->Branch("reta", &reta);
  G->Branch("rphi", &rphi);
  G->Branch("nmvtx", &nmvtx);
  G->Branch("nintt", &nintt);
  G->Branch("ntpc", &ntpc);
  G->Branch("crossing", &xing);
  // [emb-truth] tid = G4 track id (0: not in the table); pnm, pni, pnt = clusters with a hit of the particle in the event;
  // the fitted track with most of them: cn (= cnm + cni + cnt) of its ctot clusters, csame = it is the track of the
  // kinematic match, cq = it has the charge of the particle, crpt = its pT
  int tid, pnm, pni, pnt, cn, cnm, cni, cnt, ctot, csame, cq;
  float crpt;
  if (havetru)
  {
    G->Branch("tid", &tid);
    G->Branch("pnm", &pnm);
    G->Branch("pni", &pni);
    G->Branch("pnt", &pnt);
    G->Branch("cn", &cn);
    G->Branch("cnm", &cnm);
    G->Branch("cni", &cni);
    G->Branch("cnt", &cnt);
    G->Branch("ctot", &ctot);
    G->Branch("csame", &csame);
    G->Branch("cq", &cq);
    G->Branch("crpt", &crpt);
  }
  long ncf = 0, nc1 = 0, ncmaj = 0, nc20 = 0, ncsame = 0;
  TFile* f = TFile::Open(embf);
  TTree* T = f ? (TTree*) f->Get("T") : nullptr;
  if (!T)
  {
    printf("TRKEFF cannot read %s\n", embf);
    fo->Write();
    fo->Close();
    return;
  }
  TObject *ot = nullptr, *oh = nullptr, *os = nullptr, *otp = nullptr, *osi = nullptr;
  T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot);
  T->SetBranchAddress("DST#EventHeader", &oh);
  T->SetBranchAddress("DST#SVTX#SvtxTrackSeedContainer", &os);
  T->SetBranchAddress("DST#SVTX#TpcTrackSeedContainer", &otp);
  T->SetBranchAddress("DST#SVTX#SiliconTrackSeedContainer", &osi);
  long nden = 0, nnum = 0, nq = 0, nev = 0, nnot = 0, ndir = 0;
  for (Long64_t ie = 0; ie < T->GetEntries(); ie++)
  {
    T->GetEntry(ie);
    if (!oh || !ot) continue;
    seq = ((EventHeader*) oh)->get_EvtSequence();
    nev++;
    auto pit = pm.find(seq);
    if (pit == pm.end()) continue;
    auto sit = side.find(pit->second);
    if (sit == side.end()) continue;
    std::set<SvtxTrack*> usedt;
    for (const auto& v : sit->second)
    {
      pid = (int) v[1];
      const int ap = abs(pid);
      if (ap != 211 && ap != 321 && ap != 2212) continue;
      z = v[5];
      if (fabs(z) > 10) continue;
      vk = vok.count(seq) ? 1 : 0;
      if (!vk)
      {
        nnot++;
        continue;
      }  // [emb-fix] no target vertex -> EmbMerge3 merged nothing, not in the denominator
      TLorentzVector P;
      P.SetXYZM(v[6], v[7], v[8], mass(pid));
      pt = P.Pt();
      eta = P.Eta();
      y = P.Rapidity();
      phi = P.Phi();
      const int qt = pid > 0 ? 1 : -1;
      if (pt < ptmin || pt > ptmax || y < ymin || y > ymax) continue;
      // fitted track
      SvtxTrack* best = nullptr;
      double bd = 1e9;
      for (auto& [k, t] : *(SvtxTrackMap*) ot)
      {
        if (!t || usedt.count(t) || t->get_charge() != qt) continue;
        double dphi = TVector2::Phi_mpi_pi(t->get_phi() - phi), deta = t->get_eta() - eta;
        if (fabs(dphi) < 0.03 && fabs(deta) < 0.03 && fabs(t->get_pt() / pt - 1) < 0.15)
        {
          double d = std::hypot(dphi, deta);
          if (d < bd)
          {
            bd = d;
            best = t;
          }
        }
      }
      if (best) usedt.insert(best);
      matched = best ? 1 : 0;
      q = 0;
      nmvtx = nintt = ntpc = -1;
      xing = -9999;
      rpt = reta = rphi = -99;
      if (best)
      {
        rpt = best->get_pt();
        reta = best->get_eta();
        rphi = best->get_phi();
        xing = best->get_crossing();
        // cluster counts from the seeds the track was made of [emb-seedid]
        auto* SS = (TrackSeedContainer*) os;
        auto* TP = (TrackSeedContainer*) otp;
        auto* SI = (TrackSeedContainer*) osi;
        if (TrackSeed* ts = trkseed(best, TP, true))
        {
          nmvtx = nintt = ntpc = 0;
          if (TrackSeed* ss = trkseed(best, SI, false))
            for (auto c = ss->begin_cluster_keys(); c != ss->end_cluster_keys(); ++c)
            {
              int id = TrkrDefs::getTrkrId(*c);
              if (id == TrkrDefs::mvtxId)
                nmvtx++;
              else if (id == TrkrDefs::inttId)
                nintt++;
            }
          for (auto c = ts->begin_cluster_keys(); c != ts->end_cluster_keys(); ++c)
            if (TrkrDefs::getTrkrId(*c) == TrkrDefs::tpcId) ntpc++;
        }
        else
          ndir++;
        // track without seed pointer and seed id: the combined seed closest to the fitted track (one per TPC seed)
        double sd = 1e9;
        std::set<unsigned> used;
        if (ntpc < 0 && SS && TP)
          for (unsigned key = 0; key < SS->size(); key++)
          {
            auto* sv = SS->get(key);
            if (!sv) continue;
            unsigned itp = sv->get_tpc_seed_index();
            if (used.count(itp)) continue;
            auto* ts = TP->get(itp);
            if (!ts) continue;
            used.insert(itp);
            double d = std::hypot(TVector2::Phi_mpi_pi(ts->get_phi() - rphi), ts->get_eta() - reta);
            if (d > 0.05 || d >= sd || ts->get_charge() != qt) continue;
            sd = d;
            int m = 0, i = 0;
            if (auto* ss = SI ? SI->get(sv->get_silicon_seed_index()) : nullptr)
              for (auto c = ss->begin_cluster_keys(); c != ss->end_cluster_keys(); ++c)
              {
                int id = TrkrDefs::getTrkrId(*c);
                if (id == TrkrDefs::mvtxId)
                  m++;
                else if (id == TrkrDefs::inttId)
                  i++;
              }
            int t = 0;
            for (auto c = ts->begin_cluster_keys(); c != ts->end_cluster_keys(); ++c)
              if (TrkrDefs::getTrkrId(*c) == TrkrDefs::tpcId) t++;
            nmvtx = m;
            nintt = i;
            ntpc = t;
          }
        q = (nmvtx >= 1 && nintt >= 1 && ntpc >= 20) ? 1 : 0;
      }
      tid = 0;
      pnm = pni = pnt = -1;
      cn = cnm = cni = cnt = ctot = csame = cq = 0;
      crpt = -99;
      if (havetru)
      {  // [emb-truth] the G4 primary with this momentum, then the fitted track with most of its clusters
        const TruP* tp = nullptr;
        double bdp = 0.01;
        auto pe = trup.find(seq);
        if (pe != trup.end())
          for (const auto& u : pe->second)
          {
            const double dp =
                std::sqrt(std::pow(u.px - v[6], 2) + std::pow(u.py - v[7], 2) + std::pow(u.pz - v[8], 2)) / P.P();
            if (u.pid == pid && dp < bdp)
            {
              bdp = dp;
              tp = &u;
            }
          }
        if (tp)
        {
          ncf++;
          tid = tp->trkid;
          pnm = tp->n[0];
          pni = tp->n[1];
          pnt = tp->n[2];
          const std::set<ULong64_t>* ck = nullptr;
          auto ce = truc.find(seq);
          if (ce != truc.end())
          {
            auto ct = ce->second.find(tid);
            if (ct != ce->second.end()) ck = &ct->second;
          }
          SvtxTrack* cb = nullptr;
          if (ck)
            for (auto& [k, t] : *(SvtxTrackMap*) ot)
            {
              if (!t) continue;
              int n[3] = {0, 0, 0}, tot = 0;
              for (TrackSeed* s :
                   {trkseed(t, (TrackSeedContainer*) osi, false), trkseed(t, (TrackSeedContainer*) otp, true)})
                if (s)
                  for (auto c = s->begin_cluster_keys(); c != s->end_cluster_keys(); ++c)
                  {
                    tot++;
                    if (!ck->count(*c)) continue;
                    const int id = TrkrDefs::getTrkrId(*c);
                    n[id == TrkrDefs::mvtxId ? 0 : id == TrkrDefs::inttId ? 1 : 2]++;
                  }
              const int nn = n[0] + n[1] + n[2];
              if (nn > cn)
              {
                cn = nn;
                cnm = n[0];
                cni = n[1];
                cnt = n[2];
                ctot = tot;
                cb = t;
              }
            }
          if (cb)
          {
            crpt = cb->get_pt();
            cq = cb->get_charge() == qt ? 1 : 0;
            csame = cb == best ? 1 : 0;
            nc1++;
            if (2 * cn > ctot) ncmaj++;
            if (cnt >= 20) nc20++;
            if (csame) ncsame++;
          }
        }
      }
      G->Fill();
      nden++;
      nnum += matched;
      nq += q;
      const double xv[4] = {pt, eta, y, phi};
      for (int a = 0; a < 4; a++)
        for (int s = 0; s < 1 + vk; s++)
        {
          std::string sf = s ? "_vtx" : "";
          H["den_vs" + std::string(ax[a].n) + sf]->Fill(xv[a]);
          if (matched) H["num_vs" + std::string(ax[a].n) + sf]->Fill(xv[a]);
          if (q) H["numq_vs" + std::string(ax[a].n) + sf]->Fill(xv[a]);
        }
    }
  }
  printf(
      "TRKEFF %s: DST events %ld | generated (|z|<10) %ld | matched track %ld (%.4f) | + quality MVTX>=1 INTT>=1 TPC>=20 %ld (%.4f)\n",
      sidef, nev, nden, nnum, nden ? double(nnum) / nden : 0., nq, nden ? double(nq) / nden : 0.);
  printf("TRKEFF %s: not embedded (no target vertex, skipped) %ld\n", sidef, nnot);
  if (ndir)
    printf(
        "TRKEFFN %s: %ld of %ld matched tracks without seed pointer and seed id, cluster counts from the nearest seed\n",
        sidef, ndir, nnum);
  if (havetru)
    printf(
        "TRKEFFC %s: generated %ld | in the truth table %ld | a track with >= 1 of its clusters %ld | with more than half of the track's clusters %ld | with >= 20 of its TPC clusters %ld | kinematic match %ld, the same track %ld\n",
        sidef, nden, ncf, nc1, ncmaj, nc20, nnum, ncsame);
  f->Close();
  fo->cd();
  fo->Write();
  fo->Close();
}
