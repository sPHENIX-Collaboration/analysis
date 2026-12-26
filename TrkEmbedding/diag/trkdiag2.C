// [diag] why embedded pi+ are lost: per generated particle (embedded only), closest same-charge fitted track in a LOOSE
// window, its residuals (dphi, deta, pT ratio) and cluster counts of its combined seed, plus whether a TPC / silicon
// seed exists near the truth.
// usage: trkdiag("chunk-dir list file", "out.root"); each line: chunk dir (with emb_, side0/x, pairs_, vtx0/x files)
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
void trkdiag2(const char* lst, const char* fout, int sys)
{
  TFile* fo = TFile::Open(fout, "RECREATE");
  TTree* D = new TTree("d", "");
  int xc, k, matched, nm, ni, nt, tpcs, sis, sism, sisi, ntrk, chunk;
  float tz, teta, tphi, sz, seta, sphi;
  int scr;
  float pt, eta, phi, z, dphi, deta, rat, dist, tpr, tdist, sdist, cdist;
  D->Branch("sys", &sys);
  D->Branch("chunk", &chunk);
  D->Branch("k", &k);
  D->Branch("xc", &xc);
  D->Branch("pt", &pt);
  D->Branch("eta", &eta);
  D->Branch("phi", &phi);
  D->Branch("z", &z);
  D->Branch("matched", &matched);
  D->Branch("dphi", &dphi);
  D->Branch("deta", &deta);
  D->Branch("rat", &rat);
  D->Branch("dist", &dist);
  D->Branch("ntrk", &ntrk);
  D->Branch("nm", &nm);
  D->Branch("ni", &ni);
  D->Branch("nt", &nt);
  D->Branch("cdist", &cdist);
  D->Branch("tpcs", &tpcs);
  D->Branch("tdist", &tdist);
  D->Branch("tpr", &tpr);
  D->Branch("sis", &sis);
  D->Branch("sdist", &sdist);
  D->Branch("sism", &sism);
  D->Branch("tz", &tz);
  D->Branch("teta", &teta);
  D->Branch("tphi", &tphi);
  D->Branch("sz", &sz);
  D->Branch("seta", &seta);
  D->Branch("sphi", &sphi);
  D->Branch("scr", &scr);
  D->Branch("sisi", &sisi);
  std::ifstream L(lst);
  std::string dir;
  chunk = 0;
  while (L >> dir)
  {
    chunk++;
    std::string tag = dir.substr(dir.rfind('/') + 1);
    std::map<int, int> pm;
    {
      TFile* pf = TFile::Open((dir + "/pairs_" + tag + ".root").c_str());
      if (!pf) continue;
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
    std::set<int> vok[2];
    std::map<int, int> xcm;
    std::map<int, std::vector<std::vector<double>>> side[2];
    for (int kk = 0; kk < 2; kk++)
    {
      const char* s = kk ? "x" : "0";
      {
        std::ifstream in((dir + "/vtx" + s + "_" + tag + ".txt").c_str());
        int i, sq, c6, ok;
        double x, y, zz;
        while (in >> i >> sq >> x >> y >> zz >> c6 >> ok)
          if (ok == 1)
          {
            vok[kk].insert(sq);
            if (kk) xcm[sq] = c6;
          }
      }
      {
        std::ifstream in((dir + "/side" + s + "_" + tag + ".txt").c_str());
        std::string l;
        while (std::getline(in, l))
        {
          std::istringstream ss(l);
          std::vector<double> v;
          double x;
          while (ss >> x) v.push_back(x);
          if (v.size() >= 9) side[kk][(int) v[0]].push_back(v);
        }
      }
    }
    TFile* f = TFile::Open((dir + "/emb_" + tag + ".root").c_str());
    if (!f) continue;
    TTree* T = (TTree*) f->Get("T");
    if (!T) continue;
    TObject *ot = nullptr, *oh = nullptr, *os = nullptr, *otp = nullptr, *osi = nullptr;
    T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot);
    T->SetBranchAddress("DST#EventHeader", &oh);
    T->SetBranchAddress("DST#SVTX#SvtxTrackSeedContainer", &os);
    T->SetBranchAddress("DST#SVTX#TpcTrackSeedContainer", &otp);
    T->SetBranchAddress("DST#SVTX#SiliconTrackSeedContainer", &osi);
    for (Long64_t ie = 0; ie < T->GetEntries(); ie++)
    {
      T->GetEntry(ie);
      if (!oh || !ot) continue;
      int seq = ((EventHeader*) oh)->get_EvtSequence();
      auto pit = pm.find(seq);
      if (pit == pm.end()) continue;
      auto* TM = (SvtxTrackMap*) ot;
      auto* SS = (TrackSeedContainer*) os;
      auto* TP = (TrackSeedContainer*) otp;
      auto* SI = (TrackSeedContainer*) osi;
      ntrk = TM->size();
      // silicon seeds used by a combined seed
      std::set<unsigned> siused;
      if (SS)
        for (unsigned key = 0; key < SS->size(); key++)
          if (auto* sv = SS->get(key)) siused.insert(sv->get_silicon_seed_index());
      for (k = 0; k < 2; k++)
      {
        if (!vok[k].count(seq)) continue;
        xc = k ? xcm[seq] : 0;
        auto sit = side[k].find(pit->second);
        if (sit == side[k].end()) continue;
        for (const auto& v : sit->second)
        {
          if (abs((int) v[1]) != 211) continue;
          const int qt = v[1] > 0 ? 1 : -1;
          z = v[5];
          if (fabs(z) > 10) continue;
          TLorentzVector P4;
          P4.SetXYZM(v[6], v[7], v[8], 0.13957039);
          pt = P4.Pt();
          eta = P4.Eta();
          phi = P4.Phi();
          if (pt < 0.3 || pt > 6) continue;
          // loose: closest same-charge track within 0.2 in eta-phi
          SvtxTrack* best = nullptr;
          dist = 9;
          for (auto& [kk, t] : *TM)
          {
            if (!t || t->get_charge() != qt) continue;
            double d = std::hypot(TVector2::Phi_mpi_pi(t->get_phi() - phi), t->get_eta() - eta);
            if (d < dist)
            {
              dist = d;
              best = t;
            }
          }
          dphi = deta = rat = -9;
          nm = ni = nt = -1;
          cdist = 9;
          matched = 0;
          if (best && dist < 0.2)
          {
            dphi = TVector2::Phi_mpi_pi(best->get_phi() - phi);
            deta = best->get_eta() - eta;
            rat = best->get_pt() / pt;
            matched = fabs(dphi) < 0.03 && fabs(deta) < 0.03 && fabs(rat - 1) < 0.15;
            if (SS && TP)
            {
              std::set<unsigned> used;
              for (unsigned key = 0; key < SS->size(); key++)
              {
                auto* sv = SS->get(key);
                if (!sv) continue;
                unsigned itp = sv->get_tpc_seed_index();
                if (used.count(itp)) continue;
                auto* ts = TP->get(itp);
                if (!ts) continue;
                used.insert(itp);
                double d =
                    std::hypot(TVector2::Phi_mpi_pi(ts->get_phi() - best->get_phi()), ts->get_eta() - best->get_eta());
                if (d > 0.05 || d >= cdist || ts->get_charge() != qt) continue;
                cdist = d;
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
                nm = m;
                ni = i;
                nt = t;
              }
            }
          }
          // TPC seed near the truth (any, same charge)
          tpcs = 0;
          tdist = 9;
          tpr = -9;
          tz = teta = tphi = -99;
          if (TP)
            for (unsigned key = 0; key < TP->size(); key++)
            {
              auto* ts = TP->get(key);
              if (!ts || ts->get_charge() != qt) continue;
              double d = std::hypot(TVector2::Phi_mpi_pi(ts->get_phi() - phi), ts->get_eta() - eta);
              if (d < tdist)
              {
                tdist = d;
                tpr = ts->get_pt() / pt;
                tz = ts->get_Z0();
                teta = ts->get_eta();
                tphi = ts->get_phi();
              }
            }
          tpcs = tdist < 0.05;
          // silicon seed near the truth (charge not required: few-hit seeds), with its MVTX/INTT cluster counts and
          //   whether it was used in a combined seed
          sis = 0;
          sdist = 9;
          sism = sisi = -1;
          sz = seta = sphi = -99;
          scr = -9999;
          if (SI)
            for (unsigned key = 0; key < SI->size(); key++)
            {
              auto* ss = SI->get(key);
              if (!ss) continue;
              double d = std::hypot(TVector2::Phi_mpi_pi(ss->get_phi() - phi), ss->get_eta() - eta);
              if (d < sdist)
              {
                sdist = d;
                int m = 0, i = 0;
                for (auto c = ss->begin_cluster_keys(); c != ss->end_cluster_keys(); ++c)
                {
                  int id = TrkrDefs::getTrkrId(*c);
                  if (id == TrkrDefs::mvtxId)
                    m++;
                  else if (id == TrkrDefs::inttId)
                    i++;
                }
                sism = m * 10 + i;
                sisi = siused.count(key);
                sz = ss->get_Z0();
                seta = ss->get_eta();
                sphi = ss->get_phi();
                scr = (int) ss->get_crossing();
              }
            }
          sis = sdist < 0.05;
          fo->cd();
          D->Fill();
        }
      }
    }
    f->Close();
    printf("TRKDIAG chunk %d %s entries %lld\n", chunk, tag.c_str(), D->GetEntries());
    fflush(stdout);
  }
  fo->cd();
  D->Write();
  fo->Close();
}
