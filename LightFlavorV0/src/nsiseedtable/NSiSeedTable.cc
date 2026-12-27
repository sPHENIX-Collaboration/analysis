#include "NSiSeedTable.h"
#include "SiSeedCount.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <ffaobjects/EventHeader.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <TDatabasePDG.h>
#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLorentzVector.h>
#include <TParticlePDG.h>
#include <TString.h>
#include <TTree.h>

#include <climits>
#include <cmath>
#include <iostream>
#include <map>

NSiSeedTable::NSiSeedTable(const std::string& name) : SubsysReco(name) {}

int NSiSeedTable::InitRun(PHCompositeNode*)
{
  m_file = new TFile(m_outfile_name.c_str(), "RECREATE");
  m_tv = new TTree("vtx", "one entry per SvtxVertex: silicon-seed counts in its crossing");
  m_tv->Branch("run", &v_run); m_tv->Branch("seg", &v_seg); m_tv->Branch("evt", &v_evt); m_tv->Branch("cnt", &v_cnt);
  m_tv->Branch("vid", &v_vid); m_tv->Branch("cross", &v_cross); m_tv->Branch("ntrk", &v_ntrk); m_tv->Branch("nvtxx", &v_nvtxx);
  m_tv->Branch("x", &v_x); m_tv->Branch("y", &v_y); m_tv->Branch("z", &v_z);
  m_tv->Branch("nv1", &v_nv1); m_tv->Branch("nv1pt", &v_nv1pt);
  m_tv->Branch("na_t", &v_na_t); m_tv->Branch("na_m", &v_na_m); m_tv->Branch("na_l", &v_na_l); m_tv->Branch("na_m3", &v_na_m3);
  m_tv->Branch("na_mx", &v_na_mx); m_tv->Branch("best", &v_best); m_tv->Branch("atrk", &v_atrk);
  m_tv->Branch("na_dd", &v_na_dd); m_tv->Branch("atrk_t", &v_atrk_t); m_tv->Branch("atrk_l", &v_atrk_l); m_tv->Branch("agrp", &v_agrp);
  m_tv->Branch("na_ddt", &v_na_ddt); m_tv->Branch("na_ddl", &v_na_ddl); m_tv->Branch("agrp_t", &v_agrp_t); m_tv->Branch("agrp_l", &v_agrp_l);
  m_te = new TTree("ev", "one entry per event");
  m_te->Branch("run", &e_run); m_te->Branch("seg", &e_seg); m_te->Branch("evt", &e_evt); m_te->Branch("cnt", &e_cnt);
  m_te->Branch("nseeds", &e_nseeds); m_te->Branch("nseedsx", &e_nseedsx); m_te->Branch("nvtx", &e_nvtx);
  m_te->Branch("nv1_0", &e_nv1_0); m_te->Branch("nv1_0pt", &e_nv1_0pt);
  m_te->Branch("bvid", &e_bvid); m_te->Branch("bntrk", &e_bntrk); m_te->Branch("bcross", &e_bcross); m_te->Branch("bz", &e_bz);
  m_te->Branch("bna_t", &e_bna_t); m_te->Branch("bna_m", &e_bna_m); m_te->Branch("bna_l", &e_bna_l); m_te->Branch("bna_m3", &e_bna_m3);
  if (m_isMC)
  {
    m_te->Branch("tx", &t_x); m_te->Branch("ty", &t_y); m_te->Branch("tz", &t_z); m_te->Branch("tt", &t_t);
    m_te->Branch("nch11", &t_nch11); m_te->Branch("nch10", &t_nch10); m_te->Branch("nch05", &t_nch05);
    m_te->Branch("nchall10", &t_nchall10); m_te->Branch("nch10_pt", &t_nch10_pt); m_te->Branch("inel0", &t_inel0);
    m_te->Branch("nprim", &t_nprim); m_te->Branch("sphenixmap", &t_sphenixmap);
    m_te->Branch("tna_t", &t_na_t); m_te->Branch("tna_m", &t_na_m); m_te->Branch("tna_l", &t_na_l); m_te->Branch("tna_m3", &t_na_m3); m_te->Branch("tatrk", &t_atrk);
    m_te->Branch("tna_dd", &t_na_dd); m_te->Branch("tatrk_t", &t_atrk_t); m_te->Branch("tatrk_l", &t_atrk_l); m_te->Branch("tagrp", &t_agrp);
    m_te->Branch("tna_ddt", &t_na_ddt); m_te->Branch("tna_ddl", &t_na_ddl); m_te->Branch("tagrp_t", &t_agrp_t); m_te->Branch("tagrp_l", &t_agrp_l);
  }
  const char* tag[2] = {"1vtx", "all"};
  for (int i = 0; i < 2; i++)
  {
    h_dxy[i] = new TH1F(Form("h_dxy_%s", tag[i]), ";seed DCA_{xy} to vertex [cm];seeds", 200, 0, 1);
    h_dz[i] = new TH1F(Form("h_dz_%s", tag[i]), ";seed z - z_{vtx} [cm];seeds", 200, -2, 2);
  }
  h_dxy_dz = new TH2F("h_dxy_dz", ";seed DCA_{xy} [cm];seed #Deltaz [cm]", 100, 0, 0.5, 100, -1, 1);
  h_dz_vs_eta = new TH2F("h_dz_vs_eta", ";seed #eta;seed #Deltaz [cm]", 30, -1.5, 1.5, 100, -1, 1);
  return Fun4AllReturnCodes::EVENT_OK;
}

int NSiSeedTable::process_event(PHCompositeNode* topNode)
{
  auto* sc = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  auto* vm = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto* eh = findNode::getClass<EventHeader>(topNode, "EventHeader");
  const int run = eh ? eh->get_RunNumber() : -1;
  const int evt = eh ? eh->get_EvtSequence() : -1;
  const auto seeds = nss::load_seeds(sc);
  auto* tm = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  const auto lookup = nss::build_lookup(sc);
  const auto skeys = nss::load_keys(sc);  // [nsiseeds2]
  std::vector<std::pair<int, int>> trkseed;  // (track id, seed index)
  if (tm)
    for (auto& [tid, t] : *tm) { const int si = nss::seed_index(t, sc, lookup); if (si >= 0 && si < (int) seeds.size()) trkseed.push_back({(int) tid, si}); }
  auto assoc_tracks = [&](int cr, double x, double y, double z, std::vector<int>& out)
  {
    out.clear();
    for (auto& [tid, si] : trkseed)
      if (nss::is_v1(seeds[si], cr) && nss::is_assoc(seeds[si], x, y, z, nss::kDxyNom, nss::kDzNom)) out.push_back(tid);
  };

  e_run = run; e_seg = m_segment; e_evt = evt; e_cnt = m_counter;
  e_nseeds = seeds.size(); e_nseedsx = 0;
  for (const auto& s : seeds) if (s.crossing != SHRT_MAX && s.crossing != -99999) e_nseedsx++;
  e_nv1_0 = nss::count_v1(seeds, 0);
  e_nv1_0pt = 0;
  for (const auto& s : seeds) if (nss::is_v1(s, 0) && s.pt > 0.2 && std::fabs(s.eta) < 1.1) e_nv1_0pt++;
  e_nvtx = vm ? vm->size() : 0;

  // MC truth
  PHG4TruthInfoContainer* truth = m_isMC ? findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo") : nullptr;
  t_x = t_y = t_z = t_t = -999; t_nch11 = t_nch10 = t_nch05 = t_nchall10 = t_nch10_pt = t_inel0 = t_nprim = t_sphenixmap = 0;
  if (truth)
  {
    PHG4VtxPoint* pv = truth->GetPrimaryVtx(truth->GetPrimaryVertexIndex());
    if (pv) { t_x = pv->get_x(); t_y = pv->get_y(); t_z = pv->get_z(); t_t = pv->get_t(); }
    t_sphenixmap = truth->GetSPHENIXPrimaryParticleMap().size();
    auto count = [&](PHG4Particle* p)
    {
      if (!p) return;
      t_nprim++;
      TParticlePDG* pdg = TDatabasePDG::Instance()->GetParticle(p->get_pid());
      if (!pdg || pdg->Charge() == 0 || pdg->Stable() != 1) return;
      TString cl = pdg->ParticleClass();
      const bool had = cl.Contains("Baryon") || cl.Contains("Meson");
      TLorentzVector lv(p->get_px(), p->get_py(), p->get_pz(), p->get_e());
      if (lv.Pt() <= 0) return;
      const double aeta = std::fabs(lv.Eta());
      if (aeta < 1.0) t_nchall10++;
      if (!had) return;
      if (aeta < 1.1) t_nch11++;
      if (aeta < 1.0) t_nch10++;
      if (aeta < 0.5) t_nch05++;
      if (aeta < 1.0 && lv.Pt() > 0.2) t_nch10_pt++;
    };
    if (t_sphenixmap > 0)
    {
      auto r = truth->GetSPHENIXPrimaryParticleRange();
      for (auto it = r.first; it != r.second; ++it) count(truth->GetParticle(it->second->get_track_id()));
    }
    else
    {
      auto r = truth->GetPrimaryParticleRange();
      for (auto it = r.first; it != r.second; ++it) if (it->second->get_parent_id() == 0) count(it->second);
    }
    t_inel0 = (t_nchall10 > 0);
  }
  t_na_t = t_na_m = t_na_l = t_na_m3 = -1; t_atrk.clear();
  t_na_dd = -1; t_atrk_t.clear(); t_atrk_l.clear(); t_agrp.clear();
  t_na_ddt = t_na_ddl = -1; t_agrp_t.clear(); t_agrp_l.clear();
  if (truth && t_z > -900)
  {
    t_na_t = nss::count_v2(seeds, 0, t_x, t_y, t_z, 0.05, 0.15);
    t_na_m = nss::count_v2(seeds, 0, t_x, t_y, t_z, nss::kDxyNom, nss::kDzNom);
    t_na_l = nss::count_v2(seeds, 0, t_x, t_y, t_z, 0.2, 0.6);
    t_na_m3 = nss::count_v2(seeds, 0, t_x, t_y, t_z, nss::kDxyNom, nss::kDzNom, 3);
    assoc_tracks(0, t_x, t_y, t_z, t_atrk);
    const auto va = nss::vertex_assoc(seeds, skeys, trkseed, 0, t_x, t_y, t_z);  // [nsiseeds2]
    if (va.n_m != t_na_m || va.atrk_m != t_atrk) std::cout << "NSiSeedTable: WARNING truth vertex_assoc mismatch" << std::endl;
    t_na_dd = va.n_dd; t_atrk_t = va.atrk_t; t_atrk_l = va.atrk_l; t_agrp = va.agrp;
    t_na_ddt = va.n_dd_t; t_na_ddl = va.n_dd_l; t_agrp_t = va.agrp_t; t_agrp_l = va.agrp_l;
  }

  // vertices
  std::map<int, int> nvtx_cross;
  if (vm) for (auto& [id, v] : *vm) nvtx_cross[v->get_beam_crossing()]++;
  double bestdz = 1e9; SvtxVertex* best = nullptr;
  if (vm && truth)
    for (auto& [id, v] : *vm) { const double d = std::fabs(v->get_z() - t_z); if (d < bestdz) { bestdz = d; best = v; } }
  if (vm)
  {
    for (auto& [id, v] : *vm)
    {
      const int cr = v->get_beam_crossing();
      v_run = run; v_seg = m_segment; v_evt = evt; v_cnt = m_counter; v_vid = id; v_cross = cr;
      v_ntrk = v->size_tracks(); v_nvtxx = nvtx_cross[cr];
      v_x = v->get_x(); v_y = v->get_y(); v_z = v->get_z(); v_best = (v == best);
      v_nv1 = nss::count_v1(seeds, cr);
      v_nv1pt = 0; v_na_mx = 0;
      for (const auto& s : seeds)
      {
        if (!nss::is_v1(s, cr)) continue;
        if (s.pt > 0.2 && std::fabs(s.eta) < 1.1) v_nv1pt++;
        double dxy, dz; nss::seed_vtx_dist(s, v_x, v_y, v_z, dxy, dz);
        h_dxy[1]->Fill(dxy); if (dxy < nss::kDxyNom) h_dz[1]->Fill(dz);
        if (v_nvtxx == 1)
        {
          h_dxy[0]->Fill(dxy); if (dxy < nss::kDxyNom) { h_dz[0]->Fill(dz); h_dz_vs_eta->Fill(s.eta, dz); }
          h_dxy_dz->Fill(dxy, dz);
        }
        // exclusive assignment: seed goes to the same-crossing vertex with the smallest |dz|
        if (dxy < nss::kDxyNom && std::fabs(dz) < nss::kDzNom)
        {
          bool mine = true;
          for (auto& [id2, v2] : *vm)
          {
            if (id2 == id || v2->get_beam_crossing() != cr) continue;
            double dxy2, dz2; nss::seed_vtx_dist(s, v2->get_x(), v2->get_y(), v2->get_z(), dxy2, dz2);
            if (std::fabs(dz2) < std::fabs(dz)) { mine = false; break; }
          }
          if (mine) v_na_mx++;
        }
      }
      v_na_t = nss::count_v2(seeds, cr, v_x, v_y, v_z, 0.05, 0.15);
      v_na_m = nss::count_v2(seeds, cr, v_x, v_y, v_z, nss::kDxyNom, nss::kDzNom);
      v_na_l = nss::count_v2(seeds, cr, v_x, v_y, v_z, 0.2, 0.6);
      v_na_m3 = nss::count_v2(seeds, cr, v_x, v_y, v_z, nss::kDxyNom, nss::kDzNom, 3);
      assoc_tracks(cr, v_x, v_y, v_z, v_atrk);
      {  // [nsiseeds2]
        const auto va = nss::vertex_assoc(seeds, skeys, trkseed, cr, v_x, v_y, v_z);
        if (va.n_m != v_na_m || va.n_t != v_na_t || va.n_l != v_na_l || va.atrk_m != v_atrk) std::cout << "NSiSeedTable: WARNING vertex_assoc mismatch" << std::endl;
        v_na_dd = va.n_dd; v_atrk_t = va.atrk_t; v_atrk_l = va.atrk_l; v_agrp = va.agrp;
        v_na_ddt = va.n_dd_t; v_na_ddl = va.n_dd_l; v_agrp_t = va.agrp_t; v_agrp_l = va.agrp_l;
      }
      m_tv->Fill();
    }
  }
  e_bvid = -1; e_bntrk = e_bcross = e_bna_t = e_bna_m = e_bna_l = e_bna_m3 = -1; e_bz = -999;
  if (best)
  {
    const int cr = best->get_beam_crossing();
    e_bvid = best->get_id(); e_bntrk = best->size_tracks(); e_bcross = cr; e_bz = best->get_z();
    e_bna_t = nss::count_v2(seeds, cr, best->get_x(), best->get_y(), best->get_z(), 0.05, 0.15);
    e_bna_m = nss::count_v2(seeds, cr, best->get_x(), best->get_y(), best->get_z(), nss::kDxyNom, nss::kDzNom);
    e_bna_l = nss::count_v2(seeds, cr, best->get_x(), best->get_y(), best->get_z(), 0.2, 0.6);
    e_bna_m3 = nss::count_v2(seeds, cr, best->get_x(), best->get_y(), best->get_z(), nss::kDxyNom, nss::kDzNom, 3);
  }
  m_te->Fill();
  m_counter++;
  return Fun4AllReturnCodes::EVENT_OK;
}

int NSiSeedTable::End(PHCompositeNode*)
{
  m_file->cd();
  m_tv->Write(); m_te->Write();
  for (int i = 0; i < 2; i++) { h_dxy[i]->Write(); h_dz[i]->Write(); }
  h_dxy_dz->Write(); h_dz_vs_eta->Write();
  m_file->Close();
  std::cout << "NSiSeedTable: " << m_counter << " events written to " << m_outfile_name << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
