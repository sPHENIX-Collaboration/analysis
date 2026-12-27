// [inel] vertex and tracking efficiency of a standalone PYTHIA simulation DST, same definitions as emb/code/ana/vtxeff.C (embedding)
// with crossing c = 0: truth = primary vertex, charged primaries (pi, K, p, e, mu) |eta|<1; vertex found = SvtxVertex with
// beam_crossing == 0 and |z - z_true| < 1 cm; track found = |dphi|<0.02, |deta|<0.02, |pT/pT_true-1|<0.1, same charge, crossing 0.
R__LOAD_LIBRARY(libg4dst.so)
void simeff(const char* dstf, const char* outf, const char* tag)
{
  TFile* fo = new TFile(outf, "RECREATE");
  const double nb[] = {0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50}; const int nn = 13;
  TH1D *hN = new TH1D("ev_vsNch", "events;N_{ch} (|#eta|<1, p_{T}>0.2)", nn, nb), *hNv = new TH1D("vtx_vsNch", "vertex found (crossing c, |dz|<1cm)", nn, nb), *hNa = new TH1D("vtxany_vsNch", "vertex found (any crossing, |dz|<1cm)", nn, nb);
  TH1D *hZ = new TH1D("ev_vsz", "events;z_{true} (cm)", 12, -30, 30), *hZv = new TH1D("vtx_vsz", "vertex found", 12, -30, 30);
  TH1D *hdz = new TH1D("vtx_dz", "z_{reco}-z_{true} (crossing c);cm", 100, -1, 1);
  const double pb[] = {0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2, 3, 5}; const int np = 11;
  TH1D *tP = new TH1D("trk_den_vspT", "charged primaries |eta|<1;p_{T}", np, pb), *tPc = new TH1D("trk_num_vspT", "matched, crossing c", np, pb), *tPx = new TH1D("trk_numx_vspT", "matched, other crossing", np, pb), *tPv = new TH1D("trk_numv_vspT", "matched, crossing c, in the found vertex", np, pb);
  TH1D *tE = new TH1D("trk_den_vseta", ";#eta", 10, -1, 1), *tEc = new TH1D("trk_num_vseta", "", 10, -1, 1);
  for (auto* h : {hN, hNv, hNa, hZ, hZv, tP, tPc, tPx, tPv, tE, tEc}) h->Sumw2();
  TFile* ef = TFile::Open(dstf); TTree* T = (TTree*) ef->Get("T"); TObject *ot = nullptr, *ov = nullptr, *og = nullptr;
  T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot); T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &ov); T->SetBranchAddress("DST#G4TruthInfo", &og);
  long nev = 0, nvf = 0, ntr = 0, ntc = 0; const int c = 0;
  for (Long64_t ie = 0; ie < T->GetEntries(); ie++) { T->GetEntry(ie);
    auto* ti = (PHG4TruthInfoContainer*) og; auto* pv = ti->GetPrimaryVtx(ti->GetPrimaryVertexIndex()); if (!pv) continue; double zt = pv->get_z();
    std::vector<PHG4Particle*> ch; int nch = 0; auto r = ti->GetPrimaryParticleRange();
    for (auto p = r.first; p != r.second; ++p) { int a = abs(p->second->get_pid()); if (a != 211 && a != 321 && a != 2212 && a != 11 && a != 13) continue; double pt = std::hypot(p->second->get_px(), p->second->get_py()); if (pt < 0.05) continue; double eta = asinh(p->second->get_pz() / pt); if (fabs(eta) > 1) continue; ch.push_back(p->second); if (pt > 0.2) nch++; }
    nev++; hN->Fill(std::min(nch, 49)); hZ->Fill(zt);
    auto* vm = (SvtxVertexMap*) ov; SvtxVertex* vf = nullptr; bool any = false;
    for (auto& [k, v] : *vm) { if (fabs(v->get_z() - zt) > 1.) continue; any = true; if (v->get_beam_crossing() == c && (!vf || v->size_tracks() > vf->size_tracks())) vf = v; }
    if (vf) { nvf++; hNv->Fill(std::min(nch, 49)); hZv->Fill(zt); hdz->Fill(vf->get_z() - zt); } if (any) hNa->Fill(std::min(nch, 49));
    auto* tm = (SvtxTrackMap*) ot;
    for (auto* p : ch) { double pt = std::hypot(p->get_px(), p->get_py()); if (pt < 0.2) continue; double eta = asinh(p->get_pz() / pt), phi = atan2(p->get_py(), p->get_px()); int q = (p->get_pid() > 0) == (abs(p->get_pid()) == 11 || abs(p->get_pid()) == 13) ? -1 : 1;
      ntr++; tP->Fill(pt); tE->Fill(eta); SvtxTrack* best = nullptr;
      for (auto& [k, t] : *tm) if (t->get_charge() == q && fabs(TVector2::Phi_mpi_pi(t->get_phi() - phi)) < 0.02 && fabs(t->get_eta() - eta) < 0.02 && fabs(t->get_pt() / pt - 1) < 0.1) { if (!best || t->get_crossing() == c) best = t; }
      if (!best) continue; if (best->get_crossing() == c) { ntc++; tPc->Fill(pt); tEc->Fill(eta); if (vf && best->get_vertex_id() == vf->get_id()) tPv->Fill(pt); } else tPx->Fill(pt); } }
  printf("SIMEFF %s events %ld | vertex found in crossing 0 %ld (%.3f) | charged primaries pT>0.2 %ld, tracked in crossing 0 %ld (%.3f)\n", tag, nev, nvf, nev ? double(nvf) / nev : 0., ntr, ntc, ntr ? double(ntc) / ntr : 0.);
  fo->Write(); fo->Close(); }
