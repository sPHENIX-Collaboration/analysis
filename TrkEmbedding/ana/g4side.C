// Truth side files from the Geant4 truth of a simulated PYTHIA event DST (G4TruthInfo), in the generator side-file
// format (one line per particle; first column = sim event index = DST entry):
//   outv0 : primary K0S / Lambda / Lambdabar that Geant4 decayed into the charged channel (pi+ pi-, p pi-, pbar pi+;
//     exactly two
//           daughters): iev pid 1 x0 y0 z0 px py pz xd yd zd tau_ps lxy 1  pid1 px1 py1 pz1  pid2 px2 py2 pz2
//   outtrk: primary pi+-, K+-, p, pbar: iev pid 1 x0 y0 z0 px py pz x0 y0 z0 0 0 1  0 0 0 0  0 0 0 0
// Prints G4SIDE counts (primary V0s found, charged-channel decays found).
R__LOAD_LIBRARY(libg4dst.so)
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4VtxPoint.h>
#include <map>
#include <vector>
void g4side(const char* simf, const char* outv0, const char* outtrk)
{
  TFile* f = TFile::Open(simf);
  TTree* T = f ? (TTree*) f->Get("T") : nullptr;
  if (!T)
  {
    printf("G4SIDE cannot read %s\n", simf);
    return;
  }
  TObject* o = nullptr;
  T->SetBranchAddress("DST#G4TruthInfo", &o);
  FILE* fv = fopen(outv0, "w");
  FILE* ft = fopen(outtrk, "w");
  const int pdg[3] = {310, 3122, -3122};
  const int e1[3] = {211, 2212, -2212}, e2[3] = {-211, -211, 211};
  const double mv[3] = {0.497611, 1.115683, 1.115683};
  long nv[3] = {0, 0, 0}, nvc[3] = {0, 0, 0}, ntr = 0, nev = 0, nsec = 0;
  for (Long64_t i = 0; i < T->GetEntries(); i++)
  {
    T->GetEntry(i);
    auto* ti = (PHG4TruthInfoContainer*) o;
    if (!ti) continue;
    nev++;
    std::map<int, std::vector<PHG4Particle*>> kids;
    for (auto r = ti->GetParticleRange(); r.first != r.second; ++r.first)
    {
      auto* p = r.first->second;
      if (p->get_parent_id() != 0)
      {
        kids[p->get_parent_id()].push_back(p);
        nsec++;
      }
    }
    for (auto r = ti->GetPrimaryParticleRange(); r.first != r.second; ++r.first)
    {
      auto* p = r.first->second;
      const int pid = p->get_pid(), ap = abs(pid);
      auto* pv = ti->GetVtx(p->get_vtx_id());
      if (!pv) continue;
      const double x0 = pv->get_x(), y0 = pv->get_y(), z0 = pv->get_z();
      if (ap == 211 || ap == 321 || ap == 2212)
      {
        fprintf(ft, "%lld %d 1 %.5f %.5f %.4f %.5f %.5f %.5f %.5f %.5f %.4f 0 0 1  0 0 0 0  0 0 0 0\n", i, pid, x0, y0,
                z0, p->get_px(), p->get_py(), p->get_pz(), x0, y0, z0);
        ntr++;
        continue;
      }
      int s = -1;
      for (int k = 0; k < 3; k++)
        if (pid == pdg[k]) s = k;
      if (s < 0) continue;
      nv[s]++;
      auto it = kids.find(p->get_track_id());
      if (it == kids.end() || it->second.size() != 2) continue;
      PHG4Particle *d1 = nullptr, *d2 = nullptr;
      for (auto* d : it->second)
      {
        if (d->get_pid() == e1[s])
          d1 = d;
        else if (d->get_pid() == e2[s])
          d2 = d;
      }
      if (!d1 || !d2) continue;
      auto* dv = ti->GetVtx(d1->get_vtx_id());
      if (!dv) continue;
      const double xd = dv->get_x(), yd = dv->get_y(), zd = dv->get_z();
      const double P = std::sqrt(p->get_px() * p->get_px() + p->get_py() * p->get_py() + p->get_pz() * p->get_pz()),
                   L = std::sqrt((xd - x0) * (xd - x0) + (yd - y0) * (yd - y0) + (zd - z0) * (zd - z0));
      const double tau = P > 0 ? L * mv[s] / P / 0.0299792458 : 0, lxy = std::hypot(xd - x0, yd - y0);
      fprintf(
          fv,
          "%lld %d 1 %.5f %.5f %.4f %.5f %.5f %.5f %.5f %.5f %.4f %.4f %.5f 1  %d %.5f %.5f %.5f  %d %.5f %.5f %.5f\n",
          i, pid, x0, y0, z0, p->get_px(), p->get_py(), p->get_pz(), xd, yd, zd, tau, lxy, d1->get_pid(), d1->get_px(),
          d1->get_py(), d1->get_pz(), d2->get_pid(), d2->get_px(), d2->get_py(), d2->get_pz());
      nvc[s]++;
    }
  }
  fclose(fv);
  fclose(ft);
  printf(
      "G4SIDE %s: events %ld | secondaries in truth %ld | primary K0S %ld (charged decay %ld) Lambda %ld (%ld) Lambdabar %ld (%ld) | charged pi/K/p primaries %ld\n",
      simf, nev, nsec, nv[0], nvc[0], nv[1], nvc[1], nv[2], nvc[2], ntr);
  f->Close();
}
