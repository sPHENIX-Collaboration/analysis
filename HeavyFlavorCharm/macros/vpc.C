// [hf-dplus-note] vpc.C (2026-12-26): reconstructed vertices per embedded collision from the ev trees of pyeff.C (one row per embedded event).
// Per sample, events with |z0| < 10 cm: mean of nxc (vertices with >= 2 tracks, |z| < 10 cm in the embedded crossing), of nctl (the same in the
// data-only control crossing), of nxc - nctl and of nxc - nctl / 0.925 (0.925 = filled fraction of the control crossings stated in the pyeff.C header),
// each with the error of the mean from the event-by-event spread.
#include <TFile.h>
#include <TTree.h>
#include <cmath>
#include <cstdio>
void vpc() {
  const char* O = getenv("HFC_VPC_TOP") ? getenv("HFC_VPC_TOP") : ".";
  const char* F[4] = {"emb9py_dplus/ana_final/pyeff_81556.root", "emb9py_dplus/ana_final/pyeff_80908.root", "emb10ks/ana_vtx/pyeff_81556.root", "emb10ks/ana_vtx/pyeff_80908.root"};
  const char* T[4] = {"pyd81556", "pyd80908", "pyks81556", "pyks80908"};
  for (int i = 0; i < 4; i++) {
    TFile* f = TFile::Open(Form("%s/%s", O, F[i])); if (!f || f->IsZombie()) { printf("VPC %s cannot open\n", T[i]); continue; }
    TTree* t = (TTree*) f->Get("ev"); if (!t) { printf("VPC %s no ev tree\n", T[i]); continue; }
    int nxc, nctl, found, alone; float z0; t->SetBranchAddress("nxc", &nxc); t->SetBranchAddress("nctl", &nctl); t->SetBranchAddress("found", &found); t->SetBranchAddress("alone", &alone); t->SetBranchAddress("z0", &z0);
    double n = 0, s[4] = {0}, q[4] = {0}, nf = 0, na = 0; const long ne = t->GetEntries();
    for (long j = 0; j < ne; j++) { t->GetEntry(j); if (fabs(z0) >= 10) continue; const double v[4] = {double(nxc), double(nctl), double(nxc - nctl), nxc - nctl / 0.925};
      n++; nf += found; na += alone; for (int k = 0; k < 4; k++) { s[k] += v[k]; q[k] += v[k] * v[k]; } }
    double m[4], e[4]; for (int k = 0; k < 4; k++) { m[k] = s[k] / n; e[k] = sqrt((q[k] / n - m[k] * m[k]) / n); }
    printf("VPC %s entries %ld N %.0f | nxc %.4f +- %.4f | nctl %.4f +- %.4f | nxc-nctl %.4f +- %.4f | nxc-nctl/0.925 %.4f +- %.4f | found %.4f alone %.4f\n", T[i], ne, n, m[0], e[0], m[1], e[1], m[2], e[2], m[3], e[3], nf / n, na / n);
    f->Close(); }
}
