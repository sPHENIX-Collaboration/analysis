// [hf-p007] tq.C: track-quality summary from trkdiag3 output: embedded daughters (matched, pT 0.5-6) vs data tracks in the same events
void tq(const char* f, const char* tag) {
  TFile* F = TFile::Open(f); TTree* d = (TTree*) F->Get("d"); TTree* e = (TTree*) F->Get("e");
  const char* PB[4] = {"pt>=0.5&&pt<1", "pt>=1&&pt<2", "pt>=2&&pt<6", "pt>=0.5&&pt<6"};
  for (int b = 0; b < 4; b++) { const TString base = Form("matched==1&&%s&&k==1", PB[b]); const double n = d->GetEntries(base), nq = d->GetEntries(base + "&&bq<5"), ni = d->GetEntries(base + "&&biv==1");
    printf("TQ %-7s emb  %-14s N %5.0f | chi2/ndf<5 %.3f +- %.3f | in-vertex %.3f +- %.3f\n", tag, PB[b], n, nq / n, sqrt(nq * (n - nq) / n) / n, ni / n, sqrt(ni * (n - ni) / n) / n); }
  e->Draw("n:nq5:niv", "k==1", "goff"); double s[3] = {0}; for (Long64_t i = 0; i < e->GetSelectedRows(); i++) { s[0] += e->GetV1()[i]; s[1] += e->GetV2()[i]; s[2] += e->GetV3()[i]; }
  printf("TQ %-7s data pT 0.5-6 (same events) N %.0f | chi2/ndf<5 %.4f | in-vertex %.4f | per event %.1f\n", tag, s[0], s[1] / s[0], s[2] / s[0], s[0] / e->GetSelectedRows()); }
