// [emb-mclass] vertex-finding efficiency per silicon-seed class for crossings 1-359 from the PYTHIA embedding (pyev.C trees):
// collision class from tdd = nominal DD silicon-seed count at the TRUE vertex (crossing c), data class thresholds (DD 5 7 9 11 14 17),
// |z_true| < 10 cm; vertex found = vertex in crossing c within 1 cm of z_true with >= 2 tracks.
// Samples per tune: MB embedding (event normalisation) and V0-triggered embedding split by content (events with a K0S / Lambda /
// Lambdabar of pT > 0.3 [V0EVPT of the set, applied by pyev.C], |eta|<1). Output text: VTXCLS <tune> <sample> class eff(found/all) n  (read by effclass_plot).
#include <TFile.h>
#include <cmath>
#include <cstdlib>
#include <TTree.h>
#include <TSystem.h>
#include <cstdio>
#include <string>
#include <vector>
void vtxcls(const char* ind, const char* out) {
  const int T[6] = {5, 7, 9, 11, 14, 17}; auto cl = [&](int n) { int c = 0; for (int k = 0; k < 6; k++) if (n >= T[k]) c = k + 1; return c; };
  // [emb-sel1] env VTXCLS_SEL=1: accepted vertex must also have |z_reco|<10 and be the only vertex in its crossing (nvc == 1), as the data selection
  const bool SEL = getenv("VTXCLS_SEL"); printf("VTXCLS sel %d\n", (int) SEL);
  FILE* fo = fopen(out, "w"); const char* tn[2] = {"det", "cra"}; const char* sn[4] = {"MB", "K0S", "Lambda", "Lambdabar"};
  for (int u = 0; u < 2; u++) for (int x = 0; x < 2; x++) { double N[4][8] = {{0}}, F[4][8] = {{0}};  // x 0: crossing 0 (pure inelastic sim, emulated bit 12 + vertex); 1: crossings 1-359 (embedding)
    for (const char* K : (x ? std::vector<const char*>{"M", "V"} : std::vector<const char*>{"I"})) { TString dir = Form("%s/%s", ind, K); void* dp = gSystem->OpenDirectory(dir); const char* e;
      while ((e = gSystem->GetDirEntry(dp))) { TString f = e; if (!f.BeginsWith("pe_") || !f.Contains(x ? Form("p%s", tn[u]) : Form("pe_%s_", tn[u]))) continue; TFile Fi(dir + "/" + f); TTree* t = (TTree*) Fi.Get("pe"); if (!t) continue;
        int found, ntrk, tdd, nK, nL, nA, mbdN, mbdS, nvc; float zt, vz; t->SetBranchAddress("nvc", &nvc); t->SetBranchAddress("vz", &vz); t->SetBranchAddress("mbdN", &mbdN); t->SetBranchAddress("mbdS", &mbdS); t->SetBranchAddress("found", &found); t->SetBranchAddress("ntrk", &ntrk); t->SetBranchAddress("tdd", &tdd); t->SetBranchAddress("zt", &zt);
        t->SetBranchAddress("nK", &nK); t->SetBranchAddress("nL", &nL); t->SetBranchAddress("nA", &nA);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (fabs(zt) > 10) continue; int c = cl(tdd); bool ok = found && ntrk >= 2 && (x || (mbdN > 0 && mbdS > 0)) && (!SEL || (nvc == 1 && fabs(vz) < 10)); std::vector<int> ss;
          if (K[0] == 'M') ss = {0}; else if (K[0] == 'I') { ss = {0}; if (nK) ss.push_back(1); if (nL) ss.push_back(2); if (nA) ss.push_back(3); } else { if (nK) ss.push_back(1); if (nL) ss.push_back(2); if (nA) ss.push_back(3); }
          for (int s : ss) { N[s][c]++; N[s][7]++; if (ok) { F[s][c]++; F[s][7]++; } } } }
      gSystem->FreeDirectory(dp); }
    for (int s = 0; s < 4; s++) for (int c = 0; c < 8; c++) { fprintf(fo, "VTXCLS %s %s %d %.5f %.0f %d\n", tn[u], sn[s], c, N[s][c] ? F[s][c] / N[s][c] : 0., N[s][c], x); printf("VTXCLS x%d %s %-9s class %d eff %.4f n %.0f\n", x, tn[u], sn[s], c, N[s][c] ? F[s][c] / N[s][c] : 0., N[s][c]); } }
  fclose(fo); }
