// [hf-emb8q] effcmp.C: D+- embedding efficiency with common denominators, from dmatchP files (effD/effD2 output: trees gen, cand)
// usage: effcmp("list of dmatch files", "tag")
#include <TFile.h>
#include <TTree.h>
#include <fstream>
#include <set>
#include <cmath>
void effcmp(const char* lst, const char* tag) {
  std::ifstream L(lst); std::string f; long nf = 0;
  // [definition][mode]: 0 all generated, 1 data vertex ok, 2 vertex ok && |y|<1, 3 = 2 && all daughters |eta|<1.1 && pT>0.2
  double n[4][2] = {}, m[4][2] = {};
  while (L >> f) { TFile* F = TFile::Open(f.c_str()); if (!F || F->IsZombie()) continue; TTree* g = (TTree*) F->Get("gen"); TTree* c = (TTree*) F->Get("cand"); if (!g) { F->Close(); continue; } nf++;
    std::set<int> got; if (c) { int mt, mg; c->SetBranchAddress("matched", &mt); c->SetBranchAddress("mgen", &mg); for (Long64_t i = 0; i < c->GetEntries(); i++) { c->GetEntry(i); if (mt) got.insert(mg); } }
    int mode, vok, nd; double y, dpt[3], deta[3]; g->SetBranchAddress("mode", &mode); g->SetBranchAddress("vok", &vok); g->SetBranchAddress("y", &y); g->SetBranchAddress("nd", &nd);
    g->SetBranchAddress("dpt", dpt); g->SetBranchAddress("deta", deta);
    for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); const bool hit = got.count(i); bool acc = true; for (int k = 0; k < 3; k++) if (!(dpt[k] > 0.2 && fabs(deta[k]) < 1.1)) acc = false;
      const bool d[4] = {true, vok == 1, vok == 1 && fabs(y) < 1, vok == 1 && fabs(y) < 1 && acc};
      for (int k = 0; k < 4; k++) if (d[k]) { n[k][mode]++; if (hit) m[k][mode]++; } }
    F->Close(); }
  const char* nm[4] = {"all generated", "data vertex ok", "vtx ok, |y|<1", "vtx ok, |y|<1, daughters pT>0.2 |eta|<1.1"};
  for (int k = 0; k < 4; k++) { const double N = n[k][0] + n[k][1], M = m[k][0] + m[k][1];
    auto e = [](double a, double b) { return b > 0 ? a / b : 0.; }; auto er = [](double a, double b) { return b > 0 ? std::sqrt(std::max(a, 1.) * (1 - a / b)) / b : 0.; };
    printf("EFFCMP %-10s files %4ld | %-42s | all %6.0f/%7.0f = %.4f +- %.4f | x0 %.4f +- %.4f | x1-359 %.4f +- %.4f\n", tag, nf, nm[k], M, N, e(M, N), er(M, N),
           e(m[k][0], n[k][0]), er(m[k][0], n[k][0]), e(m[k][1], n[k][1]), er(m[k][1], n[k][1])); } }
