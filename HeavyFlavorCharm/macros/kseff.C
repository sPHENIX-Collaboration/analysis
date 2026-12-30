// [hf-p007 ks] kseff.C (2026-12-26): K0S efficiency of the embedding chunks of job_emb9ks.sh with the selections of the data K0S rate study (ksrate2.C).
// Input: list of chunk directories (dmatchP_<tag>.root = gen + cand trees of effKs.C, kfpP_<mode>_<tag>.root = KFParticle Ks tree, production cuts).
// Denominator: generated K0S (side file) with a target vertex (vok), |z| < 10 cm, |y| < 1, true pT in the bin; class x0 = crossing 0 (single K0S only),
// x1 = crossings 1-359. Numerator: generated K0S with at least one truth-matched candidate passing the level (reco quantities):
//   matched = any matched candidate (KFP production cuts)
//   class   = both tracks in the same crossing (0 for x0; 1-359 for x1), |z_PV| < 10 cm, mass 0.40-0.60, pT 0.5-3   (ksrate2.C event class E1)
//   L       = class + X. Dong's skim (DIRA > 0.995, L_xy > 0.5 cm, pair DCA < 0.2 cm, |DCA_xy| > 0.02 cm both tracks)  (ksrate2.C cut set L)
//   LS / LG = L with L_xy < 2 cm / >= 2 cm
//   D       = L + vertex chi2/ndf < 10, pair DCA < 0.015, both track pT > 0.5, both 3D PV-DCA > 0.01             (ksrate2.C cut set D)
//   DS / DG = D with L_xy < 2 cm / >= 2 cm
//   L1      = L + one vertex in the crossing (nPrimaryVerticesOfBC == 1)                                          (event class E0)
//   Lm      = L + |m - 0.4976| < 0.02
// Output lines: KSE tag class ptlo pthi level num den eff err | KSX tag class lxylo lxyhi level num den eff err (true L_xy bins, pT 0.5-3) | KSINFO.
#include <TFile.h>
#include <TTree.h>
#include <TTreeFormula.h>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
void kseff(const char* list, const char* tag) {
  const int NL = 10, NP = 4, NX = 5; const char* LN[NL] = {"matched", "class", "L", "LS", "LG", "D", "DS", "DG", "L1", "Lm"};
  const double PB[NP][2] = {{0.5, 1}, {1, 2}, {2, 3}, {0.5, 3}}; const double XB[NX + 1] = {0, 0.5, 2, 4.5, 10, 1e9};
  static long den[2][NP], num[2][NP][NL], denx[2][NX], numx[2][NX][NL]; long nch = 0, ngen = 0, ncand = 0, nmat = 0, nbadk = 0, ndl = 0, nm = 0; std::map<int, long> mr; double sdl = 0, sdl2 = 0, sm = 0, sm2 = 0;
  const std::string base = "abs(primary_vertex_z)<10&&K_S0_mass>0.40&&K_S0_mass<0.60&&K_S0_pT>0.5&&K_S0_pT<3&&track_1_bunch_crossing==track_2_bunch_crossing";
  std::ifstream in(list); std::string d;
  while (in >> d) { const std::string T = d.substr(d.find_last_of('/') + 1), md = T.substr(0, T.find_first_of("0123456789"));   // sample name = text before the first digit (was: before the first '8', 0 candidates for run 79516)
    TFile* fm = TFile::Open((d + "/dmatchP_" + T + ".root").c_str()); if (!fm || fm->IsZombie()) continue; TTree* g = (TTree*) fm->Get("gen"); TTree* c = (TTree*) fm->Get("cand"); if (!g) { fm->Close(); continue; } nch++;
    int gm, gv; double gpt, gy, gl, gz; g->SetBranchAddress("mode", &gm); g->SetBranchAddress("vok", &gv); g->SetBranchAddress("pt", &gpt); g->SetBranchAddress("y", &gy); g->SetBranchAddress("lxy", &gl); g->SetBranchAddress("z", &gz);
    const Long64_t NG = g->GetEntries(); std::vector<int> vm(NG), vok(NG), lev(NG, 0); std::vector<double> vpt(NG), vl(NG);
    for (Long64_t i = 0; i < NG; i++) { g->GetEntry(i); vm[i] = gm; vok[i] = gv == 1 && fabs(gz) < 10 && fabs(gy) < 1; vpt[i] = gpt; vl[i] = gl; } ngen += NG;
    TFile* fk = TFile::Open((d + "/kfpP_" + md + "_" + T + ".root").c_str()); TTree* K = (fk && !fk->IsZombie()) ? (TTree*) fk->Get("DecayTree") : nullptr;
    if (K && c && K->GetEntries() == c->GetEntries()) {
      auto F = [&](const std::string& e) { return new TTreeFormula(e.c_str(), e.c_str(), K); };
      TTreeFormula *fb = F(base), *fx0 = F("track_1_bunch_crossing==0"), *fx1 = F("track_1_bunch_crossing>=1&&track_1_bunch_crossing<=359"),
                   *fs = F("K_S0_DIRA>0.995&&K_S0_decayLength_xy>0.5&&track_1_track_2_DCA<0.2&&abs(track_1_PV_DCA_xy)>0.02&&abs(track_2_PV_DCA_xy)>0.02"),
                   *fd = F("K_S0_chi2/K_S0_nDoF<10&&track_1_track_2_DCA<0.015&&track_1_pT>0.5&&track_2_pT>0.5&&track_1_PV_DCA>0.01&&track_2_PV_DCA>0.01"),
                   *f1 = F("nPrimaryVerticesOfBC==1"), *fl = F("K_S0_decayLength_xy"), *fmass = F("K_S0_mass");
      int matched, mgen, mmode, mref; c->SetBranchAddress("matched", &matched); c->SetBranchAddress("mgen", &mgen); c->SetBranchAddress("mmode", &mmode); c->SetBranchAddress("mref", &mref);
      for (Long64_t i = 0; i < K->GetEntries(); i++) { c->GetEntry(i); ncand++; if (!matched || mgen < 0 || mgen >= NG) continue; K->GetEntry(i); nmat++; mr[mref]++;
        int bits = 1; const double rl = fl->EvalInstance(), ms = fmass->EvalInstance();
        if (fb->EvalInstance() != 0 && (mmode == 1 ? fx1 : fx0)->EvalInstance() != 0) { bits |= 2;
          if (fs->EvalInstance() != 0) { bits |= 4; bits |= rl < 2 ? 8 : 16; if (fd->EvalInstance() != 0) { bits |= 32; bits |= rl < 2 ? 64 : 128; } if (f1->EvalInstance() != 0) bits |= 256; if (fabs(ms - 0.497611) < 0.02) bits |= 512;
            sdl += rl - vl[mgen]; sdl2 += (rl - vl[mgen]) * (rl - vl[mgen]); ndl++; sm += ms; sm2 += ms * ms; nm++; } }
        lev[mgen] |= bits; }
    } else if (K) nbadk++;
    for (Long64_t i = 0; i < NG; i++) { if (!vok[i]) continue; const int m = vm[i] ? 1 : 0;
      for (int p = 0; p < NP; p++) if (vpt[i] >= PB[p][0] && vpt[i] < PB[p][1]) { den[m][p]++; for (int l = 0; l < NL; l++) if (lev[i] & (1 << l)) num[m][p][l]++; }
      if (vpt[i] >= 0.5 && vpt[i] < 3) for (int x = 0; x < NX; x++) if (vl[i] >= XB[x] && vl[i] < XB[x + 1]) { denx[m][x]++; for (int l = 0; l < NL; l++) if (lev[i] & (1 << l)) numx[m][x][l]++; } }
    if (fk) fk->Close(); fm->Close(); }
  printf("KSINFO %s chunks %ld | generated %ld | KFP candidates %ld | matched %ld | chunks with unequal tree lengths %ld | phi reference patterns (decay point + 10 x sense+ + 100 x sense-):", tag, nch, ngen, ncand, nmat, nbadk);
  for (auto& [k, v] : mr) printf(" %d:%ld", k, v);
  printf(" | level L: reco - true L_xy mean %.3f rms %.3f cm (N %ld), mass mean %.2f rms %.2f MeV\n", ndl ? sdl / ndl : 0., ndl ? std::sqrt(std::max(0., sdl2 / ndl - sdl * sdl / ndl / ndl)) : 0., ndl, nm ? sm / nm * 1e3 : 0., nm ? std::sqrt(std::max(0., sm2 / nm - sm * sm / nm / nm)) * 1e3 : 0.);
  for (int m = 0; m < 2; m++) { for (int p = 0; p < NP; p++) { if (!den[m][p]) continue; for (int l = 0; l < NL; l++) { const double e = double(num[m][p][l]) / den[m][p];
        printf("KSE %s x%d %.1f %.1f %s %ld %ld %.5f %.5f\n", tag, m, PB[p][0], PB[p][1], LN[l], num[m][p][l], den[m][p], e, std::sqrt(e * (1 - e) / den[m][p])); } }
    for (int x = 0; x < NX; x++) { if (!denx[m][x]) continue; for (int l = 0; l <= 2; l += 2) { const double e = double(numx[m][x][l]) / denx[m][x];
        printf("KSX %s x%d %.1f %.1f %s %ld %ld %.5f %.5f\n", tag, m, XB[x], x == NX - 1 ? 999. : XB[x + 1], LN[l], numx[m][x][l], denx[m][x], e, std::sqrt(e * (1 - e) / denx[m][x])); } } }
}
