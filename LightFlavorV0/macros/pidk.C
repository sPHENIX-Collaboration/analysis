// pidk.C -- data-driven efficiency of the K0S dE/dx cut (both pion legs within n sigma of the pion band), per pT bin of CV::PB,
// for n = 2.5, 3, 3.5 and for the p+p bands (CV::I7MU/I7SG) and, optionally, the O+O bands of a band file.
// Input list: one KFParticle pipi file per line. Selection: CV::Eval mode 2 (all cuts, no crossing requirement), |y| <= 0.5,
// pT from CV::ptk_min(); crossing classes are reported separately (x0 = both tracks in crossing 0, xx = both in 1-359).
// Yield = signal-window count minus the linear interpolation of the two sidebands (cutvars.h windows), as the p+p pideff macro.
#include "cutvars.h"
#include <TFile.h>
#include <TSystem.h>
#include <TString.h>
#include <TTree.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
namespace PK {
double BMU[24], BSG[24]; int BN = 0;
inline bool inband(const double *mu, const double *sg, double p, double d, double n)
{ const int j = p < 0.2 ? 0 : std::min(23, (int) ((p - 0.2) / 0.1)); return std::fabs(d - mu[j]) < n * sg[j]; }
}  // namespace PK
void pidk(const char *list, const char *bandfile, const char *out)
{
  gSystem->Setenv("CV_PID7", "3");  // books the dE/dx formulas; the cuts are applied here
  if (bandfile && *bandfile) { std::ifstream ib(bandfile); std::string leg; int b; double mu, sg; while (ib >> leg >> b >> mu >> sg) { if (leg == "pi" && b >= 0 && b < 24) { PK::BMU[b] = mu; PK::BSG[b] = sg; PK::BN++; } } }
  const double NS[3] = {2.5, 3.0, 3.5}; const int NB = CV::NB;
  // [x class][band set][n sigma or -1 = no cut][pT bin][mass region]
  static double C[2][2][4][40][3] = {{{{{0}}}}};
  std::ifstream in(list); std::string f; long nf = 0, ncand = 0;
  while (std::getline(in, f))
  {
    if (f.empty()) { continue; }
    TFile *F = TFile::Open(f.c_str()); TTree *K = F && !F->IsZombie() ? (TTree *) F->Get("DecayTree") : nullptr; if (!K) { delete F; continue; }
    CV::Eval e(K, "K_S0", 2); e.pid7 = 0; auto val = [&](int q) { return e.f[q]->EvalInstance(); };
    for (Long64_t i = 0, n = K->GetEntries(); i < n; i++)
    { K->LoadTree(i); if (e.f[0]->GetNdata() <= 0) { continue; }
      double pt, y, mass; if (e.allpass(pt, y, mass) < 0) { continue; }
      if (pt < CV::ptk_min() - 1e-9 || pt >= CV::PB[NB] || std::fabs(y) > 0.5) { continue; }
      const int c1 = (int) val(CV::Eval::CR1), c2 = (int) val(CV::Eval::CR2); int xc = -1;
      if (c1 == 0 && c2 == 0) { xc = 0; } else if (c1 >= 1 && c1 <= 359 && c2 >= 1 && c2 <= 359) { xc = 1; } else { continue; }
      int b = -1; for (int k = 0; k < NB; k++) { if (pt >= CV::PB[k] && pt < CV::PB[k + 1]) { b = k; } } if (b < 0) { continue; }
      int r = -1; for (int k = 0; k < 3; k++) { if (mass >= CV::WK[k][0] && mass < CV::WK[k][1]) { r = k; } } if (r < 0) { continue; }
      ncand++;
      const double p1 = val(CV::Eval::PM1), d1 = val(CV::Eval::DE1), p2 = val(CV::Eval::PM2), d2 = val(CV::Eval::DE2);
      for (int bs = 0; bs < 2; bs++)
      { if (bs == 1 && PK::BN != 24) { continue; } const double *mu = bs ? PK::BMU : CV::I7MU, *sg = bs ? PK::BSG : CV::I7SG;
        C[xc][bs][0][b][r]++;
        for (int q = 0; q < 3; q++) { if (PK::inband(mu, sg, p1, d1, NS[q]) && PK::inband(mu, sg, p2, d2, NS[q])) { C[xc][bs][1 + q][b][r]++; } } }
    }
    delete F; nf++;
  }
  FILE *O = fopen(out, "w"); auto P = [&](const char *fmt, auto... a) { fprintf(O, fmt, a...); printf(fmt, a...); };
  auto yld = [&](const double *c, double &e) { const double wS = CV::WK[0][1] - CV::WK[0][0], wL = CV::WK[1][1] - CV::WK[1][0], wR = CV::WK[2][1] - CV::WK[2][0];
    const double cS = 0.5 * (CV::WK[0][0] + CV::WK[0][1]), cL = 0.5 * (CV::WK[1][0] + CV::WK[1][1]), cR = 0.5 * (CV::WK[2][0] + CV::WK[2][1]);
    const double aR = (cS - cL) / (cR - cL), aL = 1 - aR; const double s = c[0] - wS * (aL * c[1] / wL + aR * c[2] / wR);
    e = std::sqrt(std::max(0., c[0]) + std::pow(wS * aL / wL, 2) * c[1] + std::pow(wS * aR / wR, 2) * c[2]); return s; };
  P("PIDK files %ld candidates %ld | band file %s (%d pion bins)\n", nf, ncand, bandfile && *bandfile ? bandfile : "-", PK::BN);
  P("PIDK | crossings | bands | pT | S no cut | S 2.5 sigma | eff | S 3 sigma | eff | S 3.5 sigma | eff\n");
  for (int xc = 0; xc < 2; xc++) { for (int bs = 0; bs < 2; bs++) { if (bs == 1 && PK::BN != 24) { continue; }
      for (int b = -1; b < NB; b++)
      { double c[4][3] = {{0}}; for (int q = 0; q < 4; q++) { for (int r = 0; r < 3; r++) { if (b < 0) { for (int k = 0; k < NB; k++) { c[q][r] += C[xc][bs][q][k][r]; } } else { c[q][r] = C[xc][bs][q][b][r]; } } }
        double e0, e1, e2, e3; const double y0 = yld(c[0], e0), y1 = yld(c[1], e1), y2 = yld(c[2], e2), y3 = yld(c[3], e3); if (y0 < 20) { continue; }
        auto rr = [&](double y, double ee) { return y0 > 0 ? y / y0 : 0.; };
        P("PIDK | %s | %s | %s | %.0f +- %.0f | %.0f | %.4f | %.0f | %.4f | %.0f | %.4f\n", xc ? "1-359" : "0", bs ? "O+O" : "p+p",
          b < 0 ? "all" : Form("%.1f-%.1f", CV::PB[b], CV::PB[b + 1]), y0, e0, y1, rr(y1, e1), y2, rr(y2, e2), y3, rr(y3, e3)); } } }
  P("PIDK END\n"); fclose(O);
}
