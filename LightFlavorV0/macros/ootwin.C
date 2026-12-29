// ootwin.C -- twin V0 candidates: the same decay reconstructed twice in one event.
// Candidates: CV::Eval allpass (set cuts, mode 2 = no crossing requirement), both tracks in the same crossing c (c = 0 or 1-359),
// pT K0S 0.2-4.5, Lambda 0.4-4.5; Lambda PID (3 sigma, p+p bands) applied.
// Pairs of candidates of the same species in the same event:
//   SAME    same two track IDs (the same pair stored twice)
//   SHARE   exactly one track ID in common (combinatorics; reported only)
//   TWINX   no common track, different crossings, |dpT|/pT < 2%, |deta| < 0.01, |dphi| < 0.01  (= split collision: the decay
//           tracks exist twice, once per crossing)
//   TWIN0   as TWINX but in the same crossing (duplicate tracks within one crossing)
// For TWINX also: |crossing difference| and whether both crossings have a vertex at the candidates' common primary-vertex z
// (nss table, 0.01 cm). Background subtraction: weight of each twin pair = signal-window/sideband weight of the first candidate
// (both are within 1 MeV in mass for true twins); fraction = twin pairs / all candidates, both background subtracted.
// list lines (oopilot list): "run seg ev_file nss_file pipi_file ppi_file"
#include "cutvars.h"
#include <TFile.h>
#include <TLeaf.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeFormula.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
namespace TW {
inline double bsw(double m, int s)
{
  const double (*W)[2] = s ? CV::WL : CV::WK; const double wS = W[0][1] - W[0][0], wL = W[1][1] - W[1][0], wR = W[2][1] - W[2][0];
  const double cS = 0.5 * (W[0][0] + W[0][1]), cL = 0.5 * (W[1][0] + W[1][1]), cR = 0.5 * (W[2][0] + W[2][1]), aR = (cS - cL) / (cR - cL), aL = 1 - aR;
  if (m >= W[0][0] && m < W[0][1]) { return 1; } if (m >= W[1][0] && m < W[1][1]) { return -wS * aL / wL; } if (m >= W[2][0] && m < W[2][1]) { return -wS * aR / wR; } return 0;
}
struct C { int s, c, id1, id2; double pt, eta, phi, m, pz; };
}  // namespace TW
void ootwin(const char *list, const char *tag)
{
  gSystem->Setenv("CV_PID7", "3");
  std::ifstream in(list); std::string line; long nfile = 0;
  // [species][0 = crossing 0, 1 = crossings 1-359]
  double S[3][2] = {{0}}, Ssig[3][2] = {{0}}, Tx[3] = {0}, T0[3][2] = {{0}}, Tsame[3][2] = {{0}}; long nTx[3] = {0}, nT0[3][2] = {{0}}, nSame[3][2] = {{0}}, nShare[3][2] = {{0}}, nTxv[3] = {0}, nTxnov[3] = {0};
  std::map<int, long> DC; double dm = 0; long ndm = 0;
  while (std::getline(in, line))
  {
    std::istringstream ss(line); std::string run, seg, fe, fk[2], fn; if (!(ss >> run >> seg >> fe >> fn >> fk[0] >> fk[1])) { continue; }
    std::map<long, std::vector<std::pair<int, double>>> VT;  // evt -> (crossing, z)
    if (!fn.empty()) { TFile *B = TFile::Open(fn.c_str()); TTree *tv = B && !B->IsZombie() ? (TTree *) B->Get("vtx") : nullptr;
      if (tv) { TLeaf *le = tv->GetLeaf("evt"), *lc = tv->GetLeaf("cross"), *lz = tv->GetLeaf("z"); for (long i = 0, n = tv->GetEntries(); i < n; i++) { tv->GetEntry(i); VT[(long) le->GetValue()].push_back({(int) lc->GetValue(), lz->GetValue()}); } } delete B; }
    std::map<long, std::vector<TW::C>> EV;
    for (int fi = 0; fi < 2; fi++)
    {
      TFile *kf = TFile::Open(fk[fi].c_str()); TTree *K = kf && !kf->IsZombie() ? (TTree *) kf->Get("DecayTree") : nullptr; if (!K) { delete kf; continue; } nfile++;
      const char *mo = fi ? "Lambda0" : "K_S0"; CV::Eval e(K, mo, 2); e.pid7 = 0;
      TTreeFormula fev("fev", "eventNumber", K), fpz("fpz", "primary_vertex_z", K), fi1("fi1", "track_1_track_ID", K), fi2("fi2", "track_2_track_ID", K), fet("fet", Form("%s_pseudorapidity", mo), K), fph("fph", Form("%s_phi", mo), K);
      auto val = [&](int q) { return e.f[q]->EvalInstance(); };
      for (Long64_t i = 0, n = K->GetEntries(); i < n; i++)
      {
        K->LoadTree(i); if (e.f[0]->GetNdata() <= 0) { continue; } double pt, y, mass; const int s = e.allpass(pt, y, mass); if (s < 0) { continue; }
        if (pt < (s ? 0.4 : 0.2) || pt >= 4.5) { continue; }
        const int c1 = (int) val(CV::Eval::CR1), c2 = (int) val(CV::Eval::CR2); if (c1 != c2 || c1 < 0 || c1 > 359) { continue; }
        if (s > 0 && !CV::pid7_ok(val(CV::Eval::PM2), val(CV::Eval::DE2), val(CV::Eval::PM1), val(CV::Eval::DE1), 3)) { continue; }
        EV[(long) fev.EvalInstance()].push_back({s, c1, (int) fi1.EvalInstance(), (int) fi2.EvalInstance(), pt, fet.EvalInstance(), fph.EvalInstance(), mass, fpz.EvalInstance()});
      }
      delete kf;
    }
    for (auto &[evt, v] : EV)
    {
      for (auto &a : v) { const double w = TW::bsw(a.m, a.s); S[a.s][a.c > 0] += w; Ssig[a.s][a.c > 0] += w == 1; }
      for (size_t i = 0; i < v.size(); i++) { for (size_t j = i + 1; j < v.size(); j++) { const TW::C &a = v[i], &b = v[j]; if (a.s != b.s) { continue; } const int x = a.c > 0;
          const int nsh = (a.id1 == b.id1) + (a.id2 == b.id2) + (a.id1 == b.id2) + (a.id2 == b.id1); const double w = TW::bsw(a.m, a.s);
          if (nsh >= 2 && a.c == b.c) { nSame[a.s][x]++; Tsame[a.s][x] += w; continue; } if (nsh == 1) { nShare[a.s][x]++; continue; } if (nsh) { continue; }
          double dphi = std::fabs(a.phi - b.phi); if (dphi > M_PI) { dphi = 2 * M_PI - dphi; }
          if (!(std::fabs(a.pt - b.pt) < 0.02 * a.pt && std::fabs(a.eta - b.eta) < 0.01 && dphi < 0.01)) { continue; }
          if (a.c == b.c) { nT0[a.s][x]++; T0[a.s][x] += w; continue; }
          nTx[a.s]++; Tx[a.s] += w; DC[std::abs(a.c - b.c)]++; if (w == 1) { dm += std::fabs(a.m - b.m); ndm++; }
          auto iv = VT.find(evt); if (iv != VT.end()) { bool va = false, vb = false; for (auto &u : iv->second) { if (std::fabs(u.second - a.pz) < 0.01) { va |= u.first == a.c; vb |= u.first == b.c; } } (va && vb ? nTxv : nTxnov)[a.s]++; } } }
    }
  }
  printf("OOTWIN %s files %ld (pipi + ppi)\n", tag, nfile);
  printf("OOTWIN %s | species | sample | S (bkg sub) | signal-window entries | SAME pairs (S) | SHARE pairs | TWIN same crossing pairs (S) | TWIN other crossing pairs (S) [x1-359 only] | twin fraction (S_twin / S)\n", tag);
  for (int s = 0; s < 3; s++) { for (int x = 0; x < 2; x++) {
      printf("OOTWIN %s | %-10s | %s | %.1f | %.0f | %ld (%.1f) | %ld | %ld (%.1f) | %s | %s\n", tag, CV::SPN[s], x ? "x1-359" : "x0", S[s][x], Ssig[s][x], nSame[s][x], Tsame[s][x], nShare[s][x], nT0[s][x], T0[s][x],
             x ? Form("%ld (%.1f); both crossings have a vertex at the PV z: %ld, not: %ld", nTx[s], Tx[s], nTxv[s], nTxnov[s]) : "-",
             S[s][x] > 0 ? Form("%.4f", (x ? Tx[s] + T0[s][x] : T0[s][x]) / S[s][x]) : "-"); } }
  printf("OOTWIN %s other-crossing twins: |crossing difference| counts:", tag); int k = 0; for (auto &[d, n] : DC) { if (k++ < 12) { printf(" %d:%ld", d, n); } } printf(" | mean |dm| in the signal window %.2f MeV (n %ld)\nOOTWIN END\n", ndm ? 1e3 * dm / ndm : 0., ndm);
}
