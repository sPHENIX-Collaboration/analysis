// oopilotx.C -- O+O data-stage pilot, second look (new macro; macros/oopilot.C stays as it was run on pilot p1):
//  (a) crossings 1-359: the pile-up collisions of the readout window, analysed as crossing 0 in oopilot.C but WITHOUT centrality
//      (no MBD for those crossings) and without a trigger requirement (they are not the triggered crossing). Candidate selection
//      as the p+p crossings-1-359 work: CV::Eval::allpass mode 0 (both tracks in crossings 1-359, all cuts of the set), plus the
//      two tracks in the SAME crossing c and the candidate's primary vertex = a vertex of crossing c in the vertex table.
//      Class = seed class (config/oo_seedcls_edges.txt, na_dd ranges) of that vertex; normalisation = number of vertices of crossings
//      1-359 with |z| < 10 cm per seed class (one vertex = one collision; no vertex efficiency yet).
//      Readout windows of consecutive triggers can overlap: absolute crossing = GL1 bco of the event + crossing; a vertex / candidate
//      is used only from the first event of the segment in which its absolute crossing appears (duplicates counted and reported).
//  (b) vertex matching by z: primary_vertex_ID of the KFParticle candidates is not the vid of the vertex table (pilot p1 flag
//      "class-vertex ID but another z"); the vertex is found by |z_cand - z_table| < 0.01 cm, preferring the vertex in the crossing of
//      the tracks, then the one with vid = primary_vertex_ID.
//  (c) dE/dx of V0 daughters against the p+p bands (CV::I7MU/I7SG pions, CV::P7MU/P7SG protons), crossing 0 (accepted events,
//      vertex of crossing 0) and crossings 1-359 separately: signal window minus linearly interpolated sidebands entry by entry,
//      Gaussian fit per momentum bin of the p+p band -> O+O band table (OOXBAND lines).
// Input list: as oopilot.C (run seg ev nss pipi ppi [...]). Nothing is efficiency corrected: raw counts.
#include "cutvars.h"
#include <TF1.h>
#include <TFitResult.h>
#include <TH2D.h>
#include <TLeaf.h>
#include <TSystem.h>
#include <TTreeFormula.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
namespace OX {
struct Cls { int k; int nlo, nhi; };
struct V { int c, id, na, nt; double z; };
struct Y { double s = 0, b = 0, e = 0, nsig = 0; };
const double MPDG[3] = {0.497611, 1.115683, 1.115683};
inline double integ(TH1 *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6)); }
inline Y yield(TH1 *h, int s)
{
  const double (*W)[2] = s ? CV::WL : CV::WK; Y y; const double nS = integ(h, W[0][0], W[0][1]), nL = integ(h, W[1][0], W[1][1]), nR = integ(h, W[2][0], W[2][1]);
  const double wS = W[0][1] - W[0][0], wL = W[1][1] - W[1][0], wR = W[2][1] - W[2][0], cS = 0.5 * (W[0][0] + W[0][1]), cL = 0.5 * (W[1][0] + W[1][1]), cR = 0.5 * (W[2][0] + W[2][1]);
  const double aR = (cS - cL) / (cR - cL), aL = 1 - aR; y.nsig = nS; y.b = wS * (aL * nL / wL + aR * nR / wR); y.s = nS - y.b; y.e = std::sqrt(nS + std::pow(wS * aL / wL, 2) * nL + std::pow(wS * aR / wR, 2) * nR); return y;
}
// weight of a candidate of mass m in the background-subtracted daughter distributions: +1 signal window, -(interpolation weight) sidebands
inline double bsw(double m, int s)
{
  const double (*W)[2] = s ? CV::WL : CV::WK; const double wS = W[0][1] - W[0][0], wL = W[1][1] - W[1][0], wR = W[2][1] - W[2][0];
  const double cS = 0.5 * (W[0][0] + W[0][1]), cL = 0.5 * (W[1][0] + W[1][1]), cR = 0.5 * (W[2][0] + W[2][1]), aR = (cS - cL) / (cR - cL), aL = 1 - aR;
  if (m >= W[0][0] && m < W[0][1]) { return 1; } if (m >= W[1][0] && m < W[1][1]) { return -wS * aL / wL; } if (m >= W[2][0] && m < W[2][1]) { return -wS * aR / wR; } return 0;
}
inline bool gfit(TH1 *h, int s, double &m, double &em, double &sg, double &esg)
{
  Y y = yield(h, s); if (y.s < 150 || y.s < 5 * y.e) { return false; }
  const double lo = s ? 1.095 : 0.44, hi = s ? 1.14 : 0.56; TF1 f("oxf", "gaus(0)+pol1(3)", lo, hi); const double bw = h->GetBinWidth(1);
  f.SetParameters(y.s * bw / (2.5066 * (s ? 0.002 : 0.006)), MPDG[s], s ? 0.002 : 0.006, y.b / ((s ? 0.016 : 0.045) / bw), 0); f.SetParLimits(2, 0.0005, 0.03);
  TFitResultPtr r = h->Fit(&f, "QNLSR"); if ((int) r != 0) { return false; } m = f.GetParameter(1); em = f.GetParError(1); sg = std::fabs(f.GetParameter(2)); esg = f.GetParError(2); return true;
}
// Gaussian fit of a background-subtracted dE/dx slice around (mu0, sg0); iterated twice in +-2 sigma
inline bool bfit(TH1D *h, double mu0, double sg0, double &mu, double &emu, double &sg, double &esg, double &n)
{
  n = h->Integral(h->FindBin(mu0 - 3 * sg0), h->FindBin(mu0 + 3 * sg0)); if (n < 40) { return false; }
  mu = mu0; sg = sg0; for (int it = 0; it < 3; it++) { TF1 f("obf", "gaus", mu - 2 * sg, mu + 2 * sg); f.SetParameters(n * h->GetBinWidth(1) / (2.5066 * sg), mu, sg); TFitResultPtr r = h->Fit(&f, "QNSR"); if ((int) r != 0) { return false; }
    mu = f.GetParameter(1); emu = f.GetParError(1); sg = std::fabs(f.GetParameter(2)); esg = f.GetParError(2); if (!(sg > 0.2 * sg0 && sg < 3 * sg0)) { return false; } }
  return true;
}
}  // namespace OX
void oopilotx(const char *list, const char *clsfile, const char *outtxt, const char *outroot)
{
  TH1::AddDirectory(false);
  const double nsig = 3; gSystem->Setenv("CV_PID7", "3");
  std::vector<OX::Cls> C; { std::ifstream ic(clsfile); std::string l; while (std::getline(ic, l)) { if (l.empty() || l[0] == '#') { continue; } std::istringstream ss(l); OX::Cls c; double a, b; if (ss >> c.k >> a >> b >> c.nlo >> c.nhi) { C.push_back(c); } } }
  const int NCL = C.size(); FILE *F = fopen(outtxt, "w"); if (!F || NCL < 1) { printf("OOX cannot write %s or no classes in %s\n", outtxt, clsfile); return; }
  auto P = [&](const char *fmt, auto... a) { fprintf(F, fmt, a...); printf(fmt, a...); };
  auto cls = [&](int na) { for (auto &c : C) { if (na >= c.nlo && na <= c.nhi) { return c.k; } } return -1; };
  P("OOX config: seed classes %d (%s) | daughter |eta| cut %s, daughter pT cut %s, PID %.0f sigma | pT K0S 0.2-4.5, Lambda 0.4-4.5 | crossings 1-359, both tracks in the crossing of the vertex, |z_vtx| < 10\n", NCL, clsfile, getenv("CV_ETADAU") ? getenv("CV_ETADAU") : "none", getenv("CV_PTDAU") ? getenv("CV_PTDAU") : "0.2 (default)", nsig);
  const int NPT = 6; const double PTE[NPT + 1] = {0.2, 0.4, 0.6, 1.0, 1.5, 2.5, 4.5};
  auto mk = [](const char *n, int s) { TH1D *h = s ? new TH1D(n, "", 120, 1.08, 1.20) : new TH1D(n, "", 280, 0.38, 0.66); h->Sumw2(); return h; };
  // crossings 1-359: [species][class, NCL = all][variant A (mode 0 only), B (same crossing + vertex + first occurrence)][PID off, on]
  std::vector<TH1D *> hm(3 * (NCL + 1) * 2 * 2), hpt(3 * NPT), h0(3 * 2); auto ix = [&](int s, int k, int v, int p) { return ((s * (NCL + 1) + k) * 2 + v) * 2 + p; };
  for (int s = 0; s < 3; s++) { for (int k = 0; k <= NCL; k++) { for (int v = 0; v < 2; v++) { for (int p = 0; p < 2; p++) { hm[ix(s, k, v, p)] = mk(Form("mx_%s_s%d_%c_pid%d", CV::SPN[s], k, v ? 'B' : 'A', p), s); } } }
    for (int b = 0; b < NPT; b++) { hpt[s * NPT + b] = mk(Form("mxpt_%s_b%d", CV::SPN[s], b), s); } for (int p = 0; p < 2; p++) { h0[s * 2 + p] = mk(Form("m0_%s_pid%d", CV::SPN[s], p), s); } }
  // dE/dx: [leg 0 pion K0S, 1 proton Lambda, 2 antiproton Lambda-bar, 3 pion Lambda + Lambda-bar][crossing 0, 1-359], background subtracted
  TH2D *hd[4][2]; const char *LN[4] = {"pi_K0S", "p_Lambda", "pbar_Lambdabar", "pi_Lambda"};
  for (int j = 0; j < 4; j++) { for (int x = 0; x < 2; x++) { hd[j][x] = j == 1 || j == 2 ? new TH2D(Form("dedx_%s_x%d", LN[j], x), ";p;dE/dx", 11, 0.4, 2.6, 500, 0, 2500) : new TH2D(Form("dedx_%s_x%d", LN[j], x), ";p;dE/dx", 24, 0.2, 2.6, 200, 0, 1000); hd[j][x]->Sumw2(); } }
  std::vector<long> NV(NCL + 1, 0), NVc(NCL + 1, 0); long nvsplit = 0, nseg = 0, nbad = 0, nev = 0, nacc0 = 0, nv1 = 0, nvz = 0, nvdup = 0, nxsame = 0;
  long nc[3] = {0, 0, 0}, nsame[3] = {0, 0, 0}, nvm[3] = {0, 0, 0}, nvmid[3] = {0, 0, 0}, namb[3] = {0, 0, 0}, ndup[3] = {0, 0, 0}, nB[3] = {0, 0, 0}, nBp[3] = {0, 0, 0};
  long n0[3] = {0, 0, 0}, n0v[3] = {0, 0, 0}, n0id[3] = {0, 0, 0}; std::map<int, long> XC;
  std::ifstream in(list); std::string line;
  while (std::getline(in, line))
  {
    std::istringstream ss(line); int run, seg; std::string fe, fn, fk[2]; if (!(ss >> run >> seg >> fe >> fn >> fk[0] >> fk[1])) { continue; }
    TFile *A = TFile::Open(fe.c_str()), *B = TFile::Open(fn.c_str()); TTree *ev = A && !A->IsZombie() ? (TTree *) A->Get("ev") : nullptr, *tv = B && !B->IsZombie() ? (TTree *) B->Get("vtx") : nullptr;
    if (!ev || !tv) { nbad++; delete A; delete B; continue; } nseg++;
    // events: bco, crossing-0 acceptance (as oopilot.C)
    struct E { ULong64_t bco = 0; bool acc0 = false; }; std::map<long, E> EV;
    { TLeaf *le = ev->GetLeaf("evt"), *lb = ev->GetLeaf("bco"), *ls = ev->GetLeaf("scaled"), *lz = ev->GetLeaf("zmbd"), *lc = ev->GetLeaf("centile");
      for (long i = 0, n = ev->GetEntries(); i < n; i++) { ev->GetEntry(i); nev++; E e; e.bco = (ULong64_t) lb->GetValueLong64(); const ULong64_t sc = (ULong64_t) ls->GetValueLong64();
        e.acc0 = (((sc >> 12) & 1U) || ((sc >> 14) & 1U)) && std::fabs(lz->GetValue()) < 10 && lc->GetValue() >= 0; nacc0 += e.acc0; EV[(long) le->GetValue()] = e; } }
    // vertices, in event order; first event of each absolute crossing (segment-local)
    std::map<long, std::vector<OX::V>> VT; std::map<ULong64_t, long> first;
    { tv->SetBranchStatus("*", false); for (const char *b : {"evt", "cross", "ntrk", "na_dd", "z", "vid"}) { tv->SetBranchStatus(b, true); }
      TLeaf *le = tv->GetLeaf("evt"), *lc = tv->GetLeaf("cross"), *ln = tv->GetLeaf("ntrk"), *la = tv->GetLeaf("na_dd"), *lz = tv->GetLeaf("z"), *lv = tv->GetLeaf("vid");
      for (long i = 0, n = tv->GetEntries(); i < n; i++) { tv->GetEntry(i); VT[(long) le->GetValue()].push_back({(int) lc->GetValue(), (int) lv->GetValue(), (int) la->GetValue(), (int) ln->GetValue(), lz->GetValue()}); } }
    for (auto &[evt, vv] : VT) { auto ie = EV.find(evt); if (ie == EV.end()) { continue; } std::set<int> seen;
      for (auto &v : vv) { if (v.c < 1 || v.c > 359) { continue; } nv1++; if (!(std::fabs(v.z) < 10)) { continue; } nvz++; const ULong64_t key = ie->second.bco + v.c;
        auto it = first.find(key); if (it == first.end()) { first[key] = evt; } else if (it->second != evt) { nvdup++; continue; }
        const int k = cls(std::max(0, v.na)); if (k >= 0) { NV[k]++; } NV[NCL]++;
        // split collisions: a vertex at the same z (0.01 cm) in another crossing of the event; cluster count = one per z, kept in the
        // crossing of its vertex with the most tracks (alternative normalisation)
        bool split = false, lead = true; for (auto &u : vv) { if (&u == &v || std::fabs(u.z - v.z) >= 0.01) { continue; } if (u.c != v.c) { split = true; } if (u.nt > v.nt || (u.nt == v.nt && u.id < v.id)) { lead = false; } }
        nvsplit += split; if (lead) { if (k >= 0) { NVc[k]++; } NVc[NCL]++; } } }
    for (int fi = 0; fi < 2; fi++)
    {
      TFile *kf = TFile::Open(fk[fi].c_str()); TTree *K = kf && !kf->IsZombie() ? (TTree *) kf->Get("DecayTree") : nullptr; if (!K) { delete kf; continue; }
      CV::Eval e(K, fi ? "Lambda0" : "K_S0", 2); e.pid7 = 0; TTreeFormula fev("fev", "eventNumber", K), fpv("fpv", "primary_vertex_ID", K), fpz("fpz", "primary_vertex_z", K); auto val = [&](int q) { return e.f[q]->EvalInstance(); };
      for (Long64_t i = 0, n = K->GetEntries(); i < n; i++)
      {
        K->LoadTree(i); if (e.f[0]->GetNdata() <= 0 || fev.GetNdata() <= 0) { continue; } double pt, y, mass; const int s = e.allpass(pt, y, mass); if (s < 0) { continue; }
        if (pt < (s ? 0.4 : 0.2) || pt >= 4.5) { continue; }
        const int c1 = (int) val(CV::Eval::CR1), c2 = (int) val(CV::Eval::CR2); const long evt = (long) fev.EvalInstance(); const double pz = fpz.EvalInstance(); const int pid0 = (int) fpv.EvalInstance();
        const double pp = val(CV::Eval::PM2), dp = val(CV::Eval::DE2), pi = val(CV::Eval::PM1), di = val(CV::Eval::DE1); const bool pid = s == 0 || CV::pid7_ok(pp, dp, pi, di, nsig);
        auto ie = EV.find(evt); auto iv = VT.find(evt);
        // vertex of the candidate: |dz| < 0.01 cm, preferring crossing c1, then vid = primary_vertex_ID
        const OX::V *vb = nullptr; int nz = 0; if (iv != VT.end()) { for (auto &v : iv->second) { if (std::fabs(v.z - pz) >= 0.01) { continue; } nz++; if (!vb || (v.c == c1 && vb->c != c1) || (v.c == vb->c && v.id == pid0 && vb->id != pid0)) { vb = &v; } } }
        auto dfill = [&](int x) { const double w = OX::bsw(mass, s); if (w == 0) { return; } if (s == 0) { hd[0][x]->Fill(pi, di, w); hd[0][x]->Fill(pp, dp, w); } else { hd[3][x]->Fill(pi, di, w); hd[s][x]->Fill(pp, dp, w); } };
        if (c1 == 0 && c2 == 0)
        { // crossing 0: check of the z matching and dE/dx only
          if (ie == EV.end() || !ie->second.acc0) { continue; } n0[s]++; if (!vb || vb->c != 0) { continue; } n0v[s]++; n0id[s] += vb->id == pid0;
          for (int p = 0; p < 2; p++) { if (!p || pid) { h0[s * 2 + p]->Fill(mass); } } dfill(0); continue;
        }
        if (!(c1 > 0 && c1 < 360 && c2 > 0 && c2 < 360)) { continue; } nc[s]++;  // = allpass mode 0
        for (int p = 0; p < 2; p++) { if (!p || pid) { hm[ix(s, NCL, 0, p)]->Fill(mass); } }
        if (c1 != c2) { continue; } nsame[s]++; XC[c1]++; if (!vb || vb->c != c1 || ie == EV.end()) { continue; } nvm[s]++; nvmid[s] += vb->id == pid0; namb[s] += nz > 1; if (!(std::fabs(vb->z) < 10)) { continue; }
        auto it = first.find(ie->second.bco + c1); if (it == first.end() || it->second != evt) { ndup[s]++; continue; }
        nB[s]++; nBp[s] += pid; const int k = cls(std::max(0, vb->na));
        for (int p = 0; p < 2; p++) { if (p && !pid) { continue; } if (k >= 0) { hm[ix(s, k, 1, p)]->Fill(mass); } hm[ix(s, NCL, 1, p)]->Fill(mass); }
        if (pid) { for (int b = 0; b < NPT; b++) { if (pt >= PTE[b] && pt < PTE[b + 1]) { hpt[s * NPT + b]->Fill(mass); } } }
        dfill(1);
      }
      delete kf;
    }
    delete A; delete B;
  }
  P("OOX segments read %ld, unreadable %ld | events %ld, crossing-0 accepted %ld | vertices in crossings 1-359: %ld, |z| < 10: %ld, of these in an earlier event of the segment (overlapping readout, dropped): %ld\n", nseg, nbad, nev, nacc0, nv1, nvz, nvdup);
  P("OOX vertices used for the normalisation (x1-359, |z| < 10, first occurrence) %ld | with a vertex at the same z (0.01 cm) in another crossing of the event: %ld | z-clusters (alternative count) %ld\n", NV[NCL], nvsplit, NVc[NCL]);
  for (int s = 0; s < 3; s++) { P("OOX %-10s crossings 1-359 (mode 0) %ld | same crossing %ld | vertex of that crossing found by z %ld (vid = primary_vertex_ID: %ld; more than one vertex at that z: %ld) | dropped as duplicate crossing %ld | used (B) %ld, PID pass %ld\n", CV::SPN[s], nc[s], nsame[s], nvm[s], nvmid[s], namb[s], ndup[s], nB[s], nBp[s]); }
  for (int s = 0; s < 3; s++) { P("OOX %-10s crossing 0, accepted events: %ld | vertex of crossing 0 found by z %ld (vid = primary_vertex_ID: %ld)\n", CV::SPN[s], n0[s], n0v[s], n0id[s]); }
  { long a = 0, b = 0; for (auto &[c, n] : XC) { (c <= 179 ? a : b) += n; } P("OOX same-crossing candidates in crossings 1-179: %ld, 180-359: %ld\n", a, b); }
  P("OOX inclusive | sample | species | variant | PID | signal-window counts | S | error | S/B | S per vertex (x1-359) or accepted event (x0) | fit mean [MeV] | fit sigma [MeV]\n");
  auto line_ = [&](const char *smp, TH1D *h, int s, char v, int p, double norm) { OX::Y y = OX::yield(h, s); double m = 0, em = 0, sg = 0, esg = 0; const bool ok = OX::gfit(h, s, m, em, sg, esg);
    P("OOX inclusive | %s | %-10s | %c | %s | %.0f | %.1f | %.1f | %.2f | %.6f | %s | %s\n", smp, CV::SPN[s], v, s ? (p ? "on" : "off") : "-", y.nsig, y.s, y.e, (y.b > 0 && y.s > 0) ? y.s / y.b : 0., norm > 0 ? y.s / norm : 0., ok ? Form("%.2f +- %.2f", 1e3 * m, 1e3 * em) : "-", ok ? Form("%.2f +- %.2f", 1e3 * sg, 1e3 * esg) : "-"); };
  for (int s = 0; s < 3; s++) { for (int p = 0; p < (s ? 2 : 1); p++) { line_("x0", h0[s * 2 + p], s, 'z', p, nacc0); line_("x1-359", hm[ix(s, NCL, 0, p)], s, 'A', p, NV[NCL]); line_("x1-359", hm[ix(s, NCL, 1, p)], s, 'B', p, NV[NCL]); } }
  P("OOX pT bins x1-359 (B, PID on) | species | pT | S | error | S/B | fit mean [MeV] | fit sigma [MeV]\n");
  for (int s = 0; s < 3; s++) { for (int b = s ? 1 : 0; b < NPT; b++) { TH1D *h = hpt[s * NPT + b]; OX::Y y = OX::yield(h, s); double m = 0, em = 0, sg = 0, esg = 0; const bool ok = OX::gfit(h, s, m, em, sg, esg);
      P("OOX pT | %-10s | %.1f-%.1f | %.1f | %.1f | %.2f | %s | %s\n", CV::SPN[s], PTE[b], PTE[b + 1], y.s, y.e, (y.b > 0 && y.s > 0) ? y.s / y.b : 0., ok ? Form("%.2f +- %.2f", 1e3 * m, 1e3 * em) : "-", ok ? Form("%.2f +- %.2f", 1e3 * sg, 1e3 * esg) : "-"); } }
  P("OOX seed classes x1-359 (B, PID on) | class | seed count | vertices | K0S: S, error, S/B, 1e3 S/vertex | Lambda: S, error, S/B, 1e3 S/vertex | Lambda-bar: S, error, S/B, 1e3 S/vertex | Lambda-bar / Lambda (raw)\n");
  int nlow[3] = {0, 0, 0};
  for (int k = 0; k <= NCL; k++) { const long nv = NV[k]; OX::Y y[3]; for (int s = 0; s < 3; s++) { y[s] = OX::yield(hm[ix(s, k, 1, 1)], s); if (k < NCL && !(y[s].s > 5 * y[s].e)) { nlow[s]++; } }
    const double rat = y[1].s > 0 ? y[2].s / y[1].s : 0, er = y[1].s > 0 && y[2].s > 0 ? rat * std::hypot(y[1].e / y[1].s, y[2].e / y[2].s) : 0; std::string rg = k == NCL ? "all" : Form("%d-%d", C[k].nlo, C[k].nhi);
    P("OOX seed | %2d | %s | %ld (z-clusters %ld) | %.1f %.1f %.2f %.3f | %.1f %.1f %.2f %.3f | %.1f %.1f %.2f %.3f | %.3f +- %.3f\n", k, rg.c_str(), nv, NVc[k], y[0].s, y[0].e, (y[0].b > 0 && y[0].s > 0) ? y[0].s / y[0].b : 0., nv ? 1e3 * y[0].s / nv : 0.,
      y[1].s, y[1].e, (y[1].b > 0 && y[1].s > 0) ? y[1].s / y[1].b : 0., nv ? 1e3 * y[1].s / nv : 0., y[2].s, y[2].e, (y[2].b > 0 && y[2].s > 0) ? y[2].s / y[2].b : 0., nv ? 1e3 * y[2].s / nv : 0., rat, er); }
  for (int s = 0; s < 3; s++) { if (nlow[s]) { P("OOX FLAG %s: %d of %d seed classes (x1-359) with S below 5 times its error\n", CV::SPN[s], nlow[s], NCL); } }
  // O+O dE/dx bands
  P("OOXBAND leg | sample | p bin | p range | entries (+-3 sigma_pp, bkg subtracted) | mu_pp | sigma_pp | mu_OO +- err | sigma_OO +- err | (mu_OO - mu_pp) / sigma_pp | sigma_OO / sigma_pp\n");
  TFile *O = TFile::Open(outroot, "RECREATE");
  for (int j = 0; j < 4; j++) { for (int x = 0; x < 3; x++) { TH2D *h2 = x < 2 ? hd[j][x] : (TH2D *) hd[j][0]->Clone(Form("dedx_%s_xall", LN[j])); if (x == 2) { h2->Add(hd[j][1]); } double sw = 0, swd = 0, swr = 0;
      for (int b = 1; b <= h2->GetNbinsX(); b++) { TH1D *sl = h2->ProjectionY(Form("%s_b%d", h2->GetName(), b), b, b); const int q = b - 1; const bool pr = j == 1 || j == 2; const double mu0 = pr ? CV::P7MU[q] : CV::I7MU[q], sg0 = pr ? CV::P7SG[q] : CV::I7SG[q];
        double mu = 0, emu = 0, sg = 0, esg = 0, n = 0; const bool ok = OX::bfit(sl, mu0, sg0, mu, emu, sg, esg, n); const double lo = h2->GetXaxis()->GetBinLowEdge(b), hi = h2->GetXaxis()->GetBinUpEdge(b);
        if (ok) { const double w = 1 / (emu * emu); sw += w; swd += w * (mu - mu0) / sg0; swr += w * sg / sg0; }
        P("OOXBAND %s | %s | %d | %.1f-%.1f | %.0f | %.1f | %.1f | %s | %s | %s | %s\n", LN[j], x == 0 ? "x0" : x == 1 ? "x1-359" : "all", q, lo, hi, n, mu0, sg0, ok ? Form("%.1f +- %.1f", mu, emu) : "-", ok ? Form("%.1f +- %.1f", sg, esg) : "-", ok ? Form("%+.2f", (mu - mu0) / sg0) : "-", ok ? Form("%.2f", sg / sg0) : "-");
        O->cd(); sl->Write(); }
      P("OOXBAND %s | %s | mean over fitted bins (weight 1/err^2): shift %+.2f sigma_pp, width ratio %.2f\n", LN[j], x == 0 ? "x0" : x == 1 ? "x1-359" : "all", sw > 0 ? swd / sw : 0., sw > 0 ? swr / sw : 0.); O->cd(); h2->Write(); } }
  for (auto *h : hm) { h->Write(); } for (auto *h : hpt) { h->Write(); } for (auto *h : h0) { h->Write(); } O->Close();
  P("OOX END\n"); fclose(F);
}
