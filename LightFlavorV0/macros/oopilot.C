// oopilot.C -- check of the O+O data-stage pilot (prod/oo/job_oodata.sh outputs): K0S, Lambda, Lambda-bar mass peaks per event
// class with the candidate selection of the p+p work (macros/cutvars.h, CV::Eval::allpass: all cuts of the set, CV_ETADAU /
// CV_PTDAU from the environment) and BOTH tracks in crossing 0 (the triggered crossing of O+O; p+p data used crossings 1-359).
// Input list, one segment per line:  run seg ev-file nss-file pipi-file ppi-file [reference ev-file reference nss-file]
// Events: GL1 scaled bit 12 or 14, |z_MBD| < 10 cm, centile available (as macros/ooedges.C). Class vertex of an event = its
// crossing-0 vertex with the most tracks; seed count = na_dd of that vertex (0 if none). Classes: config/oo_seedcls_edges.txt.
// Candidate variants: A = every selected crossing-0 candidate of an accepted event; B = A with the candidate's primary vertex
// being the class vertex. Lambda / Lambda-bar: without and with the s7 dE/dx cut (3 sigma, p+p bands of cutvars.h).
// Yield = signal window minus sidebands (windows of cutvars.h; background density interpolated linearly between the sideband
// centres to the centre of the signal window). pT: K0S 0.2-4.5, Lambda / Lambda-bar 0.4-4.5 GeV/c, |y| <= 0.5.
// Nothing here is corrected for efficiency: the numbers are raw counts per accepted event.
#include "cutvars.h"
#include <TCanvas.h>
#include <TFitResult.h>
#include <TLatex.h>
#include <TLeaf.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
namespace OP {
struct Cls { int k; double clo, chi; int nlo, nhi; };
struct Ev { int cc = -1, sc = -1, vid = -1; double z = -999; };
struct Y { double s = 0, b = 0, e = 0, nsig = 0; };
const double MPDG[3] = {0.497611, 1.115683, 1.115683};
inline double integ(TH1 *h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6)); }
inline Y yield(TH1 *h, int s)
{
  const double (*W)[2] = s ? CV::WL : CV::WK; Y y; const double nS = integ(h, W[0][0], W[0][1]), nL = integ(h, W[1][0], W[1][1]), nR = integ(h, W[2][0], W[2][1]);
  const double wS = W[0][1] - W[0][0], wL = W[1][1] - W[1][0], wR = W[2][1] - W[2][0], cS = 0.5 * (W[0][0] + W[0][1]), cL = 0.5 * (W[1][0] + W[1][1]), cR = 0.5 * (W[2][0] + W[2][1]);
  const double aR = (cS - cL) / (cR - cL), aL = 1 - aR; y.nsig = nS; y.b = wS * (aL * nL / wL + aR * nR / wR); y.s = nS - y.b; y.e = std::sqrt(nS + std::pow(wS * aL / wL, 2) * nL + std::pow(wS * aR / wR, 2) * nR); return y;
}
// Gaussian + straight line; returns false if there is too little signal or the fit fails
inline bool gfit(TH1 *h, int s, double &m, double &em, double &sg, double &esg)
{
  Y y = yield(h, s); if (y.s < 150 || y.s < 5 * y.e) { return false; }
  const double lo = s ? 1.095 : 0.44, hi = s ? 1.14 : 0.56; TF1 f("opf", "gaus(0)+pol1(3)", lo, hi); const double bw = h->GetBinWidth(1);
  f.SetParameters(y.s * bw / (2.5066 * (s ? 0.002 : 0.006)), MPDG[s], s ? 0.002 : 0.006, y.b / ((s ? 0.016 : 0.045) / bw), 0); f.SetParLimits(2, 0.0005, 0.03);
  TFitResultPtr r = h->Fit(&f, "QNLSR"); if ((int) r != 0) { return false; } m = f.GetParameter(1); em = f.GetParError(1); sg = std::fabs(f.GetParameter(2)); esg = f.GetParError(2); return true;
}
}  // namespace OP
void oopilot(const char *list, const char *clsfile, const char *outtxt, const char *outroot, const char *outpng = "")
{
  gStyle->SetOptStat(0); TH1::AddDirectory(false);
  const double nsig = 3; gSystem->Setenv("CV_PID7", "3");  // books the dE/dx formulas of CV::Eval; the cut itself is applied here (pid7 member set to 0)
  std::vector<OP::Cls> C; { std::ifstream ic(clsfile); std::string l; while (std::getline(ic, l)) { if (l.empty() || l[0] == '#') { continue; } std::istringstream ss(l); OP::Cls c; if (ss >> c.k >> c.clo >> c.chi >> c.nlo >> c.nhi) { C.push_back(c); } } }
  const int NCL = C.size(); FILE *F = fopen(outtxt, "w"); if (!F || NCL < 1) { printf("OOPILOT cannot write %s or no classes in %s\n", outtxt, clsfile); return; }
  auto P = [&](const char *fmt, auto... a) { fprintf(F, fmt, a...); printf(fmt, a...); };
  P("OOPILOT config: classes %d (%s) | daughter |eta| cut %s, daughter pT cut %s, PID %.0f sigma (Lambda, Lambda-bar) | pT K0S 0.2-4.5, Lambda 0.4-4.5 | both tracks in crossing 0\n", NCL, clsfile, getenv("CV_ETADAU") ? getenv("CV_ETADAU") : "none", getenv("CV_PTDAU") ? getenv("CV_PTDAU") : "0.2 (default)", nsig);
  // histograms: [species][classification: 0 centrality, 1 seed][class, NCL = all][variant A, B][PID off, on]
  const char *TN[2] = {"cent", "seed"}; const int NPT = 6; const double PTE[NPT + 1] = {0.2, 0.4, 0.6, 1.0, 1.5, 2.5, 4.5};
  std::vector<TH1D *> hm(3 * 2 * (NCL + 1) * 2 * 2, nullptr), hpt(3 * NPT, nullptr); auto ix = [&](int s, int t, int k, int v, int p) { return (((s * 2 + t) * (NCL + 1) + k) * 2 + v) * 2 + p; };
  auto mk = [](const char *n, int s) { TH1D *h = s ? new TH1D(n, "", 120, 1.08, 1.20) : new TH1D(n, "", 280, 0.38, 0.66); h->Sumw2(); return h; };
  for (int s = 0; s < 3; s++) { for (int t = 0; t < 2; t++) { for (int k = 0; k <= NCL; k++) { for (int v = 0; v < 2; v++) { for (int p = 0; p < 2; p++) { hm[ix(s, t, k, v, p)] = mk(Form("m_%s_%s_c%d_%c_pid%d", CV::SPN[s], TN[t], k, v ? 'B' : 'A', p), s); } } } } for (int b = 0; b < NPT; b++) { hpt[s * NPT + b] = mk(Form("mpt_%s_b%d", CV::SPN[s], b), s); } }
  TH1D *hn[3][2]; const char *NN[3] = {"pi_K0S", "p_Lambda", "p_Lambdabar"}; for (int j = 0; j < 3; j++) { for (int r = 0; r < 2; r++) { hn[j][r] = new TH1D(Form("nsig_%s_r%d", NN[j], r), "", 120, -6, 6); hn[j][r]->Sumw2(); } }
  TH1D *hnpl[2]; for (int r = 0; r < 2; r++) { hnpl[r] = new TH1D(Form("nsig_pi_Lambda_r%d", r), "", 120, -6, 6); hnpl[r]->Sumw2(); }
  std::vector<std::vector<long>> NE(2, std::vector<long>(NCL + 1, 0)); long nseg = 0, nbad = 0, nev = 0, nmb = 0, nacc = 0, nvidsame = 0, nvidboth = 0, nrep = 0, nrepok = 0;
  long nxsame[3] = {0, 0, 0}, nxdiff[3] = {0, 0, 0}, nxnear[3] = {0, 0, 0}; std::map<int, long> XC;
  long ncand[3] = {0, 0, 0}, nx0[3] = {0, 0, 0}, nfound[3] = {0, 0, 0}, nin[3] = {0, 0, 0}, npv[3] = {0, 0, 0}, npvz[3] = {0, 0, 0}, nxo[3] = {0, 0, 0}, npid[3] = {0, 0, 0}; std::map<int, std::vector<long>> RN;
  std::ifstream in(list); std::string line;
  while (std::getline(in, line))
  {
    std::istringstream ss(line); int run, seg; std::string fe, fn, fk[2], re, rn; if (!(ss >> run >> seg >> fe >> fn >> fk[0] >> fk[1])) { continue; } ss >> re >> rn;
    TFile *A = TFile::Open(fe.c_str()), *B = TFile::Open(fn.c_str()); TTree *ev = A && !A->IsZombie() ? (TTree *) A->Get("ev") : nullptr, *tv = B && !B->IsZombie() ? (TTree *) B->Get("vtx") : nullptr;
    if (!ev || !tv) { nbad++; delete A; delete B; continue; } nseg++;
    struct V { int ntrk = 0, nadd = 0, nv = 0, vid = -1; double z = -999; }; std::map<long, V> m; double snadd = 0;
    { tv->SetBranchStatus("*", false); for (const char *b : {"evt", "cross", "ntrk", "na_dd", "z", "vid"}) { tv->SetBranchStatus(b, true); }
      TLeaf *le = tv->GetLeaf("evt"), *lc = tv->GetLeaf("cross"), *ln = tv->GetLeaf("ntrk"), *la = tv->GetLeaf("na_dd"), *lz = tv->GetLeaf("z"), *lv = tv->GetLeaf("vid");
      for (long i = 0, n = tv->GetEntries(); i < n; i++) { tv->GetEntry(i); snadd += la->GetValue(); if ((int) lc->GetValue() != 0) { continue; } V &v = m[(long) le->GetValue()]; v.nv++; const int nt = (int) ln->GetValue(); if (v.nv == 1 || nt > v.ntrk) { v.ntrk = nt; v.nadd = (int) la->GetValue(); v.z = lz->GetValue(); v.vid = (int) lv->GetValue(); } } }
    const long nvtx = tv->GetEntries(); std::map<long, OP::Ev> E; int evt, vid0; ULong64_t scaled; float zmbd, centile; double scent = 0; long nacs = 0;
    ev->SetBranchAddress("evt", &evt); ev->SetBranchAddress("scaled", &scaled); ev->SetBranchAddress("zmbd", &zmbd); ev->SetBranchAddress("centile", &centile); ev->SetBranchAddress("vid0", &vid0);
    std::vector<long> &rr = RN[run]; if (rr.empty()) { rr.assign(4, 0); } rr[0]++;
    for (long i = 0, n = ev->GetEntries(); i < n; i++)
    {
      ev->GetEntry(i); nev++; rr[1]++; if (!(((scaled >> 12) & 1U) || ((scaled >> 14) & 1U)) || !(std::fabs(zmbd) < 10)) { continue; } nmb++; if (centile < 0) { continue; }
      nacc++; nacs++; rr[2]++; scent += centile; auto it = m.find(evt); const bool hv = it != m.end(); const int na = hv ? std::max(0, it->second.nadd) : 0; const double cp = std::lround(100. * centile);
      OP::Ev e; e.vid = hv ? it->second.vid : -1; e.z = hv ? it->second.z : -999; for (auto &c : C) { if (cp > c.clo && cp <= c.chi) { e.cc = c.k; } if (na >= c.nlo && na <= c.nhi) { e.sc = c.k; } }
      if (e.cc < 0) { e.cc = cp <= C.front().clo ? C.front().k : C.back().k; } if (hv && vid0 >= 0) { nvidboth++; if (vid0 == e.vid) { nvidsame++; } }
      E[evt] = e; NE[0][e.cc]++; NE[0][NCL]++; if (e.sc >= 0) { NE[1][e.sc]++; } NE[1][NCL]++;
    }
    const long nevs = ev->GetEntries();
    if (!re.empty() && !rn.empty())
    { // same segment in the seed-class stage: identical event and vertex content expected
      nrep++; TFile *RA = TFile::Open(re.c_str()), *RB = TFile::Open(rn.c_str()); TTree *e2 = RA && !RA->IsZombie() ? (TTree *) RA->Get("ev") : nullptr, *v2 = RB && !RB->IsZombie() ? (TTree *) RB->Get("vtx") : nullptr; bool ok = e2 && v2;
      if (ok) { double sc2 = 0, sn2 = 0; long na2 = 0; TLeaf *l1 = e2->GetLeaf("scaled"), *l2 = e2->GetLeaf("zmbd"), *l3 = e2->GetLeaf("centile"); for (long i = 0, n = e2->GetEntries(); i < n; i++) { e2->GetEntry(i); const ULong64_t sv = (ULong64_t) l1->GetValueLong64(); if (!(((sv >> 12) & 1U) || ((sv >> 14) & 1U)) || !(std::fabs(l2->GetValue()) < 10) || l3->GetValue() < 0) { continue; } na2++; sc2 += l3->GetValue(); }
        TLeaf *l4 = v2->GetLeaf("na_dd"); for (long i = 0, n = v2->GetEntries(); i < n; i++) { v2->GetEntry(i); sn2 += l4->GetValue(); }
        ok = e2->GetEntries() == nevs && na2 == nacs && std::fabs(sc2 - scent) < 1e-6 * std::max(1., scent) && v2->GetEntries() == nvtx && std::fabs(sn2 - snadd) < 0.5;
        if (!ok) { P("OOPILOT reference differs: run %d seg %d | events %lld / %ld, accepted %ld / %ld, sum centile %.4f / %.4f, vertices %lld / %ld, sum na_dd %.0f / %.0f (reference / this stage)\n", run, seg, e2->GetEntries(), nevs, na2, nacs, sc2, scent, v2->GetEntries(), nvtx, sn2, snadd); } }
      if (ok) { nrepok++; } delete RA; delete RB;
    }
    for (int fi = 0; fi < 2; fi++)
    {
      TFile *kf = TFile::Open(fk[fi].c_str()); TTree *K = kf && !kf->IsZombie() ? (TTree *) kf->Get("DecayTree") : nullptr; if (!K) { rr[3]++; delete kf; continue; }
      { CV::Eval e(K, fi ? "Lambda0" : "K_S0", 2); e.pid7 = 0; TTreeFormula fev("fev", "eventNumber", K), fpv("fpv", "primary_vertex_ID", K), fpz("fpz", "primary_vertex_z", K); auto val = [&](int q) { return e.f[q]->EvalInstance(); };
        for (Long64_t i = 0, n = K->GetEntries(); i < n; i++)
        {
          K->LoadTree(i); if (e.f[0]->GetNdata() <= 0 || fev.GetNdata() <= 0) { continue; } double pt, y, mass; const int s = e.allpass(pt, y, mass); if (s < 0) { continue; }
          if (pt < (s ? 0.4 : 0.2) || pt >= 4.5) { continue; } ncand[s]++; const int c1 = (int) val(CV::Eval::CR1), c2 = (int) val(CV::Eval::CR2); if (c1 != 0 || c2 != 0) { nxo[s]++; if (c1 == c2) { nxsame[s]++; XC[c1]++; if (std::abs(c1) <= 3) { nxnear[s]++; } } else { nxdiff[s]++; } continue; } nx0[s]++;
          auto it = E.find((long) fev.EvalInstance()); if (it == E.end()) { continue; } nfound[s]++; const OP::Ev &q = it->second; nin[s]++;
          const bool pv = q.vid >= 0 && (int) fpv.EvalInstance() == q.vid; if (pv) { npv[s]++; if (std::fabs(fpz.EvalInstance() - q.z) < 0.01) { npvz[s]++; } }
          const double pp = val(CV::Eval::PM2), dp = val(CV::Eval::DE2), pi = val(CV::Eval::PM1), di = val(CV::Eval::DE1); const bool pid = s == 0 || CV::pid7_ok(pp, dp, pi, di, nsig); if (pid) { npid[s]++; }
          for (int p = 0; p < 2; p++) { if (p && !pid) { continue; } for (int v = 0; v < 2; v++) { if (v && !pv) { continue; } hm[ix(s, 0, q.cc, v, p)]->Fill(mass); hm[ix(s, 0, NCL, v, p)]->Fill(mass); if (q.sc >= 0) { hm[ix(s, 1, q.sc, v, p)]->Fill(mass); } hm[ix(s, 1, NCL, v, p)]->Fill(mass); } }
          if (pv && pid) { for (int b = 0; b < NPT; b++) { if (pt >= PTE[b] && pt < PTE[b + 1]) { hpt[s * NPT + b]->Fill(mass); } } }
          // dE/dx in units of the p+p band width, variant B, no PID cut; region 0 = signal window, 1 = sidebands
          if (pv) { const double (*W)[2] = s ? CV::WL : CV::WK; const int r = (mass >= W[0][0] && mass < W[0][1]) ? 0 : ((mass >= W[1][0] && mass < W[1][1]) || (mass >= W[2][0] && mass < W[2][1])) ? 1 : -1;
            if (r >= 0) { auto npi = [](double p, double d) { const int j = p < 0.2 ? 0 : std::min(23, (int) ((p - 0.2) / 0.1)); return (d - CV::I7MU[j]) / CV::I7SG[j]; };
              if (s == 0) { hn[0][r]->Fill(npi(pi, di)); hn[0][r]->Fill(npi(pp, dp)); } else { hnpl[r]->Fill(npi(pi, di)); if (pp >= 0.4 && pp < 2.6) { const int k = std::min(10, (int) ((pp - 0.4) / 0.2)); hn[s][r]->Fill((dp - CV::P7MU[k]) / CV::P7SG[k]); } } } }
        } }
      delete kf;
    }
    delete A; delete B;
  }
  P("OOPILOT segments read %ld, unreadable %ld | events %ld, MB (bit 12 or 14) and |z_MBD|<10: %ld, with centile (accepted) %ld | class vertex = vid0 of the event tree in %ld of %ld\n", nseg, nbad, nev, nmb, nacc, nvidsame, nvidboth);
  for (auto &[r, v] : RN) { P("OOPILOT run %d: segments %ld, events %ld, accepted %ld, candidate files without tree %ld\n", r, v[0], v[1], v[2], v[3]); }
  P("OOPILOT comparison with the seed-class stage: segments compared %ld, identical %ld\n", nrep, nrepok);
  for (int s = 0; s < 3; s++) { P("OOPILOT %-10s selected (pT range) %ld | a track outside crossing 0: %ld | both in crossing 0: %ld | event found in the event tree and accepted %ld | primary vertex = class vertex %ld (z equal within 0.01 cm: %ld) | PID pass %ld\n", CV::SPN[s], ncand[s], nxo[s], nx0[s], nin[s], npv[s], npvz[s], npid[s]); }
  for (int s = 0; s < 3; s++) { P("OOPILOT %-10s crossings of the selected candidates: both tracks 0: %ld | both in the same other crossing: %ld (of these |crossing| <= 3: %ld) | tracks in different crossings: %ld\n", CV::SPN[s], nx0[s], nxsame[s], nxnear[s], nxdiff[s]); }
  { std::vector<std::pair<long, int>> v; for (auto &[c, n] : XC) { v.push_back({n, c}); } std::sort(v.rbegin(), v.rend()); std::string o; for (size_t i = 0; i < v.size() && i < 8; i++) { o += Form(" %d: %ld;", v[i].second, v[i].first); } P("OOPILOT most frequent other crossings (both tracks, all species): %zu values;%s\n", v.size(), o.c_str()); }
  // inclusive peaks
  P("OOPILOT inclusive | species | variant | PID | signal-window counts | S | error | S/B | S per accepted event | fit mean [MeV] | fit sigma [MeV]\n");
  for (int s = 0; s < 3; s++) { for (int v = 0; v < 2; v++) { for (int p = 0; p < (s ? 2 : 1); p++) { TH1D *h = hm[ix(s, 0, NCL, v, p)]; OP::Y y = OP::yield(h, s); double m = 0, em = 0, sg = 0, esg = 0; const bool ok = OP::gfit(h, s, m, em, sg, esg);
        P("OOPILOT inclusive | %-10s | %c | %s | %.0f | %.1f | %.1f | %.2f | %.5f | %s | %s\n", CV::SPN[s], v ? 'B' : 'A', s ? (p ? "on" : "off") : "-", y.nsig, y.s, y.e, (y.b > 0 && y.s > 0) ? y.s / y.b : 0., nacc ? y.s / nacc : 0., ok ? Form("%.2f +- %.2f", 1e3 * m, 1e3 * em) : "-", ok ? Form("%.2f +- %.2f", 1e3 * sg, 1e3 * esg) : "-"); } } }
  P("OOPILOT pT bins (variant B, PID on) | species | pT | S | error | S/B | fit mean [MeV] | fit sigma [MeV]\n");
  for (int s = 0; s < 3; s++) { for (int b = s ? 1 : 0; b < NPT; b++) { TH1D *h = hpt[s * NPT + b]; OP::Y y = OP::yield(h, s); double m = 0, em = 0, sg = 0, esg = 0; const bool ok = OP::gfit(h, s, m, em, sg, esg);
      P("OOPILOT pT | %-10s | %.1f-%.1f | %.1f | %.1f | %.2f | %s | %s\n", CV::SPN[s], PTE[b], PTE[b + 1], y.s, y.e, (y.b > 0 && y.s > 0) ? y.s / y.b : 0., ok ? Form("%.2f +- %.2f", 1e3 * m, 1e3 * em) : "-", ok ? Form("%.2f +- %.2f", 1e3 * sg, 1e3 * esg) : "-"); } }
  // per class (variant B; Lambda, Lambda-bar with PID)
  int nlow[2][3] = {{0, 0, 0}, {0, 0, 0}};
  for (int t = 0; t < 2; t++)
  {
    P("OOPILOT classes by %s (variant B, PID on) | class | range | accepted events | K0S: S, error, S/B, 1e3 S/event, A/B | Lambda: S, error, S/B, 1e3 S/event | Lambda-bar: S, error, S/B, 1e3 S/event | Lambda-bar / Lambda (raw)\n", t ? "seed count" : "centrality");
    for (int k = 0; k <= NCL; k++)
    {
      const long ne = NE[t][k]; std::string rg = k == NCL ? "all" : (t ? Form("%d-%d", C[k].nlo, C[k].nhi) : Form("%.0f-%.0f%%", C[k].clo, C[k].chi)); OP::Y y[3]; for (int s = 0; s < 3; s++) { y[s] = OP::yield(hm[ix(s, t, k, 1, 1)], s); if (k < NCL && !(y[s].s > 5 * y[s].e)) { nlow[t][s]++; } }
      const OP::Y ya = OP::yield(hm[ix(0, t, k, 0, 1)], 0); const double rat = y[1].s > 0 ? y[2].s / y[1].s : 0, er = y[1].s > 0 && y[2].s > 0 ? rat * std::hypot(y[1].e / y[1].s, y[2].e / y[2].s) : 0;
      P("OOPILOT %s | %2d | %s | %ld | %.1f %.1f %.2f %.3f %.3f | %.1f %.1f %.2f %.3f | %.1f %.1f %.2f %.3f | %.3f +- %.3f\n", TN[t], k, rg.c_str(), ne, y[0].s, y[0].e, (y[0].b > 0 && y[0].s > 0) ? y[0].s / y[0].b : 0., ne ? 1e3 * y[0].s / ne : 0., y[0].s > 0 ? ya.s / y[0].s : 0.,
        y[1].s, y[1].e, (y[1].b > 0 && y[1].s > 0) ? y[1].s / y[1].b : 0., ne ? 1e3 * y[1].s / ne : 0., y[2].s, y[2].e, (y[2].b > 0 && y[2].s > 0) ? y[2].s / y[2].b : 0., ne ? 1e3 * y[2].s / ne : 0., rat, er);
    }
  }
  // dE/dx against the p+p bands
  P("OOPILOT dE/dx in units of the p+p band width (variant B, signal window minus sidebands) | leg | entries | mean | RMS | fraction within 3 sigma\n");
  auto band = [&](TH1D *a, TH1D *b, int s, const char *nm) { OP::Y y = OP::yield(hm[ix(s, 0, NCL, 1, 0)], s); const double nsb = b->Integral(0, b->GetNbinsX() + 1);
    // background under the peak: sideband shape scaled to the fraction B / N(signal window) of the signal-window entries
    const double na = a->Integral(0, a->GetNbinsX() + 1), fb = y.nsig > 0 ? y.b / y.nsig : 0, k = nsb > 0 ? fb * na / nsb : 0; TH1D *d = (TH1D *) a->Clone(Form("%s_sub", a->GetName())); d->Add(b, -k);
    const double tot = d->Integral(0, d->GetNbinsX() + 1), in3 = d->Integral(d->FindBin(-3 + 1e-6), d->FindBin(3 - 1e-6)); P("OOPILOT dedx | %s | %.0f | %.3f | %.3f | %.4f\n", nm, tot, d->GetMean(), d->GetRMS(), tot > 0 ? in3 / tot : 0.); return d; };
  TH1D *dsub[4] = {band(hn[0][0], hn[0][1], 0, "pion (K0S daughters)"), band(hn[1][0], hn[1][1], 1, "proton (Lambda, p 0.4-2.6)"), band(hn[2][0], hn[2][1], 2, "antiproton (Lambda-bar, p 0.4-2.6)"), band(hnpl[0], hnpl[1], 1, "pion (Lambda + Lambda-bar)")};
  // flags
  { double m = 0, em = 0, sg = 0, esg = 0; int nf = 0;
    for (int s = 0; s < 3; s++) { const bool ok = OP::gfit(hm[ix(s, 0, NCL, 1, 1)], s, m, em, sg, esg); const double dm = 1e3 * (m - OP::MPDG[s]);
      if (!ok) { P("OOPILOT FLAG %s: no inclusive peak fit\n", CV::SPN[s]); nf++; } else if (std::fabs(dm) > (s ? 1.0 : 2.0) || 1e3 * sg < (s ? 1.0 : 3.0) || 1e3 * sg > (s ? 4.0 : 10.0)) { P("OOPILOT FLAG %s: inclusive peak mean - PDG %.2f MeV, sigma %.2f MeV outside the expected range\n", CV::SPN[s], dm, 1e3 * sg); nf++; } }
    for (int t = 0; t < 2; t++) { for (int s = 0; s < 3; s++) { if (nlow[t][s]) { P("OOPILOT FLAG %s: %d of %d %s classes with S below 5 times its error\n", CV::SPN[s], nlow[t][s], NCL, TN[t]); nf++; } } }
    for (int j = 0; j < 4; j++) { if (dsub[j]->Integral() > 100 && (std::fabs(dsub[j]->GetMean()) > 0.3 || dsub[j]->GetRMS() < 0.8 || dsub[j]->GetRMS() > 1.2)) { P("OOPILOT FLAG dE/dx leg %d: mean %.2f RMS %.2f against the p+p band (0, 1)\n", j, dsub[j]->GetMean(), dsub[j]->GetRMS()); nf++; } }
    if (nrep != nrepok) { P("OOPILOT FLAG %ld of %ld segments differ from the seed-class stage\n", nrep - nrepok, nrep); nf++; }
    for (int s = 0; s < 3; s++) { if (npv[s] != npvz[s]) { P("OOPILOT FLAG %s: %ld candidates with the class-vertex ID but another z\n", CV::SPN[s], npv[s] - npvz[s]); nf++; } }
    P("OOPILOT flags: %d\n", nf); }
  TFile *O = TFile::Open(outroot, "RECREATE"); for (auto *h : hm) { h->Write(); } for (auto *h : hpt) { h->Write(); } for (int j = 0; j < 3; j++) { for (int r = 0; r < 2; r++) { hn[j][r]->Write(); } } hnpl[0]->Write(); hnpl[1]->Write(); for (auto *d : dsub) { d->Write(); } O->Close();
  if (outpng && outpng[0])
  { // rows: all accepted events / most central class / most peripheral class (centrality, variant B, PID on)
    TCanvas c("c", "", 1500, 1300); c.Divide(3, 3, 0.002, 0.002); const int ks[3] = {NCL, 0, NCL - 1}; TLatex tx; tx.SetNDC(); tx.SetTextSize(0.05);
    for (int r = 0; r < 3; r++) { for (int s = 0; s < 3; s++) { c.cd(3 * r + s + 1); gPad->SetLeftMargin(0.14); TH1D *h = (TH1D *) hm[ix(s, 0, ks[r], 1, 1)]->Clone(Form("pl_%d_%d", r, s)); if (!s) { h->Rebin(2); } h->SetMarkerStyle(20); h->SetMarkerSize(0.6); h->SetTitle(Form(";m(%s) [GeV/c^{2}];candidates / %.0f MeV", s ? "p#pi" : "#pi#pi", 1e3 * h->GetBinWidth(1))); h->SetMinimum(0); h->Draw("e");
        OP::Y y = OP::yield(hm[ix(s, 0, ks[r], 1, 1)], s); tx.DrawLatex(0.18, 0.84, Form("%s, %s", s == 0 ? "K^{0}_{S}" : s == 1 ? "#Lambda" : "#bar{#Lambda}", ks[r] == NCL ? "all" : Form("%.0f-%.0f%%", C[ks[r]].clo, C[ks[r]].chi))); tx.DrawLatex(0.18, 0.77, Form("S = %.0f #pm %.0f", y.s, y.e)); } }
    c.SaveAs(outpng);
  }
  P("OOPILOT END\n"); fclose(F);
}
