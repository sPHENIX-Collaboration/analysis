// [hf-p007] embmass3.C (user 2026-12-23, "3") = embmass2.C with the "corr" mass made with a bias table in charge x pT (0.5-1, 1-2, 2-10) x eta (6 bins)
// with an azimuthal term: b = m + s sin(phi) + c cos(phi) (BPT lines of bphi2.C, from the matched daughters of the same sample). This is the embedding
// analogue of the momentum-scale (kappa) correction applied to the data. Output embmass3_sel<sel>.txt. From embmass2.C:
// [hf-p007] embmass2.C (user 2026-12-23, "3") = embmass.C + selection argument sel: 0 = all truth-matched KFP candidates, 1 = the dp8 analysis cuts
// (D pT 1.5-10; min |track PV DCA| > 0.01 cm; DIRA > 0.995 (0.99 below 2 GeV/c); L/sigma_L > 10 (15); chi2/ndf < 10; max pair DCA < 0.015 cm
// (0.01 below 2 and above 6 GeV/c)), 2 = 1 + event class (three tracks in one crossing 1-359, one vertex in it, |z_PV| < 10 cm). Output embmass_sel<sel>.txt.
// From embmass.C (user 2026-12-23: "check what the pT bias does to the embedded D+/- mass peak or to the efficiency of the mass window")
// Truth-matched D+- candidates of the embedding (dmatchP tree cand, entry-aligned with the KFP DecayTree of the same chunk; production cuts
// only). Mass recomputed from the three tracks (kaon = the track with the charge opposite to the D), "reco"; and with each track pT divided
// by (1 + b), b = mean pT_reco/pT_true - 1 of matched daughters for its charge and pT bin (0.5-1, 1-3, 3-10 GeV/c; inverse-variance average
// of the K and pi lines of biassplit2), "corr". Output per sample and per group: Gaussian core fit (iterated +-2 sigma, 2 MeV bins, likelihood),
// mean, fractions within +-45 / +-65 MeV of the PDG mass, and the per-candidate shift reco - corr.
// Usage: embmass3.C+("control file", sel); control lines: group tag list BPT-file BPT-tag ; control lines: group tag list-of-chunk-dirs-or-dmatchP-files BSP2-file BSP2-tag
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <cmath>
struct CD { double mr, mc; int q; };
struct BT { double m[2][3][6], s[2][3][6], c[2][3][6]; int n; };
static const double MPDG = 1.86966, MK = 0.493677, MPI = 0.13957039;
static int ebin(double e) { const double E[5] = {-0.7, -0.4, 0, 0.4, 0.7}; int i = 0; while (i < 5 && e >= E[i]) i++; return i; }
static BT rdb(const char* f, const char* tag) { BT B; B.n = 0; for (int a = 0; a < 2; a++) for (int b = 0; b < 3; b++) for (int e = 0; e < 6; e++) B.m[a][b][e] = B.s[a][b][e] = B.c[a][b][e] = 0; std::ifstream in(f); std::string l;
  while (std::getline(in, l)) { std::istringstream ss(l); std::vector<std::string> t; std::string w; while (ss >> w) t.push_back(w); if (t.size() < 9 || t[0] != "BPT" || t[1] != tag) continue;
    const int ic = atoi(t[2].c_str()), ip = atoi(t[3].c_str()), ie = atoi(t[4].c_str()); if (ic < 0 || ic > 1 || ip < 0 || ip > 2 || ie < 0 || ie > 5) continue; B.m[ic][ip][ie] = atof(t[6].c_str()); B.s[ic][ip][ie] = atof(t[7].c_str()); B.c[ic][ip][ie] = atof(t[8].c_str()); B.n++; }
  return B; }
static double m3(const double* pt, const double* eta, const double* phi, int ik) { double s[4] = {0, 0, 0, 0};
  for (int k = 0; k < 3; k++) { const double m = k == ik ? MK : MPI, px = pt[k] * cos(phi[k]), py = pt[k] * sin(phi[k]), pz = pt[k] * sinh(eta[k]); s[0] += px; s[1] += py; s[2] += pz; s[3] += sqrt(px * px + py * py + pz * pz + m * m); }
  return sqrt(std::max(s[3] * s[3] - s[0] * s[0] - s[1] * s[1] - s[2] * s[2], 0.)); }
static void stat(FILE* fo, const char* tag, const char* sel, const char* kind, const std::vector<double>& v) { const int n = v.size(); if (n < 20) { fprintf(fo, "EMS %-8s %-3s %-4s N %d (too few)\n", tag, sel, kind, n); return; }
  TH1D h("h", "", 175, 1.70, 2.05); h.SetDirectory(nullptr); double s1 = 0, s2 = 0; int n45 = 0, n65 = 0, nr = 0;
  for (double m : v) { h.Fill(m); s1 += m; s2 += m * m; if (fabs(m - MPDG) < 0.045) n45++; if (fabs(m - MPDG) < 0.065) n65++; if (m > 1.70 && m < 2.05) nr++; }
  const double mean = s1 / n, rms = sqrt(std::max(s2 / n - mean * mean, 0.)); TF1 g("g", "gaus", 1.70, 2.05); double mu = 1.87, sg = 0.02, emu = 0, esg = 0;
  for (int it = 0; it < 4; it++) { g.SetParameters(h.GetMaximum(), mu, sg); g.SetRange(mu - 2 * sg, mu + 2 * sg); h.Fit(&g, "LQRN0"); mu = g.GetParameter(1); sg = fabs(g.GetParameter(2)); emu = g.GetParError(1); esg = g.GetParError(2); }
  auto fr = [&](int k) { const double p = double(k) / n; return std::make_pair(p, sqrt(p * (1 - p) / n)); }; const auto a = fr(n45), b = fr(n65), c = fr(nr);
  fprintf(fo, "EMS %-8s %-3s %-4s N %4d | core fit mu %.2f +- %.2f sigma %.2f +- %.2f MeV | mu - PDG %+.2f | mean %.2f +- %.2f rms %.2f | within 45 MeV %.3f +- %.3f, 65 MeV %.3f +- %.3f, in 1.70-2.05 %.3f\n", tag, sel, kind, n,
          1000 * mu, 1000 * emu, 1000 * sg, 1000 * esg, 1000 * (mu - MPDG), 1000 * mean, 1000 * rms / sqrt(n), 1000 * rms, a.first, a.second, b.first, b.second, c.first); }
static void report(FILE* fo, const char* tag, const std::vector<CD>& v) {
  for (int s = 0; s < 3; s++) { std::vector<double> r, c; double d1 = 0, d2 = 0; int in_r = 0, in_c = 0;
    for (const CD& x : v) { if ((s == 1 && x.q < 0) || (s == 2 && x.q > 0)) continue; r.push_back(x.mr); c.push_back(x.mc); const double d = x.mr - x.mc; d1 += d; d2 += d * d; if (fabs(x.mr - MPDG) < 0.045) in_r++; if (fabs(x.mc - MPDG) < 0.045) in_c++; }
    const char* sn = s == 0 ? "all" : (s == 1 ? "D+" : "D-"); stat(fo, tag, sn, "reco", r); stat(fo, tag, sn, "corr", c); const int n = r.size(); if (n < 2) continue; const double m = d1 / n;
    fprintf(fo, "EMD %-8s %-3s N %4d | per-candidate shift reco - corr: mean %+.2f +- %.2f MeV (rms %.2f) | within 45 MeV of PDG: reco %d, corr %d (ratio %.4f)\n", tag, sn, n, 1000 * m, 1000 * sqrt(std::max(d2 / n - m * m, 0.) / n), 1000 * sqrt(std::max(d2 / n - m * m, 0.)), in_r, in_c, in_c ? double(in_r) / in_c : 0); } }
void embmass3(const char* ctl, int sel) { std::ifstream in(ctl); std::string grp, tag, lst, bf, bt; std::map<std::string, std::vector<CD>> G; std::vector<std::string> gord; FILE* fo = fopen(Form("embmass3_sel%d.txt", sel), "w"); fprintf(fo, "EMSEL selection %d\n", sel);
  while (in >> grp >> tag >> lst >> bf >> bt) { const BT B = rdb(bf.c_str(), bt.c_str());
    fprintf(fo, "EMB %-8s bias table (%d of 36 lines of %s tag %s): sin amplitude at pT 2-10, eta < -0.7 / > 0.7: positive %+.4f / %+.4f, negative %+.4f / %+.4f\n", tag.c_str(), B.n, bf.c_str(), bt.c_str(), B.s[1][2][0], B.s[1][2][5], B.s[0][2][0], B.s[0][2][5]);
    std::vector<CD> V; std::ifstream il(lst); std::string d; int nch = 0, nbad = 0, nq = 0, ncand = 0, nmat = 0; double dk1 = 0, dk2 = 0, mlo = 9, mhi = 0;
    while (il >> d) { if (d.size() > 5 && d.substr(d.size() - 5) == ".root") d = d.substr(0, d.rfind('/')); const std::string nm = d.substr(d.rfind('/') + 1);
      TFile* fm = TFile::Open((d + "/dmatchP_" + nm + ".root").c_str()); TFile* fk = TFile::Open((d + "/kfpP_dplus_" + nm + ".root").c_str()); if (fm == nullptr || fk == nullptr || fm->IsZombie() || fk->IsZombie()) { nbad++; continue; }
      TTree* c = (TTree*) fm->Get("cand"); TTree* t = (TTree*) fk->Get("DecayTree"); nch++; if (c == nullptr || t == nullptr) { if ((c == nullptr) != (t == nullptr)) nbad++; fm->Close(); fk->Close(); continue; }
      if (c->GetEntries() != t->GetEntries()) { nbad++; fm->Close(); fk->Close(); continue; }
      int mt; c->SetBranchAddress("matched", &mt); float pt[3], eta[3], phi[3], mk; Char_t q[3]; t->SetBranchAddress("Dplus_mass", &mk); float dira, dl, dle, chi, dpt, pvz, dca[3], pd[3]; UInt_t ndf; int npv, xg[3];
      t->SetBranchAddress("Dplus_DIRA", &dira); t->SetBranchAddress("Dplus_decayLength", &dl); t->SetBranchAddress("Dplus_decayLengthErr", &dle); t->SetBranchAddress("Dplus_chi2", &chi); t->SetBranchAddress("Dplus_nDoF", &ndf); t->SetBranchAddress("Dplus_pT", &dpt);
      t->SetBranchAddress("primary_vertex_z", &pvz); t->SetBranchAddress("nPrimaryVerticesOfBC", &npv); t->SetBranchAddress("track_1_track_2_DCA", &pd[0]); t->SetBranchAddress("track_1_track_3_DCA", &pd[1]); t->SetBranchAddress("track_2_track_3_DCA", &pd[2]);
      for (int k = 0; k < 3; k++) { t->SetBranchAddress(Form("track_%d_PV_DCA", k + 1), &dca[k]); t->SetBranchAddress(Form("track_%d_bunch_crossing", k + 1), &xg[k]); }
      for (int k = 0; k < 3; k++) { t->SetBranchAddress(Form("track_%d_pT", k + 1), &pt[k]); t->SetBranchAddress(Form("track_%d_pseudorapidity", k + 1), &eta[k]); t->SetBranchAddress(Form("track_%d_phi", k + 1), &phi[k]); t->SetBranchAddress(Form("track_%d_charge", k + 1), &q[k]); }
      for (Long64_t i = 0; i < t->GetEntries(); i++) { c->GetEntry(i); t->GetEntry(i); ncand++; if (mk < mlo) mlo = mk; if (mk > mhi) mhi = mk; if (mt == 0) continue; nmat++;
        if (sel >= 1) { const bool lo = dpt < 2, hi = dpt >= 6; const double v0 = std::min(fabs(dca[0]), std::min(fabs(dca[1]), fabs(dca[2]))), v4 = std::max(pd[0], std::max(pd[1], pd[2]));
          if (dpt < 1.5 || dpt >= 10 || v0 <= 0.01 || dira <= (lo ? 0.99 : 0.995) || dle <= 0 || dl / dle <= (lo ? 15 : 10) || ndf == 0 || chi / ndf >= 10 || v4 >= (lo || hi ? 0.01 : 0.015)) continue; }
        if (sel >= 2 && (xg[0] != xg[1] || xg[1] != xg[2] || xg[0] < 1 || xg[0] > 359 || npv != 1 || fabs(pvz) >= 10)) continue;
        const int sq = q[0] + q[1] + q[2]; int ik = -1, nk = 0;
        for (int k = 0; k < 3; k++) if (q[k] == -sq) { ik = k; nk++; } if (abs(sq) != 1 || nk != 1) { nq++; continue; }
        double p[3], pc[3], e[3], h[3]; for (int k = 0; k < 3; k++) { p[k] = pt[k]; e[k] = eta[k]; h[k] = phi[k]; const int ic = q[k] > 0 ? 1 : 0, ip = pt[k] < 1 ? 0 : (pt[k] < 2 ? 1 : 2), ie = ebin(eta[k]); pc[k] = pt[k] / (1 + B.m[ic][ip][ie] + B.s[ic][ip][ie] * sin(phi[k]) + B.c[ic][ip][ie] * cos(phi[k])); }
        CD x; x.mr = m3(p, e, h, ik); x.mc = m3(pc, e, h, ik); x.q = sq; V.push_back(x); dk1 += x.mr - mk; dk2 += (x.mr - mk) * (x.mr - mk); }
      fm->Close(); fk->Close(); }
    const int n = V.size(); fprintf(fo, "EMC %-8s chunks %d unreadable-or-misaligned %d | KFP candidates %d (KFP mass %.3f-%.3f) | matched %d, selected and used %d, charge pattern rejected %d | recomputed - KFP mass: mean %+.2f rms %.2f MeV\n", tag.c_str(), nch, nbad, ncand, mlo, mhi, nmat, n, nq,
                                1000 * (n ? dk1 / n : 0), 1000 * (n ? sqrt(std::max(dk2 / n - dk1 * dk1 / n / n, 0.)) : 0));
    report(fo, tag.c_str(), V); if (G.find(grp) == G.end()) gord.push_back(grp); G[grp].insert(G[grp].end(), V.begin(), V.end()); }
  for (const std::string& g : gord) report(fo, g.c_str(), G[g]); fclose(fo); printf("EMBMASS3 DONE sel %d\n", sel); }
