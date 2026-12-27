// [hf-p007] embmass4.C (user 2026-12-23 "plot D+/- mean and sigma from data and embedding"): D+- mass peak position and width versus D pT, data and embedding.
// Embedding: truth-matched KFP candidates of the emb8v8 samples passing the analysis cuts (sel 1; as embmass3.C), mass recomputed from the three tracks,
// "reco" = as reconstructed, "corr" = track pT divided by (1 + bias) with the per-sample bias table of bphi2.C (charge x pT x eta, sin/cos phi).
// Per pT bin: Gaussian core fit iterated +-2 sigma (2 MeV bins, likelihood); bins with fewer than 40 candidates are not used.
// Data: DP8 lines of dp8.txt (Gaussian + pol2 fit; R_raw-recomputed and K_kappa-corrected = NN momentum-scale map), low-rate and high-rate runs;
// a data point is used when N/err >= 3.5 and the width is not at a fit limit (8-50 MeV).
// Output embmass4_sel<sel>.txt (EMP and DPD lines) and embmass4_sel<sel>.png (left: uncorrected, right: corrected; top: peak position, bottom: width).
// Usage: embmass4.C+("control file", sel, "dp8lo/dp8.txt", "dp8hi/dp8.txt")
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
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TH1.h>
struct CD { double mr, mc, pt; int q; };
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
struct FR { int n; double mu, emu, sg, esg; bool ok; };
static FR fitc(const std::vector<double>& v) { FR r = {(int) v.size(), 0, 0, 0, 0, false}; if (r.n < 40) return r; TH1D h("h", "", 175, 1.70, 2.05); h.SetDirectory(nullptr); for (double m : v) h.Fill(m);
  TF1 g("g", "gaus", 1.70, 2.05); double mu = 1.87, sg = 0.025; for (int it = 0; it < 5; it++) { g.SetParameters(h.GetMaximum(), mu, sg); g.SetRange(mu - 2 * sg, mu + 2 * sg); h.Fit(&g, "LQRN0"); mu = g.GetParameter(1); sg = fabs(g.GetParameter(2)); r.emu = 1000 * g.GetParError(1); r.esg = 1000 * g.GetParError(2); }
  r.mu = 1000 * mu; r.sg = 1000 * sg; r.ok = r.emu > 0 && r.esg > 0 && r.sg > 5 && r.sg < 60 && r.esg < 0.5 * r.sg && fabs(mu - MPDG) < 0.04; return r; }
static const int NB = 5; static const double PB[NB + 1] = {1.5, 2, 3, 4, 6, 10};
static void rdd(const char* f, const char* pat, FR* out, FILE* fo, const char* lab) { for (int b = 0; b <= NB; b++) out[b] = {0, 0, 0, 0, 0, false}; std::ifstream in(f); std::string l;
  while (std::getline(in, l)) { char nm[64]; double a, b, n, en, sig, mu, emu, sg, esg; int ent;
    if (sscanf(l.c_str(), "DP8 %63s pT %lf-%lf | entries %d | N %lf +- %lf (%lf sigma) | mu %lf +- %lf MeV sigma %lf +- %lf MeV", nm, &a, &b, &ent, &n, &en, &sig, &mu, &emu, &sg, &esg) != 11 || std::string(nm) != pat) continue;
    int ib = -1; for (int k = 0; k < NB; k++) if (fabs(a - PB[k]) < 1e-3 && fabs(b - PB[k + 1]) < 1e-3) ib = k; if (fabs(a - 1.5) < 1e-3 && fabs(b - 10) < 1e-3) ib = NB; if (ib < 0) continue;
    out[ib] = {ent, mu, emu, sg, esg, sig >= 3.5 && sg > 8.05 && sg < 49.9}; fprintf(fo, "DPD %-22s %-17s pT %.1f-%.1f | N %.1f +- %.1f (%.1f sigma) | mu %.1f +- %.1f sigma %.1f +- %.1f MeV | %s\n", lab, pat, a, b, n, en, sig, mu, emu, sg, esg, out[ib].ok ? "used" : "not used"); } }
void embmass4(const char* ctl, int sel, const char* dlo, const char* dhi) { std::ifstream in(ctl); std::string grp, tag, lst, bf, bt; std::map<std::string, std::vector<CD>> G; std::vector<std::string> gord; FILE* fo = fopen(Form("embmass4_sel%d.txt", sel), "w"); fprintf(fo, "EMSEL selection %d\n", sel);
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
        CD x; x.mr = m3(p, e, h, ik); x.mc = m3(pc, e, h, ik); x.q = sq; x.pt = dpt; V.push_back(x); dk1 += x.mr - mk; dk2 += (x.mr - mk) * (x.mr - mk); }
      fm->Close(); fk->Close(); }
    const int n = V.size(); fprintf(fo, "EMC %-8s chunks %d unreadable-or-misaligned %d | KFP candidates %d (KFP mass %.3f-%.3f) | matched %d, selected and used %d, charge pattern rejected %d | recomputed - KFP mass: mean %+.2f rms %.2f MeV\n", tag.c_str(), nch, nbad, ncand, mlo, mhi, nmat, n, nq,
                                1000 * (n ? dk1 / n : 0), 1000 * (n ? sqrt(std::max(dk2 / n - dk1 * dk1 / n / n, 0.)) : 0));
    if (G.find(grp) == G.end()) gord.push_back(grp); G[grp].insert(G[grp].end(), V.begin(), V.end()); }
  // curves: 0 data low, 1 data high, 2 embedding low, 3 embedding high; version 0 uncorrected, 1 corrected
  FR R[2][4][NB + 1]; rdd(dlo, "R_raw-recomputed", R[0][0], fo, "data low rate"); rdd(dhi, "R_raw-recomputed", R[0][1], fo, "data high rate"); rdd(dlo, "K_kappa-corrected", R[1][0], fo, "data low rate"); rdd(dhi, "K_kappa-corrected", R[1][1], fo, "data high rate");
  for (const std::string& g : gord) { const int ig = g == "lowNew" ? 2 : (g == "highNew" ? 3 : -1);
    for (int k = 0; k < 2; k++) for (int b = 0; b <= NB; b++) { std::vector<double> v; for (const CD& x : G[g]) if (b == NB || (x.pt >= PB[b] && x.pt < PB[b + 1])) v.push_back(k ? x.mc : x.mr); const FR r = fitc(v); if (ig >= 0) R[k][ig][b] = r;
      fprintf(fo, "EMP %-8s %-4s pT %.1f-%.1f | N %4d | core fit mu %.2f +- %.2f sigma %.2f +- %.2f MeV | %s\n", g.c_str(), k ? "corr" : "reco", b == NB ? 1.5 : PB[b], b == NB ? 10. : PB[b + 1], r.n, r.mu, r.emu, r.sg, r.esg, r.ok ? "used" : "not used"); } }
  fclose(fo); const char* CN[4] = {"data, low-rate runs", "data, high-rate runs", "embedding, 80908 + 81566 (low rate)", "embedding, 81556 (high rate)"}; const int col[4] = {kBlue + 1, kRed + 1, kBlue + 1, kRed + 1}, mst[4] = {20, 21, 24, 25};
  TCanvas cv("cv", "", 1500, 1050); cv.Divide(2, 2, 0.003, 0.003);
  for (int k = 0; k < 2; k++) for (int row = 0; row < 2; row++) { cv.cd(2 * row + k + 1); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetGridy();
    TH1* fr = gPad->DrawFrame(1.2, row ? 5 : 1838, 10.2, row ? 62 : 1898); fr->SetTitle(Form("%s;D^{#pm} p_{T} (GeV/c);%s", k ? "corrected: data NN momentum-scale map, embedding own bias table" : "uncorrected track momenta", row ? "D^{#pm} width (MeV)" : "D^{#pm} mass peak (MeV)")); fr->GetYaxis()->SetTitleOffset(1.35);
    if (!row) { TLine* l = new TLine(1.2, 1000 * MPDG, 10.2, 1000 * MPDG); l->SetLineStyle(2); l->Draw(); }
    TLegend* lg = new TLegend(0.16, row ? 0.68 : 0.14, 0.62, row ? 0.88 : 0.34); lg->SetBorderSize(0); lg->SetFillStyle(0);
    for (int c = 0; c < 4; c++) { TGraphErrors* g = new TGraphErrors; for (int b = 0; b < NB; b++) { const FR& r = R[k][c][b]; if (!r.ok) continue; const int i = g->GetN(); g->SetPoint(i, 0.5 * (PB[b] + PB[b + 1]) + (c - 1.5) * 0.06, row ? r.sg : r.mu); g->SetPointError(i, 0, row ? r.esg : r.emu); }
      g->SetMarkerStyle(mst[c]); g->SetMarkerColor(col[c]); g->SetLineColor(col[c]); g->SetMarkerSize(1.3); if (g->GetN()) g->Draw("P same"); lg->AddEntry(g, CN[c], "p"); }
    lg->Draw(); }
  cv.SaveAs(Form("embmass4_sel%d.png", sel)); printf("EMBMASS4 DONE sel %d\n", sel); }
