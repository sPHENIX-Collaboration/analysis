// [emb-mix] data-yield-weighted mixture of masked no-NN two-V0 efficiency files (user 2026-12-13: main chain with per-period masked
// efficiencies). Groups g (run / INTT period) with efficiency file E_g (prefix + class + .root) and raw data yields N_{g,s} (sideband-
// subtracted, pT 0.6-4.5, crossings as in ptx18; from the per-1000-segment ptx18 files, boundary blocks split by segment fraction).
// Every histogram of species s in E_g is scaled by c_{g,s} = k_s (N_{g,s}/eps_{g,s}) / den_{g,s}, eps/den pT-integrated over 0.6-4.5
// (numw/den _vspT_vtx), k_s keeps the total generated count. Then sum(num)/sum(den) = N_s / sum_g(N_{g,s}/eps_{g,s}) in each bin up to
// shape differences between the groups, i.e. corrected yield = sum_g N_g/eps_g. Output <out>/mixU_<cls>.root for cls in {x, 0}.
// grp file: "group frac ptxfile" per line; eff file: "group prefix" per line.
#include "cutvars.h"
#include <fstream>
#include <map>
const char* SPX[3] = {"K_S0", "Lambda0", "Lambda0bar"};
double yldint(TFile* f, int s) {
  TH2* h = (TH2*) f->Get(Form("m_%s", CV::SPN[s])); if (!h) return 0; const double(*W)[2] = s ? CV::WL : CV::WK; double WS = W[0][1] - W[0][0], WL = W[1][1] - W[1][0], WR = W[2][1] - W[2][0], mS = (W[0][0] + W[0][1]) / 2, mL = (W[1][0] + W[1][1]) / 2, mR = (W[2][0] + W[2][1]) / 2;
  double wR = WS * (mS - mL) / (WR * (mR - mL)), wL = (WS - wR * WR) / WL; TAxis* ay = h->GetYaxis(); int i1 = h->GetXaxis()->FindBin(0.6 + 1e-6), i2 = h->GetXaxis()->FindBin(4.5 - 1e-6);
  auto c = [&](int r) { return h->Integral(i1, i2, ay->FindBin(W[r][0] + 1e-6), ay->FindBin(W[r][1] - 1e-6)); }; return c(0) - wL * c(1) - wR * c(2); }
int spof(const TString& n) { if (n.Contains("Lambda0bar")) return 2; if (n.Contains("Lambda0")) return 1; if (n.Contains("K_S0")) return 0; return -1; }
void combeff(const char* grp, const char* effl, const char* out) {
  std::map<std::string, std::array<double, 3>> N; std::ifstream g(grp); std::string gn, pf; double fr;
  while (g >> gn >> fr >> pf) { TFile* f = TFile::Open(pf.c_str()); if (!f || f->IsZombie()) { printf("MIX FAIL open %s\n", pf.c_str()); return; } for (int s = 0; s < 3; s++) N[gn][s] += fr * yldint(f, s); f->Close(); }
  std::map<std::string, std::string> EP; std::ifstream e(effl); while (e >> gn >> pf) EP[gn] = pf;
  double NT[3] = {0, 0, 0}; for (auto& [k, v] : N) for (int s = 0; s < 3; s++) NT[s] += v[s];
  printf("MIXYIELD total K0S %.0f Lambda %.0f Lambdabar %.0f\n", NT[0], NT[1], NT[2]);
  if (getenv("MIX_CHECK")) { TFile* f = TFile::Open(getenv("MIX_CHECK")); printf("MIXYIELD check %s K0S %.0f Lambda %.0f Lambdabar %.0f\n", getenv("MIX_CHECK"), yldint(f, 0), yldint(f, 1), yldint(f, 2)); f->Close(); }
  for (auto& [k, v] : N) printf("MIXYIELD %-12s K0S %10.0f (%.4f) Lambda %10.0f (%.4f) Lambdabar %10.0f (%.4f) eff %s\n", k.c_str(), v[0], v[0] / NT[0], v[1], v[1] / NT[1], v[2], v[2] / NT[2], EP[k].c_str());
  for (const char* cls : {"x", "0"}) {
    std::map<std::string, std::array<double, 3>> C; double sd[3] = {0, 0, 0}, scd[3] = {0, 0, 0}, sinv[3] = {0, 0, 0};
    for (auto& [k, v] : N) { if (!EP.count(k)) { printf("MIX FAIL no eff for %s\n", k.c_str()); return; } TFile* f = TFile::Open(Form("%s%s.root", EP[k].c_str(), cls)); if (!f) return;
      for (int s = 0; s < 3; s++) { TH1* nw = (TH1*) f->Get(Form(cls[0] == '0' ? "num_%s_vspT_vtx" : "numw_%s_vspT_vtx", SPX[s]));  /* crossing 0: no crossing window */ TH1* dn = (TH1*) f->Get(Form("den_%s_vspT_vtx", SPX[s])); int j1 = dn->FindBin(0.6 + 1e-6), j2 = dn->FindBin(4.5 - 1e-6);
        double a = nw->Integral(j1, j2), b = dn->Integral(j1, j2), ep = a / b; C[k][s] = v[s] / ep / b; sd[s] += b; scd[s] += C[k][s] * b; sinv[s] += v[s] / ep;
        printf("MIXEFF x%s %-12s %-10s eps %.4f den %.0f\n", cls, k.c_str(), SPX[s], ep, b); } f->Close(); }
    for (int s = 0; s < 3; s++) printf("MIXEFF x%s %-12s %-10s eps %.4f (harmonic, raw-yield weighted)\n", cls, "MIX", SPX[s], NT[s] / sinv[s]);
    TFile* fo = new TFile(Form("%s/mixU_%s.root", out, cls), "RECREATE"); std::map<std::string, TH1*> S;
    for (auto& [k, v] : N) { TFile* f = TFile::Open(Form("%s%s.root", EP[k].c_str(), cls));
      for (auto* key : *f->GetListOfKeys()) { TObject* o = f->Get(key->GetName()); if (!o->InheritsFrom("TH1")) continue; TH1* h = (TH1*) o; int s = spof(h->GetName()); if (s < 0) { printf("MIX skip %s\n", h->GetName()); continue; }
        double sc = C[k][s] * sd[s] / scd[s]; if (!S.count(h->GetName())) { fo->cd(); TH1* c = (TH1*) h->Clone(); c->SetDirectory(fo); c->Reset(); c->Sumw2(); S[h->GetName()] = c; } S[h->GetName()]->Add(h, sc); }
      f->Close(); }
    fo->cd(); for (auto& [n, h] : S) h->Write(); printf("MIX wrote %s/mixU_%s.root histograms %zu\n", out, cls, S.size()); fo->Close(); } }
