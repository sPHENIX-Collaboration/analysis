// [lfv0-in3] data and embedding fills behind three chain inputs: signal-window fractions (masschk.C), PID-cut efficiency (pideff7.C)
// and topological-cut variations (cutsys6.C). The functions are the ones of the ana581_2026p005 analysis (LightFlavorRatios
// hermes_tmp/emb/note/scripts: effcls4_cutv6.C, dedx18.C, dedx19.C, mbdx.C), unchanged except that a Lambda / Lambda-bar below the
// lowest spectrum edge of the set (CV_PTLMIN) is not filled into the pT-binned histograms; the bins are CV::PB of cutvars.h.
//   effcls4_cutv(list, t, gl1, out)   N-1 cut-quantity and mass histograms per species and pT bin, dirs x0 / x1          (data)
//   dedx18(list, gl1, out)            (anti)proton leg: p x dE/dx x mass per pT bin        (data; gl1 = "": embedding candidates)
//   dedx19(list, t, gl1, out)         t = 0: K0S daughters p x dE/dx x mass; t = 1: Lambda pion leg, m_ee, PID code      (as dedx18)
//   mbdx(list "pipi ppi", gl1, out)   mass x pT per crossing class, all cuts except the pT and crossing windows          (data)
// The PID code of dedx19 (histograms hc_*) uses the proton / pion bands of ana581_2026p005: a monitor only.
#include "effcls4.C"
#include <TH3F.h>
// [emb-cutv6] N-1 cut-quantity and mass histograms (cutvars.h Store, old PB bins) on data with the s6 selection (V0 PV |z|<10, one vertex in
//   the crossing), split crossing 0 + bit 12 (dir x0) / crossings 1-359 (dir x1). Both daughters must share the crossing. args as effcls4_fill.
void effcls4_cutv(const char* list, int t, const char* gl1f, const char* out) {
  std::vector<std::pair<Long64_t, char>> b12; { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Long64_t bco; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("bco", 1); g->SetBranchStatus("scaled", 1);
    g->SetBranchAddress("bco", &bco); g->SetBranchAddress("scaled", &sc); b12.reserve(g->GetEntries()); for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); b12.push_back({bco, (char) ((sc >> 12) & 1)}); } std::sort(b12.begin(), b12.end()); }
  CV::Store* S[2]; S[0] = new CV::Store(); S[1] = new CV::Store();
  std::ifstream in(list); std::string f; TChain ch("DecayTree"); while (in >> f) ch.Add(f.c_str()); nss_attach(&ch);
  CV::Eval e(&ch, t ? "Lambda0" : "K_S0", 2); TTreeFormula fb("b", "GL1_BCO", &ch), fpz("pz", "primary_vertex_z", &ch), fnv("nv", "nss.nVtxInXing", &ch); int cur = -1; long n[2] = {0, 0}, nog = 0, nsel = 0;
  for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.LoadTree(i); if (ch.GetTreeNumber() != cur) { cur = ch.GetTreeNumber(); e.update(); fb.UpdateFormulaLeaves(); fpz.UpdateFormulaLeaves(); fnv.UpdateFormulaLeaves(); }
    if (e.f[0]->GetNdata() <= 0) continue;
    int c1 = (int) e.f[CV::Eval::CR1]->EvalInstance(), c2 = (int) e.f[CV::Eval::CR2]->EvalInstance(); if (c1 != c2 || c1 < 0 || c1 > 359) continue;
    if (fabs(fpz.EvalInstance()) >= 10. || (int) fnv.EvalInstance() != 1) { nsel++; continue; }
    int k = 1; if (c1 == 0) { Long64_t q = (Long64_t) fb.EvalInstance(); auto it = std::lower_bound(b12.begin(), b12.end(), std::make_pair(q, (char) -1)); if (it == b12.end() || it->first != q) { nog++; continue; } if (it->second != 1) continue; k = 0; }
    if (e.fill(*S[k])) n[k]++; }
  printf("EFFCLS4 cutv t %d entries %lld filled x0 %ld x1 %ld crossing-0 without GL1 %ld sel-rejected %ld\n", t, ch.GetEntries(), n[0], n[1], nog, nsel);
  TFile O(out, "RECREATE"); for (int k = 0; k < 2; k++) { TDirectory* d = O.mkdir(Form("x%d", k)); d->cd(); for (int s = 0; s < 3; s++) for (int b = 0; b <= CV::NB; b++) S[k]->hm[s][b]->Write(); for (auto& h : S[k]->H) if (h.second->GetEntries() > 0) h.second->Write(); } O.Close(); }
// ---- dedx18.C
void dedx18(const char* list, const char* gl1f, const char* out) {
  const bool DATA = gl1f && *gl1f; TH1::AddDirectory(false);
  std::vector<std::pair<Long64_t, char>> b12;
  if (DATA) { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Long64_t bco; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("bco", 1); g->SetBranchStatus("scaled", 1);
    g->SetBranchAddress("bco", &bco); g->SetBranchAddress("scaled", &sc); for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); b12.push_back({bco, (char) ((sc >> 12) & 1)}); } std::sort(b12.begin(), b12.end()); }
  TH3F* H[3][2][CV::NB + 1]; for (int s = 1; s <= 2; s++) for (int k = 0; k < 2; k++) for (int b = 0; b <= CV::NB; b++) H[s][k][b] = new TH3F(Form("h3_%s_x%d_b%d", CV::SPN[s], k, b), "", 12, 0.2, 2.6, 150, 0, 3000, 60, 1.08, 1.20);
  std::ifstream in(list); std::string f; TChain ch("DecayTree"); while (in >> f) ch.Add(f.c_str()); if (DATA) nss_attach(&ch);
  CV::Eval e(&ch, "Lambda0", 2); TTreeFormula fd("d", "track_2_calculated_dEdx", &ch), fp("p", "track_2_p", &ch);
  TTreeFormula* fb = DATA ? new TTreeFormula("b", "GL1_BCO", &ch) : nullptr; TTreeFormula* fpz = DATA ? new TTreeFormula("pz", "primary_vertex_z", &ch) : nullptr; TTreeFormula* fnv = DATA ? new TTreeFormula("nv", "nss.nVtxInXing", &ch) : nullptr;
  int cur = -1; long n[2] = {0, 0};
  for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.LoadTree(i); if (ch.GetTreeNumber() != cur) { cur = ch.GetTreeNumber(); e.update(); fd.UpdateFormulaLeaves(); fp.UpdateFormulaLeaves(); if (DATA) { fb->UpdateFormulaLeaves(); fpz->UpdateFormulaLeaves(); fnv->UpdateFormulaLeaves(); } }
    if (e.f[0]->GetNdata() <= 0) continue; int k = 1;
    if (DATA) { int c1 = (int) e.f[CV::Eval::CR1]->EvalInstance(), c2 = (int) e.f[CV::Eval::CR2]->EvalInstance(); if (c1 != c2 || c1 < 0 || c1 > 359) continue;
      if (fabs(fpz->EvalInstance()) >= 10. || (int) fnv->EvalInstance() != 1) continue;
      if (c1 == 0) { Long64_t q = (Long64_t) fb->EvalInstance(); auto it = std::lower_bound(b12.begin(), b12.end(), std::make_pair(q, (char) -1)); if (it == b12.end() || it->first != q || it->second != 1) continue; k = 0; } }
    double pt, y, m; int s = e.allpass(pt, y, m); if (s < 1 || pt < CV::PB[0] || pt >= CV::PB[CV::NB] || pt < CV::ptl_min()) continue; int b = -1; for (int q = 0; q < CV::NB; q++) if (pt >= CV::PB[q] && pt < CV::PB[q + 1]) b = q;
    double p = fp.EvalInstance(), d = fd.EvalInstance(); H[s][k][b]->Fill(p, d, m); H[s][k][CV::NB]->Fill(p, d, m); n[k]++; }
  printf("DEDX18 %s entries %lld filled x0 %ld x1 %ld\n", DATA ? "data" : "emb", ch.GetEntries(), n[0], n[1]);
  TFile O(out, "RECREATE"); for (int s = 1; s <= 2; s++) for (int k = 0; k < 2; k++) for (int b = 0; b <= CV::NB; b++) if (H[s][k][b]->GetEntries() > 0) H[s][k][b]->Write(); O.Close(); }
// ---- dedx19.C
namespace DX19 {
const double PMU[11] = {771.5, 515.5, 372.7, 297.6, 258.5, 234.2, 219.0, 208.2, 202.1, 197.6, 194.1}, PSG[11] = {156.7, 107.1, 73.5, 55.2, 47.8, 41.9, 40.6, 38.0, 38.2, 35.1, 34.9};  // p 0.4-2.6, 0.2 steps
const double IMU[11] = {207.5, 195.7, 191.8, 190.5, 186.4, 189.9, 190.6, 188.5, 190.4, 198.1, 200.7}, ISG[11] = {39.6, 41.7, 39.7, 38.7, 36.3, 33.8, 34.7, 31.3, 28.1, 26.0, 23.3};  // p 0.2-1.3, 0.1 steps
bool inp(double p, double d) { if (p < 0.4 || p >= 2.6) return true; int i = (int) ((p - 0.4) / 0.2); return fabs(d - PMU[i]) < 3 * PSG[i]; }
bool inpi(double p, double d) { int i = p < 0.2 ? 0 : (p >= 1.3 ? 10 : (int) ((p - 0.2) / 0.1)); return fabs(d - IMU[i]) < 3 * ISG[i]; } }
void dedx19(const char* list, int t, const char* gl1f, const char* out) {
  const bool DATA = gl1f && *gl1f; TH1::AddDirectory(false); const double me = 0.000511;
  std::vector<std::pair<Long64_t, char>> b12;
  if (DATA) { TFile G(gl1f); TTree* g = (TTree*) G.Get("gl1"); Long64_t bco; ULong64_t sc; g->SetBranchStatus("*", 0); g->SetBranchStatus("bco", 1); g->SetBranchStatus("scaled", 1);
    g->SetBranchAddress("bco", &bco); g->SetBranchAddress("scaled", &sc); for (Long64_t i = 0; i < g->GetEntries(); i++) { g->GetEntry(i); b12.push_back({bco, (char) ((sc >> 12) & 1)}); } std::sort(b12.begin(), b12.end()); }
  std::vector<TH1*> OUT;
  std::ifstream in(list); std::string f; TChain ch("DecayTree"); while (in >> f) ch.Add(f.c_str()); if (DATA) nss_attach(&ch);
  CV::Eval e(&ch, t ? "Lambda0" : "K_S0", 2);
  std::vector<TTreeFormula*> F; for (const char* x : {"track_1_calculated_dEdx", "track_1_p", "track_2_calculated_dEdx", "track_2_p", "track_1_px", "track_1_py", "track_1_pz", "track_2_px", "track_2_py", "track_2_pz"}) F.push_back(new TTreeFormula(x, x, &ch));
  TTreeFormula* fb = DATA ? new TTreeFormula("b", "GL1_BCO", &ch) : nullptr; TTreeFormula* fpz = DATA ? new TTreeFormula("pz", "primary_vertex_z", &ch) : nullptr; TTreeFormula* fnv = DATA ? new TTreeFormula("nv", "nss.nVtxInXing", &ch) : nullptr;
  TH2F* HC[3][2][CV::NB + 1]; TH3F* HPI[3][2]; TH3F* HEE[3][2]; TH3F* HK[2];
  if (t) { for (int s = 1; s <= 2; s++) for (int k = 0; k < 2; k++) { for (int b = 0; b <= CV::NB; b++) { HC[s][k][b] = new TH2F(Form("hc_%s_x%d_b%d", CV::SPN[s], k, b), "", 120, 1.08, 1.20, 8, -0.5, 7.5); OUT.push_back(HC[s][k][b]); }
      HPI[s][k] = new TH3F(Form("hpi_%s_x%d", CV::SPN[s], k), "", 13, 0.0, 1.3, 150, 0, 1500, 60, 1.08, 1.20); OUT.push_back(HPI[s][k]);
      HEE[s][k] = new TH3F(Form("hee_%s_x%d", CV::SPN[s], k), "", 3, 0, 3, 60, 0, 0.3, 60, 1.08, 1.20); OUT.push_back(HEE[s][k]); } }  // pT group 0.6-0.8, 0.8-1.2, 1.2-2.0
  else for (int k = 0; k < 2; k++) { HK[k] = new TH3F(Form("hk_x%d", k), "", 26, 0.0, 2.6, 150, 0, 1500, 120, 0.38, 0.62); OUT.push_back(HK[k]); }
  int cur = -1; long n[2] = {0, 0};
  for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.LoadTree(i); if (ch.GetTreeNumber() != cur) { cur = ch.GetTreeNumber(); e.update(); for (auto* x : F) x->UpdateFormulaLeaves(); if (DATA) { fb->UpdateFormulaLeaves(); fpz->UpdateFormulaLeaves(); fnv->UpdateFormulaLeaves(); } }
    if (e.f[0]->GetNdata() <= 0) continue; int k = 1;
    if (DATA) { int c1 = (int) e.f[CV::Eval::CR1]->EvalInstance(), c2 = (int) e.f[CV::Eval::CR2]->EvalInstance(); if (c1 != c2 || c1 < 0 || c1 > 359) continue;
      if (fabs(fpz->EvalInstance()) >= 10. || (int) fnv->EvalInstance() != 1) continue;
      if (c1 == 0) { Long64_t q = (Long64_t) fb->EvalInstance(); auto it = std::lower_bound(b12.begin(), b12.end(), std::make_pair(q, (char) -1)); if (it == b12.end() || it->first != q || it->second != 1) continue; k = 0; } }
    double pt, y, m; int s = e.allpass(pt, y, m); if (s < 0 || (t && s < 1)) continue; double v[10]; for (int j = 0; j < 10; j++) v[j] = F[j]->EvalInstance(); n[k]++;
    if (!t) { HK[k]->Fill(v[1], v[0], m); HK[k]->Fill(v[3], v[2], m); continue; }
    if (pt < CV::PB[0] || pt >= CV::PB[CV::NB] || pt < CV::ptl_min()) continue; int b = -1; for (int q = 0; q < CV::NB; q++) if (pt >= CV::PB[q] && pt < CV::PB[q + 1]) b = q;
    double a2 = v[4] * v[4] + v[5] * v[5] + v[6] * v[6], c2 = v[7] * v[7] + v[8] * v[8] + v[9] * v[9], E = sqrt(a2 + me * me) + sqrt(c2 + me * me), px = v[4] + v[7], py = v[5] + v[8], pz = v[6] + v[9];
    double mee = sqrt(std::max(0., E * E - px * px - py * py - pz * pz));
    int code = (DX19::inp(v[3], v[2]) ? 1 : 0) | (DX19::inpi(v[1], v[0]) ? 2 : 0) | (mee < 0.05 ? 4 : 0);  // proton = track_2, pion = track_1
    HC[s][k][b]->Fill(m, code); HC[s][k][CV::NB]->Fill(m, code);
    int g = pt < 0.8 ? 0 : (pt < 1.2 ? 1 : (pt < 2.0 ? 2 : -1)); if (g >= 0) { HPI[s][k]->Fill(v[1], v[0], m); HEE[s][k]->Fill(g + 0.5, mee, m); } }
  printf("DEDX19 %s t %d entries %lld filled x0 %ld x1 %ld\n", DATA ? "data" : "emb", t, ch.GetEntries(), n[0], n[1]);
  TFile O(out, "RECREATE"); for (auto* h : OUT) if (h->GetEntries() > 0) h->Write(); O.Close(); }
// ---- mbdx.C: crossing class 0 = crossing 0 with scaled bit 12, 1 = crossing 0 without it, 2 = crossing 0 with no GL1 match, 3 = crossings 1-5, 4 = crossings 6-359
void mbdx(const char* listf, const char* gl1f, const char* outf) {
  std::vector<std::pair<Long64_t, ULong64_t>> tab; { TFile g(gl1f); TTree* t = (TTree*) g.Get("gl1"); Long64_t b; ULong64_t s; t->SetBranchAddress("bco", &b); t->SetBranchAddress("scaled", &s);
    tab.reserve(t->GetEntries()); for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); tab.push_back({b, s}); } } std::sort(tab.begin(), tab.end());
  TFile* fo = new TFile(outf, "RECREATE"); const int NCL = 5; const char* cl[NCL] = {"x0mbd", "x0other", "x0nomatch", "x1to5", "x6to359"};
  TH2D *hp[3][NCL], *hn[3][NCL]; for (int s = 0; s < 3; s++) for (int c = 0; c < NCL; c++) {
    hp[s][c] = new TH2D(Form("mpt_%s_%s", CV::SPN[s], cl[c]), "", 240, 0, 12, 120, s ? 1.08 : 0.38, s ? 1.20 : 0.66); hp[s][c]->Sumw2();
    hn[s][c] = new TH2D(Form("mntrk_%s_%s", CV::SPN[s], cl[c]), "", 60, -0.5, 59.5, 120, s ? 1.08 : 0.38, s ? 1.20 : 0.66); hn[s][c]->Sumw2(); }
  TH1D* hc = new TH1D("ncand", "selected candidates per class", NCL, 0, NCL); TH1D* hf = new TH1D("nfiles", "", 1, 0, 1);
  std::ifstream in(listf); std::string a, b;
  while (in >> a >> b) { hf->Fill(0.5); for (int k = 0; k < 2; k++) { TFile* f = TFile::Open((k ? b : a).c_str()); if (!f || f->IsZombie()) continue; TTree* K = (TTree*) f->Get("DecayTree"); if (!K) { f->Close(); continue; }
      CV::Eval E(K, k ? "Lambda0" : "K_S0", 2); TTreeFormula fb("b", "GL1_BCO", K), fc1("c1", "track_1_bunch_crossing", K), fc2("c2", "track_2_bunch_crossing", K), fn("n", "nTracksOfVertex", K); E.update(); double pt, y, m;
      for (Long64_t i = 0; i < K->GetEntries(); i++) { K->GetEntry(i); int s = E.allpass(pt, y, m); if (s < 0) continue; int c1 = (int) lround(fc1.EvalInstance()), c2 = (int) lround(fc2.EvalInstance()); if (c1 != c2 || c1 < 0 || c1 > 359) continue;
        int c; if (c1 == 0) { Long64_t bc = (Long64_t) fb.EvalInstance64(); auto it = std::lower_bound(tab.begin(), tab.end(), std::make_pair(bc, (ULong64_t) 0)); if (it == tab.end() || it->first != bc) c = 2; else c = ((it->second >> 12) & 1) ? 0 : 1; }
        else c = c1 <= 5 ? 3 : 4;
        hc->Fill(c); hp[s][c]->Fill(pt, m); if (pt >= 0.6 && pt < 4.) hn[s][c]->Fill(fn.EvalInstance(), m); } f->Close(); } }
  printf("MBDX files %.0f candidates:", hf->GetBinContent(1)); for (int c = 0; c < NCL; c++) printf(" %s %.0f", cl[c], hc->GetBinContent(c + 1)); printf("\n");
  fo->Write(); fo->Close(); }
