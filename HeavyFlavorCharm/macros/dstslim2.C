// [hf-v2] dstslim2.C (2026-12-28): dstslim.C for X. Dong's second production (charm591_v2), where the hit counts are in the leaves
// <track>_MVTX_nHits (the _nStates leaves are 0). Nothing else is changed; the slim tree has the same format. Usage: dstslim2.C+(file, out)
// [hf-p007] dstslim.C (user 2026-12-22 "D*": D*+- -> D0(K pi) pi rate probe): slim tree of D* candidates from one of X. Dong's merged
// ana.591/2026p007 KFP_Dstar files. Masses recomputed from the three tracks with the momentum-scale (kappa) map of the run period.
// Right sign (RS): kaon = the D0 daughter with the charge opposite to the soft pion; wrong sign (WS): the other D0 daughter as kaon.
// Kept: class E1 (all three tracks in one crossing 1-359, |z_PV| < 10 cm; npv stored, not cut), D* pT 2-10 GeV/c, D0 DIRA > 0.9,
// D0 pair DCA < 0.03 cm, and (|m(K pi) - m_D0| < 0.06 and dm < 0.165) for RS or WS. Usage: dstslim.C+("KFP_Dstar_run000<run>_p<k>.root", "out.root")
#include "c9.h"
#include <TFile.h>
#include <TTree.h>
#include <TParameter.h>
#include <TTreeFormula.h>
static std::string nnmap7(int r) { const std::string M = getenv("HFC_NNMAP7") ? getenv("HFC_NNMAP7") : "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana591privateKFP_2026p007_v001_";
  const std::string p = r <= 80915 ? "run80904to80915" : (r <= 81566 ? "run81556to81566" : (r <= 81586 ? "run81575to81586" : "run81600to81609")); return M + p + "_20261215/kappa_lookup.csv"; }
void dstslim2(const char* f, const char* out) {
  const std::string fs(f); const int run = atoi(fs.substr(fs.find("_run") + 4, 8).c_str()); const int part = atoi(fs.substr(fs.rfind("_p") + 2).c_str());
  c6::Kappa K; if (!K.load(nnmap7(run).c_str())) { printf("DSS STOP cannot load %s\n", nnmap7(run).c_str()); return; }
  TFile F(f); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) { printf("DSS STOP no DecayTree in %s\n", f); return; }
  auto* pn = (TParameter<Long64_t>*) F.Get("nEventsProcessed"); const double nev = pn ? pn->GetVal() : -1;
  const char* D[3] = {"D0_track_1_", "D0_track_2_", "track_3_"}; TTreeFormula *fp[3], *fe[3], *fh[3], *fq[3], *fx[3], *fd[3], *fm[3];
  for (int k = 0; k < 3; k++) { auto mk = [&](const char* v) { return new TTreeFormula("a", (std::string(D[k]) + v).c_str(), t); };
    fp[k] = mk("pT"); fe[k] = mk("pseudorapidity"); fh[k] = mk("phi"); fq[k] = mk("charge"); fx[k] = mk("bunch_crossing"); fd[k] = mk("PV_DCA"); fm[k] = mk("MVTX_nHits"); }
  TTreeFormula dira("dira", "D0_DIRA", t), ls("ls", "D0_decayLength/D0_decayLengthErr", t), pd("pd", "track_1_track_2_DCA", t), chi("chi", "D0_chi2/D0_nDoF", t), npv("npv", "nPrimaryVerticesOfBC", t), pvz("pvz", "primary_vertex_z", t);
  TFile O(out, "recreate"); TTree T("d", "Dstar slim"); float b[17];
  T.Branch("b", b, "dm/F:mk/F:dmw/F:mkw/F:pt/F:dira/F:ls/F:pd/F:chi/F:dca/F:minpt/F:spt/F:sdca/F:npv/F:mvtx/F:smvtx/F:run/F");
  const double MK = 0.493677, MP = 0.13957039, MD = 1.86484; const Long64_t n = t->GetEntries(); Long64_t ncl = 0, nk = 0, nss = 0, nrs = 0;
  for (Long64_t i = 0; i < n; i++) { t->LoadTree(i);
    const double x0 = fx[0]->EvalInstance(), x1 = fx[1]->EvalInstance(), x2 = fx[2]->EvalInstance(); if (!(x0 == x1 && x1 == x2 && x0 >= 1 && x0 <= 359)) continue; if (!(fabs(pvz.EvalInstance()) < 10)) continue; ncl++;
    const double di = dira.EvalInstance(), pdc = pd.EvalInstance(); if (!(di > 0.9 && pdc < 0.03)) continue;
    double p[3], e[3], h[3]; int q[3]; for (int k = 0; k < 3; k++) { p[k] = fp[k]->EvalInstance(); e[k] = fe[k]->EvalInstance(); h[k] = fh[k]->EvalInstance(); q[k] = fq[k]->EvalInstance() > 0 ? 1 : -1; p[k] *= K(q[k], p[k], e[k], h[k]); }
    if (q[0] == q[1]) { nss++; continue; }
    const double sx = p[0] * cos(h[0]) + p[1] * cos(h[1]) + p[2] * cos(h[2]), sy = p[0] * sin(h[0]) + p[1] * sin(h[1]) + p[2] * sin(h[2]); const double pt = hypot(sx, sy); if (pt < 2 || pt >= 10) continue;
    auto mass = [&](int nd, const double* m) { double s[4] = {0, 0, 0, 0}; for (int k = 0; k < nd; k++) { const double px = p[k] * cos(h[k]), py = p[k] * sin(h[k]), pz = p[k] * sinh(e[k]); s[0] += px; s[1] += py; s[2] += pz; s[3] += sqrt(px * px + py * py + pz * pz + m[k] * m[k]); }
      return sqrt(std::max(s[3] * s[3] - s[0] * s[0] - s[1] * s[1] - s[2] * s[2], 0.)); };
    const int ik = q[0] != q[2] ? 0 : 1; double mk[2], dm[2];
    for (int w = 0; w < 2; w++) { const int kk = w ? 1 - ik : ik; const double m[3] = {kk == 0 ? MK : MP, kk == 1 ? MK : MP, MP}; mk[w] = mass(2, m); dm[w] = mass(3, m) - mk[w]; }
    const bool rs = fabs(mk[0] - MD) < 0.06 && dm[0] < 0.165, ws = fabs(mk[1] - MD) < 0.06 && dm[1] < 0.165; if (!rs && !ws) continue; if (rs) nrs++;
    b[0] = dm[0]; b[1] = mk[0]; b[2] = dm[1]; b[3] = mk[1]; b[4] = pt; b[5] = di; b[6] = ls.EvalInstance(); b[7] = pdc; b[8] = chi.EvalInstance();
    b[9] = std::min(fabs(fd[0]->EvalInstance()), fabs(fd[1]->EvalInstance())); b[10] = std::min(p[0], p[1]); b[11] = p[2]; b[12] = fabs(fd[2]->EvalInstance()); b[13] = npv.EvalInstance();
    b[14] = std::min(fm[0]->EvalInstance(), fm[1]->EvalInstance()); b[15] = fm[2]->EvalInstance(); b[16] = run; nk++; T.Fill(); }
  O.cd(); T.Write(); O.Close();
  printf("DSS run %d part %d nEvP %.0f entries %lld inclassE1 %lld kept %lld RS %lld sameSignD0 %lld\n", run, part, nev, n, ncl, nk, nrs, nss); }
