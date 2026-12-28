// [hf-v2] d0slim2.C (2026-12-28): d0slim.C for X. Dong's second production (charm591_v2), where the hit counts are in the leaves
// track_N_<det>_nHits (the _nStates leaves are 0). Nothing else is changed; the slim tree has the same format. Usage: d0slim2.C+(file, out)
// [hf-p007] d0slim.C (user 2026-12-22 "Do both": D0 -> K pi rate probe): slim tree of D0 -> K pi candidates from one of X. Dong's merged
// ana.591/2026p007 KFP_D0 files. Mass recomputed from the daughters (PDG masses from track_N_PDG_ID) with the momentum-scale (kappa) map of
// the run period, as dp8.C/dp9.C do for D+-. Kept: event class of dp9c "E1" (both daughters in one crossing 1-359, |z_PV| < 10 cm; the
// one-vertex requirement npv == 1 is NOT applied here, npv is stored), pT 1-10, mass 1.69-2.05, and a loose preselection
// (min |trk PV-DCA| > 0.006, DIRA > 0.98, pair DCA < 0.02, vertex chi2/ndf < 20). Usage: d0slim.C+("KFP_D0_run000<run>_p<k>.root", "out.root")
#include "c9.h"
#include <TFile.h>
#include <TTree.h>
#include <TParameter.h>
#include <TTreeFormula.h>
static std::string nnmap7(int r) { const std::string M = getenv("HFC_NNMAP7") ? getenv("HFC_NNMAP7") : "/sphenix/tg/tg01/hf/hjheng/Momentum-Scale-Map/run3pp_ana591privateKFP_2026p007_v001_";
  const std::string p = r <= 80915 ? "run80904to80915" : (r <= 81566 ? "run81556to81566" : (r <= 81586 ? "run81575to81586" : "run81600to81609")); return M + p + "_20261215/kappa_lookup.csv"; }
void d0slim2(const char* f, const char* out) {
  const std::string fs(f); const int run = atoi(fs.substr(fs.find("_run") + 4, 8).c_str()); const int part = atoi(fs.substr(fs.rfind("_p") + 2).c_str());
  c6::Kappa K; if (!K.load(nnmap7(run).c_str())) { printf("D0S STOP cannot load %s\n", nnmap7(run).c_str()); return; }
  TFile F(f); TTree* t = (TTree*) F.Get("DecayTree"); if (!t) { printf("D0S STOP no DecayTree in %s\n", f); return; }
  auto* pn = (TParameter<Long64_t>*) F.Get("nEventsProcessed"); const double nev = pn ? pn->GetVal() : -1;
  const c9::Ch9 G = c9::chan("d0"); c6::Reader R(G.C, t);
  TTreeFormula p1("p1", "track_1_pT", t), p2("p2", "track_2_pT", t), i1("i1", "track_1_INTT_nHits", t), i2("i2", "track_2_INTT_nHits", t), m1("m1", "track_1_MVTX_nHits", t), m2("m2", "track_2_MVTX_nHits", t);
  TTreeFormula t1("t1", "track_1_TPC_nHits", t), t2("t2", "track_2_TPC_nHits", t), c1("c1", "track_1_chi2/track_1_nDoF", t), c2("c2", "track_2_chi2/track_2_nDoF", t), pid("pid", "D0_PDG_ID", t);
  TFile O(out, "recreate"); TTree T("d", "D0 slim"); float b[16]; T.Branch("b", b, "m/F:pt/F:y/F:v0/F:v1/F:v2/F:v3/F:v4/F:npv/F:minpt/F:mvtx/F:intt/F:tpc/F:tchi/F:pid/F:run/F");
  const Long64_t n = t->GetEntries(); Long64_t ncl = 0, nk = 0; double smv = 0, sin = 0;
  for (Long64_t i = 0; i < n; i++) { t->LoadTree(i); c6::Cand c; R.fill(c, &K);
    if (!(fabs(c.pvz) < 10 && c.xing == c.xingmin && c.xing >= 1 && c.xing <= 359)) continue; ncl++;
    if (c.pt < 1 || c.pt >= 10 || c.m < 1.69 || c.m >= 2.05) continue; if (!(c.v[0] > 0.006 && c.v[1] > 0.98 && c.v[4] < 0.02 && c.v[3] < 20)) continue;
    const double mt = sqrt(c.m * c.m + c.pt * c.pt);
    b[0] = c.m; b[1] = c.pt; b[2] = asinh(c.pt * sinh(c.eta) / mt); for (int k = 0; k < 5; k++) b[3 + k] = c.v[k]; b[8] = c.npv;
    b[9] = std::min(p1.EvalInstance(), p2.EvalInstance()); b[10] = std::min(m1.EvalInstance(), m2.EvalInstance()); b[11] = std::min(i1.EvalInstance(), i2.EvalInstance());
    b[12] = std::min(t1.EvalInstance(), t2.EvalInstance()); b[13] = std::max(c1.EvalInstance(), c2.EvalInstance()); b[14] = pid.EvalInstance(); b[15] = run;
    smv += b[10]; sin += b[11]; nk++; T.Fill(); }
  O.cd(); T.Write(); O.Close();
  printf("D0S run %d part %d nEvP %.0f entries %lld inclassE1 %lld kept %lld meanMinMVTX %.2f meanMinINTT %.2f\n", run, part, nev, n, ncl, nk, nk ? smv / nk : 0, nk ? sin / nk : 0); }
