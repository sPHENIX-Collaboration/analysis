// [hf-emb6-ana] c9.h: c6.h extended to D0 -> K pi, D+ -> K pi pi, Ds -> phi pi, D+ -> phi pi (+ Lc, D*) and to the extended variables
// of the BDT / rectangular-cut study (user 2026-12-14: "do it for D0, D+, D*, Ds&D+, Lc", "also try rectangular cuts optimization").
// Channels: lc dstar (as c6), d0, dplus (K pi pi), ds (phi pi, Ds peak), dpphi (phi pi, D+ peak; same KFP_Ds tree as ds).
// v0..v4 for d0/dplus/ds/dpphi as lc: min |trk PV-DCA|, DIRA, L/sigma_L, vertex chi2/ndf, max pair DCA.
// X (12 extended variables, all from the KFP trees; "trk" = the D (D*: D0) daughters):
//   x0 |D PV-DCA| (D*: D0), x1 D FDchi2, x2 min |trk PV-DCA/sigma|, x3 max trk chi2/ndf, x4 min trk MVTX hits, x5 min trk TPC hits,
//   x6 max pair DCA/sigma, x7 D decay length, x8 ds/dpphi |m(KK) - m(phi)|, dstar |soft-pi PV-DCA/sigma|, x9 ds/dpphi |phi PV-DCA|,
//   dstar soft-pi chi2/ndf, x10 3-body |track_3 PV-DCA|, x11 min trk pT.
#pragma once
#include "c6.h"
#include <TString.h>
namespace c9 {
struct X { float x[12]; };
inline const char* x_leaves() { return "x0/F:x1/F:x2/F:x3/F:x4/F:x5/F:x6/F:x7/F:x8/F:x9/F:x10/F:x11/F"; }
struct Ch9 { c6::Ch C; std::string kfpData; std::vector<std::string> xf; double fLo, fHi, m2;  // fit range, second peak (phi pi) or 0
};
inline Ch9 chan(const std::string& c) {
  Ch9 r; if (c == "lc" || c == "dstar") { r.C = c6::chan(c); }
  else { c6::Ch& x = r.C; x.tag = c; x.dst = false; x.d0k = "0"; x.upper = {false, false, false, true, true};
    x.grid = {{0.005, 0.01}, {0.95, 0.99}, {-1e9, 5}, {10, 3}, {0.03, 0.01}}; x.vn = {"min trk PV-DCA >", "DIRA >", "L/sL >", "vtx chi2/ndf <", "max pair DCA <"};
    std::string P; if (c == "d0") { x.kfp = "D0"; P = "D0_"; x.title = "D^{0}#rightarrowK#pi"; x.dau = {"track_1_", "track_2_"}; x.q = "track_1_charge+track_2_charge";
        x.mPDG = 1.86484; x.mLo = 1.70; x.mHi = 2.05; x.sbLL = 1.72; x.sbLH = 1.78; x.sbRL = 1.95; x.sbRH = 2.01; x.frag = 0.542; x.br = 0.03947; x.nbins = 70; }
    else if (c == "dplus") { x.kfp = "Dplus"; P = "Dplus_"; x.title = "D^{#pm}#rightarrowK#pi#pi"; x.dau = {"track_1_", "track_2_", "track_3_"}; x.q = "track_1_charge+track_2_charge+track_3_charge";
        x.mPDG = 1.86966; x.mLo = 1.70; x.mHi = 2.05; x.sbLL = 1.73; x.sbLH = 1.80; x.sbRL = 1.94; x.sbRH = 2.01; x.frag = 0.226; x.br = 0.0938; x.nbins = 70; }
    else { x.kfp = "Ds"; P = "D_splus_"; x.dau = {"phi_track_1_", "phi_track_2_", "track_3_"}; x.q = "phi_track_1_charge+phi_track_2_charge+track_3_charge"; x.mLo = 1.75; x.mHi = 2.10; x.nbins = 70;
      if (c == "ds") { x.title = "D_{s}^{#pm}#rightarrow#phi#pi"; x.mPDG = 1.96835; x.sbLL = 1.905; x.sbLH = 1.935; x.sbRL = 2.01; x.sbRH = 2.08; x.frag = 0.088; x.br = 0.0224; }
      else { x.title = "D^{#pm}#rightarrow#phi#pi"; x.mPDG = 1.86966; x.sbLL = 1.76; x.sbLH = 1.825; x.sbRL = 1.905; x.sbRH = 1.935; x.frag = 0.226; x.br = 0.00269; } }
    x.mk = P + "mass"; x.ptk = P + "pT";
    std::vector<std::string> pd; for (auto& d : x.dau) pd.push_back("fabs(" + d + "PV_DCA)");
    x.vf = {c6::mn(pd, true), P + "DIRA", P + "decayLength/" + P + "decayLengthErr", P + "chi2/" + P + "nDoF", x.dau.size() == 2 ? std::string("track_1_track_2_DCA") : c6::mn({"track_1_track_2_DCA", "track_1_track_3_DCA", "track_2_track_3_DCA"}, false)}; }
  c6::Ch& x = r.C; r.kfpData = x.kfp; r.m2 = 0; r.fLo = x.mLo; r.fHi = x.mHi;
  if (x.tag == "lc") { r.fLo = 2.20; r.fHi = 2.40; } if (x.tag == "d0") { r.fLo = 1.72; r.fHi = 2.02; } if (x.tag == "dplus") { r.fLo = 1.72; r.fHi = 2.03; }
  if (x.tag == "ds") r.m2 = 1.86966; if (x.tag == "dpphi") r.m2 = 1.96835;
  const std::string P = x.tag == "lc" ? "Lambda_cplus_" : (x.tag == "dstar" || x.tag == "d0" ? "D0_" : (x.tag == "dplus" ? "Dplus_" : "D_splus_"));
  std::vector<std::string> T = x.dst ? std::vector<std::string>{"D0_track_1_", "D0_track_2_"} : x.dau; const bool three = !x.dst && T.size() == 3;
  auto L = [&](const char* s, const char* f) { std::vector<std::string> v; for (auto& t : T) v.push_back(Form(f, (t + s).c_str(), t.c_str())); return v; };
  std::vector<std::string> nd; for (auto& t : T) nd.push_back(t + "chi2/" + t + "nDoF");
  r.xf = {"fabs(" + P + "PV_DCA)", P + "FDchi2", c6::mn(L("PV_DCA_sig", "fabs(%s)"), true), c6::mn(nd, false), c6::mn(L("MVTX_nHits", "%s"), true), c6::mn(L("TPC_nHits", "%s"), true),
          three ? c6::mn({"fabs(track_1_track_2_DCA_sig)", "fabs(track_1_track_3_DCA_sig)", "fabs(track_2_track_3_DCA_sig)"}, false) : std::string("fabs(track_1_track_2_DCA_sig)"), P + "decayLength",
          x.kfp == "Ds" ? std::string("fabs(phi_mass-1.019461)") : (x.dst ? std::string("fabs(track_3_PV_DCA_sig)") : std::string("0")),
          x.kfp == "Ds" ? std::string("fabs(phi_PV_DCA)") : (x.dst ? std::string("track_3_chi2/track_3_nDoF") : std::string("0")),
          three ? std::string("fabs(track_3_PV_DCA)") : std::string("0"), c6::mn(L("pT", "%s"), true)};
  return r; }
struct XReader { std::vector<TTreeFormula*> f; XReader(const Ch9& c, TTree* t) { for (auto& s : c.xf) f.push_back(new TTreeFormula("xf", s.c_str(), t)); }
  void fill(X& x) { for (size_t k = 0; k < f.size(); k++) x.x[k] = f[k]->EvalInstance(); } };
}  // namespace c9
