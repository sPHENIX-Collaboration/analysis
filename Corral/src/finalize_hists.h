#ifndef FINALIZE_HISTS_H
#define FINALIZE_HISTS_H
#include <cstdlib>
#include "TString.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraph.h"
#include "TDirectory.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TH1.h"
#include "TLine.h"
#include "TLegend.h"
#include "TVirtualPad.h"
#include "fluct_common.h"
#include <cmath>
#include <algorithm>
#ifndef CORRAL_DIR_DEFAULT
#define CORRAL_DIR_DEFAULT "./"
#endif
inline TString CorralDir(){
	const char* e	= getenv("CORRAL_DIR");
	TString d		= (e && *e) ? TString(e) : TString(CORRAL_DIR_DEFAULT);
	if (!d.EndsWith("/")) d += "/";
	return d;
}
//
// dE/dx gates (2026-12-22): the KFP gates of the dedxStabilizer, read in place from the analysis repo,
// <repo>/dedxStabilizer/tables/v002/dedxGates_stabilized_ana591_{pp,oo}.root (TF1 <sp>_lo/_hi vs |p|, GeV/c), one per
// collision system (source name contains "oo" -> O+O). Sampled into TGraphs lo[ig], hi[ig], ig = 0 pi, 1 K, 2 p, 3 d, 4 t, on
// pmin..pmax. pi, K, p are drawn on the full-track |p|; d, t (2026-12-23) on the |p| of the TPC SEED, and valid only above
// <sp>_pmin (their graphs start there; gpmin[ig] if given). Returns the file name, "" if it cannot be read.
inline TString DedxGatesFile(const TString &src){
	return CorralDir() + "../dedxStabilizer/tables/v002/dedxGates_stabilized_ana591_" + (src.Contains("oo") ? "oo" : "pp") + ".root";
}
static const int NDEDXGATE = 5;
static const int DedxGateSpecies[NDEDXGATE] = { kSpeciesPion, kSpeciesKaon, kSpeciesProton, kSpeciesDeuteron, kSpeciesTriton };
inline TString DedxGateGraphs(const TString &src, TGraph *lo[NDEDXGATE], TGraph *hi[NDEDXGATE], double pmin=0.1, double pmax=5.0, double *gpmin=0){
	const char* sp[NDEDXGATE]	= {"pi","K","p","d","t"};
	TString fn			= DedxGatesFile(src);
	TDirectory *dsave	= gDirectory;
	TFile *f			= TFile::Open(fn.Data(),"READ");
	if (!f || f->IsZombie()){ if (dsave) dsave->cd(); return ""; }
	bool ok	= true;
	for (int i=0;i<NDEDXGATE;i++){
		TF1 *fl	= (TF1*)f->Get(Form("%s_lo",sp[i])), *fh = (TF1*)f->Get(Form("%s_hi",sp[i]));
		if (!fl || !fh){ ok = false; lo[i] = hi[i] = 0; continue; }
		double p0	= pmin;
		if (i>=3){ TParameter<double> *q = (TParameter<double>*)f->Get(Form("%s_pmin",sp[i])); if (!q){ ok = false; lo[i] = hi[i] = 0; continue; } p0 = std::max(pmin,q->GetVal()); }
		if (gpmin) gpmin[i] = p0;
		const int N	= 1000;
		lo[i]	= new TGraph(N); lo[i]->SetName(Form("gGateLo_%s",sp[i]));
		hi[i]	= new TGraph(N); hi[i]->SetName(Form("gGateHi_%s",sp[i]));
		for (int k=0;k<N;k++){ double p = p0*pow(pmax/p0,k/(N-1.)); lo[i]->SetPoint(k,p,fl->Eval(p)); hi[i]->SetPoint(k,p,fh->Eval(p)); }
	}
	f->Close(); delete f;
	if (dsave) dsave->cd();
	return ok ? fn : TString("");
}
//
//---- The d, t PID page (2026-12-23, README_PID.md sec 13), for the chunk PDF and the Finalize PDF. get(name) = the histogram.
//---- Top: dE/dx vs the SEED p with all five gates (vertical lines: seed p caps), positive | negative; seed pT/A of the tracks in the
//---- d | t gate, positive black, negative blue, filled = given the PID. Bottom: d: dcaxy, full p / seed p vs pT/A; y-pT of d and dbar.
template<class GET> void NucleiPage(TCanvas *c, GET get, TGraph *lo[NDEDXGATE], TGraph *hi[NDEDXGATE]){
	const int gcol[NDEDXGATE]	= {kBlue,kGreen+2,kRed,kMagenta+1,kOrange+7};
	const char* gn[NDEDXGATE]	= {"#pi","K","p","d","t"};
	const int nsp[2]			= {kSpeciesDeuteron,kSpeciesTriton};
	c->Clear(); c->Divide(4,2,0.0001,0.0001);
	auto line	= [](double x1,double y1,double x2,double y2,int col){ TLine *l = new TLine(x1,y1,x2,y2); l->SetLineColor(col); l->SetLineWidth(2); l->SetLineStyle(2); l->Draw(); return l; };
	for (int q=0;q<2;q++){
		c->cd(1+q); gPad->SetLogz(1); gPad->SetRightMargin(0.13); gPad->SetLeftMargin(0.13);
		TH1 *h = get(Form("hdedxNuc_%d",q)); if (!h) continue;
		h->SetStats(0); h->Draw("colz");
		TLegend *lg = new TLegend(0.60,0.60,0.86,0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
		for (int i=0;i<NDEDXGATE;i++) for (int s=0;s<2;s++){
			TGraph *g = s ? hi[i] : lo[i]; if (!g) continue;
			g = (TGraph*)g->Clone(); g->SetLineColor(gcol[i]); g->SetLineWidth(1); g->SetLineStyle(1); g->Draw("L same");
			if (s==0) lg->AddEntry(g,Form("%s gate",gn[i]),"l");
		}
		for (int n=0;n<2;n++) line(Species_pmax_pid[nsp[n]],0.,Species_pmax_pid[nsp[n]],2500.,gcol[3+n]);
		lg->Draw();
	}
	for (int n=0;n<2;n++){
		c->cd(3+n); gPad->SetLogy(1); gPad->SetLeftMargin(0.13);
		TH1 *h[2] = {get(Form("hnuc_ptA_%d_0",n)),get(Form("hnuc_ptA_%d_1",n))}, *hi2[2] = {get(Form("hnuc_ptAid_%d_0",n)),get(Form("hnuc_ptAid_%d_1",n))};
		if (!h[0] || !h[1] || !hi2[0] || !hi2[1]) continue;
		TLegend *lg = new TLegend(0.42,0.68,0.89,0.89); lg->SetBorderSize(0); lg->SetFillStyle(0);
		for (int q=0;q<2;q++){
			const int col = q ? kBlue : kBlack; const char* nm = ParticleIDNames[(n ? (q?kParticleIDAntiTriton:kParticleIDTriton) : (q?kParticleIDAntiDeuteron:kParticleIDDeuteron))];
			h[q]->SetStats(0); h[q]->SetLineColor(col); h[q]->SetMinimum(0.5); if (q==0) h[q]->SetTitle(Form("in the %s gate;seed p_{T}/A (GeV/c);tracks",gn[3+n]));
			h[q]->Draw(q?"hist same":"hist");
			hi2[q]->SetLineColor(col); hi2[q]->SetFillColorAlpha(col,0.25); hi2[q]->SetFillStyle(1001); hi2[q]->Draw("hist same");
			lg->AddEntry(hi2[q],Form("%s: gate %.4g, PID %.4g",nm,h[q]->Integral(0,-1),hi2[q]->Integral(0,-1)),"lf");
		}
		lg->AddEntry(line(NUCLEUS_PTA_MIN,0.5,NUCLEUS_PTA_MIN,h[0]->GetMaximum(),kRed),Form("p_{T}/A > %.2f",NUCLEUS_PTA_MIN),"l"); lg->Draw();
	}
	const char* bn[4]	= {"hnuc_dcaxy_0_0","hnuc_pratio_0_0","hnuc_ypt_0_0","hnuc_ypt_0_1"};
	for (int k=0;k<4;k++){
		c->cd(5+k); gPad->SetLogz(1); gPad->SetRightMargin(0.13); gPad->SetLeftMargin(0.13);
		TH1 *h = get(bn[k]); if (!h) continue;
		h->SetStats(0); h->Draw("colz");
		if (k<2) line(NUCLEUS_PTA_MIN,h->GetYaxis()->GetXmin(),NUCLEUS_PTA_MIN,h->GetYaxis()->GetXmax(),kRed);
		else { const double yu = Species_yu[kSpeciesDeuteron], pt0 = Species_ptmin[kSpeciesDeuteron]; line(-yu,0.,-yu,3.,kRed); line(yu,0.,yu,3.,kRed); line(-1.1,pt0,1.1,pt0,kRed); }
	}
}
//
// Finalize configuration (README_Finalize.md). Edit this file to choose what Finalize processes.
//
// FINALIZE_SET : default dataset to combine = lists/<set>/ (manifest.txt gives nlists) and
//                root/<set>/chunks/<prefix>_NN.root (made by run_m_array.bash; <prefix> = CorralFilePrefix(set):
//                corral_m for ana532, corral from ana573 on); -d <dataset> overrides
// FINALIZE_REF : single-job full-stats reference to compare against, root/<dataset>/FINALIZE_REF
// CorralDir()  : project directory holding lists/ and root/ = $CORRAL_DIR if set, else the source
//                tree the binary was built from (CORRAL_DIR_DEFAULT, set by CMakeLists.txt)
// FinalizeHists: histogram BASE names; Finalize appends _<ipaty> for every pairtype, so
//                "hmult" -> hmult_0 .. hmult_15, "hrho2_1" -> hrho2_1_0 .. hrho2_1_15.
//                Naming in the corral_m root files:
//                  hzvtx, hmult, hmult1, hmult2, hy1, hy2          (per pairtype)
//                  hrho2_<ir2>      rho2(S)   ir2: 0=(y1,y2) 1=(dy,dphi) 2=(dy,dq)
//                  hrho1rho1_<ir2>  rho2(M)
//                  hC2_<ir2>, hR2_<ir2>
//                  hrho2C_1, hC2C_1, hR2C_1   crossing-corrected (dy,dphi)
//                  hMempty_1                  # used Zvtx slices with empty rho2(M)
//                  hR2dy, hR2dphi, hR2yydy, hR2dq, hCQ, hQsib, hQmix, hMinv_S, hMinv_M, hMinv
//
static const char*	FINALIZE_SET	= "ana591pp";		// default dataset; -d <dataset> overrides
//---- File-name convention per dataset (user 2026-09-27: the dataset decides, not a file-exists guess).
//---- ana532 was made when the binary was corral_m: root/ana532/corral_m.root, chunks/corral_m_NN.root.
//---- Every later dataset (ana573 on): root/<set>/corral.root, chunks/corral_NN.root. Add a dataset to
//---- the legacy list only if it was produced with the old names.
inline const char* CorralFilePrefix(const char* set){
	static const char* LEGACY[]	= { "ana532" };
	for (const char* l : LEGACY) if (TString(set)==l) return "corral_m";
	return "corral";
}
static const double	FINALIZE_FIELD	= 1.4;		// must match `double field` in corral_loop.cxx (crossing dirty side)
//
// Zvtx-average validity (README_Finalize step 3, option A): the threshold N_min is now PER PAIRTYPE,
// the 3rd field of PairTypes_Info in PairTypes.h (user 2026-09-26). The environment variable
// FINALIZE_NEXPMIN overrides it for all pairtypes (scans).
//
// CF names (hrho2_<ir2>, hrho1rho1_<ir2>, hC2_<ir2>, hR2_<ir2>, hrho2C_1, hC2C_1, hR2C_1) get the full
// per-zvtx-bin treatment (README_Finalize step 2); any other name is a plain sum over chunks.
static const char*	FinalizeHists[]	= {
						"hzvtx",
						"hmult",
						"hmult1",
						"hmult2",
						"hrho2_0",
						"hrho1rho1_0",
						"hC2_0",
						"hR2_0",
						"hrho2_1",
						"hrho1rho1_1",
						"hC2_1",
						"hR2_1",
						"hrho2C_1",
						"hC2C_1",
						"hR2C_1",
					};
static const int	NFINALIZEHISTS	= sizeof(FinalizeHists)/sizeof(FinalizeHists[0]);

#endif
