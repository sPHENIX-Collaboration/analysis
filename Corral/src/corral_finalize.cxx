#include "corral_class.h"
#include <TSystem.h>
#include "fluct_common.h"
#include "CQResonances.h"	// QPT_NOTE for the ir2=2 page
#include "QPTPage.h"		// ir2=2 (Q,pT_pair) summary page, shared with corral_m
#include "PairTypes.h"
#include "EtaLabels.h"		// h+, h- pages in eta
#include "finalize_hists.h"
#include "CrossingCorrect.h"	// same dirty-side rule and correction as CalcRm::Calculate
#include "ZvtxAverage.h"		// same Zvtx average as CalcRm::Calculate
#include "SegLive.h"			// TPC live fraction per segment (the segveto rule)
#include "FinalizeQA.h"			// title page, QA pages, vs-segment pages, info/ of the chunks
#include "corral_version.h"		// CORRAL_GIT, CORRAL_BUILD_TIME of this binary
#include <fstream>
#include <map>
#include <algorithm>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLine.h>
#include <TBox.h>
#include <TLatex.h>
#include <TFitResult.h>
#include <TParameter.h>
#include <TTree.h>
#include <TObjString.h>
#include <TArrayD.h>
#include <sstream>

//------------------------------------------------------------
// Finalize (README_Finalize.md). Combine the chunk outputs of a chunked production.
//   CF histograms (hrho2_<ir2>, hrho1rho1_<ir2>, hC2_<ir2>, hR2_<ir2>, hrho2C_1, hC2C_1, hR2C_1):
//     step 2, per zvtx bin z: S = sum_c(nevt S)/sum_c(nevt), M = sum_c(nevt df M)/sum_c(nevt df) over the
//     chunks where z was computed (df>0, nevt>=2); then C2/R2 exactly as CalcRm::Calculate, crossing
//     correction (ir2=1) with CrossingCorrect.h, and the Zvtx average with ZvtxAverageValid (weights =
//     combined hzvtx fractions).
//     Zvtx-average validity (option A, user 2026-09-26): zvtx bin z counts for a bin iff rho2(M)>0 and
//     N_exp = nevt_z*rho2(M)_z >= N_min (PairTypes.h 3rd field, per pairtype) at full statistics (edge zvtx bins with O(1) pairs
//     otherwise dominate the noise of the average).
//     step 3, subgroup errors: the SAME chain run on each chunk alone (a subgroup = one chunk), with the
//     FULL-STATS zvtx weights and validity masks, so each subgroup is the same linear combination as the
//     central value. Per bin, error = s/sqrt(N), s = sample std (N-1) over all subgroups. R2 of a subgroup = the full-stats R2
//     plus the change the subgroup makes, (S - r0 M)/M0 with r0 = S0/M0 (2026-12-31), so it is linear like S, M, C2 and no
//     subgroup is skipped; before, the ratio S/M of the subgroup gave 1.15-1.4 x too large errors for rare pairs.
//     The central value stays the full-stats combination.
//   Anything else in the list: plain sum over chunks (step 1).
// Every listed histogram is compared with the single-job reference (root/<set>/<CorralFilePrefix(set)>.root) and written to
// root/<base>.root; one pdf page per name (4x4 pairtypes), plus subgroup-error pages for the CF names.
//
void DrawCQSignposts(int ipid1, int ipid2, double ymin, double ymax, double xmax);	// corral_loop.cxx

namespace {
	//---- is this base name a CF histogram Finalize rebuilds?  kind: 0 S, 1 M, 2 C2, 3 R2, 4 rho2C, 5 C2C, 6 R2C
	bool ParseCF(const TString& base, int& kind, int& ir2){
		const char* pre[4]	= {"hrho2_","hrho1rho1_","hC2_","hR2_"};
		if (base=="hrho2C_1"){ kind=4; ir2=1; return true; }
		if (base=="hC2C_1")  { kind=5; ir2=1; return true; }
		if (base=="hR2C_1")  { kind=6; ir2=1; return true; }
		for (int k=0;k<4;k++){
			TString p	= pre[k];
			if (base.BeginsWith(p) && base.Length()==p.Length()+1 && isdigit(base[p.Length()])){
				kind	= k; ir2 = base[p.Length()]-'0';
				return ir2>=0 && ir2<=2;
			}
		}
		return false;
	}
	//---- base name of each CF kind (same order as ParseCF), %d = ir2
	const char* KINDNAME[7]	= {"hrho2_%d","hrho1rho1_%d","hC2_%d","hR2_%d","hrho2C_%d","hC2C_%d","hR2C_%d"};
	//---- output of one run of the CF chain: Zvtx-averaged maps per kind, and their validity
	//---- (V: some used zvtx bin has rho2(M)>0; VC: same with the crossing-corrected mask; ir2=1 only)
	//---- keepMasks: also the per-zvtx-bin validity masks (VZ, uncorrected; MK, corrected) and the Zvtx
	//---- weights, so that the subgroups can be run with the full-stats ones (option A)
	struct CFSet {
		TH2D	*h[7];
		TH2D	*V, *VC;
		std::vector<TH2D*>	vz, mk;
		std::vector<TH2D*>	s0, m0;		// keepMasks: rho2(S), rho2(M) per zvtx bin at full statistics (for the R2 of a subgroup)
		double	wz[64];
		bool	okz[64];
		CFSet(){ for (int k=0;k<7;k++) h[k]=0; V=0; VC=0; for (int z=0;z<64;z++){ wz[z]=0.; okz[z]=false; } }
		void Delete(){
			for (int k=0;k<7;k++){ delete h[k]; h[k]=0; } delete V; V=0; delete VC; VC=0;
			for (TH2D* h2 : vz) delete h2; vz.clear();
			for (TH2D* h2 : mk) delete h2; mk.clear();
			for (TH2D* h2 : s0) delete h2; s0.clear();
			for (TH2D* h2 : m0) delete h2; m0.clear();
		}
	};
	//---- copy of h with the errors s x (off + content): off = 1 for R2, 0 for C(Q)
	TH1D* SysCopy(const TH1D* h, double s, double off){
		TH1D *b	= (TH1D*)h->Clone(Form("%s_sys",h->GetName())); b->SetDirectory(0);
		for (int i=0;i<b->GetNcells();i++) b->SetBinError(i, (h->GetBinError(i)>0. || h->GetBinContent(i)!=0.) ? s*fabs(off+h->GetBinContent(i)) : 0.);
		return b;
	}
	double Median(std::vector<double> v){
		if (v.empty()) return 0.;
		std::sort(v.begin(),v.end());
		return v[v.size()/2];
	}
}

void corral::Finalize(){
	//
	//---- 2026-12-31 (user): histograms are not registered with ROOT's directories. Registered ones carry the kMustCleanup mark, so every
	//---- delete searched all open chunk files and their histograms: > 90% of the CPU time, growing faster than the number of chunks.
	TH1::AddDirectory(kFALSE);
	TString PROJ	= CorralDir();
	TString SET		= (Dataset!="") ? Dataset : TString(FINALIZE_SET);	// -d <dataset>
	const int NVALIDMIN	= 10;		// step 3 pick (a): fewer valid subgroups -> error 0
	//---- 2026-12-30 (user): a subgroup of the R2 errors = one chunk for the frequent pairs, several neighboring chunks joined for the rare ones (the files
	//---- stay as they are): number of subgroups = (5% lowest N_exp of the used bin-zvtx)/5, between 25 and the number of chunks. FINALIZE_SUBGROUPS=N fixes
	//---- the number for all (0 = one chunk each, the rule before).
	const int NCHK1	= 10;			// step 3 check 1: number of chunks compared with their own saved averages
	const int SGMIN	= 25; const double SGPAIRS = 5.;
	const int sgFix	= getenv("FINALIZE_SUBGROUPS") ? atoi(getenv("FINALIZE_SUBGROUPS")) : -1;
	//---- Zvtx-average validity threshold N_min per pairtype = PairTypes_Info[ipaty][2] (PairTypes.h);
	//---- the environment variable FINALIZE_NEXPMIN overrides it for ALL pairtypes (scans)
	const bool nexpOverride	= (getenv("FINALIZE_NEXPMIN")!=0);
	const double nexpGlobal	= nexpOverride ? atof(getenv("FINALIZE_NEXPMIN")) : -1.;
	//---- README_SplitTracks573 sec 38: acceptance-edge rule. A bin-zvtx whose rho2(M) is below MFRAC x the largest rho2(M) of
	//---- that bin over the zvtx slices (full statistics) is a partial-acceptance edge (the central-membrane mask, the y reach
	//---- of the outer slices); it is left out of the Zvtx average like N_exp < N_min. FINALIZE_MFRAC overrides (0 = off).
	const double mFrac	= getenv("FINALIZE_MFRAC") ? atof(getenv("FINALIZE_MFRAC")) : 0.3;
	cout<<"corral::Finalize -- Zvtx-average validity: rho2(M) >= "<<mFrac<<" x the bin's largest rho2(M) over the slices (acceptance edges; FINALIZE_MFRAC)"<<endl;
	if (nexpOverride) cout<<"corral::Finalize -- Zvtx-average validity: N_exp = nevt*rho2(M) >= "<<nexpGlobal<<" for ALL pairtypes (FINALIZE_NEXPMIN override)"<<endl;
	else              cout<<"corral::Finalize -- Zvtx-average validity: N_exp = nevt*rho2(M) >= N_min per pairtype (PairTypes.h 3rd field)"<<endl;
	//
	//---- number of chunks from the list manifest
	int nlists	= -1;
	{
		std::ifstream fm((PROJ+"lists/"+SET+"/manifest.txt").Data());
		std::string key; std::string val;
		while (fm>>key>>val){ if (key=="nlists") nlists = atoi(val.c_str()); }
	}
	if (nlists<=0){ cout<<"corral::Finalize -- no nlists in "<<PROJ<<"lists/"<<SET<<"/manifest.txt (set CORRAL_DIR?), exit"<<endl; exit(1); }
	cout<<"corral::Finalize -- set "<<SET<<": "<<nlists<<" chunks, "<<NFINALIZEHISTS<<" histogram base names x "<<NPairTypes<<" pairtypes"<<endl;
	//
	//---- open all chunk files (all must exist) and the reference
	std::vector<TFile*> fch;
	for (int ic=0;ic<nlists;ic++){
		TString fn	= PROJ+"root/"+SET+Form("/chunks/%s_%02d.root",CorralFilePrefix(SET.Data()),ic);	// per-dataset convention
		TFile *f	= TFile::Open(fn.Data());
		if (!f || f->IsZombie()){ cout<<"corral::Finalize -- cannot open "<<fn<<", exit"<<endl; exit(1); }
		fch.push_back(f);
	}
	//---- 2026-12-31 (user): common correction of 1+R2 to rate 0 and a fully live TPC. lists/<src>/correction.txt (format: README.md) has the
	//---- coefficients and the rate and dead TPC of every chunk; the sibling pairs of a chunk are multiplied by exp(-(b rate + cS dead_S + cN dead_N)),
	//---- the same for all pair types, before the chunks are added. The run set of a chunk is the directory its file is in (links followed).
	//---- FINALIZE_CORR=0 = off; no table for this source, or a Raw / ZB set: no correction.
	std::vector<double> cfac(nlists,1.);
	bool corrOn	= false;
	TString corrSrc = "", corrText = "";		// the source, and the coefficients and chunk conditions used (kept in work/rateLiveCorrection)
	{
		const bool off	= getenv("FINALIZE_CORR") && atoi(getenv("FINALIZE_CORR"))==0;
		std::map<std::string,std::map<std::string,double>> tab;		// source -> "run_set chunk" -> factor
		int nset = 0; double cmin=1e9, cmax=-1e9; TString why = off ? "FINALIZE_CORR=0" : "";
		for (int ic=0;ic<nlists && why=="";ic++){
			char *rp	= realpath(fch[ic]->GetName(),0);
			if (!rp){ cout<<"corral::Finalize -- cannot resolve "<<fch[ic]->GetName()<<", exit"<<endl; exit(1); }
			TString full(rp); free(rp);
			TString dir	= gSystem->BaseName(gSystem->DirName(gSystem->DirName(full.Data())));		// <run set>[_<variant>]
			TString fil	= gSystem->BaseName(full.Data());
			const int nn	= TString(fil(fil.Last('_')+1,fil.Length())).Atoi();
			int p = -1; for (int i=0;i+5<dir.Length() && p<0;i++) if (dir[i]=='_' && TString(dir(i+1,5)).IsDigit() && TString(dir(i+1,5)).Length()==5) p = i;
			if (p<0){ why = "chunks not in per-run sets"; break; }
			TString var	= dir(p+6,dir.Length()); const bool part = (var.Length()>0 && var[0]=='b');
			TString rset	= dir(0,p+6+(part?1:0)), src = dir(0,p); if (part) var = var(1,var.Length());
			if (var.Contains("Raw") || var.Contains("ZB")){ why = "a Raw or ZB set"; break; }
			if (!tab.count(src.Data())){
				auto &t	= tab[src.Data()];
				std::ifstream fc((PROJ+"lists/"+src+"/correction.txt").Data()); std::string line; double b=0,cs=0,cn=0; bool have=false;
				while (std::getline(fc,line)){
					std::istringstream is(line); std::string key, rs; int k; double r,ds,dn;
					if (!(is>>key)) continue;
					if (key=="coef"){ have = (bool)(is>>b>>cs>>cn); if (have) corrText = "coef (ln(1+R2) per 100 kHz, x dead South, x dead North): "+TString(line.c_str())+"\nchunk, run set, chunk of the run set, factor\n"; if (have) cout<<"corral::Finalize -- rate / dead-TPC correction: "<<src<<" ln(1+R2) "<<b<<" per 100 kHz, "<<cs<<" x dead South, "<<cn<<" x dead North"<<endl; }
					if (key=="chunk" && have && (is>>rs>>k>>r>>ds>>dn)) t[Form("%s %d",rs.c_str(),k)] = exp(-(b*r/100.+cs*ds+cn*dn));
				}
				if (t.empty()){ why = "no lists/"+src+"/correction.txt"; break; }
			}
			auto it	= tab[src.Data()].find(Form("%s %d",rset.Data(),nn));
			if (it==tab[src.Data()].end()){ cout<<"corral::Finalize -- correction.txt of "<<src<<" has no line for "<<rset<<" chunk "<<nn<<" (remake the table, or FINALIZE_CORR=0), exit"<<endl; exit(1); }
			corrSrc		= src; corrText += Form("%d %s %d %.5f\n",ic,rset.Data(),nn,it->second);
			cfac[ic]	= it->second; ++nset; cmin = std::min(cmin,cfac[ic]); cmax = std::max(cmax,cfac[ic]);
		}
		corrOn	= (why=="" && nset==nlists);
		if (!corrOn){ cfac.assign(nlists,1.); cout<<"corral::Finalize -- rate / dead-TPC correction OFF: "<<why<<endl; }
		else cout<<Form("corral::Finalize -- rate / dead-TPC correction ON: sibling pairs of each chunk x %.4f to %.4f",cmin,cmax)<<endl;
	}
	//---- 2026-12-31 (user): systematic errors. lists/<src>/systematics.txt: per pair type what is left between the epochs after the correction, in % of 1+R2
	//---- (and of C(Q), which carries the same factor) and of C(Q)/(1+r2). Every 1-D and 2-D result hX gets a copy hX_sys: same values, systematic errors.
	//---- R2, C(Q): s x (1+R2), s x C(Q);  C2: s x (sibling pairs in the bin). Common to all bins of a pair type. Only with the correction on.
	std::vector<double> sysR2(NPairTypes,0.), sysCQ(NPairTypes,0.);
	bool sysOn	= false;
	if (corrOn){
		std::ifstream fs((PROJ+"lists/"+corrSrc+"/systematics.txt").Data()); std::string line; int nf=0;
		while (std::getline(fs,line)){
			std::istringstream is(line); std::string key, a, b; double x, y;
			if (!(is>>key) || key!="syst" || !(is>>a>>b>>x>>y)) continue;
			for (int k=0;k<NPairTypes;k++){
				TString n1 = ParticleIDNames[PairTypes_Info[k][0]], n2 = PairLeg2Name(k); n1.ReplaceAll(" ",""); n2.ReplaceAll(" ","");
				if ((n1==a.c_str() && n2==b.c_str()) || (n1==b.c_str() && n2==a.c_str())){ if (sysR2[k]<=0.) ++nf; sysR2[k] = 0.01*x; sysCQ[k] = 0.01*y; }
			}
		}
		sysOn	= (nf==NPairTypes);
		if (nf>0 && !sysOn){ cout<<"corral::Finalize -- lists/"<<corrSrc<<"/systematics.txt has only "<<nf<<" of "<<NPairTypes<<" pair types, exit"<<endl; exit(1); }
	}
	cout<<"corral::Finalize -- systematic errors (hX_sys): "<<(sysOn ? "ON, sizes from lists/"+corrSrc+"/systematics.txt" : TString("none (no table, or the correction is off)"))<<endl;
	TString REF	= PROJ+"root/"+SET+"/"+CorralFilePrefix(SET.Data())+".root";	// per-dataset convention
	//---- a whole-dataset job is optional (most chunked passes have none, user 2026-10-02): without it, no reference pages
	TFile *fref	= gSystem->AccessPathName(REF.Data()) ? nullptr : TFile::Open(REF.Data());
	if (fref && fref->IsZombie()) fref = nullptr;
	cout<<"corral::Finalize -- whole-dataset reference "<<REF<<(fref?": found, pages vs the reference follow":": none (optional), no pages vs the reference")<<endl;
	//
	//---- crossing correction: follow the chunks. A "nocross" job leaves its C maps empty (CalcRm), and Finalize then
	//---- leaves the C maps uncorrected too (copies of the plain ones), so a nocross set stays uncorrected end to end.
	bool chunkCross	= true;
	{
		TH1 *hp	= (TH1*)fch[0]->Get("hrho2_1_0");
		TH1 *hc	= (TH1*)fch[0]->Get("hrho2C_1_0");
		if (hp && hp->Integral()>0 && (!hc || hc->Integral()==0)) chunkCross = false;
		cout<<"corral::Finalize -- crossing correction "<<(chunkCross?"ON":"OFF (the chunks ran nocross: C maps = plain maps)")<<endl;
	}
	bool anyCF	= false;
	for (int ih=0;ih<NFINALIZEHISTS;ih++){ int kd,ir; if (ParseCF(TString(FinalizeHists[ih]),kd,ir)) anyCF = true; }
	//
	//---- results: name -> histogram (all pairtypes), filled pairtype by pairtype; extra = written, not compared
	std::map<TString,TH1*> result;
	std::vector<TH1*> extra;
	std::vector<TObject*> extraW;		// written only (step 1b maps and graphs)
	if (corrOn){
		TH1D *hc	= new TH1D("hRateLiveCorr","factor on the sibling pairs of each chunk (rate #rightarrow 0, TPC fully live);chunk;factor",nlists,-0.5,nlists-0.5);
		for (int ic=0;ic<nlists;ic++) hc->SetBinContent(ic+1,cfac[ic]);
		extraW.push_back(hc);
	}
	//
	//---- README_Finalize step 1b: crossing loss = dphi-mirror asymmetry of C2 on the near side, per pairtype.
	//---- Tested half: the pions' dirty side (dirty side sign; dphi<0 here) for ALL pairtypes, so the V0
	//---- pairtypes (no correction) are the null test on the same half. Windows: 0 = whole near-side half,
	//---- 1 = near side |dy|<XLDYCUT, 2 = away-side half (internal null). Bins: valid at full stats in the
	//---- bin AND its mirror. D = sum[C2(mirror)-C2(bin)], f = D / sum rho2(S)(mirror); fM = the same with
	//---- rho2(M) (acceptance asymmetry check). D is built from avg(S)-avg(M) (= avg(C2), linear), so every
	//---- chunk contributes (no usability cut).
	const double XLDYCUT	= 0.2;
	struct XLoss {
		bool	have;
		int		ds, half;
		double	f[3], ef[3], fM[3], efM[3], fA[3], efA[3], fC, dycut, xlo, xhi;
		int		nuse[3];
		std::vector<double>	fc[3], efc[3], fMc[3], fAc[3];
		std::vector<bool>	usec[3];
		std::vector<double>	x;		// <n1><n2> per chunk (hmult)
		TH2D	*A;					// full stats C2(mirror)-C2
		TH1D	*Ady;				// D per dy column, near half, subgroup errors
		double	chi2c, ndfc, slopex, eslopex, slopec, eslopec;	// fits (filled when drawing)
		XLoss(){ have=false; ds=0; half=-1; fC=0; dycut=0; xlo=xhi=0; A=0; Ady=0; chi2c=ndfc=slopex=eslopex=slopec=eslopec=0;
			for (int w=0;w<3;w++){ f[w]=ef[w]=fM[w]=efM[w]=fA[w]=efA[w]=0; nuse[w]=0; } }
	};
	std::vector<XLoss> xl(NPairTypes);
	//
	//---- physics pages (user 2026-09-26): per pairtype, the corral_m pages rebuilt from the Finalize maps,
	//---- all projections with SUBGROUP errors (the projection is formed inside every chunk with the
	//---- full-stats validity; in a bin where a chunk is not usable it takes the full-stats value -- the
	//---- fraction of such fill-ins is logged). dC2 = C2C - C2 = what the crossing correction adds.
	const double DYCUTPAGE		= 0.1;		// as corral_m's crossing page
	const double DPHICUTPAGE	= 30.;
	struct Phys {
		TH1D	*R2yy;							// R2(dy) from R2(y1,y2)
		TH1D	*pU[2], *pC[2], *nU[2], *nC[2];	// [0] R2(dy), [1] R2(dphi): whole range / narrow window, uncorrected / corrected
		TH1D	*qS[2];							// rho2C (sibling pairs) summed like C2C(dy), C2C(dphi): for the systematic errors
		TH1D	*qU[2], *qC[2];					// [0] C2(dy), [1] C2(dphi): sums over the valid bins, uncorrected / corrected
		TH2D	*dC2;							// C2C - C2 (full stats; bins valid in both)
		TH1D	*dC2dy, *dC2dphi;				// its sums over dphi / over dy
		double	I, eI, Sfull, frac, efrac;		// integral of dC2 (pairs per event), sum rho2(S), I/S; subgroup errors
		std::vector<double>	Ic, fracc, efracc;	// per chunk
		std::vector<double>	C2c, C2Cc;			// per chunk: integral of C2 (valid bins), of C2C (bins valid in both); pairs per event
		TH1D	*hy1, *hy2;						// nevt-weighted averages over chunks
		double	fillin;							// fraction of chunk-bin values taken from full stats in the projections
		TH1D	*CQ, *CQ5, *CQ20;				// C(Q) at 1 MeV (written), 5 MeV (display) and 20 MeV (comparisons), ratio of zvtx sums
		TH2D	*CQKT, *CQKT10;					// C(Q,kT) at 2 MeV and 10 MeV (display)
		TH2D	*CQvarPT, *QPTsib, *QPTmix;		// ir2=2: C(Q,pT_pair) and its zvtx sums (variable width in Q)
		TH1D	*CQvar;							// ir2=2: C(Q) over all pT_pair (variable width in Q)
		TH1D	*MinvS, *MinvM;					// hMinvFS/FM plain sums (counts)
		Phys(){ R2yy=0; for (int k=0;k<2;k++){ pU[k]=pC[k]=nU[k]=nC[k]=qU[k]=qC[k]=qS[k]=0; } dC2=0; dC2dy=dC2dphi=0; I=eI=Sfull=frac=efrac=0; hy1=hy2=0; fillin=0; CQ=CQ5=CQ20=0; CQKT=CQKT10=0; MinvS=MinvM=0; }
	};
	std::vector<Phys> ph(NPairTypes);
	std::vector<long> fillN(NPairTypes,0), fillT(NPairTypes,0);
	std::vector<int> chunkRun(nlists,-1);
	{
		std::ifstream fs((PROJ+"lists/"+SET+"/lists_summary.txt").Data());
		std::string line; int nread=0;
		while (std::getline(fs,line)){
			std::istringstream is(line); int il=-1, run=-1; std::string tok;
			if (!(is>>il>>tok>>run) || tok!="run") continue;
			if (il>=0 && il<nlists){ chunkRun[il] = run; ++nread; }
		}
		cout<<"corral::Finalize -- step 1b: runs for "<<nread<<" of "<<nlists<<" chunks from lists_summary.txt"<<endl;
	}
	//
	for (int ipaty=0;ipaty<NPairTypes;ipaty++){
		//
		//---- plain sums (non-CF names)
		for (int ih=0;ih<NFINALIZEHISTS;ih++){
			TString base	= TString(FinalizeHists[ih]);
			int kd,ir;
			if (ParseCF(base,kd,ir)) continue;
			TString name	= Form("%s_%d",base.Data(),ipaty);
			TH1 *hsum		= 0;
			for (int ic=0;ic<nlists;ic++){
				TH1 *h	= (TH1*)fch[ic]->Get(name.Data());
				if (!h){ cout<<"corral::Finalize -- "<<name<<" missing in chunk "<<ic<<", exit"<<endl; exit(1); }
				if (!hsum){ hsum = (TH1*)h->Clone(name.Data()); hsum->SetDirectory(0); }
				else        hsum->Add(h);
				delete h;
			}
			result[name]	= hsum;
		}
		//---- hy1, hy2 are per event (dN/dy): average over chunks weighted by the chunk's events (hmult entries)
		for (int iyh=0;iyh<2;iyh++){
			TH1D *avg	= 0; double sw = 0.;
			for (int ic=0;ic<nlists;ic++){
				TH1D *h		= (TH1D*)fch[ic]->Get(Form("hy%d_%d",iyh+1,ipaty));
				TH1 *hm		= (TH1*)fch[ic]->Get(Form("hmult_%d",ipaty));
				if (!h || !hm){ cout<<"corral::Finalize -- hy"<<iyh+1<<"_"<<ipaty<<" or hmult missing in chunk "<<ic<<", exit"<<endl; exit(1); }
				double w	= hm->GetEntries();
				if (!avg){ avg = (TH1D*)h->Clone(Form("hy%d_%d",iyh+1,ipaty)); avg->SetDirectory(0); avg->Reset(); }
				avg->Add(h,w); sw += w;
				delete h; delete hm;
			}
			if (sw>0.) avg->Scale(1./sw);
			if (iyh==0) ph[ipaty].hy1 = avg; else ph[ipaty].hy2 = avg;
		}
		if (!anyCF) continue;
		//
		//---- per-chunk, per-zvtx-bin bookkeeping: nevt (hnevtz), rho2(M) normalization (hdenomz), hzvtx
		TH1D *hn0	= (TH1D*)fch[0]->Get(Form("hnevtz_%d",ipaty));
		if (!hn0){ cout<<"corral::Finalize -- hnevtz_"<<ipaty<<" missing (chunks made before README_Finalize step 1b?), exit"<<endl; exit(1); }
		const int NZ	= hn0->GetNbinsX();
		if (NZ>64){ cout<<"corral::Finalize -- NZ="<<NZ<<" > 64, exit"<<endl; exit(1); }
		std::vector<std::vector<double>> nc(nlists,std::vector<double>(NZ,0.)), dc(nlists,std::vector<double>(NZ,0.));
		std::vector<std::vector<double>> zc(nlists,std::vector<double>(NZ,0.));
		std::vector<double> zentc(nlists,0.), nevc(nlists,0.);
		std::vector<std::vector<double>> ncA(nlists), dcA(nlists), zcA(nlists); std::vector<double> zentA(nlists,0.);	// all slices, for self-check 1
		for (int ic=0;ic<nlists;ic++){
			TH1D *hn	= (TH1D*)fch[ic]->Get(Form("hnevtz_%d",ipaty));
			TH1D *hd	= (TH1D*)fch[ic]->Get(Form("hdenomz_%d",ipaty));
			TH1D *hz	= (TH1D*)fch[ic]->Get(Form("hzvtx_%d",ipaty));
			for (int z=0;z<NZ;z++){
				nc[ic][z]	= hn->GetBinContent(z+1);
				dc[ic][z]	= hd->GetBinContent(z+1);
				zc[ic][z]	= hz->GetBinContent(z+1);
				nevc[ic]	+= nc[ic][z];
			}
			zentc[ic]	= hz->GetEntries();
			ncA[ic] = nc[ic]; dcA[ic] = dc[ic]; zcA[ic] = zc[ic]; zentA[ic] = zentc[ic];
			//---- README_SplitTracks573 sec 30: the physics Zvtx range. A slice outside abs(zvtx) < valFinZMax gets no events
			//---- and no weight, so every step below (the CF chain, masks, C(Q)) leaves it out; its maps stay in the chunks.
			for (int z=0;z<NZ;z++){
				double lo = hz->GetXaxis()->GetBinLowEdge(z+1), hi = hz->GetXaxis()->GetBinUpEdge(z+1);
				if (lo < -valFinZMax-1e-6 || hi > valFinZMax+1e-6){
					zentc[ic]	-= zc[ic][z];
					nevc[ic]	-= nc[ic][z];
					nc[ic][z] = 0.; dc[ic][z] = 0.; zc[ic][z] = 0.;
				}
			}
			if (ic==0 && ipaty==0){
				int nin=0; for (int z=0;z<NZ;z++) if (zc[0][z]>0.) ++nin;
				cout<<"corral::Finalize -- physics Zvtx range abs(zvtx) < "<<valFinZMax<<" cm: "<<nin<<" of "<<NZ<<" slices (chunk 0)"<<endl;
			}
			delete hn; delete hd; delete hz;
		}
		double nevtAll	= 0.;	// events of this pairtype, all chunks (sum of hnevtz)
		for (int ic=0;ic<nlists;ic++) nevtAll += nevc[ic];
		//---- C(Q) (README_Finalize step 4; user 2026-09-26: RATIO OF SUMS over zvtx bins, standard femtoscopy):
		//----   the mixed denominator is still formed within each zvtx bin, in expected-sibling-pair units:
		//----   D_z = (sum_c df_c*Qmix_c,z) * N_z/ND_z  (Qmix in the chunk files is already /df_c; N_z = sum nevt,
		//----   ND_z = sum nevt*df over the chunks where z was computed), C(Q) = sum_z Qsib_z / sum_z D_z.
		//----   Chunk pieces S_c = sum_z Qsib_c,z and D_c = sum_z df_c*Qmix_c,z*N_z/ND_z add up exactly, so the
		//----   error is the ratio-estimator subgroup error sigma^2 = n/(n-1) sum_c (S_c - C D_c)^2 / (sum_c D_c)^2
		//----   (no per-chunk ratio: sparse chunks are fine). S=0 over D>0: valid zero, one-pair error 1/D.
		{
			Phys &P	= ph[ipaty];
			double Nz[64], NDz[64]; bool okq[64];
			for (int z=0;z<NZ;z++){
				Nz[z]=0.; NDz[z]=0.;
				for (int ic=0;ic<nlists;ic++) if (nc[ic][z]>=2. && dc[ic][z]>0.){ Nz[z] += nc[ic][z]; NDz[z] += nc[ic][z]*dc[ic][z]; }
				okq[z]	= (Nz[z]>=2. && NDz[z]>0.);
			}
			//---- ir2=2 (README_meanpT_from_CQ.md sec 11): the same ratio of zvtx sums from the (Q,pT_pair) densities.
			//----   perEvent: inputs are rho2(S) = sib/nevt and rho2(M) = mix/nevt/denomfactor (CalcRm::Calculate), so
			//----   x nevt (= hnevtz, the same hmult entries) gives back exactly what hQsib, hQmix hold. projQ: sum over
			//----   pT_pair (incl. under/overflow) first, for C(Q) over all pT_pair. keepSD names: sname_k, dname_k.
			auto buildCQ	= [&](const char* bs, const char* bm, int rebin, const char* outname, const char* title, bool keepSD=false,
								  bool perEvent=false, bool projQ=false, const char* sname="hQsib", const char* dname="hQmix") -> TH1* {
				TH1 *t0	= (TH1*)fch[0]->Get(Form("%s_z00_%d",bs,ipaty));
				if (!t0){ cout<<"corral::Finalize -- "<<bs<<"_z00_"<<ipaty<<" missing, exit"<<endl; exit(1); }
				if (projQ){ TH1 *p0 = ((TH2*)t0)->ProjectionX(Form("%s_t0p",outname),0,-1); p0->SetDirectory(0); delete t0; t0 = p0; }
				TH1 *out	= (TH1*)t0->Clone(outname); out->SetDirectory(0); delete t0;
				if (rebin>1){ if (out->GetDimension()==2) ((TH2*)out)->RebinX(rebin); else out->Rebin(rebin); }
				out->Reset(); out->SetTitle(title);
				int nce	= out->GetNcells();
				std::vector<std::vector<double>> Sc(nlists,std::vector<double>(nce,0.)), Dc(nlists,std::vector<double>(nce,0.));
				for (int ic=0;ic<nlists;ic++){
					for (int z=0;z<NZ;z++){
						if (!okq[z] || !(nc[ic][z]>=2. && dc[ic][z]>0.)) continue;
						TH1 *hs	= (TH1*)fch[ic]->Get(Form("%s_z%02d_%d",bs,z,ipaty));
						TH1 *hm	= (TH1*)fch[ic]->Get(Form("%s_z%02d_%d",bm,z,ipaty));
						if (!hs || !hm){ cout<<"corral::Finalize -- "<<bs<<"/"<<bm<<"_z"<<z<<"_"<<ipaty<<" missing in chunk "<<ic<<", exit"<<endl; exit(1); }
						hs->SetDirectory(0); hm->SetDirectory(0);
						if (perEvent){ hs->Scale(nc[ic][z]); hm->Scale(nc[ic][z]); }
						if (projQ){
							TH1 *ps	= ((TH2*)hs)->ProjectionX(Form("%s_ps",outname),0,-1), *pm = ((TH2*)hm)->ProjectionX(Form("%s_pm",outname),0,-1);
							ps->SetDirectory(0); pm->SetDirectory(0); delete hs; delete hm; hs = ps; hm = pm;
						}
						if (rebin>1){
							if (hs->GetDimension()==2){ ((TH2*)hs)->RebinX(rebin); ((TH2*)hm)->RebinX(rebin); }
							else { hs->Rebin(rebin); hm->Rebin(rebin); }
						}
						double w	= dc[ic][z]*Nz[z]/NDz[z];
						for (int ib=0;ib<nce;ib++){ Sc[ic][ib] += cfac[ic]*hs->GetBinContent(ib); Dc[ic][ib] += w*hm->GetBinContent(ib); }
						delete hs; delete hm;
					}
				}
				//---- keepSD (user 2026-10-06): also keep the numerator and denominator, hQsib_k = sum_z Qsib (sibling pairs,
				//---- sqrt(N) errors) and hQmix_k = sum_z D_z (mixed, expected-sibling-pair units), so peak yields in pairs
				//---- = sum (C - base) * hQmix need no pass over the chunks
				TH1 *hS = 0, *hD = 0;
				if (keepSD){
					TString pn	= TString(out->GetTitle()); pn.Remove(pn.First(','));	// the pair label (title is a Form() buffer, long reused here)
					TString ot	= out->GetTitle();
					TString ax	= (out->GetDimension()==2) ? TString(ot(ot.First(';'),ot.Length())) : TString(";Q_{inv} (GeV);pairs");	// 2D: the x;y axes of C
					hS	= (TH1*)out->Clone(Form("%s_%d",sname,ipaty)); hS->SetDirectory(0);
					hD	= (TH1*)out->Clone(Form("%s_%d",dname,ipaty)); hD->SetDirectory(0);
					double nevQ	= 0.; for (int z=0;z<NZ;z++) if (okq[z]) nevQ += Nz[z];
					hS->SetTitle(Form("%s, #Sigma_{z} sibling pairs (N_{evt} = %.0f)%s",pn.Data(),nevQ,ax.Data()));
					hD->SetTitle(Form("%s, #Sigma_{z} mixed pairs, expected-sibling units (N_{evt} = %.0f)%s",pn.Data(),nevQ,ax.Data()));
					if (TString(sname)=="hQsib") extraW.push_back(new TParameter<double>(Form("nevtQ_%d",ipaty),nevQ));
				}
				for (int ib=0;ib<nce;ib++){
					double S=0, D=0, S2=0;		// S2 = sum c^2 N (= S without the correction)
					for (int ic=0;ic<nlists;ic++){ S += Sc[ic][ib]; D += Dc[ic][ib]; S2 += cfac[ic]*Sc[ic][ib]; }
					if (hS){ hS->SetBinContent(ib,S); hS->SetBinError(ib,sqrt(S2)); hD->SetBinContent(ib,D); hD->SetBinError(ib,0.); }
					if (D<=0.){ out->SetBinContent(ib,0.); out->SetBinError(ib,0.); continue; }
					double C	= S/D;
					double v	= 0.;
					for (int ic=0;ic<nlists;ic++) v += pow(Sc[ic][ib] - C*Dc[ic][ib],2);
					double e	= sqrt(v*nlists/(nlists-1.))/D;
					if (S<=0.) e = 1./D;
					out->SetBinContent(ib,C); out->SetBinError(ib,e);
				}
				extraW.push_back(out);
				if (hS){ extraW.push_back(hS); extraW.push_back(hD); }
				return out;
			};
			TString pnm	= Form("%s%s",ParticleIDNames[PairTypes_Info[ipaty][0]],PairLeg2Name(ipaty));
			P.CQ	= (TH1D*)buildCQ("hQsib","hQmix",1,Form("hFin_CQ_%d",ipaty),    Form("%s, C(Q) = #Sigma_{z}sib / #Sigma_{z}mix (1 MeV bins);Q_{inv} (GeV);C(Q)",pnm.Data()),true);
			P.CQ5	= (TH1D*)buildCQ("hQsib","hQmix",5,Form("hFin_CQ5_%d",ipaty),   Form("%s, C(Q) (5 MeV bins, #pm subgroup err);Q_{inv} (GeV);C(Q)",pnm.Data()));
			P.CQ20	= (TH1D*)buildCQ("hQsib","hQmix",20,Form("hFin_CQ20_%d",ipaty), Form("%s, C(Q) (20 MeV bins, #pm subgroup err);Q_{inv} (GeV);C(Q)",pnm.Data()));
			//---- 2026-10-08: pair-normalized C(Q) at 20 MeV, hCQ20n_k = hCQ20_k / (1+r2), with 1+r2 = total sibling pairs /
			//---- total mixed pairs (expected-sibling units) over ALL Q incl. overflow, same zvtx slices = int rho2 / int rho1rho1
			//---- of exactly the pairs in C(Q). Removes the event-normalization offset (baseline -> ~1); 1+r2 is in the title
			//---- and in work/onePlusR2_k.
			{
				TH1 *hS = 0, *hD = 0;
				for (TObject *o : extraW){ TString n = o->GetName(); if (n==Form("hQsib_%d",ipaty)) hS = (TH1*)o; if (n==Form("hQmix_%d",ipaty)) hD = (TH1*)o; }
				double St = hS ? hS->Integral(0,hS->GetNbinsX()+1) : 0., Dt = hD ? hD->Integral(0,hD->GetNbinsX()+1) : 0.;
				double opr	= (St>0. && Dt>0.) ? St/Dt : 0.;
				TH1D *hn	= (TH1D*)P.CQ20->Clone(Form("hFin_CQ20n_%d",ipaty)); hn->SetDirectory(0);
				if (opr>0.) hn->Scale(1./opr); else hn->Reset();
				hn->SetTitle(Form("%s, C(Q)/(1+r_{2}), 1+r_{2} = %.4f (20 MeV bins, #pm subgroup err);Q_{inv} (GeV);C(Q)/(1+r_{2})",pnm.Data(),opr));
				extraW.push_back(hn);
				extraW.push_back(new TParameter<double>(Form("onePlusR2_%d",ipaty),opr));
				cout<<"corral::Finalize -- pairtype "<<ipaty<<" "<<pnm<<": 1+r2 (C(Q) pairs, all Q) = "<<opr<<endl;
			}
			P.CQKT	= (TH2D*)buildCQ("hQsibKT","hQmixKT",1,Form("hFin_CQKT_%d",ipaty),  Form("%s, C(Q,k_{T});Q_{inv} (GeV);k_{T} (GeV)",pnm.Data()));
			//---- ir2=2 (README_meanpT_from_CQ.md sec 11): C(Q,pT_pair) and C(Q) over all pT_pair, variable width in Q;
			//---- the sums behind them kept as work/hQPTsib_k (sibling pairs), work/hQPTmix_k (mixed, expected-sibling units)
			P.CQvarPT	= (TH2D*)buildCQ("hrho2_2","hrho1rho1_2",1,Form("hFin_CQvarPT_%d",ipaty),
							Form("%s, C(Q,p_{T,pair}) (variable width binning in Q);Q_{inv} (GeV);p_{T,pair} (GeV/c)",pnm.Data()),true,true,false,"hQPTsib","hQPTmix");
			P.CQvar		= (TH1D*)buildCQ("hrho2_2","hrho1rho1_2",1,Form("hFin_CQvar_%d",ipaty),
							Form("%s, C(Q) all p_{T,pair} (variable width binning, #pm subgroup err);Q_{inv} (GeV);C(Q)",pnm.Data()),false,true,true);
			for (TObject *o : extraW){ TString n = o->GetName(); if (n==Form("hQPTsib_%d",ipaty)) P.QPTsib = (TH2D*)o; if (n==Form("hQPTmix_%d",ipaty)) P.QPTmix = (TH2D*)o; }
			P.CQKT10= (TH2D*)buildCQ("hQsibKT","hQmixKT",5,Form("hFin_CQKT10_%d",ipaty),Form("%s, C(Q,k_{T}) (10 MeV bins);Q_{inv} (GeV);k_{T} (GeV)",pnm.Data()));
			//---- Minv near threshold: plain sums (counts)
			for (int im=0;im<2;im++){
				TH1D *sum	= 0;
				for (int ic=0;ic<nlists;ic++){
					TH1D *h	= (TH1D*)fch[ic]->Get(Form("%s_%d",im==0?"hMinvFS":"hMinvFM",ipaty));
					if (!h) continue;
					if (!sum){ sum = (TH1D*)h->Clone(Form("hFin_%s_%d",im==0?"MinvFS":"MinvFM",ipaty)); sum->SetDirectory(0); }
					else sum->Add(h);
					delete h;
				}
				if (im==0) P.MinvS = sum; else P.MinvM = sum;
				if (sum) extraW.push_back(sum);
			}
			cout<<Form("corral::Finalize -- C(Q) pairtype %2d: ratio of zvtx sums built (%d zvtx bins used)",ipaty,(int)std::count(okq,okq+NZ,true))<<endl;
		}
		std::vector<int> allc(nlists);
		for (int ic=0;ic<nlists;ic++) allc[ic] = ic;
		//
		const double nexpmin	= nexpOverride ? nexpGlobal : (double)PairTypes_Info[ipaty][2];
		cout<<"corral::Finalize -- pairtype "<<ipaty<<": N_min = "<<nexpmin<<endl;
		int chg1	= ParticleCharge[PairTypes_Info[ipaty][0]];
		int chg2	= ParticleCharge[PairTypes_Info[ipaty][1]];
		int ds		= CrossingDirtySide(FINALIZE_FIELD,chg1,chg2);
		//
		for (int ir2=0;ir2<3;ir2++){
			//---- does the list want anything from this ir2?
			bool want	= false;
			for (int ih=0;ih<NFINALIZEHISTS;ih++){ int kd,ir; if (ParseCF(TString(FinalizeHists[ih]),kd,ir) && ir==ir2) want = true; }
			if (!want) continue;
			const int NK	= (ir2==1) ? 7 : 4;
			//
			//---- cache this pairtype's per-zvtx-bin maps: read once, used by the full chain and all subgroups
			std::vector<std::vector<TH2D*>> cS(nlists,std::vector<TH2D*>(NZ,(TH2D*)0)), cM(nlists,std::vector<TH2D*>(NZ,(TH2D*)0));
			for (int ic=0;ic<nlists;ic++){
				for (int z=0;z<NZ;z++){
					if (!(nc[ic][z]>=2. && dc[ic][z]>0.)) continue;
					cS[ic][z]	= (TH2D*)fch[ic]->Get(Form("hrho2_%d_z%02d_%d"    ,ir2,z,ipaty));
					cM[ic][z]	= (TH2D*)fch[ic]->Get(Form("hrho1rho1_%d_z%02d_%d",ir2,z,ipaty));
					if (!cS[ic][z] || !cM[ic][z]){ cout<<"corral::Finalize -- per-zvtx maps missing in chunk "<<ic<<", exit"<<endl; exit(1); }
					cS[ic][z]->SetDirectory(0); cM[ic][z]->SetDirectory(0);
					if (cfac[ic]!=1.) cS[ic][z]->Scale(cfac[ic]);		// rate / dead-TPC correction of this chunk
				}
			}
			TH2D *tmpl	= (TH2D*)fch[0]->Get(Form("hrho2_%d_z%02d_%d",ir2,0,ipaty));	// binning template
			if (!tmpl){ cout<<"corral::Finalize -- hrho2_"<<ir2<<"_z00_"<<ipaty<<" missing in chunk 0, exit"<<endl; exit(1); }
			tmpl	= (TH2D*)tmpl->Clone(Form("tmpl_%d_%d",ir2,ipaty)); tmpl->SetDirectory(0); tmpl->Reset();
			//---- sec 38: the bin's largest full-stats rho2(M) over the zvtx slices used (reference of the acceptance-edge rule)
			TH2D *mRef	= (TH2D*)tmpl->Clone(Form("mRef_%d_%d",ir2,ipaty)); mRef->SetDirectory(0);
			for (int z=0;z<NZ;z++){
				double nd = 0.; for (int ic=0;ic<nlists;ic++) if (cM[ic][z]) nd += nc[ic][z]*dc[ic][z];
				if (nd<=0.) continue;
				TH2D *mz	= (TH2D*)tmpl->Clone("mz_tmp"); mz->SetDirectory(0);
				for (int ic=0;ic<nlists;ic++) if (cM[ic][z]) mz->Add(cM[ic][z], nc[ic][z]*dc[ic][z]/nd);
				for (int ib=0;ib<mz->GetNcells();ib++) if (mz->GetBinContent(ib)>mRef->GetBinContent(ib)) mRef->SetBinContent(ib,mz->GetBinContent(ib));
				delete mz;
			}
			//
			//---- the CF chain on a set of chunks (all = full stats, step 2; one = a subgroup, step 3)
			//----   own mode (fx==0): zvtx weights, zvtx-bin use and validity masks from these chunks;
			//----     VZ[z] = 1 where rho2(M)>0 and N_exp = nevt*rho2(M) >= nmin (nmin=0: CalcRm's M>0 rule)
			//----   fixed mode (fx = the full-stats set): the full-stats weights and masks VZ/MK, so a
			//----     subgroup is the same linear combination as the full-stats value. out.V/VC then say
			//----     where this chunk is USABLE: every zvtx bin (and, corrected, every source bin) that the
			//----     full-stats value uses is defined in this chunk (computed, rho2(M)>0).
			auto chain	= [&](const std::vector<int>& chs, bool report, const TString& tag, double nmin, const CFSet* fx, bool keepMasks, bool linR2=false) -> CFSet {
				double N[64], ND[64], wz[64]; bool okz[64], okn[64];
				double zent	= 0.;
				for (int z=0;z<NZ;z++){ N[z]=0.; ND[z]=0.; wz[z]=0.; }
				for (int ic : chs){
					zent	+= zentc[ic];
					for (int z=0;z<NZ;z++){
						wz[z]	+= zc[ic][z];
						if (nc[ic][z]>=2. && dc[ic][z]>0.){ N[z] += nc[ic][z]; ND[z] += nc[ic][z]*dc[ic][z]; }
					}
				}
				for (int z=0;z<NZ;z++){ wz[z] = (zent>0.) ? wz[z]/zent : 0.; okn[z] = (N[z]>=2. && ND[z]>0.); okz[z] = okn[z]; }
				if (fx) for (int z=0;z<NZ;z++){ wz[z] = fx->wz[z]; okz[z] = fx->okz[z]; }
				std::vector<TH2D*> S(NZ,0), M(NZ,0), C2(NZ,0), R2(NZ,0), SC(NZ,0), C2C(NZ,0), R2C(NZ,0), MK(NZ,0), VZ(NZ,0), BADU(NZ,0), BADC(NZ,0);
				long nBelow=0, nBelowS=0;		// bin-zvtx with rho2(M)>0 but N_exp<nmin (own mode)
				long nEdge=0, nEdgeS=0;			// sec 38: bin-zvtx left out as acceptance edges (rho2(M) < mFrac x mRef; own mode, nmin>0)
				for (int z=0;z<NZ;z++){
					S[z]	= (TH2D*)tmpl->Clone(Form("S%d_%d_%d%s",ir2,z,ipaty,tag.Data())); S[z]->SetDirectory(0);
					M[z]	= (TH2D*)tmpl->Clone(Form("M%d_%d_%d%s",ir2,z,ipaty,tag.Data())); M[z]->SetDirectory(0);
					for (int ic : chs){
						if (!cS[ic][z]) continue;
						S[z]->Add(cS[ic][z], nc[ic][z]);
						M[z]->Add(cM[ic][z], nc[ic][z]*dc[ic][z]);
					}
					if (okn[z]){ S[z]->Scale(1./N[z]); M[z]->Scale(1./ND[z]); }
					//---- validity mask of this zvtx bin
					if (fx){
						VZ[z]	= (TH2D*)fx->vz[z]->Clone(Form("VZ_%d_%d_%d%s",ir2,z,ipaty,tag.Data())); VZ[z]->SetDirectory(0);
					} else {
						VZ[z]	= (TH2D*)tmpl->Clone(Form("VZ_%d_%d_%d%s",ir2,z,ipaty,tag.Data())); VZ[z]->SetDirectory(0);
						for (int ib=0;ib<VZ[z]->GetNcells();ib++){
							double m	= M[z]->GetBinContent(ib);
							if (!okn[z] || m<=0.) continue;
							if (nmin>0. && mFrac>0. && m<mFrac*mRef->GetBinContent(ib)){
								if (!VZ[z]->IsBinUnderflow(ib) && !VZ[z]->IsBinOverflow(ib)){ ++nEdge; if (S[z]->GetBinContent(ib)>0.) ++nEdgeS; }
								continue;
							}
							if (N[z]*m>=nmin) VZ[z]->SetBinContent(ib,1.);
							else if (!VZ[z]->IsBinUnderflow(ib) && !VZ[z]->IsBinOverflow(ib)){ ++nBelow; if (S[z]->GetBinContent(ib)>0.) ++nBelowS; }
						}
					}
					//---- fixed mode: where the full-stats value uses this zvtx bin but this chunk has nothing
					if (fx){
						BADU[z]	= (TH2D*)tmpl->Clone(Form("BADU_%d_%d_%d%s",ir2,z,ipaty,tag.Data())); BADU[z]->SetDirectory(0);
						for (int ib=0;ib<BADU[z]->GetNcells();ib++){
							if (VZ[z]->GetBinContent(ib)<=0.) continue;
							if (!okn[z] || M[z]->GetBinContent(ib)<=0.) BADU[z]->SetBinContent(ib,1.);
						}
					}
					//---- C2 and R2 per zvtx bin: CalcRm::Calculate's rules (defined iff M>0; S=0 is a valid zero)
					C2[z]	= (TH2D*)S[z]->Clone(Form("C2_%d_%d_%d%s",ir2,z,ipaty,tag.Data())); C2[z]->SetDirectory(0); C2[z]->Reset();
					R2[z]	= (TH2D*)S[z]->Clone(Form("R2_%d_%d_%d%s",ir2,z,ipaty,tag.Data())); R2[z]->SetDirectory(0); R2[z]->Reset();
					if (okn[z]){
						for (int ibin=1;ibin<=S[z]->GetNbinsX();ibin++){
							for (int jbin=1;jbin<=S[z]->GetNbinsY();jbin++){
								double valn	= S[z]->GetBinContent(ibin,jbin), valne = S[z]->GetBinError(ibin,jbin);
								double vald	= M[z]->GetBinContent(ibin,jbin), valde = M[z]->GetBinError(ibin,jbin);
								double valC2,valC2e,valR2,valR2e;
								if (vald>0. && valn<=0.){
									double valne1	= 1./N[z];
									valC2	= -vald;	valC2e	= sqrt(valne1*valne1 + valde*valde);
									valR2	= -1.;		valR2e	= valne1/vald;
								} else if (valn>0. && vald>0.){
									valC2	= valn - vald;	valC2e	= sqrt(valne*valne + valde*valde);
									valR2	= valn/vald;	valR2e	= valR2*sqrt(pow(valde/vald,2)+pow(valne/valn,2));
									valR2	-= 1.;
								} else {
									valC2	= 0.; valC2e = 0.; valR2 = -1.; valR2e = 0.;
									//---- fixed mode (a subgroup): C2 = S - M stays linear where this chunk has M=0 but
									//---- the full-stats mask uses the bin, so S, M, C2, C2C of a chunk are defined
									//---- everywhere (only R2 needs the chunk to be usable)
									if (fx){ valC2 = valn - vald; valC2e = sqrt(valne*valne + valde*valde); }
								}
								C2[z]->SetBinContent(ibin,jbin,valC2); C2[z]->SetBinError(ibin,jbin,valC2e);
								R2[z]->SetBinContent(ibin,jbin,valR2); R2[z]->SetBinError(ibin,jbin,valR2e);
							}
						}
					}
					//---- 2026-12-31 (user): R2 of a subgroup = the full-stats R2 plus the change this subgroup makes, (S - r0 M)/M0 with
					//---- r0 = S0/M0 of the full stats. The ratio S/M of the subgroup itself scatters too much when its M is noisy (R2
					//---- errors of rare pairs were 1.15-1.4 x too large); this one is linear in S and M and defined in every subgroup.
					if (fx && linR2 && z<(int)fx->s0.size() && fx->s0[z] && fx->m0[z]){
						for (int ibin=1;ibin<=S[z]->GetNbinsX();ibin++) for (int jbin=1;jbin<=S[z]->GetNbinsY();jbin++){
							double s0 = fx->s0[z]->GetBinContent(ibin,jbin), m0 = fx->m0[z]->GetBinContent(ibin,jbin);
							if (m0<=0.) continue;
							double r0 = s0/m0, sv = S[z]->GetBinContent(ibin,jbin), mv = M[z]->GetBinContent(ibin,jbin);
							R2[z]->SetBinContent(ibin,jbin, r0 - 1. + (okn[z] ? (sv - r0*mv)/m0 : 0.));
						}
					}
					//---- crossing correction per zvtx bin (ir2=1), as in Calculate; validity = the VZ mask
					if (ir2==1){
						TH2D* src[3]	= {S[z], C2[z], R2[z]};
						TH2D** dst[3]	= {&SC[z], &C2C[z], &R2C[z]};
						for (int k=0;k<3;k++){
							*dst[k]	= (TH2D*)src[k]->Clone(Form("%s_C",src[k]->GetName())); (*dst[k])->SetDirectory(0);
							if (okz[z] && chunkCross) CrossingCorrect(*dst[k],ds,VZ[z]);
						}
						if (fx){
							MK[z]	= (TH2D*)fx->mk[z]->Clone(Form("MK_%d_%d%s",z,ipaty,tag.Data())); MK[z]->SetDirectory(0);
							//---- a corrected bin draws on itself and/or its dphi mirror exactly as a map does: correct
							//---- the flags with an all-valid mask (near: dirty takes the clean's flag; away: either flags both)
							BADC[z]	= (TH2D*)BADU[z]->Clone(Form("BADC_%d_%d%s",z,ipaty,tag.Data())); BADC[z]->SetDirectory(0);
							TH2D *ones	= (TH2D*)tmpl->Clone("ones_tmp"); ones->SetDirectory(0);
							for (int ib=0;ib<ones->GetNcells();ib++) ones->SetBinContent(ib,1.);
							if (okz[z] && chunkCross) CrossingCorrect(BADC[z],ds,ones);
							delete ones;
						} else {
							MK[z]	= (TH2D*)VZ[z]->Clone(Form("MK_%d_%d%s",z,ipaty,tag.Data())); MK[z]->SetDirectory(0);
							if (okz[z] && chunkCross) CrossingCorrect(MK[z],ds,MK[z]);
						}
					}
				}
				//---- empty-denominator report at full statistics (the squawk belongs here, README_Crossing sec 0)
				if (report){
					long nMz=0, nSMz=0; int nbinAny=0;
					for (int ib=0;ib<S[0]->GetNcells();ib++){
						if (S[0]->IsBinUnderflow(ib) || S[0]->IsBinOverflow(ib)) continue;
						int nzb=0;
						for (int z=0;z<NZ;z++){
							if (!okz[z] || wz[z]<=0.) continue;
							if (M[z]->GetBinContent(ib)>0.) continue;
							++nzb; ++nMz; if (S[z]->GetBinContent(ib)>0.) ++nSMz;
						}
						if (nzb>0) ++nbinAny;
					}
					cout<<Form("corral::Finalize -- pairtype %2d ir2=%d: %d bins have rho2(M)=0 in >=1 used zvtx bin (%ld bin-zvtx, %ld of them with rho2(S)>0); %ld more bin-zvtx below N_exp>=%g (%ld with rho2(S)>0) left out",
						ipaty,ir2,nbinAny,nMz,nSMz,nBelow,nmin,nBelowS)<<endl;
					cout<<Form("corral::Finalize -- pairtype %2d ir2=%d: %ld bin-zvtx left out as acceptance edges (rho2(M) < %.2f x the bin's largest over the slices; %ld with rho2(S)>0)",
						ipaty,ir2,nEdge,mFrac,nEdgeS)<<endl;
				}
				//---- Zvtx averages (masks: VZ uncorrected, MK corrected)
				auto zavg	= [&](std::vector<TH2D*>& v, std::vector<TH2D*>& mk, double sentinel, const char* nm){
					TH2D *avg	= (TH2D*)v[0]->Clone(nm); avg->SetDirectory(0);
					std::vector<TH1*> sl(NZ), ms(NZ);
					for (int z=0;z<NZ;z++){ sl[z] = v[z]; ms[z] = mk[z]; }
					ZvtxAverageValid(avg,sl.data(),ms.data(),wz,okz,NZ,sentinel);
					return avg;
				};
				//---- validity of the average: some used zvtx bin valid; fixed mode also: no used zvtx bin BAD
				auto zvalid	= [&](std::vector<TH2D*>& mk, std::vector<TH2D*>& bad, const char* nm){
					TH2D *hv	= (TH2D*)tmpl->Clone(nm); hv->SetDirectory(0); hv->Reset();
					for (int ib=0;ib<hv->GetNcells();ib++){
						bool any=false, isbad=false;
						for (int z=0;z<NZ;z++){
							if (!okz[z] || wz[z]<=0. || mk[z]->GetBinContent(ib)<=0.) continue;
							any	= true;
							if (fx && bad[z]->GetBinContent(ib)>0.) isbad = true;
						}
						if (any && !isbad) hv->SetBinContent(ib,1.);
					}
					return hv;
				};
				CFSet out;
				std::vector<TH2D*>* src[7]	= {&S,&M,&C2,&R2,&SC,&C2C,&R2C};
				for (int k=0;k<NK;k++){
					double sentinel	= (k==3 || k==6) ? -1. : 0.;
					out.h[k]	= zavg(*src[k], (k<4) ? VZ : MK, sentinel, Form("%s_%d%s",Form(KINDNAME[k],ir2),ipaty,tag.Data()));
				}
				out.V	= zvalid(VZ, BADU, Form("V_%d_%d%s",ir2,ipaty,tag.Data()));
				if (ir2==1) out.VC	= zvalid(MK, BADC, Form("VC_%d_%d%s",ir2,ipaty,tag.Data()));
				if (keepMasks){
					out.vz	= VZ; out.mk = MK; out.s0 = S; out.m0 = M;
					for (int z=0;z<NZ;z++){ out.wz[z] = wz[z]; out.okz[z] = okz[z]; }
					VZ.assign(NZ,0); MK.assign(NZ,0); S.assign(NZ,0); M.assign(NZ,0);
				}
				for (int z=0;z<NZ;z++){ delete S[z]; delete M[z]; delete C2[z]; delete R2[z]; delete SC[z]; delete C2C[z]; delete R2C[z]; delete MK[z]; delete VZ[z]; delete BADU[z]; delete BADC[z]; }
				return out;
			};
			//
			//---- step 2: full statistics, with the N_exp>=nmin validity; its masks and weights are kept
			CFSet full	= chain(allc, true, TString(""), nexpmin, 0, true);
			double chk1d[7]={0,0,0,0,0,0,0}, chk1e[7]={0,0,0,0,0,0,0}; int chk1miss[7]={0,0,0,0,0,0,0};
			//---- check 1: a one-chunk chain with the chunks' own rule (nmin=0, ALL zvtx slices) must reproduce that chunk's
			//---- saved Zvtx averages from CalcRm::Calculate; otherwise the job stops.
			//---- 2026-12-30 (user): before, the chain had only the physics slices (abs(zvtx) < valFinZMax) and the saved maps all of them, so the
			//---- check always differed and tested nothing. Now with all slices, on NCHK1 chunks spread over the set (was: every chunk).
			const int nchk1	= std::min(NCHK1,nlists); bool chk1bad = false;
			for (int jc=0;jc<nchk1;jc++){
				const int ic	= (nchk1>1) ? (int)((Long64_t)jc*(nlists-1)/(nchk1-1)) : 0;
				const std::vector<double> ncS=nc[ic], dcS=dc[ic], zcS=zc[ic]; const double zentS=zentc[ic];
				nc[ic] = ncA[ic]; dc[ic] = dcA[ic]; zc[ic] = zcA[ic]; zentc[ic] = zentA[ic];
				//---- the chunk's own maps are not corrected: the check uses its sibling maps as they are in the file
				std::vector<TH2D*> keepS(NZ,(TH2D*)0);
				if (cfac[ic]!=1.) for (int z=0;z<NZ;z++) if (cS[ic][z]){ keepS[z] = cS[ic][z]; cS[ic][z] = (TH2D*)fch[ic]->Get(Form("hrho2_%d_z%02d_%d",ir2,z,ipaty)); }
				std::vector<int> extraz;		// slices outside the physics range, read for this check only
				for (int z=0;z<NZ;z++){
					if (cS[ic][z] || !(nc[ic][z]>=2. && dc[ic][z]>0.)) continue;
					cS[ic][z]	= (TH2D*)fch[ic]->Get(Form("hrho2_%d_z%02d_%d"    ,ir2,z,ipaty));
					cM[ic][z]	= (TH2D*)fch[ic]->Get(Form("hrho1rho1_%d_z%02d_%d",ir2,z,ipaty));
					if (!cS[ic][z] || !cM[ic][z]){ cout<<"corral::Finalize -- per-zvtx maps missing in chunk "<<ic<<", exit"<<endl; exit(1); }
					cS[ic][z]->SetDirectory(0); cM[ic][z]->SetDirectory(0); extraz.push_back(z);
				}
				CFSet own	= chain(std::vector<int>(1,ic), false, TString(Form("_own%02d",ic)), 0., 0, false);
				for (int z : extraz){ delete cS[ic][z]; delete cM[ic][z]; cS[ic][z] = 0; cM[ic][z] = 0; }
				for (int z=0;z<NZ;z++) if (keepS[z]){ delete cS[ic][z]; cS[ic][z] = keepS[z]; }
				nc[ic] = ncS; dc[ic] = dcS; zc[ic] = zcS; zentc[ic] = zentS;
				for (int k=0;k<NK;k++){
					int kc		= (!chunkCross && k>=4) ? ((k==4) ? 0 : k-3) : k;	// nocross chunks (rho2C,C2C,R2C -> rho2,C2,R2): C must equal the chunk's plain map
					TString nm	= Form("%s_%d",Form(KINDNAME[kc],ir2),ipaty);
					TH2D *hc	= (TH2D*)fch[ic]->Get(nm.Data());
					if (!hc){ ++chk1miss[k]; continue; }
					for (int ib=0;ib<hc->GetNcells();ib++){
						if (hc->IsBinUnderflow(ib) || hc->IsBinOverflow(ib)) continue;
						const double c = hc->GetBinContent(ib), e = hc->GetBinError(ib), dc1 = fabs(own.h[k]->GetBinContent(ib)-c), de1 = fabs(own.h[k]->GetBinError(ib)-e);
						chk1d[k]	= std::max(chk1d[k],dc1);
						chk1e[k]	= std::max(chk1e[k],de1);
						if (!(dc1<=1e-9*std::max(1.,fabs(c))) || !(de1<=1e-9*std::max(1.,fabs(e)))) chk1bad = true;
					}
					delete hc;
				}
				own.Delete();
			}
			for (int k=0;k<NK;k++){
				cout<<Form("corral::Finalize -- step 3 check 1 %-16s one-chunk chain (own rule, all zvtx slices) vs the chunk's own map, %d chunks: max |diff| content %.2e uncertainty %.2e (expect < 1e-9; %d chunks missing it)",
					Form("%s_%d",Form(KINDNAME[k],ir2),ipaty),nchk1,chk1d[k],chk1e[k],chk1miss[k])<<endl;
				chk1d[k]=0.; chk1e[k]=0.; chk1miss[k]=0;
			}
			if (chk1bad){ cout<<"corral::Finalize -- step 3 check 1 FAILED for pairtype "<<ipaty<<" ir2="<<ir2<<": Finalize and the chunks average the zvtx slices differently, exit"<<endl; exit(1); }
			//---- check 2: the fixed-mask chain on ALL chunks must reproduce the full-stats result exactly
			{
				CFSet fx2	= chain(allc, false, TString("_fx2"), nexpmin, &full, false);
				int nd=0;
				for (int k=0;k<NK;k++){
					for (int ib=0;ib<fx2.h[k]->GetNcells();ib++){
						if (fx2.h[k]->GetBinContent(ib)!=full.h[k]->GetBinContent(ib) || fx2.h[k]->GetBinError(ib)!=full.h[k]->GetBinError(ib)) ++nd;
					}
				}
				for (int ib=0;ib<full.V->GetNcells();ib++){
					if (fx2.V->GetBinContent(ib)!=full.V->GetBinContent(ib)) ++nd;
					if (ir2==1 && fx2.VC->GetBinContent(ib)!=full.VC->GetBinContent(ib)) ++nd;
				}
				cout<<Form("corral::Finalize -- step 3 check 2 pairtype %2d ir2=%d: fixed-mask chain on all chunks vs full: %d differing cells (expect 0)",ipaty,ir2,nd)<<endl;
				fx2.Delete();
			}
			//---- step 3: each chunk alone, with the full-stats masks and weights
			std::vector<CFSet> sub(nlists);
			for (int ic=0;ic<nlists;ic++) sub[ic] = chain(std::vector<int>(1,ic), false, TString(Form("_sg%02d",ic)), nexpmin, &full, false, true);
			//
			//---- subgroups of the R2 errors (see SGMIN): joined neighboring chunks when a single chunk has too few mixed pairs
			int nsg	= nlists;
			{
				std::vector<double> ne;
				for (int z=0;z<NZ;z++){
					if (!full.okz[z] || full.wz[z]<=0. || !full.vz[z]) continue;
					double n=0., nd=0.; for (int ic=0;ic<nlists;ic++) if (cM[ic][z]){ n += nc[ic][z]; nd += nc[ic][z]*dc[ic][z]; }
					if (nd<=0.) continue;
					std::vector<double> m(tmpl->GetNcells(),0.);
					for (int ic=0;ic<nlists;ic++) if (cM[ic][z]) for (int ib=0;ib<tmpl->GetNcells();ib++) m[ib] += cM[ic][z]->GetBinContent(ib)*nc[ic][z]*dc[ic][z]/nd;
					for (int ib=0;ib<tmpl->GetNcells();ib++) if (!tmpl->IsBinUnderflow(ib) && !tmpl->IsBinOverflow(ib) && full.vz[z]->GetBinContent(ib)>0.) ne.push_back(n*m[ib]);
				}
				double lo5	= 0.; if (ne.size()){ std::nth_element(ne.begin(),ne.begin()+ne.size()/20,ne.end()); lo5 = ne[ne.size()/20]; }
				if (sgFix>0) nsg = std::min(sgFix,nlists);
				else if (sgFix<0) nsg = (int)std::min((double)nlists,std::max((double)std::min(SGMIN,nlists),lo5/SGPAIRS));
				cout<<Form("corral::Finalize -- step 3 pairtype %2d ir2=%d: %d subgroups of %.1f chunks (5%% lowest N_exp of the used bin-zvtx %.1f)",ipaty,ir2,nsg,(double)nlists/nsg,lo5)<<endl;
			}
			std::vector<CFSet> joined; std::vector<double> nevg(nsg,0.);
			for (int ig=0;ig<nsg;ig++){
				std::vector<int> chs; for (int ic=(int)((Long64_t)ig*nlists/nsg);ic<(int)((Long64_t)(ig+1)*nlists/nsg);ic++){ chs.push_back(ic); nevg[ig] += nevc[ic]; }
				if (nsg<nlists) joined.push_back(chain(chs, false, TString(Form("_jg%02d",ig)), nexpmin, &full, false, true));
			}
			std::vector<CFSet>& sg	= (nsg<nlists) ? joined : sub;
			//---- step 3: subgroup errors on the full-stats values
			for (int k=0;k<NK;k++){
				TH2D *hf	= full.h[k];
				TH2D *vf	= (k<4) ? full.V : full.VC;
				std::vector<double> rsp, rw;	// sg/per-run-style error, weighted/unweighted error
				int nlow=0, nset=0;
				for (int ib=0;ib<hf->GetNcells();ib++){
					if (hf->IsBinUnderflow(ib) || hf->IsBinOverflow(ib)) continue;
					if (vf->GetBinContent(ib)<=0.) continue;			// not valid at full stats: sentinel, error 0
					double sx=0, sw=0, swx=0; int n=0;
					std::vector<double> xv, wv;
					for (int ic=0;ic<nsg;ic++){
						// all seven maps are linear in S and M and defined in every subgroup (R2, R2C since 2026-12-31), none is skipped
						double x	= sg[ic].h[k]->GetBinContent(ib);
						xv.push_back(x); wv.push_back(nevg[ic]);
						sx += x; sw += nevg[ic]; swx += nevg[ic]*x; ++n;
					}
					double eold	= hf->GetBinError(ib);
					double err	= 0.;
					if (n>=NVALIDMIN){
						double m	= sx/n, mw = swx/sw, s2 = 0., sw2d2 = 0.;
						for (size_t j=0;j<xv.size();j++){ s2 += (xv[j]-m)*(xv[j]-m); sw2d2 += wv[j]*wv[j]*(xv[j]-mw)*(xv[j]-mw); }
						err	= sqrt(s2/(n-1.))/sqrt((double)n);
						double errw	= sqrt(sw2d2)/sw*sqrt(n/(n-1.));	// pick (b): event-weighted version, printed only
						if (err>0.){ rw.push_back(errw/err); if (eold>0.) rsp.push_back(err/eold); }
						++nset;
					} else {
						++nlow;
					}
					hf->SetBinError(ib,err);
				}
				cout<<Form("corral::Finalize -- step 3 %-16s subgroup uncertainties in %d bins, %d valid bins with N_valid<%d -> uncertainty 0; median sg/per-run-style uncertainty %.3f, median weighted/unweighted %.4f",
					hf->GetName(),nset,nlow,NVALIDMIN,Median(rsp),Median(rw))<<endl;
			}
			//---- N_valid maps (same for kinds 0-3; kinds 4-6 use the corrected validity)
			for (int iv=0;iv<((ir2==1)?2:1);iv++){
				TH2D *hnv	= (TH2D*)tmpl->Clone(Form("%s_%d_%d",(iv==0)?"hNvalid":"hNvalidC",ir2,ipaty)); hnv->SetDirectory(0); hnv->Reset();
				hnv->SetTitle(Form("%s: N_{valid} subgroups%s;%s;%s",hnv->GetName(),(iv==0)?"":" (crossing-corrected)",tmpl->GetXaxis()->GetTitle(),tmpl->GetYaxis()->GetTitle()));
				for (int ic=0;ic<nsg;ic++) hnv->Add((iv==0) ? sg[ic].V : sg[ic].VC);
				extra.push_back(hnv);
			}
			//
			//---- physics pages: projections with subgroup errors (ir2=0: R2yy(dy); ir2=1: R2(dy), R2(dphi),
			//---- whole and narrow window, uncorrected and corrected) and dC2 = C2C - C2 (ir2=1)
			{
				Phys &P		= ph[ipaty];
				TAxis *ax	= tmpl->GetXaxis(), *ay = tmpl->GetYaxis();
				int nx		= ax->GetNbins(), ny = ay->GetNbins();
				//---- mean over the full-stats-valid bins mapped to each output bin; the same inside every chunk
				//---- (a chunk bin that is not usable takes the full-stats value); error = s/sqrt(N_subgroups).
				//---- mean=false: the sum over those bins instead (C2 projections, pairs per event)
				auto project	= [&](int kind, bool corr, auto outbin, TH1D* hout, bool mean=true){
					TH2D *vfull	= corr ? full.VC : full.V;
					int nb		= hout->GetNbinsX();
					std::vector<double> vf(nb+2,0.), nf(nb+2,0.);
					std::vector<std::vector<double>> vc(nsg,std::vector<double>(nb+2,0.));
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (vfull->GetBinContent(ix,iy)<=0.) continue;
						int ob	= outbin(ix,iy);
						if (ob<1 || ob>nb) continue;
						double f	= full.h[kind]->GetBinContent(ix,iy);
						vf[ob] += f; nf[ob] += 1.;
						for (int ic=0;ic<nsg;ic++){
							if (!mean){ vc[ic][ob] += sg[ic].h[kind]->GetBinContent(ix,iy); continue; }	// C2: linear, every chunk counts
							vc[ic][ob]	+= sg[ic].h[kind]->GetBinContent(ix,iy);		// R2: linear too (2026-12-31), no fill-in
							++fillT[ipaty];
						}
					}
					for (int ob=1;ob<=nb;ob++){
						if (nf[ob]<=0.) continue;
						double s=0,s2=0;
						double nrm	= mean ? nf[ob] : 1.;
						for (int ic=0;ic<nsg;ic++){ double x = vc[ic][ob]/nrm; s += x; s2 += x*x; }
						double var	= (s2-s*s/nsg)/(nsg-1.);
						hout->SetBinContent(ob, vf[ob]/nrm);
						hout->SetBinError(ob, sqrt(std::max(0.,var))/sqrt((double)nsg));
					}
				};
				//---- README_SplitTracks573 sec 26.1: R2(dy) from (y1,y2) as sum S / sum M - 1 along each dy diagonal (an
				//---- equal-weight mean of R2 cells is pulled up by the acceptance-edge cells); same validity/fill-in as project()
				//---- 2026-09-30: outbins(ix,iy,v) gives the output bins of a cell with their weights (a cell of unequal y widths
				//---- is spread over the dy bins it overlaps; DyOverlap, fluct_common.h)
				auto projectRatio	= [&](auto outbins, TH1D* hout){
					int nb		= hout->GetNbinsX();
					std::vector<double> sf(nb+2,0.), mf(nb+2,0.);
					std::vector<std::vector<double>> sc(nsg,std::vector<double>(nb+2,0.)), mc(nsg,std::vector<double>(nb+2,0.));
					std::vector<std::pair<int,double>> ov;
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (full.V->GetBinContent(ix,iy)<=0.) continue;
						outbins(ix,iy,ov);
						double fs	= full.h[0]->GetBinContent(ix,iy), fm = full.h[1]->GetBinContent(ix,iy);
						for (auto &o : ov){
							int ob	= o.first; double w = o.second;
							if (ob<1 || ob>nb) continue;
							sf[ob] += w*fs; mf[ob] += w*fm;
							for (int ic=0;ic<nsg;ic++){
								sc[ic][ob]	+= w*sg[ic].h[0]->GetBinContent(ix,iy);
								mc[ic][ob]	+= w*sg[ic].h[1]->GetBinContent(ix,iy);
							}
						}
					}
					for (int ob=1;ob<=nb;ob++){
						if (mf[ob]<=0.) continue;
						double s=0,s2=0; int n=0;
						const double r0 = sf[ob]/mf[ob];
						for (int ic=0;ic<nsg;ic++){ double x = r0-1.+(sc[ic][ob]-r0*mc[ic][ob])/mf[ob]; s += x; s2 += x*x; ++n; }		// linear, as for the maps
						hout->SetBinContent(ob, sf[ob]/mf[ob]-1.);
						if (n>1) hout->SetBinError(ob, sqrt(std::max(0.,(s2-s*s/n)/(n-1.)))/sqrt((double)n));
					}
				};
				if (ir2==0){
					TH1D *tyy	= (TH1D*)fch[0]->Get(Form("hR2yydy_%d",ipaty));
					if (!tyy){ cout<<"corral::Finalize -- hR2yydy_"<<ipaty<<" missing in chunk 0, exit"<<endl; exit(1); }
					P.R2yy	= (TH1D*)tyy->Clone(Form("hFin_R2yydy_%d",ipaty)); P.R2yy->SetDirectory(0); P.R2yy->Reset(); delete tyy;
					P.R2yy->SetTitle(Form("%s%s, R_{2}(dy) from (y_{1},y_{2}), #SigmaS/#SigmaM (#pm subgroup err);dy;R_{2}",
						ParticleIDNames[PairTypes_Info[ipaty][0]],PairLeg2Name(ipaty)));
					TAxis *ayy	= P.R2yy->GetXaxis();
					double w1 = ax->GetBinWidth(1), w2 = ay->GetBinWidth(1), wd = ayy->GetBinWidth(1);
					bool sameW	= (fabs(w1-w2)<1.e-6 && fabs(w1-wd)<1.e-6);
					projectRatio([&](int ix,int iy,std::vector<std::pair<int,double>>& ov){
						if (sameW){ ov.assign(1,{ayy->FindFixBin(ax->GetBinCenter(ix)-ay->GetBinCenter(iy)),1.0}); return; }
						DyOverlap(ax->GetBinCenter(ix),w1,ay->GetBinCenter(iy),w2,ayy->GetNbins(),ayy->GetXmin(),wd,ov);
					},P.R2yy);
					extraW.push_back(P.R2yy);
				}
				if (ir2==1){
					TString pn	= Form("%s%s",ParticleIDNames[PairTypes_Info[ipaty][0]],PairLeg2Name(ipaty));
					std::vector<double> cwp(ny+1,0.);
					for (int iy=1;iy<=ny;iy++){ double c = ay->GetBinCenter(iy); while (c>=180.) c -= 360.; while (c<-180.) c += 360.; cwp[iy] = c; }
					double dycut	= std::max(DYCUTPAGE,   0.51*ax->GetBinWidth(1));
					double dphicut	= std::max(DPHICUTPAGE, 0.51*ay->GetBinWidth(1));
					for (int k=0;k<2;k++){
						TString axn	= (k==0) ? "dy" : "d#phi";
						TString cut	= (k==0) ? TString(Form("|d#phi|<%.0f#circ",dphicut)) : TString(Form("|dy|<%.2g",dycut));
						int nb		= (k==0) ? nx : ny;
						double lo_	= (k==0) ? ax->GetXmin() : ay->GetXmin(), hi_ = (k==0) ? ax->GetXmax() : ay->GetXmax();
						const char* xt	= (k==0) ? "dy" : "d#phi (deg)";
						P.pU[k]	= new TH1D(Form("hFin_R2%s_U_%d", k==0?"dy":"dphi",ipaty),Form("%s, R_{2}(%s) from R_{2}(dy,d#phi);%s;R_{2}",pn.Data(),axn.Data(),xt),nb,lo_,hi_);
						P.pC[k]	= new TH1D(Form("hFin_R2%s_C_%d", k==0?"dy":"dphi",ipaty),Form("%s, R_{2}(%s) from R_{2}(dy,d#phi);%s;R_{2}",pn.Data(),axn.Data(),xt),nb,lo_,hi_);
						P.nU[k]	= new TH1D(Form("hFin_R2%s_nU_%d",k==0?"dy":"dphi",ipaty),Form("%s, R_{2}(%s) from R_{2}(dy,d#phi), %s;%s;R_{2}",pn.Data(),axn.Data(),cut.Data(),xt),nb,lo_,hi_);
						P.nC[k]	= new TH1D(Form("hFin_R2%s_nC_%d",k==0?"dy":"dphi",ipaty),Form("%s, R_{2}(%s) from R_{2}(dy,d#phi), %s;%s;R_{2}",pn.Data(),axn.Data(),cut.Data(),xt),nb,lo_,hi_);
						P.qU[k]	= new TH1D(Form("hFin_C2%s_U_%d", k==0?"dy":"dphi",ipaty),Form("%s, C_{2}(%s) = #Sigma_{%s} C_{2}(dy,d#phi) (#pm subgroup err);%s;pairs per event",pn.Data(),axn.Data(),k==0?"d#phi":"dy",xt),nb,lo_,hi_);
						P.qC[k]	= new TH1D(Form("hFin_C2%s_C_%d", k==0?"dy":"dphi",ipaty),Form("%s, C_{2C}(%s) = #Sigma_{%s} C_{2C}(dy,d#phi), crossing-corrected (#pm subgroup err);%s;pairs per event",pn.Data(),axn.Data(),k==0?"d#phi":"dy",xt),nb,lo_,hi_);
						TH1D *hh[6]	= {P.pU[k],P.pC[k],P.nU[k],P.nC[k],P.qU[k],P.qC[k]};
						for (int j=0;j<6;j++){ hh[j]->SetDirectory(0); extraW.push_back(hh[j]); }
					}
					project(2,false,[&](int ix,int iy){ return ix; },P.qU[0],false);
					project(5,true ,[&](int ix,int iy){ return ix; },P.qC[0],false);
					project(2,false,[&](int ix,int iy){ return iy; },P.qU[1],false);
					if (sysOn) for (int k=0;k<2;k++){ P.qS[k] = (TH1D*)P.qC[k]->Clone(Form("qS%d_%d",k,ipaty)); P.qS[k]->SetDirectory(0); P.qS[k]->Reset();
						project(4,true,[&,k](int ix,int iy){ return k==0 ? ix : iy; },P.qS[k],false); }
					project(5,true ,[&](int ix,int iy){ return iy; },P.qC[1],false);
					project(3,false,[&](int ix,int iy){ return ix; },P.pU[0]);
					project(6,true ,[&](int ix,int iy){ return ix; },P.pC[0]);
					project(3,false,[&](int ix,int iy){ return iy; },P.pU[1]);
					project(6,true ,[&](int ix,int iy){ return iy; },P.pC[1]);
					project(3,false,[&](int ix,int iy){ return fabs(cwp[iy])<dphicut ? ix : -1; },P.nU[0]);
					project(6,true ,[&](int ix,int iy){ return fabs(cwp[iy])<dphicut ? ix : -1; },P.nC[0]);
					project(3,false,[&](int ix,int iy){ return fabs(ax->GetBinCenter(ix))<dycut ? iy : -1; },P.nU[1]);
					project(6,true ,[&](int ix,int iy){ return fabs(ax->GetBinCenter(ix))<dycut ? iy : -1; },P.nC[1]);
					//---- dC2 = C2C - C2 in bins valid in both; I = its integral = pairs per event added by the
					//---- correction; frac = I / sum rho2(S) over the valid bins. Per chunk: the same bins
					//---- C2 and C2C are linear in a chunk (fixed mode: C2 = S - M everywhere), so no fill-in.
					P.dC2	= (TH2D*)full.h[5]->Clone(Form("hFin_dC2_%d",ipaty)); P.dC2->SetDirectory(0); P.dC2->Reset();
					P.dC2->SetTitle(Form("%s, #DeltaC_{2} = C_{2C} - C_{2} (pairs added by the crossing correction);dy;d#phi (deg)",pn.Data()));
					P.dC2dy		= new TH1D(Form("hFin_dC2dy_%d",ipaty),  Form("%s, #Sigma_{d#phi} #DeltaC_{2} (#pm subgroup err);dy;pairs per event",pn.Data()),nx,ax->GetXmin(),ax->GetXmax());
					P.dC2dphi	= new TH1D(Form("hFin_dC2dphi_%d",ipaty),Form("%s, #Sigma_{dy} #DeltaC_{2} (#pm subgroup err);d#phi (deg);pairs per event",pn.Data()),ny,ay->GetXmin(),ay->GetXmax());
					P.dC2dy->SetDirectory(0); P.dC2dphi->SetDirectory(0);
					P.Ic.assign(nlists,0.); P.fracc.assign(nlists,0.); P.efracc.assign(nlists,0.); P.C2c.assign(nlists,0.); P.C2Cc.assign(nlists,0.);
					std::vector<double> Sc(nlists,0.), eI2c(nlists,0.);
					std::vector<std::vector<double>> cdy(nlists,std::vector<double>(nx+2,0.)), cdp(nlists,std::vector<double>(ny+2,0.));
					P.I = 0.; P.Sfull = 0.;
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (full.V->GetBinContent(ix,iy)<=0.) continue;
						P.Sfull	+= full.h[0]->GetBinContent(ix,iy);
						for (int ic=0;ic<nlists;ic++){ Sc[ic] += sub[ic].h[0]->GetBinContent(ix,iy); P.C2c[ic] += sub[ic].h[2]->GetBinContent(ix,iy); }
						if (full.VC->GetBinContent(ix,iy)<=0.) continue;
						double d	= full.h[5]->GetBinContent(ix,iy) - full.h[2]->GetBinContent(ix,iy);
						P.dC2->SetBinContent(ix,iy,d);
						P.I	+= d;
						P.dC2dy->AddBinContent(ix,d); P.dC2dphi->AddBinContent(iy,d);
						for (int ic=0;ic<nlists;ic++){
							double dc	= sub[ic].h[5]->GetBinContent(ix,iy) - sub[ic].h[2]->GetBinContent(ix,iy);	// linear: no fill-in
							P.Ic[ic] += dc; cdy[ic][ix] += dc; cdp[ic][iy] += dc; P.C2Cc[ic] += sub[ic].h[5]->GetBinContent(ix,iy);
							eI2c[ic] += pow(sub[ic].h[5]->GetBinError(ix,iy),2);	// dirty bins: C2C error = the clean bin's
						}
					}
					P.frac	= (P.Sfull>0.) ? P.I/P.Sfull : 0.;
					double s=0,s2=0,sf=0,sf2=0;
					for (int ic=0;ic<nlists;ic++){
						double fr	= (Sc[ic]>0.) ? P.Ic[ic]/Sc[ic] : 0.;
						P.fracc[ic] = fr; P.efracc[ic] = (Sc[ic]>0.) ? sqrt(eI2c[ic])/Sc[ic] : 0.;
						s += P.Ic[ic]; s2 += P.Ic[ic]*P.Ic[ic]; sf += fr; sf2 += fr*fr;
					}
					P.eI	= sqrt(std::max(0.,(s2-s*s/nlists)/(nlists-1.)))/sqrt((double)nlists);
					P.efrac	= sqrt(std::max(0.,(sf2-sf*sf/nlists)/(nlists-1.)))/sqrt((double)nlists);
					for (int ix=1;ix<=nx;ix++){ double a=0,a2=0; for (int ic=0;ic<nlists;ic++){ a+=cdy[ic][ix]; a2+=cdy[ic][ix]*cdy[ic][ix]; }
						P.dC2dy->SetBinError(ix, sqrt(std::max(0.,(a2-a*a/nlists)/(nlists-1.)))/sqrt((double)nlists)); }
					for (int iy=1;iy<=ny;iy++){ double a=0,a2=0; for (int ic=0;ic<nlists;ic++){ a+=cdp[ic][iy]; a2+=cdp[ic][iy]*cdp[ic][iy]; }
						P.dC2dphi->SetBinError(iy, sqrt(std::max(0.,(a2-a*a/nlists)/(nlists-1.)))/sqrt((double)nlists)); }
					extraW.push_back(P.dC2); extraW.push_back(P.dC2dy); extraW.push_back(P.dC2dphi);
					cout<<Form("corral::Finalize -- dC2 pairtype %2d: integral %+.4e +- %.1e pairs/event (x %.0f events = %.4g pairs), sum rho2(S) %.4e, fraction %+.3e +- %.1e",
						ipaty,P.I,P.eI,nevtAll,P.I*nevtAll,P.Sfull,P.frac,P.efrac)<<endl;
				}
			}
			//---- step 1b: crossing loss / dphi-mirror asymmetry (dy,dphi only), full stats + every chunk
			if (ir2==1){
				XLoss &X	= xl[ipaty];
				X.have		= true; X.ds = ds; X.half = (ds!=0) ? ds : -1;
				TAxis *ax	= tmpl->GetXaxis(), *ay = tmpl->GetYaxis();
				int nx		= ax->GetNbins(), ny = ay->GetNbins();
				double lo	= ay->GetXmin();
				std::vector<int> jm(ny+1,0); std::vector<double> cw(ny+1,0.);
				for (int iy=1;iy<=ny;iy++){		// dphi mirror bin, same rule as CrossingCorrect.h
					double c	= ay->GetBinCenter(iy);
					while (c>= 180.) c -= 360.;
					while (c< -180.) c += 360.;
					cw[iy]		= c;
					double cm	= -c;
					while (cm<  lo      ) cm += 360.;
					while (cm>= lo+360. ) cm -= 360.;
					jm[iy]		= ay->FindFixBin(cm);
				}
				double dycut	= std::max(XLDYCUT, 0.51*ax->GetBinWidth(1));
				X.dycut		= dycut;
				auto inW	= [&](int w,int ix,int iy)->bool{
					double c	= cw[iy];
					if (c*X.half<=0.) return false;			// tested half only
					bool near	= fabs(c)<90.;
					if (w==2) return !near;
					if (!near) return false;
					return (w==0) || fabs(ax->GetBinCenter(ix))<dycut;
				};
				auto okF	= [&](int ix,int iy){ return full.V->GetBinContent(ix,iy)>0. && full.V->GetBinContent(ix,jm[iy])>0.; };
				//---- D from the Zvtx-averaged S and M: C2 = S - M in every valid zvtx bin and the average is linear
				//---- with the same masks and weights, so avg(C2) = avg(S) - avg(M) at full stats (checked below),
				//---- and a chunk's S and M are defined wherever the full-stats masks are (no chunk skipped)
				//---- DA = acceptance-corrected deficit: sum[S(mirror)*M(bin)/M(mirror) - S(bin)], M ratio from FULL
				//---- stats (precise, and keeps DA linear in a chunk's S) = sum M(bin)[R2(mirror)-R2(bin)] at full stats
				auto sums	= [&](const CFSet& cs, int w, double& D, double& eD2, double& Sc, double& DM, double& Mc, double& DA){
					D=0; eD2=0; Sc=0; DM=0; Mc=0; DA=0;
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (!inW(w,ix,iy) || !okF(ix,iy)) continue;
						int jy	= jm[iy];
						double sj=cs.h[0]->GetBinContent(ix,jy), si=cs.h[0]->GetBinContent(ix,iy);
						double mj=cs.h[1]->GetBinContent(ix,jy), mi=cs.h[1]->GetBinContent(ix,iy);
						D	+= (sj-mj) - (si-mi);
						eD2	+= pow(cs.h[0]->GetBinError(ix,jy),2) + pow(cs.h[1]->GetBinError(ix,jy),2) + pow(cs.h[0]->GetBinError(ix,iy),2) + pow(cs.h[1]->GetBinError(ix,iy),2);
						Sc	+= sj;
						DM	+= mj - mi;
						Mc	+= mj;
						double mfj=full.h[1]->GetBinContent(ix,jy), mfi=full.h[1]->GetBinContent(ix,iy);
						if (mfj>0.) DA += sj*mfi/mfj - si;
					}
				};
				//---- check: avg(C2) == avg(S) - avg(M) at full stats over all valid bins
				{
					double dmx=0;
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (full.V->GetBinContent(ix,iy)<=0.) continue;
						dmx	= std::max(dmx, fabs(full.h[2]->GetBinContent(ix,iy) - (full.h[0]->GetBinContent(ix,iy)-full.h[1]->GetBinContent(ix,iy))));
					}
					cout<<Form("corral::Finalize -- step 1b check pairtype %2d: max |avg(C2) - (avg(S)-avg(M))| = %.2e over valid bins",ipaty,dmx)<<endl;
				}
				for (int w=0;w<3;w++){
					double D,eD2,Sc,DM,Mc,DA;
					sums(full,w,D,eD2,Sc,DM,Mc,DA);
					X.f[w]	= (Sc>0.) ? D/Sc : 0.;
					X.fM[w]	= (Mc>0.) ? DM/Mc : 0.;
					X.fA[w]	= (Sc>0.) ? DA/Sc : 0.;
					X.fc[w].assign(nlists,0.); X.efc[w].assign(nlists,0.); X.fMc[w].assign(nlists,0.); X.fAc[w].assign(nlists,0.); X.usec[w].assign(nlists,false);
					double s=0,s2=0,sm=0,sm2=0,sa=0,sa2=0; int n=0;
					for (int ic=0;ic<nlists;ic++){
						sums(sub[ic],w,D,eD2,Sc,DM,Mc,DA);
						if (Sc<=0. || Mc<=0.) continue;
						X.usec[w][ic]	= true;
						X.fc[w][ic]		= D/Sc;  X.efc[w][ic] = sqrt(eD2)/Sc;  X.fMc[w][ic] = DM/Mc;  X.fAc[w][ic] = DA/Sc;
						s += D/Sc; s2 += pow(D/Sc,2); sm += DM/Mc; sm2 += pow(DM/Mc,2); sa += DA/Sc; sa2 += pow(DA/Sc,2); ++n;
					}
					X.nuse[w]	= n;
					if (n>=NVALIDMIN){
						X.ef[w]		= sqrt(std::max(0.,(s2-s*s/n)/(n-1.)))/sqrt((double)n);
						X.efM[w]	= sqrt(std::max(0.,(sm2-sm*sm/n)/(n-1.)))/sqrt((double)n);
						X.efA[w]	= sqrt(std::max(0.,(sa2-sa*sa/n)/(n-1.)))/sqrt((double)n);
					}
				}
				//---- check: on the near half, D = sum(C2C - C2) over the dirty bins (the correction copies the clean C2)
				{
					double DC=0, Sc=0;
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (!inW(0,ix,iy) || !okF(ix,iy)) continue;
						DC	+= full.h[5]->GetBinContent(ix,iy) - full.h[2]->GetBinContent(ix,iy);
						Sc	+= full.h[0]->GetBinContent(ix,jm[iy]);
					}
					X.fC	= (Sc>0.) ? DC/Sc : 0.;
				}
				//---- maps: A = C2(mirror)-C2 (antisymmetric), and D per dy column over the near half
				X.A		= (TH2D*)full.h[2]->Clone(Form("hC2mirrorAsym_1_%d",ipaty)); X.A->SetDirectory(0); X.A->Reset();
				for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
					if (!okF(ix,iy)) continue;
					int jy	= jm[iy];
					X.A->SetBinContent(ix,iy, full.h[2]->GetBinContent(ix,jy) - full.h[2]->GetBinContent(ix,iy));
					X.A->SetBinError(  ix,iy, sqrt(pow(full.h[2]->GetBinError(ix,jy),2) + pow(full.h[2]->GetBinError(ix,iy),2)));
				}
				X.Ady	= new TH1D(Form("hC2mirrorAsymDy_1_%d",ipaty),"",nx,ax->GetXmin(),ax->GetXmax()); X.Ady->SetDirectory(0);
				for (int ix=1;ix<=nx;ix++){
					auto colD	= [&](const CFSet& cs, bool& ok){
						double D=0; ok = true; int nb=0;
						for (int iy=1;iy<=ny;iy++){
							if (!inW(0,ix,iy) || !okF(ix,iy)) continue;
							D	+= (cs.h[0]->GetBinContent(ix,jm[iy]) - cs.h[1]->GetBinContent(ix,jm[iy])) - (cs.h[0]->GetBinContent(ix,iy) - cs.h[1]->GetBinContent(ix,iy)); ++nb;
						}
						if (nb==0) ok = false;
						return D;
					};
					bool ok; double Dfull = colD(full,ok);
					if (!ok) continue;
					double s=0,s2=0; int n=0;
					for (int ic=0;ic<nlists;ic++){ bool okc; double d = colD(sub[ic],okc); if (!okc) continue; s+=d; s2+=d*d; ++n; }
					X.Ady->SetBinContent(ix,Dfull);
					X.Ady->SetBinError(ix, (n>=NVALIDMIN) ? sqrt(std::max(0.,(s2-s*s/n)/(n-1.)))/sqrt((double)n) : 0.);
				}
				//---- occupancy proxy per chunk: <n1><n2> from the chunk's hmult
				X.x.assign(nlists,0.);
				for (int ic=0;ic<nlists;ic++){
					TH2D *hm	= (TH2D*)fch[ic]->Get(Form("hmult_%d",ipaty));
					if (hm){ X.x[ic] = hm->GetMean(1)*hm->GetMean(2); delete hm; }
				}
				{ double xs=0; for (double v : X.x) xs += v; xs /= nlists; X.xlo = *std::min_element(X.x.begin(),X.x.end())/xs; X.xhi = *std::max_element(X.x.begin(),X.x.end())/xs; }
				cout<<Form("corral::Finalize -- step 1b pairtype %2d acceptance-corrected fA: near %+.3e +- %.1e | near |dy| %+.3e +- %.1e | away %+.3e +- %.1e ; <n1><n2>/mean over chunks %.3f..%.3f",
					ipaty,X.fA[0],X.efA[0],X.fA[1],X.efA[1],X.fA[2],X.efA[2],X.xlo,X.xhi)<<endl;
				cout<<Form("corral::Finalize -- step 1b pairtype %2d (ds %+d, tested half dphi%s0): f near %+.3e +- %.1e (%d chunks) | near |dy|<%.2g %+.3e +- %.1e | away %+.3e +- %.1e | fM near %+.3e +- %.1e | check sum(C2C-C2)/S %+.3e",
					ipaty,ds,X.half<0?"<":">",X.f[0],X.ef[0],X.nuse[0],dycut,X.f[1],X.ef[1],X.f[2],X.ef[2],X.fM[0],X.efM[0],X.fC)<<endl;
			}
			for (int k=0;k<NK;k++){
				TString nm	= Form("%s_%d",Form(KINDNAME[k],ir2),ipaty);
				//---- the map was built from a per-zvtx slice clone: take title and axis titles from the chunk's own map
				TH1 *t		= (TH1*)fch[0]->Get(nm.Data());
				if (t){
					full.h[k]->SetTitle(t->GetTitle());
					full.h[k]->GetXaxis()->SetTitle(t->GetXaxis()->GetTitle());
					full.h[k]->GetYaxis()->SetTitle(t->GetYaxis()->GetTitle());
					delete t;
				}
				result[nm]	= full.h[k]; full.h[k] = 0;
			}
			full.Delete();
			for (int ic=0;ic<nlists;ic++) sub[ic].Delete();
			for (CFSet& j : joined) j.Delete();		// README_Finalize step 1b will use sub[] here
			for (int ic=0;ic<nlists;ic++) for (int z=0;z<NZ;z++){ delete cS[ic][z]; delete cM[ic][z]; }
			delete tmpl; delete mRef;
		}
		cout<<"corral::Finalize -- pairtype "<<ipaty<<" done (dirty side "<<ds<<")"<<endl;
	}
	//
	//---- compare with the reference, write, draw
	TString OutputFileBase	= (OutputName!="") ? OutputName : TString(Form("corral_%s",RunStringGiven.Data()));
	TString RootFileName	= TString("./root/") + OutputFileBase + ".root";
	TString PdfFileName		= TString("./pdf/")  + OutputFileBase + ".pdf";
	TFile *fout	= new TFile(RootFileName.Data(),"RECREATE");
	gStyle->SetOptStat(0);
	TCanvas *cfin	= new TCanvas("cfin","cfin",1400,1000);
	cfin->Print((PdfFileName+"[").Data());
	//
	//==== FRONT PAGES (2026-10-12): title page (how corral ran, from info/ of the chunks; contents), QA pages of the summed
	//==== chunk histograms with the cuts drawn, vs-segment pages (segCells). FinalizeQA.h.
	FinQA::Info finInfo	= FinQA::ReadChunkInfo(fch);
	std::vector<TH1*> qaHists;
	TTree *segQA	= 0;
	{
		std::vector<TString> pairNames;
		for (int k=0;k<NPairTypes;k++) pairNames.push_back(Form("%s%s",ParticleIDNames[PairTypes_Info[k][0]],PairLeg2Name(k)));
		//---- runs: from the chunks' segCells (all runs, in order), else from lists_summary.txt
		std::vector<int> runsT;
		for (TFile *f : fch){ TTree *t = (TTree*)f->Get("segCells"); if (!t) continue; Int_t r; t->SetBranchStatus("*",0); t->SetBranchStatus("run",1); t->SetBranchAddress("run",&r);
			for (Long64_t e=0;e<t->GetEntries();e++){ t->GetEntry(e); if (std::find(runsT.begin(),runsT.end(),r)==runsT.end()) runsT.push_back(r); } delete t; }
		if (runsT.empty()) for (int r : chunkRun) if (r>=0 && std::find(runsT.begin(),runsT.end(),r)==runsT.end()) runsT.push_back(r);
		//---- events in the physics range: events reaching CalcRm with |zvtx| < fz (hnvtxCR)
		double nevtPhys	= -1.;
		{ TH2 *h = (TH2*)FinQA::Sum(fch,"hnvtxCR"); if (h){ nevtPhys = h->Integral(h->GetXaxis()->FindBin(-valFinZMax+1e-6),h->GetXaxis()->FindBin(valFinZMax-1e-6),0,-1); delete h; } }
		FinQA::TitlePage(cfin,SET,finInfo,RunString,valFinZMax,Form("git %s, built %s",CORRAL_GIT,CORRAL_BUILD_TIME),runsT,nevtPhys,pairNames,fref!=nullptr);
		cfin->Print(PdfFileName.Data());
		FinQA::QAPages(cfin,PdfFileName.Data(),fch,finInfo,valFinZMax,qaHists);
		segQA	= FinQA::SegmentPages(cfin,PdfFileName.Data(),fch);
		cfin->Clear(); cfin->cd();
		for (const auto &m : finInfo.mismatch) cout<<"corral::Finalize -- info/: "<<m<<endl;
	}
	//
	//==== PHYSICS PAGES FIRST (user 2026-09-26), per pairtype: 1 overview (as corral_m's first page, but the
	//==== (dy,dphi) row crossing-corrected), 2 C(Q) (ratio of zvtx sums), 3 crossing page (3x2, as corral_m),
	//==== 4 dC2 = C2C - C2 page. Diagnostic pages follow after the summary.
	{
		TCanvas *cph	= new TCanvas("cph","cph",1200,800);
		//---- V0 mass histograms (global, counts): plain sums over chunks
		std::map<TString,TH1*> v0m;
		for (const char* n : {"hKSmass","hLAmass","hLAmass_clean","hALmass","hALmass_clean"}){
			for (int ic=0;ic<nlists;ic++){
				TH1 *h	= (TH1*)fch[ic]->Get(n);
				if (!h) continue;
				if (!v0m[n]){ v0m[n] = (TH1*)h->Clone(Form("%s_fin",n)); v0m[n]->SetDirectory(0); }
				else v0m[n]->Add(h);
				delete h;
			}
		}
		auto pn	= [&](int ipaty){ return TString(Form("%s%s",ParticleIDNames[PairTypes_Info[ipaty][0]],PairLeg2Name(ipaty))); };
		auto clone2	= [&](const char* nm, const char* tit){
			TH2D *h	= (TH2D*)result[nm];
			if (!h) return (TH2D*)0;
			TH2D *c	= (TH2D*)h->Clone(Form("%s_page",nm)); c->SetDirectory(0); c->SetTitle(tit);
			return c;
		};
		auto zeroline	= [&](){ gPad->Update(); TLine *l0 = new TLine(gPad->GetUxmin(),0.,gPad->GetUxmax(),0.); l0->SetLineColor(kGray+1); l0->SetLineStyle(2); l0->Draw(); };
		auto runlines	= [&](double a, double b){ for (int k=1;k<nlists;k++){ if (chunkRun[k]==chunkRun[k-1]) continue; TLine *lr = new TLine(k-0.5,a,k-0.5,b); lr->SetLineStyle(2); lr->SetLineColor(kGray+1); lr->Draw(); } };
		std::vector<int> runsP;
		for (int ic=0;ic<nlists;ic++) if (std::find(runsP.begin(),runsP.end(),chunkRun[ic])==runsP.end()) runsP.push_back(chunkRun[ic]);
		const int runcolP[6]	= {kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,kOrange+1};
		std::vector<double> slopeX(NPairTypes,0.), eslopeX(NPairTypes,0.);
		//---- gray boxes = systematic errors, under the points (redrawn on top)
		auto sysBoxes	= [&](TH1D* h, double s, double off){
			if (!sysOn || s<=0.) return;
			h->SetTitle(TString(h->GetTitle()).ReplaceAll("#pm subgroup err","#pm subgroup err, gray: syst").Data());
			TH1D *b	= SysCopy(h,s,off); b->SetFillColorAlpha(kGray+1,0.5); b->SetFillStyle(1001); b->SetLineWidth(0); b->SetMarkerSize(0); b->Draw("E2 same"); h->Draw("E1 same");
		};
		for (int ipaty=0;ipaty<NPairTypes;ipaty++){
			Phys &P	= ph[ipaty];
			if (!P.pU[0] || !P.R2yy) continue;
			TString nm	= pn(ipaty);
			int pid1	= PairTypes_Info[ipaty][0], pid2 = PairTypes_Info[ipaty][1];
			//---------------- page 1: overview
			cph->Clear(); cph->Divide(4,3,0.0001,0.0001);
			TH1 *hm1	= result[Form("hmult1_%d",ipaty)], *hm2 = result[Form("hmult2_%d",ipaty)], *hmm = result[Form("hmult_%d",ipaty)];
			cph->cd(1); gPad->SetLogy(1);
			if (hm1){
				TH1 *d	= (TH1*)hm1->Clone(Form("hm1page_%d",ipaty)); d->SetDirectory(0);
				//---- n1 (particle 1, black) and n2 (particle 2, red) per event; for identical particles (pi+pi+) they are the same
				d->SetTitle(Form("%s, n_{1} and n_{2} per event (Finalize, all chunks);n",nm.Data()));
				d->SetLineColor(kBlack); d->SetLineWidth(1); d->SetStats(0);
				TH1 *d2	= hm2 ? (TH1*)hm2->Clone(Form("hm2page_%d",ipaty)) : 0;
				if (d2){ d2->SetDirectory(0); d2->SetLineColor(kRed+1); d2->SetLineWidth(1); d->SetMaximum(2.*std::max(d->GetMaximum(),d2->GetMaximum())); }
				d->Draw("hist"); if (d2) d2->Draw("hist same");
				TLegend *lgm = new TLegend(0.45,0.22,0.88,0.40); lgm->SetBorderSize(0); lgm->SetFillStyle(0); lgm->SetTextSize(0.06);
				lgm->AddEntry(d,Form("n_{1}: %s",ParticleIDNames[pid1]),"l"); if (d2) lgm->AddEntry(d2,Form("n_{2}: %s",ParticleIDNames[pid2]),"l"); lgm->Draw();
				TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.06); tx.SetTextAlign(31);
				tx.DrawLatex(0.88,0.85,Form("N_{evt}=%.0f",hmm?hmm->GetEntries():0.));
				tx.DrawLatex(0.88,0.78,Form("<N_{1}>=%.4g",hm1->GetMean()));
				if (P.hy1) tx.DrawLatex(0.88,0.71,Form("INT #rho_{1}(1)=%.4g",P.hy1->Integral()));
				if (hm2){ tx.SetTextColor(kRed+1); tx.DrawLatex(0.88,0.60,Form("<N_{2}>=%.4g",hm2->GetMean())); }
				if (P.hy2) tx.DrawLatex(0.88,0.53,Form("INT #rho_{1}(2)=%.4g",P.hy2->Integral()));
			}
			cph->cd(2); P.R2yy->SetMarkerStyle(20); P.R2yy->SetMarkerSize(0.5); P.R2yy->Draw("E1");
			cph->cd(3);
			{ TH1D *d = (TH1D*)P.pC[1]->Clone(Form("pC1page_%d",ipaty)); d->SetDirectory(0);
			  d->SetTitle(Form("%s, R_{2C}(d#phi) crossing-corrected (#pm subgroup err);d#phi (deg);R_{2}",nm.Data()));
			  d->SetMarkerStyle(20); d->SetMarkerSize(0.5); d->Draw("E1"); sysBoxes(d,sysR2[ipaty],1.); }
			//---- V0 mass pads (as corral_m: one per distinct V0 species of the pair)
			{
				std::vector<int> v0s;
				for (int pid : {pid1,pid2}){
					if (std::find(v0s.begin(),v0s.end(),pid)!=v0s.end()) continue;
					if (pid==kParticleIDKshort || pid==kParticleIDLambda || pid==kParticleIDAntiLambda) v0s.push_back(pid);
				}
				for (size_t iv=0;iv<v0s.size() && iv<2;iv++){
					cph->cd(iv==0 ? 4 : 8);
					const char* b	= (v0s[iv]==kParticleIDKshort) ? "hKSmass" : (v0s[iv]==kParticleIDLambda) ? "hLAmass" : "hALmass";
					if (v0m[b]) v0m[b]->Draw();
					TString cl	= TString(b)+"_clean";
					if (v0s[iv]!=kParticleIDKshort && v0m[cl]) v0m[cl]->Draw("same");
				}
			}
			//---- row 2: (y1,y2), not crossing-correctable
			{
				TH2D *a	= clone2(Form("hrho2_0_%d",ipaty),    Form("%s, #rho_{2}(y_{1},y_{2});y_{1};y_{2}",nm.Data()));
				TH2D *b	= clone2(Form("hrho1rho1_0_%d",ipaty),Form("%s, #rho_{1}#rho_{1}(y_{1},y_{2}) (mixed);y_{1};y_{2}",nm.Data()));
				TH2D *c	= clone2(Form("hR2_0_%d",ipaty),      Form("%s, R_{2}(y_{1},y_{2});y_{1};y_{2}",nm.Data()));
				cph->cd(5); if (a) a->Draw("surf3");
				cph->cd(6); if (b) b->Draw("surf3");
				cph->cd(7); if (c) c->Draw("lego2");
			}
			//---- row 3: (dy,dphi), crossing-corrected
			{
				TH2D *a	= clone2(Form("hrho2C_1_%d",ipaty),   Form("%s, #rho_{2C}(dy,d#phi) crossing-corrected;dy;d#phi",nm.Data()));
				TH2D *b	= clone2(Form("hrho1rho1_1_%d",ipaty),Form("%s, #rho_{1}#rho_{1}(dy,d#phi) (mixed);dy;d#phi",nm.Data()));
				TH2D *c	= clone2(Form("hR2C_1_%d",ipaty),     Form("%s, R_{2C}(dy,d#phi) crossing-corrected;dy;d#phi",nm.Data()));
				TH2D *e	= clone2(Form("hR2C_1_%d",ipaty),     Form("%s, R_{2C}(dy,d#phi) crossing-corrected;dy;d#phi (deg)",nm.Data()));
				cph->cd(9);  if (a) a->Draw("surf3");
				cph->cd(10); if (b) b->Draw("surf3");
				cph->cd(11); if (c) c->Draw("lego2");
				cph->cd(12); if (e){ gPad->SetRightMargin(0.14); e->Draw("colz"); }
			}
			cph->cd(); cph->Update(); EtaLabelsIf(cph,ipaty); cph->Print(PdfFileName.Data());
			//---------------- page 2: C(Q) (2x2, as corral_m): C(Q) 0-3.0 GeV (5 MeV) with signposts | C(Q) in the
			//---------------- 4 kT bins (10 MeV) | C(Q) 0-0.3 GeV (1 MeV) | Minv near threshold, sibling vs mixed
			if (P.CQ && P.CQ5 && P.CQKT10){
				cph->Clear(); cph->Divide(2,2,0.0001,0.0001);
				auto yrange	= [&](TH1D* h, double qlo, double qhi, double top){
					double ymn=1e30, ymx=-1e30;
					for (int ib=h->FindBin(qlo);ib<=h->FindBin(qhi);ib++){
						if (h->GetBinError(ib)<=0.) continue;
						ymn	= std::min(ymn,h->GetBinContent(ib)); ymx = std::max(ymx,h->GetBinContent(ib));
					}
					if (ymx>ymn){ h->SetMinimum(ymn-0.05*(ymx-ymn)); h->SetMaximum(ymx+top*(ymx-ymn)); }
				};
				cph->cd(1);
				{ TH1D *h = (TH1D*)P.CQ5->Clone(Form("CQ5page_%d",ipaty)); h->SetDirectory(0);
				  yrange(h,0.0201,QPT_QMAX-1e-6,0.25); h->Draw(); sysBoxes(h,sysR2[ipaty],0.); gPad->Update();
				  DrawCQSignposts(pid1,pid2,gPad->GetUymin(),gPad->GetUymax(),h->GetXaxis()->GetXmax()); }
				cph->cd(2);
				{
					const int kcol[4]	= {kBlue,kGreen+2,kOrange+1,kRed};
					TH1D *hk[4]; double ymn=1e30, ymx=-1e30;
					for (int ik=0;ik<4;ik++){
						hk[ik]	= P.CQKT10->ProjectionX(Form("CQKTpage_%d_%d",ipaty,ik),ik+1,ik+1,"e"); hk[ik]->SetDirectory(0);
						hk[ik]->SetLineColor(kcol[ik]); hk[ik]->SetMarkerColor(kcol[ik]);
						for (int ib=hk[ik]->FindBin(0.0201);ib<=hk[ik]->GetNbinsX();ib++){
							if (hk[ik]->GetBinError(ib)<=0.) continue;
							ymn	= std::min(ymn,hk[ik]->GetBinContent(ib)); ymx = std::max(ymx,hk[ik]->GetBinContent(ib));
						}
					}
					hk[0]->SetTitle(Form("%s, C(Q) in k_{T} bins (10 MeV bins, #pm subgroup err);Q_{inv} (GeV)",nm.Data()));
					if (ymx>ymn){ hk[0]->SetMinimum(ymn-0.05*(ymx-ymn)); hk[0]->SetMaximum(ymx+0.05*(ymx-ymn)); }
					hk[0]->Draw("hist");
					for (int ik=1;ik<4;ik++) hk[ik]->Draw("hist same");
					TLegend *lgk	= new TLegend(0.55,0.65,0.89,0.89);
					lgk->SetBorderSize(0); lgk->SetFillStyle(0); lgk->SetTextSize(0.035);
					for (int ik=0;ik<4;ik++){
						double k1	= P.CQKT10->GetYaxis()->GetBinLowEdge(ik+1), k2 = P.CQKT10->GetYaxis()->GetBinUpEdge(ik+1);
						TLegendEntry *le	= lgk->AddEntry(hk[ik],Form("%.2f<k_{T}<%.2f GeV",k1,k2),"l");
						le->SetLineColor(kcol[ik]); le->SetLineWidth(2); le->SetTextColor(kcol[ik]);
					}
					lgk->Draw();
				}
				cph->cd(3);
				{ TH1D *h = (TH1D*)P.CQ->Clone(Form("CQzoompage_%d",ipaty)); h->SetDirectory(0);
				  h->GetXaxis()->SetRangeUser(0.,0.3);
				  h->SetTitle(Form("%s, C(Q) (1 MeV bins, zoom, #pm subgroup err);Q_{inv} (GeV);C(Q)",nm.Data()));
				  yrange(h,0.0201,0.2999,0.05); h->Draw(); }
				cph->cd(4);
				if (P.MinvS && P.MinvM){
					TH1D *ms	= (TH1D*)P.MinvS->Clone(Form("MinvSpage_%d",ipaty)); ms->SetDirectory(0);
					TH1D *mm	= (TH1D*)P.MinvM->Clone(Form("MinvMpage_%d",ipaty)); mm->SetDirectory(0);
					int b1		= ms->GetXaxis()->FindBin(ms->GetXaxis()->GetXmax()-0.150+1e-6), b2 = ms->GetNbinsX();
					double im	= mm->Integral(b1,b2);
					double fmix	= (im>0.) ? ms->Integral(b1,b2)/im : 0.;
					if (fmix>0.) mm->Scale(fmix);
					ms->SetLineColor(kGreen+2); mm->SetLineColor(kBlue);
					ms->SetMinimum(0.); ms->SetMaximum(1.1*std::max(ms->GetMaximum(),mm->GetMaximum()));
					ms->Draw("hist"); mm->Draw("hist same");
					TLegend *lgm	= new TLegend(0.30,0.11,0.89,0.21);
					lgm->SetBorderSize(0); lgm->SetFillColor(kWhite); lgm->SetTextSize(0.030);
					TLegendEntry *l1	= lgm->AddEntry(ms,"sibling (raw counts)","l"); l1->SetLineColor(kGreen+2);
					TLegendEntry *l2	= lgm->AddEntry(mm,Form("mixed #times %.4g (sib/mix, top 150 MeV)",fmix),"l"); l2->SetLineColor(kBlue);
					lgm->Draw();
				}
				cph->cd(); cph->Update(); EtaLabelsIf(cph,ipaty); cph->Print(PdfFileName.Data());
			}
			//---------------- page 2b: ir2=2 (Q_inv, pT_pair), 2x2, the same page as in corral_m (QPTPage.h); frame 1 with subgroup errors
			if (P.QPTsib && P.QPTmix){
				DrawQPTPage(cph,P.QPTsib,P.QPTmix,P.CQvar,pid1,pid2,nm,"#Sigma_{z} sib / #Sigma_{z} mix",Form("fin_%d",ipaty));
				EtaLabelsIf(cph,ipaty); cph->Print(PdfFileName.Data());
			}
			//---------------- page 3: crossing page (3x2), maps from Finalize, projections with subgroup errors
			{
				TH2D *hu	= clone2(Form("hR2_1_%d",ipaty), Form("%s, R_{2}(dy,d#phi) uncorrected;dy;d#phi (deg)",nm.Data()));
				TH2D *hc	= clone2(Form("hR2C_1_%d",ipaty),Form("%s, R_{2}(dy,d#phi) crossing-corrected;dy;d#phi (deg)",nm.Data()));
				TH2D *hmM	= (TH2D*)result[Form("hrho1rho1_1_%d",ipaty)];
				int ds		= xl[ipaty].ds;
				int nx=hu->GetNbinsX(), ny=hu->GetNbinsY(); double lo=hu->GetYaxis()->GetXmin();
				std::vector<int> jmir(ny+1,0); std::vector<double> cwr(ny+1,0.);
				for (int iy=1;iy<=ny;iy++){
					double c	= hu->GetYaxis()->GetBinCenter(iy);
					while (c>= 180.) c -= 360.; while (c< -180.) c += 360.;
					cwr[iy]		= c;
					double cm	= -c; while (cm<lo) cm += 360.; while (cm>=lo+360.) cm -= 360.;
					jmir[iy]	= hu->GetYaxis()->FindFixBin(cm);
				}
				auto okU	= [&](int ix,int iy){ return hmM->GetBinContent(ix,iy)>0.; };
				auto okC	= [&](int ix,int iy){
					if (ds==0) return okU(ix,iy);
					if (fabs(cwr[iy])<90.) return okU(ix, (cwr[iy]*ds>0.) ? jmir[iy] : iy);
					return okU(ix,iy) || okU(ix,jmir[iy]);
				};
				double zmin=1e30, zmax=-1e30;
				for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
					if (okU(ix,iy)){ zmin = std::min(zmin,hu->GetBinContent(ix,iy)); zmax = std::max(zmax,hu->GetBinContent(ix,iy)); }
					if (okC(ix,iy)){ zmin = std::min(zmin,hc->GetBinContent(ix,iy)); zmax = std::max(zmax,hc->GetBinContent(ix,iy)); }
				}
				if (zmin<zmax){ hu->SetMinimum(zmin); hu->SetMaximum(zmax); hc->SetMinimum(zmin); hc->SetMaximum(zmax); }
				std::vector<std::vector<bool>> flag(nx+2,std::vector<bool>(ny+2,false));
				int nflag	= 0;
				if (ds!=0){
					for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
						if (!(fabs(cwr[iy])<90. && cwr[iy]*ds>0.)) continue;
						int jy	= jmir[iy];
						if (!okU(ix,iy) || !okU(ix,jy)) continue;
						double d	= hu->GetBinContent(ix,iy) - hu->GetBinContent(ix,jy);
						double e	= sqrt(pow(hu->GetBinError(ix,iy),2) + pow(hu->GetBinError(ix,jy),2));
						if (e>0. && fabs(d)>3.*e){ flag[ix][iy] = true; ++nflag; }
					}
				}
				cph->Clear(); cph->Divide(3,2,0.0001,0.0001);
				cph->cd(1); gPad->SetRightMargin(0.14); hu->Draw("colz");
				for (int ix=1;ix<=nx;ix++) for (int iy=1;iy<=ny;iy++){
					if (!flag[ix][iy]) continue;
					double x1=hu->GetXaxis()->GetBinLowEdge(ix), x2=hu->GetXaxis()->GetBinUpEdge(ix);
					double y1=hu->GetYaxis()->GetBinLowEdge(iy), y2=hu->GetYaxis()->GetBinUpEdge(iy);
					TLine *ln[4]	= {0,0,0,0};
					if (!flag[ix-1][iy]) ln[0] = new TLine(x1,y1,x1,y2);
					if (!flag[ix+1][iy]) ln[1] = new TLine(x2,y1,x2,y2);
					if (!flag[ix][iy-1]) ln[2] = new TLine(x1,y1,x2,y1);
					if (!flag[ix][iy+1]) ln[3] = new TLine(x1,y2,x2,y2);
					for (int k=0;k<4;k++) if (ln[k]){ ln[k]->SetLineColor(kRed); ln[k]->SetLineWidth(2); ln[k]->Draw(); }
				}
				{ TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.035); tx.SetTextColor(kRed); tx.SetTextAlign(11);
				  tx.DrawLatex(0.02,0.015,Form("red: dirty |R_{2}-mirror|>3#sigma_{sg}, %d bins (d#phi%s0)",nflag,ds>0?">":"<")); }
				cph->cd(4); gPad->SetRightMargin(0.14); hc->Draw("colz");
				TH1D *hyy	= (TH1D*)P.R2yy->Clone(Form("R2yypage_%d",ipaty)); hyy->SetDirectory(0);
				hyy->SetLineColor(kGreen+2); hyy->SetMarkerColor(kGreen+2); hyy->SetMarkerStyle(21); hyy->SetMarkerSize(0.5);
				for (int k=0;k<2;k++){
					TH1D *hs[4]	= {P.pU[k],P.pC[k],P.nU[k],P.nC[k]};
					const int col[4]	= {kBlack,kRed,kBlue,kMagenta};
					const int mst[4]	= {20,24,20,24};
					for (int j=0;j<4;j++){ hs[j]->SetLineColor(col[j]); hs[j]->SetMarkerColor(col[j]); hs[j]->SetMarkerStyle(mst[j]); hs[j]->SetMarkerSize(0.5); }
					for (int iw=0;iw<2;iw++){
						cph->cd(2+3*k+iw);
						TH1D *ha	= (iw==0) ? P.pU[k] : P.nU[k];
						TH1D *hb	= (iw==0) ? P.pC[k] : P.nC[k];
						bool doyy	= (iw==0 && k==0);
						double pmin	= std::min(ha->GetMinimum(), hb->GetMinimum());
						double pmax	= std::max(ha->GetMaximum(), hb->GetMaximum());
						if (doyy){ pmin = std::min(pmin,hyy->GetMinimum()); pmax = std::max(pmax,hyy->GetMaximum()); }
						TH1D *hf	= (TH1D*)ha->Clone(Form("%s_frame",ha->GetName())); hf->SetDirectory(0);
						hf->SetMinimum(pmin-0.1*(pmax-pmin)); hf->SetMaximum(pmax+0.30*(pmax-pmin));
						hf->Draw("E1");
						if (k==1){ TLine *l0 = new TLine(0.,hf->GetMinimum(),0.,hf->GetMaximum()); l0->SetLineColor(kGray); l0->Draw(); hf->Draw("E1 same"); }
						hb->Draw("E1 same");
						if (doyy) hyy->Draw("E1 same");
						TLegend *lgc	= new TLegend(0.25,doyy?0.74:0.78,0.75,0.89);
						lgc->SetBorderSize(1); lgc->SetFillStyle(0); lgc->SetTextSize(0.04);
						lgc->AddEntry(ha,"No Corr","lp");
						lgc->AddEntry(hb,"Cross Corr","lp");
						if (doyy) lgc->AddEntry(hyy,"from R_{2}(y_{1},y_{2}), No Corr","lp");
						lgc->Draw();
					}
				}
				cph->cd(); cph->Update(); EtaLabelsIf(cph,ipaty); cph->Print(PdfFileName.Data());
			}
			//---------------- page 4: dC2 = C2C - C2
			{
				XLoss &X	= xl[ipaty];
				cph->Clear(); cph->Divide(3,2,0.0001,0.0001);
				cph->cd(1); gPad->SetRightMargin(0.14);
				P.dC2->Draw("colz");
				if (X.ds==0){ TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.05); tx.DrawLatex(0.15,0.5,"no crossing correction (dirty side 0): C_{2C} = C_{2}"); }
				cph->cd(2); P.dC2dphi->SetMarkerStyle(20); P.dC2dphi->SetMarkerSize(0.5); P.dC2dphi->Draw("E0"); zeroline();	// E0: the clean side is identically 0 (content and error) and must show
				{	// thin gray verticals at dphi = 0 and 90 deg: the clean side between them is identically 0
					gPad->Update();
					for (double xl : {0.,90.}){ TLine *lv = new TLine(xl,gPad->GetUymin(),xl,gPad->GetUymax()); lv->SetLineColor(kGray); lv->SetLineWidth(1); lv->Draw(); }
					P.dC2dphi->Draw("E0 same");
				}
				cph->cd(3); P.dC2dy->SetMarkerStyle(20);   P.dC2dy->SetMarkerSize(0.5);   P.dC2dy->Draw("E0");   zeroline();
				//---- per chunk: fraction of pairs added vs chunk index, and vs occupancy
				double ymn=1e30, ymx=-1e30;
				TGraphErrors *gi	= new TGraphErrors(); gi->SetName(Form("gdC2chunk_%d",ipaty));
				for (int ic=0;ic<nlists;ic++){
					gi->SetPoint(gi->GetN(),ic,P.fracc[ic]); gi->SetPointError(gi->GetN()-1,0.,P.efracc[ic]);
					ymn	= std::min(ymn,P.fracc[ic]-P.efracc[ic]); ymx = std::max(ymx,P.fracc[ic]+P.efracc[ic]);
				}
				if (!(ymx>ymn)){ ymn=-1e-3; ymx=1e-3; }
				{ double dd=ymx-ymn; ymn -= 0.1*dd; ymx += 0.3*dd; }
				double chi2=0, ndf=0, slc=0, eslc=0, slx=0, eslx=0;
				cph->cd(4);
				gPad->DrawFrame(-1.,ymn,nlists,ymx,Form("%s, pairs added / #Sigma#rho_{2}(S), per chunk;chunk index (time order);fraction added",nm.Data()));
				runlines(ymn,ymx);
				{ TBox *bx = new TBox(-1.,P.frac-P.efrac,nlists,P.frac+P.efrac); bx->SetFillColorAlpha(kGray,0.5); bx->SetLineWidth(0); bx->Draw(); }
				gi->SetMarkerStyle(20); gi->SetMarkerSize(0.6);
				if (X.ds!=0 && gi->GetN()>2){
					TFitResultPtr r0	= gi->Fit("pol0","QNS"); if (r0.Get() && r0->IsValid()){ chi2 = r0->Chi2(); ndf = r0->Ndf(); }
					TFitResultPtr r1	= gi->Fit("pol1","QNS"); if (r1.Get() && r1->IsValid()){ slc = r1->Parameter(1); eslc = r1->ParError(1); }
				}
				gi->Draw("P");
				extraW.push_back(gi);
				cph->cd(5);
				{
					double xs=0; for (double v : X.x) xs += v; double xm = (nlists>0 && xs>0.) ? xs/nlists : 1.;
					double xmn=1e30, xmx=-1e30;
					TGraphErrors *ga	= new TGraphErrors(); ga->SetName(Form("gdC2occ_%d",ipaty));
					std::vector<TGraphErrors*> gr(runsP.size(),(TGraphErrors*)0);
					for (int ic=0;ic<nlists;ic++){
						double xx	= X.x[ic]/xm;
						ga->SetPoint(ga->GetN(),xx,P.fracc[ic]); ga->SetPointError(ga->GetN()-1,0.,P.efracc[ic]);
						int ir	= std::find(runsP.begin(),runsP.end(),chunkRun[ic]) - runsP.begin();
						if (!gr[ir]){ gr[ir] = new TGraphErrors(); gr[ir]->SetMarkerStyle(20); gr[ir]->SetMarkerSize(0.7); gr[ir]->SetMarkerColor(runcolP[ir%6]); gr[ir]->SetLineColor(runcolP[ir%6]); }
						gr[ir]->SetPoint(gr[ir]->GetN(),xx,P.fracc[ic]); gr[ir]->SetPointError(gr[ir]->GetN()-1,0.,P.efracc[ic]);
						xmn	= std::min(xmn,xx); xmx = std::max(xmx,xx);
					}
					if (xmx>xmn){ double dx=xmx-xmn; xmn -= 0.05*dx; xmx += 0.05*dx; } else { xmn -= 0.05; xmx += 0.05; }
					gPad->DrawFrame(xmn,ymn,xmx,ymx,Form("%s, fraction added per chunk vs occupancy;#LTn_{1}#GT#LTn_{2}#GT / mean;fraction added",nm.Data()));
					if (X.ds!=0 && ga->GetN()>2){
						TF1 *fl	= new TF1(Form("fdC2occ_%d",ipaty),"pol1",xmn,xmx);
						TFitResultPtr r	= ga->Fit(fl,"QNS");
						if (r.Get() && r->IsValid()){ slx = r->Parameter(1); eslx = r->ParError(1); }
						fl->SetLineColor(kGray+2); fl->SetLineWidth(1); fl->Draw("same");
					}
					TLegend *lg	= new TLegend(0.14,0.78,0.89,0.89);
					lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035); lg->SetNColumns(2);
					for (size_t ir=0;ir<runsP.size();ir++) if (gr[ir]){ gr[ir]->Draw("P"); lg->AddEntry(gr[ir],Form("run %d",runsP[ir]),"p"); }
					lg->Draw();
					extraW.push_back(ga);
				}
				slopeX[ipaty] = slx; eslopeX[ipaty] = eslx;
				cph->cd(6);
				{
					TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.05); tx.SetTextAlign(11);
					double y	= 0.88;
					tx.DrawLatex(0.06,y,Form("%s, #DeltaC_{2} = C_{2C} - C_{2}, full statistics",nm.Data())); y -= 0.09;
					tx.DrawLatex(0.06,y,Form("integral: %+.4e #pm %.1e pairs/event",P.I,P.eI)); y -= 0.08;
					tx.DrawLatex(0.06,y,Form("#times N_{evt} = %.4g pairs added",P.I*(hmm?hmm->GetEntries():0.))); y -= 0.08;
					tx.DrawLatex(0.06,y,Form("#Sigma#rho_{2}(S) = %.4e pairs/event",P.Sfull)); y -= 0.08;
					tx.DrawLatex(0.06,y,Form("fraction added: %+.3e #pm %.1e",P.frac,P.efrac)); y -= 0.08;
					if (X.ds!=0){
						tx.DrawLatex(0.06,y,Form("const fit over chunks: #chi^{2}/ndf = %.1f/%.0f",chi2,ndf)); y -= 0.08;
						tx.DrawLatex(0.06,y,Form("slope vs chunk: %+.2e #pm %.1e per chunk",slc,eslc)); y -= 0.08;
						tx.DrawLatex(0.06,y,Form("slope vs occupancy: %+.2e #pm %.1e",slx,eslx)); y -= 0.08;
					} else {
						tx.DrawLatex(0.06,y,"not pt-ordered (neutral leg): not corrected"); y -= 0.08;
					}
					tx.SetTextSize(0.035);
					tx.DrawLatex(0.06,0.06,Form("errors: subgroup (%d chunks); per-chunk bars: propagated (approximate)",nlists));
				}
				//cph->cd(); cph->Update(); cph->Print(PdfFileName.Data());	// page 4 (dC2) not printed (2026-10-10, not needed); still drawn, the fit line below stays in the log
				cout<<Form("corral::Finalize -- dC2 fits pairtype %2d %-18s: const chi2/ndf %.1f/%.0f, slope vs chunk %+.2e +- %.1e, slope vs occupancy %+.2e +- %.1e; projection fill-ins %.2e",
					ipaty,nm.Data(),chi2,ndf,slc,eslc,slx,eslx,fillT[ipaty]>0?(double)fillN[ipaty]/fillT[ipaty]:0.)<<endl;
			}
		}
		//---------------- dC2 summary page: fraction of pairs added per pairtype; per-chunk overlay for the pions
		{
			cph->Clear(); cph->Divide(2,1,0.0001,0.0001);
			cph->cd(1); gPad->SetBottomMargin(0.18);
			TH1D *hf	= new TH1D("hFin_dC2frac","fraction of pairs added by the crossing correction (full stats #pm subgroup err);;#Sigma#DeltaC_{2} / #Sigma#rho_{2}(S)",NPairTypes,-0.5,NPairTypes-0.5);
			hf->SetDirectory(0);
			for (int ipaty=0;ipaty<NPairTypes;ipaty++){ hf->SetBinContent(ipaty+1,ph[ipaty].frac); hf->SetBinError(ipaty+1,ph[ipaty].efrac); hf->GetXaxis()->SetBinLabel(ipaty+1,pn(ipaty).Data()); }
			hf->SetMarkerStyle(20); hf->SetMarkerSize(0.9); hf->GetXaxis()->SetLabelSize(0.04);
			hf->Draw("E1 X0"); zeroline();
			extraW.push_back(hf);
			cph->cd(2);
			double a=1e30, b=-1e30;
			for (int ipaty=0;ipaty<4;ipaty++) for (int ic=0;ic<nlists && ic<(int)ph[ipaty].fracc.size();ic++){ a = std::min(a,ph[ipaty].fracc[ic]-ph[ipaty].efracc[ic]); b = std::max(b,ph[ipaty].fracc[ic]+ph[ipaty].efracc[ic]); }
			if (!(b>a)){ a=-1e-3; b=1e-3; }
			{ double dd=b-a; a -= 0.05*dd; b += 0.35*dd; }
			gPad->DrawFrame(-1.,a,nlists,b,"fraction of pairs added per chunk, pions;chunk index (time order);fraction added");
			runlines(a,b);
			TLegend *lg	= new TLegend(0.14,0.78,0.89,0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035); lg->SetNColumns(4);
			const int pc[4]	= {kBlack,kRed+1,kBlue+1,kGreen+2};
			for (int ipaty=0;ipaty<4;ipaty++){
				if (ph[ipaty].fracc.empty()) continue;
				TGraphErrors *g	= new TGraphErrors();
				for (int ic=0;ic<nlists;ic++){ g->SetPoint(g->GetN(),ic+0.15*ipaty,ph[ipaty].fracc[ic]); g->SetPointError(g->GetN()-1,0.,ph[ipaty].efracc[ic]); }
				g->SetMarkerStyle(20); g->SetMarkerSize(0.5); g->SetMarkerColor(pc[ipaty]); g->SetLineColor(pc[ipaty]); g->Draw("P");
				lg->AddEntry(g,pn(ipaty).Data(),"p");
			}
			lg->Draw();
			cph->cd(); cph->Update(); cph->Print(PdfFileName.Data());
		}
		cfin->cd();
	}
	//==== DIAGNOSTIC PAGES from here on
	for (int ih=0;ih<(fref?NFINALIZEHISTS:0);ih++){
		TString base	= TString(FinalizeHists[ih]);
		int kd=-1,ir;
		bool isCF	= ParseCF(base,kd,ir);
		for (int ipage=0;ipage<(isCF?2:1);ipage++){		// page 0: vs reference; page 1 (CF): Finalize error / reference error
			cfin->Clear(); cfin->Divide(4,4,0.0001,0.0001);
			for (int ipaty=0;ipaty<NPairTypes;ipaty++){
				TString name	= Form("%s_%d",base.Data(),ipaty);
				TH1 *hf		= result[name];
				TH1 *href	= (TH1*)fref->Get(name.Data());
				if (!hf || !href){ if (ipage==0) cout<<"corral::Finalize -- "<<name<<" missing (result or reference), skipped"<<endl; continue; }
				cfin->cd(1+ipaty);
				if (ipage==1){
					//---- subgroup error / reference (single-job, per-run-style) error, bins where both are >0
					TH2D *hr	= (TH2D*)hf->Clone(Form("%s_errratio",name.Data())); hr->SetDirectory(0); hr->Reset();
					std::vector<double> rr;
					for (int ib=0;ib<hf->GetNcells();ib++){
						if (hf->IsBinUnderflow(ib) || hf->IsBinOverflow(ib)) continue;	// u/o keep the chain's per-run errors
						double ef=hf->GetBinError(ib), er=href->GetBinError(ib);
						if (ef>0. && er>0.){ hr->SetBinContent(ib,ef/er); rr.push_back(ef/er); }
					}
					cout<<Form("corral::Finalize -- %-17s subgroup err / ref err: median %.3f (%d bins)",name.Data(),Median(rr),(int)rr.size())<<endl;
					hr->SetTitle(Form("%s: #sigma_{Finalize}/#sigma_{ref} (median %.2f)",name.Data(),Median(rr)));
					hr->SetMinimum(0.); hr->SetMaximum(3.);
					hr->Draw("colz");
					continue;
				}
				//---- relative difference (in-range bins with ref!=0) and pull vs the reference error (bins with both errors>0)
				double sd=0,sd2=0,dmax=0,sp=0,sp2=0; int nb=0,np=0;
				for (int ib=0;ib<hf->GetNcells();ib++){
					if (hf->IsBinUnderflow(ib) || hf->IsBinOverflow(ib)) continue;
					double a=hf->GetBinContent(ib), r=href->GetBinContent(ib);
					if (r!=0.){ double d=(a-r)/fabs(r); sd+=d; sd2+=d*d; dmax=std::max(dmax,fabs(d)); ++nb; }
					double er=href->GetBinError(ib);
					if (er>0. && hf->GetBinError(ib)>0.){ double p=(a-r)/er; sp+=p; sp2+=p*p; ++np; }
				}
				double mrel	= nb?sd/nb:0., rrel = nb?sqrt(std::max(0.,sd2/nb-mrel*mrel)):0.;
				double mp	= np?sp/np:0., rp = np?sqrt(std::max(0.,sp2/np-mp*mp)):0.;
				cout<<Form("corral::Finalize -- %-17s %s  rel diff mean %+.2e rms %.2e max %.2e (%d bins)   pull vs ref err: mean %+.3f rms %.3f (%d bins)",
					name.Data(), isCF?"[CF] ":"[sum]", mrel,rrel,dmax,nb, mp,rp,np)<<endl;
				if (hf->GetDimension()==1){
					href->SetLineColor(kBlack); hf->SetLineColor(kRed);
					href->Draw("hist"); hf->Draw("hist same");
				} else {
					TH2D *hp	= (TH2D*)hf->Clone(Form("%s_pull",name.Data())); hp->SetDirectory(0); hp->Reset();
					for (int ib=0;ib<hf->GetNcells();ib++){
						double er=href->GetBinError(ib);
						if (er>0.) hp->SetBinContent(ib,(hf->GetBinContent(ib)-href->GetBinContent(ib))/er);
					}
					hp->SetTitle(Form("%s: (Finalize - ref)/#sigma_{ref}",name.Data()));
					hp->SetMinimum(-5.); hp->SetMaximum(5.);
					hp->Draw("colz");
				}
			}
			cfin->Print(PdfFileName.Data());
		}
	}
	//---- step 1b pages. Per pairtype (2x2): A = C2(mirror)-C2 map | D(dy) over the near tested half |
	//---- f per chunk vs chunk index (run boundaries dashed; near half black, |dy| window blue; full-stats
	//---- value +- subgroup error as a band) | f per chunk vs <n1><n2>/mean, colored by run, linear fit.
	//---- Per-chunk error bars: propagated per-run C2 errors (approximate); pol0 chi2 says whether the
	//---- chunk-to-chunk variation exceeds them.
	auto pname	= [&](int ipaty){ return TString(Form("%s%s",ParticleIDNames[PairTypes_Info[ipaty][0]],PairLeg2Name(ipaty))); };
	std::vector<int> runs;
	for (int ic=0;ic<nlists;ic++) if (std::find(runs.begin(),runs.end(),chunkRun[ic])==runs.end()) runs.push_back(chunkRun[ic]);
	const int runcol[6]	= {kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,kOrange+1};
	for (int ipaty=0;ipaty<NPairTypes;ipaty++){
		XLoss &X	= xl[ipaty];
		if (!X.have) continue;
		cfin->Clear(); cfin->Divide(2,2,0.0001,0.0001);
		//---- pad 1: A map
		cfin->cd(1); gPad->SetRightMargin(0.14);
		double amax	= 0.;
		for (int ib=0;ib<X.A->GetNcells();ib++) amax = std::max(amax,fabs(X.A->GetBinContent(ib)));
		X.A->SetTitle(Form("%s, C_{2}(dy,-d#phi) - C_{2}(dy,d#phi) (full stats);dy;d#phi (deg)",pname(ipaty).Data()));
		if (amax>0.){ X.A->SetMinimum(-amax); X.A->SetMaximum(amax); }
		X.A->Draw("colz");
		//---- pad 2: D(dy)
		cfin->cd(2);
		X.Ady->SetTitle(Form("%s, D(dy) = #Sigma_{near, d#phi%s0}[C_{2}(mirror)-C_{2}], #pm subgroup err;dy;pairs per event",pname(ipaty).Data(),X.half<0?"<":">"));
		X.Ady->SetMarkerStyle(20); X.Ady->SetMarkerSize(0.6);
		X.Ady->Draw("E1");
		gPad->Update();
		{ TLine *l0 = new TLine(gPad->GetUxmin(),0.,gPad->GetUxmax(),0.); l0->SetLineColor(kGray+1); l0->SetLineStyle(2); l0->Draw(); }
		//---- pad 3: f vs chunk index
		cfin->cd(3);
		TGraphErrors *gc[2];
		double ymn=1e30, ymx=-1e30;
		for (int w=0;w<2;w++){
			gc[w]	= new TGraphErrors();
			gc[w]->SetName(Form("gXlossChunk_w%d_%d",w,ipaty));
			for (int ic=0;ic<nlists;ic++){
				if (!X.usec[w][ic]) continue;
				int ip	= gc[w]->GetN();
				gc[w]->SetPoint(ip, ic, X.fAc[w][ic]); gc[w]->SetPointError(ip, 0., X.efc[w][ic]);
				ymn	= std::min(ymn, X.fAc[w][ic]-X.efc[w][ic]); ymx = std::max(ymx, X.fAc[w][ic]+X.efc[w][ic]);
			}
			gc[w]->SetMarkerStyle(20); gc[w]->SetMarkerSize(0.6);
			gc[w]->SetMarkerColor(w==0?kBlack:kBlue); gc[w]->SetLineColor(w==0?kBlack:kBlue);
			extraW.push_back(gc[w]);
		}
		if (gc[0]->GetN()>1){
			gc[0]->Fit("pol0","Q");
			TF1 *f0	= gc[0]->GetFunction("pol0");
			if (f0){ f0->SetLineColor(kGray+2); f0->SetLineWidth(1); X.chi2c = f0->GetChisquare(); X.ndfc = f0->GetNDF(); }
			TFitResultPtr r1	= gc[0]->Fit("pol1","QNS");	// N: not stored, pol0 stays the drawn function
			if (r1.Get() && r1->IsValid()){ X.slopec = r1->Parameter(1); X.eslopec = r1->ParError(1); }
		}
		if (ymx>ymn){ double dd=ymx-ymn; ymn -= 0.1*dd; ymx += 0.35*dd; }
		TH1F *fr3	= gPad->DrawFrame(-1., ymn, nlists, ymx, Form("%s, f_{A} (acceptance-corrected mirror deficit / #Sigma#rho_{2}(S)_{mirror}) per chunk;chunk index (time order);f_{A}",pname(ipaty).Data()));
		(void)fr3;
		for (int k=1;k<nlists;k++){
			if (chunkRun[k]==chunkRun[k-1]) continue;
			TLine *lr	= new TLine(k-0.5,ymn,k-0.5,ymx); lr->SetLineStyle(2); lr->SetLineColor(kGray+1); lr->Draw();
		}
		{	// full-stats value +- subgroup error, near half
			TBox *bx	= new TBox(-1., X.fA[0]-X.efA[0], nlists, X.fA[0]+X.efA[0]);
			bx->SetFillColorAlpha(kGray,0.5); bx->SetLineWidth(0); bx->Draw();
			TLine *lz	= new TLine(-1.,0.,nlists,0.); lz->SetLineColor(kGray+1); lz->Draw();
		}
		gc[0]->Draw("P"); gc[1]->Draw("P");
		{
			TLegend *lg	= new TLegend(0.14,0.72,0.89,0.89);
			lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
			lg->AddEntry(gc[0],Form("near half: full %+.2e #pm %.1e, #chi^{2}/ndf(const) %.1f/%.0f, slope %+.1e #pm %.1e /chunk",X.fA[0],X.efA[0],X.chi2c,X.ndfc,X.slopec,X.eslopec),"p");
			lg->AddEntry(gc[1],Form("near |dy|<%.2g: full %+.2e #pm %.1e",X.dycut,X.fA[1],X.efA[1]),"p");
			lg->Draw();
		}
		//---- pad 4: f vs <n1><n2>/mean, by run
		cfin->cd(4);
		{
			double xs=0; int nxs=0;
			for (int ic=0;ic<nlists;ic++) if (X.usec[0][ic]){ xs += X.x[ic]; ++nxs; }
			double xm	= (nxs>0) ? xs/nxs : 1.;
			TGraphErrors *ga	= new TGraphErrors(); ga->SetName(Form("gXlossOcc_%d",ipaty));
			std::vector<TGraphErrors*> gr(runs.size(),(TGraphErrors*)0);
			double xmn=1e30, xmx=-1e30;
			for (int ic=0;ic<nlists;ic++){
				if (!X.usec[0][ic] || xm<=0.) continue;
				double xx	= X.x[ic]/xm;
				ga->SetPoint(ga->GetN(), xx, X.fAc[0][ic]); ga->SetPointError(ga->GetN()-1, 0., X.efc[0][ic]);
				int ir	= std::find(runs.begin(),runs.end(),chunkRun[ic]) - runs.begin();
				if (!gr[ir]){ gr[ir] = new TGraphErrors(); gr[ir]->SetMarkerStyle(20); gr[ir]->SetMarkerSize(0.7); gr[ir]->SetMarkerColor(runcol[ir%6]); gr[ir]->SetLineColor(runcol[ir%6]); }
				gr[ir]->SetPoint(gr[ir]->GetN(), xx, X.fAc[0][ic]); gr[ir]->SetPointError(gr[ir]->GetN()-1, 0., X.efc[0][ic]);
				xmn	= std::min(xmn,xx); xmx = std::max(xmx,xx);
			}
			extraW.push_back(ga);
			if (ga->GetN()>1){
				TFitResultPtr r	= ga->Fit("pol1","QNS");
				if (r.Get() && r->IsValid()){ X.slopex = r->Parameter(1); X.eslopex = r->ParError(1); }
			}
			if (xmx>xmn){ double dx=xmx-xmn; xmn -= 0.05*dx; xmx += 0.05*dx; } else { xmn -= 0.05; xmx += 0.05; }
			gPad->DrawFrame(xmn, ymn, xmx, ymx, Form("%s, f_{A} per chunk vs occupancy (near half);#LTn_{1}#GT#LTn_{2}#GT / mean;f_{A}",pname(ipaty).Data()));
			TLine *lz	= new TLine(xmn,0.,xmx,0.); lz->SetLineColor(kGray+1); lz->Draw();
			if (ga->GetN()>1 && X.eslopex>0.){
				TF1 *fl	= new TF1(Form("fXlossOcc_%d",ipaty),"pol1",xmn,xmx);
				TFitResultPtr r	= ga->Fit(fl,"QNS");
				fl->SetLineColor(kGray+2); fl->SetLineWidth(1); fl->Draw("same");
				(void)r;
			}
			TLegend *lg	= new TLegend(0.14,0.72,0.89,0.89);
			lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033); lg->SetNColumns(2);
			for (size_t ir=0;ir<runs.size();ir++) if (gr[ir]){ gr[ir]->Draw("P"); lg->AddEntry(gr[ir],Form("run %d",runs[ir]),"p"); }
			lg->AddEntry((TObject*)0,Form("slope df/d(x/#bar{x}) %+.2e #pm %.1e",X.slopex,X.eslopex),"");
			lg->Draw();
		}
		EtaLabelsIf(cfin,ipaty); cfin->Print(PdfFileName.Data());
		extraW.push_back(X.A); extraW.push_back(X.Ady);
	}
	//---- step 1b summary pages: (1) full-stats f per pairtype, 3 windows + the rho2(M) asymmetry;
	//---- (2) f per chunk vs chunk index, overlaid per pairtype group, and the occupancy slope per pairtype
	{
		cfin->Clear(); cfin->Divide(1,1);
		cfin->cd(1); gPad->SetBottomMargin(0.18);
		const int NSM	= 5;
		TH1D *hs[NSM];
		const char* lab[NSM]	= {"f_{A}, near half","f_{A}, near |dy| window","f_{A}, away half (null)","f (C_{2}, not acc.-corrected), near half","f_{M} = same with #rho_{2}(M), near half"};
		const int col[NSM]	= {kBlack,kBlue,kGreen+2,kGray+1,kOrange+1};
		double ymn=1e30, ymx=-1e30;
		for (int k=0;k<NSM;k++){
			hs[k]	= new TH1D(Form("hXlossSummary_%d",k),"",NPairTypes,-0.5,NPairTypes-0.5); hs[k]->SetDirectory(0);
			for (int ipaty=0;ipaty<NPairTypes;ipaty++){
				XLoss &X	= xl[ipaty];
				if (!X.have) continue;
				double v	= (k<3) ? X.fA[k] : (k==3) ? X.f[0]  : X.fM[0];
				double e	= (k<3) ? X.efA[k] : (k==3) ? X.ef[0] : X.efM[0];
				hs[k]->SetBinContent(ipaty+1,v); hs[k]->SetBinError(ipaty+1,e);
				hs[k]->GetXaxis()->SetBinLabel(ipaty+1,pname(ipaty).Data());
				ymn	= std::min(ymn,v-e); ymx = std::max(ymx,v+e);
			}
			hs[k]->SetMarkerStyle(20+k); hs[k]->SetMarkerSize(0.9); hs[k]->SetMarkerColor(col[k]); hs[k]->SetLineColor(col[k]);
			extraW.push_back(hs[k]);
		}
		double dd	= ymx-ymn; if (dd<=0.) dd = 1.;
		hs[0]->SetMinimum(ymn-0.1*dd); hs[0]->SetMaximum(ymx+0.3*dd);
		hs[0]->SetTitle(Form("mirror deficit / #Sigma#rho_{2}(S)_{mirror}, tested half d#phi%s0, full stats #pm subgroup error;;fraction",xl[0].half<0?"<":">"));
		hs[0]->GetXaxis()->SetLabelSize(0.035);
		hs[0]->Draw("E1 X0");
		for (int k=1;k<NSM;k++) hs[k]->Draw("E1 X0 same");
		gPad->Update();
		{ TLine *l0 = new TLine(gPad->GetUxmin(),0.,gPad->GetUxmax(),0.); l0->SetLineColor(kGray+1); l0->SetLineStyle(2); l0->Draw(); }
		TLegend *lg	= new TLegend(0.55,0.70,0.89,0.89);
		lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.028);
		for (int k=0;k<NSM;k++) lg->AddEntry(hs[k],lab[k],"p");
		lg->Draw();
		cfin->Print(PdfFileName.Data());
		//
		cfin->Clear(); cfin->Divide(2,2,0.0001,0.0001);
		const char* grp[3]	= {"pions (0-3)","V0-V0 (4-9)","V0-#pi (10-15)"};
		const int glo[3]	= {0,4,10}, ghi[3] = {3,9,15};
		const int pcol[6]	= {kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,kOrange+1};
		for (int g=0;g<3;g++){
			cfin->cd(1+g);
			double a=1e30, b=-1e30;
			for (int ipaty=glo[g];ipaty<=ghi[g];ipaty++){ XLoss &X = xl[ipaty]; if (!X.have) continue;
				for (int ic=0;ic<nlists;ic++) if (X.usec[0][ic]){ a = std::min(a,X.fAc[0][ic]-X.efc[0][ic]); b = std::max(b,X.fAc[0][ic]+X.efc[0][ic]); } }
			if (!(b>a)){ a=-1; b=1; }
			double d2	= b-a; a -= 0.05*d2; b += 0.35*d2;
			gPad->DrawFrame(-1.,a,nlists,b,Form("f_{A} per chunk (near half), %s;chunk index (time order);f_{A}",grp[g]));
			for (int k=1;k<nlists;k++){ if (chunkRun[k]==chunkRun[k-1]) continue; TLine *lr = new TLine(k-0.5,a,k-0.5,b); lr->SetLineStyle(2); lr->SetLineColor(kGray+1); lr->Draw(); }
			TLine *lz	= new TLine(-1.,0.,nlists,0.); lz->SetLineColor(kGray+1); lz->Draw();
			TLegend *lgg	= new TLegend(0.14,0.74,0.89,0.89);
			lgg->SetBorderSize(0); lgg->SetFillStyle(0); lgg->SetTextSize(0.035); lgg->SetNColumns(3);
			for (int ipaty=glo[g];ipaty<=ghi[g];ipaty++){
				XLoss &X	= xl[ipaty]; if (!X.have) continue;
				TGraphErrors *gg	= new TGraphErrors();
				for (int ic=0;ic<nlists;ic++) if (X.usec[0][ic]){ gg->SetPoint(gg->GetN(), ic+0.12*(ipaty-glo[g]), X.fAc[0][ic]); gg->SetPointError(gg->GetN()-1,0.,X.efc[0][ic]); }
				int c	= pcol[(ipaty-glo[g])%6];
				gg->SetMarkerStyle(20); gg->SetMarkerSize(0.5); gg->SetMarkerColor(c); gg->SetLineColor(c);
				gg->Draw("P");
				lgg->AddEntry(gg,pname(ipaty).Data(),"p");
			}
			lgg->Draw();
		}
		cfin->cd(4); gPad->SetBottomMargin(0.18);
		TH1D *hsl	= new TH1D("hXlossSlopeOcc","",NPairTypes,-0.5,NPairTypes-0.5); hsl->SetDirectory(0);
		for (int ipaty=0;ipaty<NPairTypes;ipaty++){
			XLoss &X	= xl[ipaty]; if (!X.have) continue;
			hsl->SetBinContent(ipaty+1,X.slopex); hsl->SetBinError(ipaty+1,X.eslopex);
			hsl->GetXaxis()->SetBinLabel(ipaty+1,pname(ipaty).Data());
		}
		hsl->SetTitle("occupancy slope df_{A}/d(#LTn_{1}#GT#LTn_{2}#GT/mean) per pairtype (near half, per-chunk errors);;slope");
		hsl->SetMarkerStyle(20); hsl->SetMarkerSize(0.8);
		hsl->Draw("E1 X0");
		gPad->Update();
		{ TLine *l0 = new TLine(gPad->GetUxmin(),0.,gPad->GetUxmax(),0.); l0->SetLineColor(kGray+1); l0->SetLineStyle(2); l0->Draw(); }
		extraW.push_back(hsl);
		cfin->Print(PdfFileName.Data());
		for (int ipaty=0;ipaty<NPairTypes;ipaty++){
			XLoss &X	= xl[ipaty]; if (!X.have) continue;
			cout<<Form("corral::Finalize -- step 1b fits pairtype %2d %-18s: const chi2/ndf %.1f/%.0f; slope vs chunk %+.2e +- %.1e; slope vs occupancy %+.2e +- %.1e",
				ipaty,pname(ipaty).Data(),X.chi2c,X.ndfc,X.slopec,X.eslopec,X.slopex,X.eslopex)<<endl;
		}
	}
	//---- N_valid pages (4x4 pairtypes each): one per map name without the pairtype suffix
	{
		std::vector<TString> bases;
		for (TH1* h : extra){ TString b = h->GetName(); b.Remove(b.Last('_')); if (std::find(bases.begin(),bases.end(),b)==bases.end()) bases.push_back(b); }
		for (const TString& b : bases){
			cfin->Clear(); cfin->Divide(4,4,0.0001,0.0001);
			for (TH1* h : extra){
				TString nm	= h->GetName();
				TString bb	= nm; bb.Remove(bb.Last('_'));
				if (bb!=b) continue;
				int ipaty	= TString(nm(nm.Last('_')+1,nm.Length())).Atoi();
				cfin->cd(1+ipaty);
				h->SetMinimum(0.); h->SetMaximum(nlists);
				h->Draw("colz");
			}
			cfin->Print(PdfFileName.Data());
		}
	}
	cfin->Print((PdfFileName+"]").Data());
	fout->cd();
	//---- the full-stats results under their corral names (hmult_k, hC2_1_k, hR2C_1_k, ...; CF maps with subgroup
	//---- errors), always -- not only when a single-job reference exists (user 2026-09-30)
	//---- top level = the physics set per pairtype, corral names (user 2026-09-30); everything else, incl. all hFin_*, in work/
	auto isPhys	= [](const TString& n){
		if (n.Last('_')<0) return false;
		TString t	= n; t.Remove(t.Last('_'));
		return (t=="hmult" || t=="hC2C_1" || t=="hR2C_1");
	};
	//---- top-level copies of the projections and C(Q) under corral-style names (hFin_* originals stay in work/)
	auto physCopy	= [](const TString& n) -> TString {
		static const char* MAP[][2]	= { {"hFin_C2dy_C","hC2Cdy_1"}, {"hFin_C2dphi_C","hC2Cdphi_1"},
										{"hFin_R2dy_C","hR2Cdy_1"}, {"hFin_R2dphi_C","hR2Cdphi_1"},
										{"hFin_CQ","hCQ"}, {"hFin_CQ5","hCQ5"}, {"hFin_CQ20","hCQ20"}, {"hFin_CQ20n","hCQ20n"},
										{"hFin_CQvar","hCQvar"}, {"hFin_CQvarPT","hCQvarPT"} };
		if (n.Last('_')<0) return TString("");
		TString t	= n, k = n(n.Last('_')+1,n.Length()); t.Remove(t.Last('_'));
		for (auto &m : MAP) if (t==m[0]) return TString(m[1])+"_"+k;
		return "";
	};
	TDirectory *dwork	= fout->mkdir("work");
	//---- work/chunkStats (2026-10-11, comparison/from_laptop_20261011_chunkStats_spec.md + the f2 request): one entry per
	//---- chunk, from the chunk's hmult_z<zz>_<k> (events reaching CalcRm, n = 0 included) for every pair type k. Index
	//---- [s]: 0 = |zvtx| < 8 cm (whole zvtx slices), 1 = all slices. Per pair type: 1+r2 = <n1 n2>/(<n1><n2>) (distinct)
	//---- or <n(n-1)>/<n>^2 (identical), its error (delta method from the chunk's own hmult), f2 = <n1 n2> - <n1><n2> or
	//---- <n(n-1)> - <n>^2 (pairs per event), <n1>, <n2>, P0 of each. Per particle ID: <n>, P0, P(n) (|zvtx| < 8, n >= NPN-1
	//---- in the last bin). Totals: N = sum of n over pi+-, K+-, p, pbar ("id", 21 hmults), over pi+- ("pi"), over h+- ("h");
	//---- R2tot = (<N(N-1)> - <N>^2)/<N>^2 (each species in its own y window: Species_yu). Occupancy: <nvtx> (raw vertices
	//---- in the TF) of the events reaching CalcRm (hnvtxCR; -1 in chunks made before 2026-10-11). Pair type names in
	//---- the tree's UserInfo (TObjString "k name"). Whole-sample totals with subgroup errors: log + work/R2tot_* parameters.
	//---- C2int, C2Cint, dC2Cint [pair type]: integrals of the chunk's zvtx-averaged C2(dy,dphi) over the valid bins, of C2C and of
	//---- dC2C = C2C - C2 over the bins valid in both (pairs per event; dC2C = pairs added by the crossing correction); -999 = no map.
	{
		const int NP	= NPairTypes, NPN = 20;
		TH1 *hn0c	= (TH1*)fch[0]->Get("hnevtz_0");
		const int NZc	= hn0c ? hn0c->GetNbinsX() : 0;
		if (NZc<=0){ cout<<"corral::Finalize -- chunkStats: hnevtz_0 missing, no chunkStats"<<endl; }
		struct Mom { double N=0, A=0, B=0, C=0, AA=0, BB=0, CC=0, AB=0, AC=0, BC=0, P01=0, P02=0, Pn1[20]={0}, Pn2[20]={0}; };
		auto addMom	= [&](Mom &m, TH2 *h, bool ident){
			const TArrayD *arr	= dynamic_cast<TArrayD*>(h);		// hmult is a TH2D: scan its cells directly (mostly empty)
			const int nxc		= h->GetNbinsX()+2;
			for (int ib=0;ib<arr->GetSize();ib++){
				const double w	= arr->At(ib); if (w==0.) continue;
				const int i = ib%nxc, j = ib/nxc;
				if (i<1 || i>h->GetNbinsX() || j<1 || j>h->GetNbinsY()) continue;
				const double b	= h->GetXaxis()->GetBinCenter(i), c = h->GetYaxis()->GetBinCenter(j);
				const double a	= ident ? b*(b-1.) : b*c;
				m.N += w; m.A += w*a; m.B += w*b; m.C += w*c;
				m.AA += w*a*a; m.BB += w*b*b; m.CC += w*c*c; m.AB += w*a*b; m.AC += w*a*c; m.BC += w*b*c;
				if (b<0.5) m.P01 += w;
				if (c<0.5) m.P02 += w;
				m.Pn1[std::min(NPN-1,(int)lround(b))] += w; m.Pn2[std::min(NPN-1,(int)lround(c))] += w;
			}
		};
		//---- 1+r2 and its delta-method error: F = <A>/(<B><C>), gradient (1/BC, -A/B^2C, -A/BC^2), covariance of the means / N
		auto opr	= [](const Mom &m, double &e){
			e = 0.; if (m.N<2. || m.B<=0. || m.C<=0.) return -1.;
			const double a = m.A/m.N, b = m.B/m.N, c = m.C/m.N, F = a/(b*c);
			const double g[3] = {1./(b*c), -a/(b*b*c), -a/(b*c*c)};
			const double S[3][3] = {{m.AA/m.N-a*a, m.AB/m.N-a*b, m.AC/m.N-a*c},
									{m.AB/m.N-a*b, m.BB/m.N-b*b, m.BC/m.N-b*c},
									{m.AC/m.N-a*c, m.BC/m.N-b*c, m.CC/m.N-c*c}};
			double v = 0.; for (int i=0;i<3;i++) for (int j=0;j<3;j++) v += g[i]*S[i][j]*g[j];
			e = sqrt(std::max(0.,v)/m.N); return F;
		};
		//---- per particle ID: the pair type whose hmult gives its own n (first match, either side); per particle pair:
		//---- the pair type with that pair (either order) -- found by ID, so the pair-type order does not matter
		std::vector<int> kOf(NPARTICLENAMES,-1), sideOf(NPARTICLENAMES,0);
		for (int ip=0;ip<NPARTICLENAMES;ip++) for (int k=0;k<NP && kOf[ip]<0;k++){
			if (PairTypes_Info[k][0]==ip){ kOf[ip] = k; sideOf[ip] = 0; } else if (PairTypes_Info[k][1]==ip){ kOf[ip] = k; sideOf[ip] = 1; }
		}
		auto kPair	= [&](int a, int b){ for (int k=0;k<NP;k++) if ((PairTypes_Info[k][0]==a && PairTypes_Info[k][1]==b) || (PairTypes_Info[k][0]==b && PairTypes_Info[k][1]==a)) return k; return -1; };
		const std::vector<int> setId	= {kParticleIDPionPlus,kParticleIDPionMinus,kParticleIDKaonPlus,kParticleIDKaonMinus,kParticleIDProton,kParticleIDAntiProton};
		const std::vector<int> setPi	= {kParticleIDPionPlus,kParticleIDPionMinus};
		const std::vector<int> setH		= {kParticleIDhPlus,kParticleIDhMinus};
		//---- tree branches
		Int_t	b_run, b_chunk;
		Double_t	b_nevt[2], b_occ[2];
		std::vector<Double_t> b_opr(2*NP), b_eopr(2*NP), b_f2(2*NP), b_n1(2*NP), b_n2(2*NP), b_P01(2*NP), b_P02(2*NP);
		std::vector<Double_t> b_nm(2*NPARTICLENAMES), b_P0(2*NPARTICLENAMES), b_Pn(NPARTICLENAMES*NPN);
		Double_t	b_Ntot[3][2], b_f2tot[3][2], b_R2tot[3][2];		// [id, pi, h][s]
		std::vector<Double_t> b_C2int(NP), b_C2Cint(NP), b_dC2Cint(NP);	// (dy,dphi) maps, zvtx-averaged; -999 = no map
		dwork->cd();
		TTree *tcs	= new TTree("chunkStats","per-chunk multiplicity moments (README.md, Finalize: work/chunkStats)");
		if (NZc>0){
			tcs->Branch("run",&b_run,"run/I");
			tcs->Branch("chunk",&b_chunk,"chunk/I");
			tcs->Branch("nevt",b_nevt,"nevt[2]/D");
			tcs->Branch("occ",b_occ,"occ[2]/D");
			tcs->Branch("opr",b_opr.data(),Form("opr[2][%d]/D",NP));
			tcs->Branch("eopr",b_eopr.data(),Form("eopr[2][%d]/D",NP));
			tcs->Branch("f2",b_f2.data(),Form("f2[2][%d]/D",NP));
			tcs->Branch("n1",b_n1.data(),Form("n1[2][%d]/D",NP));
			tcs->Branch("n2",b_n2.data(),Form("n2[2][%d]/D",NP));
			tcs->Branch("P0_1",b_P01.data(),Form("P0_1[2][%d]/D",NP));
			tcs->Branch("P0_2",b_P02.data(),Form("P0_2[2][%d]/D",NP));
			tcs->Branch("nmean",b_nm.data(),Form("nmean[2][%d]/D",NPARTICLENAMES));
			tcs->Branch("P0",b_P0.data(),Form("P0[2][%d]/D",NPARTICLENAMES));
			tcs->Branch("Pn",b_Pn.data(),Form("Pn[%d][%d]/D",NPARTICLENAMES,NPN));
			tcs->Branch("Ntot",b_Ntot,"Ntot[3][2]/D");
			tcs->Branch("f2tot",b_f2tot,"f2tot[3][2]/D");
			tcs->Branch("R2tot",b_R2tot,"R2tot[3][2]/D");
			tcs->Branch("C2int",b_C2int.data(),Form("C2int[%d]/D",NP));
			tcs->Branch("C2Cint",b_C2Cint.data(),Form("C2Cint[%d]/D",NP));
			tcs->Branch("dC2Cint",b_dC2Cint.data(),Form("dC2Cint[%d]/D",NP));
			for (int k=0;k<NP;k++) tcs->GetUserInfo()->Add(new TObjString(Form("%d %s%s",k,ParticleIDNames[PairTypes_Info[k][0]],PairLeg2Name(k))));
			for (int ip=0;ip<NPARTICLENAMES;ip++) tcs->GetUserInfo()->Add(new TObjString(Form("particle %d %s",ip,ParticleIDNames[ip])));
		}
		std::vector<double> sumR2tot[3][2];		// per chunk, for the subgroup errors
		std::vector<Mom> msum(2*NP);			// whole sample
		int nocc	= 0;
		for (int ic=0;ic<nlists && NZc>0;ic++){
			std::vector<Mom> m(2*NP);
			for (int k=0;k<NP;k++){
				const bool ident	= (PairTypes_Info[k][0]==PairTypes_Info[k][1]);
				for (int z=0;z<NZc;z++){
					TH2 *h	= (TH2*)fch[ic]->Get(Form("hmult_z%02d_%d",z,k));
					if (!h){ cout<<"corral::Finalize -- chunkStats: hmult_z"<<z<<"_"<<k<<" missing in chunk "<<ic<<", exit"<<endl; exit(1); }
					const double zlo = -16.+32.*z/NZc, zhi = -16.+32.*(z+1)/NZc;
					if (zlo>=-8.-1e-9 && zhi<=8.+1e-9) addMom(m[k],h,ident);
					addMom(m[NP+k],h,ident);
					delete h;
				}
			}
			b_run	= chunkRun[ic]; b_chunk = ic;
			for (int k=0;k<NP;k++){ const Phys &P = ph[k]; const bool ok = (int)P.Ic.size()==nlists;
				b_C2int[k] = ok ? P.C2c[ic] : -999.; b_C2Cint[k] = ok ? P.C2Cc[ic] : -999.; b_dC2Cint[k] = ok ? P.Ic[ic] : -999.; }
			for (int s=0;s<2;s++) b_nevt[s] = m[s*NP].N;
			TH2 *hv	= (TH2*)fch[ic]->Get("hnvtxCR");
			if (hv){
				for (int s=0;s<2;s++){ TH1 *p = hv->ProjectionY(Form("hnvtxCR_p%d",s), s==0 ? hv->GetXaxis()->FindBin(-7.99) : 0, s==0 ? hv->GetXaxis()->FindBin(7.99) : -1); b_occ[s] = p->GetMean(); delete p; }
				++nocc; delete hv;
			} else { b_occ[0] = b_occ[1] = -1.; }
			for (int s=0;s<2;s++) for (int k=0;k<NP;k++){
				const Mom &q	= m[s*NP+k];
				double e; b_opr[s*NP+k] = opr(q,e); b_eopr[s*NP+k] = e;
				const double n1 = q.N>0 ? q.B/q.N : 0., n2 = q.N>0 ? q.C/q.N : 0.;
				b_f2[s*NP+k]	= q.N>0 ? q.A/q.N - n1*n2 : 0.;
				b_n1[s*NP+k] = n1; b_n2[s*NP+k] = n2;
				b_P01[s*NP+k] = q.N>0 ? q.P01/q.N : 0.; b_P02[s*NP+k] = q.N>0 ? q.P02/q.N : 0.;
				Mom &t = msum[s*NP+k]; t.N += q.N; t.A += q.A; t.B += q.B; t.C += q.C;
			}
			for (int ip=0;ip<NPARTICLENAMES;ip++){
				for (int s=0;s<2;s++){
					b_nm[s*NPARTICLENAMES+ip] = -1.; b_P0[s*NPARTICLENAMES+ip] = -1.;
					if (kOf[ip]<0) continue;
					const Mom &q = m[s*NP+kOf[ip]]; if (q.N<=0.) continue;
					b_nm[s*NPARTICLENAMES+ip]	= (sideOf[ip]==0 ? q.B : q.C)/q.N;
					b_P0[s*NPARTICLENAMES+ip]	= (sideOf[ip]==0 ? q.P01 : q.P02)/q.N;
				}
				for (int n=0;n<NPN;n++){ b_Pn[ip*NPN+n] = -1.; if (kOf[ip]<0) continue; const Mom &q = m[kOf[ip]]; if (q.N>0.) b_Pn[ip*NPN+n] = (sideOf[ip]==0 ? q.Pn1[n] : q.Pn2[n])/q.N; }
			}
			//---- totals: <N> = sum <n_a>, <N(N-1)> = sum_a <n_a(n_a-1)> + 2 sum_{a<b} <n_a n_b>
			const std::vector<int>* sets[3]	= {&setId,&setPi,&setH};
			for (int is=0;is<3;is++) for (int s=0;s<2;s++){
				const std::vector<int> &S = *sets[is];
				double Nm = 0., NN = 0.; bool ok = true;
				for (size_t i=0;i<S.size() && ok;i++){
					const int ka = kPair(S[i],S[i]); if (ka<0 || m[s*NP+ka].N<=0.){ ok = false; break; }
					Nm += m[s*NP+ka].B/m[s*NP+ka].N; NN += m[s*NP+ka].A/m[s*NP+ka].N;
					for (size_t j=i+1;j<S.size();j++){ const int kb = kPair(S[i],S[j]); if (kb<0){ ok = false; break; } NN += 2.*m[s*NP+kb].A/m[s*NP+kb].N; }
				}
				b_Ntot[is][s] = ok ? Nm : -1.; b_f2tot[is][s] = ok ? NN - Nm*Nm : -1.; b_R2tot[is][s] = (ok && Nm>0.) ? (NN - Nm*Nm)/(Nm*Nm) : -1.;
				if (ok && Nm>0.) sumR2tot[is][s].push_back(b_R2tot[is][s]);
			}
			tcs->Fill();
		}
		if (NZc>0){
			cout<<"corral::Finalize -- chunkStats: "<<tcs->GetEntries()<<" chunks, occupancy (hnvtxCR) in "<<nocc<<" of them; written to work/chunkStats"<<endl;
			//---- whole-sample totals: mean over chunks with the subgroup error (chunk-to-chunk scatter / sqrt(n))
			const char* SETNAME[3] = {"id","pi","h"};
			for (int is=0;is<3;is++) for (int s=0;s<2;s++){
				const std::vector<double> &v = sumR2tot[is][s]; if (v.size()<2) continue;
				double a = 0., a2 = 0.; for (double x : v){ a += x; a2 += x*x; } const double n = v.size(), mu = a/n;
				const double err = sqrt(std::max(0.,(a2-a*a/n)/(n-1.)))/sqrt(n);
				cout<<Form("corral::Finalize -- chunkStats: R2tot(%s, %s) = %.4f +- %.4f (subgroup, %d chunks)",SETNAME[is],s==0?"|zvtx|<8":"all zvtx",mu,err,(int)n)<<endl;
				extraW.push_back(new TParameter<double>(Form("R2tot_%s_%s",SETNAME[is],s==0?"z8":"zall"),mu));
				extraW.push_back(new TParameter<double>(Form("eR2tot_%s_%s",SETNAME[is],s==0?"z8":"zall"),err));
			}
			for (int k=0;k<NP;k++){
				const Mom &t = msum[k]; if (t.N<=0. || t.B<=0. || t.C<=0.) continue;
				cout<<Form("corral::Finalize -- chunkStats: pairtype %2d %s%s |zvtx|<8: 1+r2 (hmult) = %.4f, f2 = %.4f pairs/event, <n1> %.3f <n2> %.3f",
					k,ParticleIDNames[PairTypes_Info[k][0]],PairLeg2Name(k),(t.A/t.N)/((t.B/t.N)*(t.C/t.N)),t.A/t.N-(t.B/t.N)*(t.C/t.N),t.B/t.N,t.C/t.N)<<endl;
			}
		}
		if (NZc>0) tcs->Write(); else delete tcs;
	}
	//---- info/ (README.md): the chunks' record (first chunk's texts, counters summed over the chunks) + this Finalize
	{
		TDirectory *di	= fout->mkdir("info","how this output was made (README.md, info/)"); di->cd();
		TNamed("runstring",finInfo.runstring.Data()).Write();
		TNamed("settings",finInfo.settings.Data()).Write();
		TNamed("code",finInfo.code.Data()).Write();
		TNamed("segveto",finInfo.segveto.Data()).Write();
		TNamed("list",finInfo.listdir.Data()).Write();
		TString mm; for (auto &m : finInfo.mismatch) mm += m+"\n";
		TNamed("chunks",Form("%d chunks of %s, %d with info/%s%s",finInfo.nchunks,SET.Data(),finInfo.nwith,mm!="" ? "; " : "; all agree",mm.Data())).Write();
		TNamed("finalize",Form("run string %s, physics |zvtx| < %.0f cm, git %s (commit date %s), built %s",RunString.Data(),valFinZMax,CORRAL_GIT,CORRAL_GIT_DATE,CORRAL_BUILD_TIME)).Write();
		for (auto &c : finInfo.counts) TParameter<double>(("count_"+c.first).Data(),c.second).Write();
		for (auto &c : finInfo.cuts) TParameter<double>(("cut_"+c.first).Data(),c.second).Write();
		TDirectory *dq	= dwork->mkdir("qa","QA histograms summed over the chunks (the QA pages)"); dq->cd();
		for (TH1 *h : qaHists) h->Write(TString(h->GetName()).ReplaceAll("_fin","").Data());
		if (segQA){ dwork->cd(); segQA->Write(); }
	}
	for (auto &r : result) if (r.second){ r.second->SetLineColor(kBlack); (isPhys(r.first) ? (TDirectory*)fout : dwork)->cd(); r.second->Write(r.first.Data()); }
	dwork->cd();
	for (TH1* h : extra) h->Write();
	for (TObject* o : extraW){
		dwork->cd(); o->Write();
		TString nc	= physCopy(o->GetName());
		if (nc!=""){ fout->cd(); o->Write(nc.Data()); }
	}
	//---- hX_sys for every result hX at the top level: same values, systematic errors (see systematics.txt above)
	if (corrOn){ dwork->cd(); TNamed("rateLiveCorrection",corrText.Data()).Write(); }
	if (sysOn){
		auto writeSys	= [&](const TH1* h, const TString& name, std::function<double(int)> err){		// err(i) = systematic error of cell i
			TH1 *b	= (TH1*)h->Clone((name+"_sys").Data()); b->SetDirectory(0);
			b->SetTitle(TString(h->GetTitle()).ReplaceAll("#pm subgroup err","systematic errors").Data());
			for (int i=0;i<b->GetNcells();i++) b->SetBinError(i, (h->GetBinError(i)>0. || h->GetBinContent(i)!=0.) ? err(i) : 0.);
			fout->cd(); b->Write((name+"_sys").Data()); delete b;
		};
		std::map<TString,TH1*> w; for (TObject* o : extraW) if (TH1 *h = dynamic_cast<TH1*>(o)) w[o->GetName()] = h;
		for (int k=0;k<NPairTypes;k++){
			const double s = sysR2[k], sc = sysCQ[k];
			TH1 *r2 = result[Form("hR2C_1_%d",k)], *c2 = result[Form("hC2C_1_%d",k)], *sib = result[Form("hrho2C_1_%d",k)];
			if (r2) writeSys(r2,Form("hR2C_1_%d",k),[&](int i){ return s*fabs(1.+r2->GetBinContent(i)); });
			if (c2 && sib && r2) writeSys(c2,Form("hC2C_1_%d",k),[&](int i){ return s*fabs(sib->GetBinContent(i)); });
			for (const char* d : {"dy","dphi"}){
				TH1 *h	= w[Form("hFin_R2%s_C_%d",d,k)];
				if (h) writeSys(h,Form("hR2C%s_1_%d",d,k),[&](int i){ return s*fabs(1.+h->GetBinContent(i)); });
				TH1 *hc	= w[Form("hFin_C2%s_C_%d",d,k)], *hs = ph[k].qS[d[1]=='y' ? 0 : 1];
				if (hc && hs) writeSys(hc,Form("hC2C%s_1_%d",d,k),[&](int i){ return s*fabs(hs->GetBinContent(i)); });
			}
			for (const char* q : {"hCQ","hCQ5","hCQ20","hCQ20n","hCQvar","hCQvarPT"}){
				TH1 *h	= w[Form("hFin_%s_%d",q+1,k)];
				const double sq = (TString(q)=="hCQ20n") ? sc : s;
				if (h) writeSys(h,Form("%s_%d",q,k),[&](int i){ return sq*fabs(h->GetBinContent(i)); });
			}
			dwork->cd(); TParameter<double>(Form("sysR2_%d",k),s).Write(); TParameter<double>(Form("sysCQn_%d",k),sc).Write();
		}
		cout<<"corral::Finalize -- hX_sys written for "<<NPairTypes<<" pair types"<<endl;
	}
	fout->cd();
	fout->Close();
	cout<<"corral::Finalize -- wrote "<<RootFileName<<" and "<<PdfFileName<<endl;
	cout<<"done."<<endl;
}
