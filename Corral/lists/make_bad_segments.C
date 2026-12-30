//---- make_bad_segments.C -- the segment mask for corral "segveto" (README.md, README_ana573.md), from the segCells trees of a
//---- production's chunk files (the acceptance pass, run WITHOUT segveto).
//----   root -l -b -q 'make_bad_segments.C+("ana573_795xx,ana573_8156x,ana573_8158x")'   (from lists/; reads ../root/<set>/chunks/)
//---- Writes the ONE file of the production, lists/<production>/bad_segments.txt (<production> = the leading "anaNNN" of the
//---- first set's name, e.g. ana578A_Raw -> lists/ana578/; corral segveto reads it from there, 2026-10-26). Give ALL Raw sets
//---- of the production (e.g. "ana578A_Raw,ana578B_Raw"): every run gets its own band, the file covers every run. One
//---- "run segment" line per LOW segment; "# band" header lines give each run's band and threshold (SegCellsView draws them).
//---- Rule (user 2026-10-12; the live fraction is computed in src/SegLive.h, shared with Finalize):
//----   x_c = TPC hits in cell c per accepted track in the segment; r_c = 90th percentile of x_c over all segments; cells with
//----   r_c < 0.1 x the median r_c are never live and left out. A cell is dead in a segment if x_c < 0.5 r_c.
//----   live fraction = 1 - (sum of r_c over dead cells) / (sum of r_c over all cells): all, South (side 0), North (side 1).
//----   Per run and view, band = mode of the per-segment live fraction (0.001 bins) +- BANDW, sigma = rms inside the band.
//----   A segment is LOW if, in any view, live < mode - max(LOWMIN, LOWNS sigma).
//----   Also LOW (2026-12-30): raw vertices per TF (segCells nvtx/nevt) more than max(vtxdrop, VTXNS sigma) below the local level = the VTXQ quantile
//----   over +-VTXW neighboring segments of the run. MVTX staves dropping out lose 15-25% of the vertices and lower r2 by up to
//----   0.08, but hardly move the TPC live fraction. Noise per segment ~1.1% pp, 2-2.4% O+O. vtxdrop = 0 switches this test off.
//----   Also LOW (2026-12-30, second vertices/TF test): among the segments that pass the tests above, the mean of VTXN neighboring segments is more than
//----   max(vtxdrop10, VTXNS sigma/sqrt(VTXN)) below the local level = the median over +-VTXW of them. Finds stretches of 30-300 segments that lose 2-5% of
//----   the vertices and 0.5-1% in 1+r2, invisible in one segment (noise 1.1%) and in the live fraction. vtxdrop10 = 0 switches it off.
//----   Steps (2026-12-30): stepfile = lines "run segment" (default lists/<production>/tpc_steps.txt, if it exists): from that segment on, a part of the TPC stays
//----   off and the detector is steady at a lower live fraction. The run is judged in two pieces, each with its own mode, sigma and vertex level,
//----   so the second piece is kept. "# band2" header lines = the second pieces.
//---- Cells: per FEE (branch "fee", tpcsector*26 + feeMap) or the older generic grid (branch "hits", 48 per sector-side).
#include "../src/SegLive.h"	// the live-fraction rule (shared with Finalize's vs-segment page)
#include <TH1D.h>
#include <TObjString.h>
#include <TPRegexp.h>
#include <TObjArray.h>
#include <TSystem.h>
#include <cmath>
#include <set>
#include <map>
#include <vector>
#include <algorithm>
#include <TFile.h>
#include <TTree.h>

//---- write = false: print the per-run counts only, write no bad_segments.txt (a check)
//---- lowmin = LOWMIN, the smallest drop below the mode that counts as low (0.005 = ana573; a nearly fully live TPC, as
//----   ana578, has sigma ~0.001, so LOWMIN alone sets the threshold: 0.005 = two dead FEEs on one side)
void make_bad_segments(const char* setlist = "ana573_795xx,ana573_8156x,ana573_8158x", bool write = true, double lowmin = 0.005, double vtxdrop = 0.05, const char* outfile = "", double vtxdrop10 = 0.02, const char* stepfile = ""){
	const int VTXW = 500; const double VTXQ = 0.70, VTXNS = 5.; const int VTXN = 10;
	const double BANDW = 0.02, LOWMIN = lowmin, LOWNS = 4.;
	TString ldir	= gSystem->DirName(gSystem->UnixPathName(__FILE__));	// lists/
	TObjArray *ts	= TString(setlist).Tokenize(",");
	const int NS	= ts->GetEntries();
	std::vector<TString> setName, files;
	for (int s=0;s<NS;s++){
		TString sn = ((TObjString*)ts->At(s))->GetName(); setName.push_back(sn);
		for (int c=0;c<1000;c++){ TString p = ldir+"/../root/"+sn+Form("/chunks/corral_%02d.root",c); if (gSystem->AccessPathName(p)) break; files.push_back(p); }
	}
	if (files.empty()){ printf("no chunk files\n"); return; }
	SegLiveResult SL	= SegLiveFractions(files);
	const bool feeMode	= SL.feeMode;
	auto &live			= SL.live;
	printf("%zu chunk files, cells %s\n",files.size(),feeMode ? "per FEE" : "generic grid");
	printf("%zu segments, %d never-live cells\n",live.size(),SL.nNever);
	TString prod = setName[0]; { TObjArray* ms = TPRegexp("^(ana[0-9]+(pp|oo|auau)?(_tpconly)?)").MatchS(prod); if (ms->GetEntriesFast()>1) prod = ((TObjString*)ms->At(1))->GetString(); delete ms; }	// data source: ana585, ana585oo, ana585pp_tpconly ... (2026-12-10)
	std::map<int,int> step; { TString sf = stepfile[0] ? TString(stepfile) : ldir+"/"+prod+"/tpc_steps.txt"; FILE *fs = fopen(sf.Data(),"r"); char ln[500]; int a,b; while (fs && fgets(ln,500,fs)) if (ln[0]!='#' && sscanf(ln,"%d %d",&a,&b)==2){ step[a] = b; printf("run %d: second piece from segment %d (%s)\n",a,b,sf.Data()); } if (fs) fclose(fs); }
	auto piece = [&](int run,int seg){ auto it = step.find(run); return 10*run+(it!=step.end() && seg>=it->second ? 1 : 0); };	// key of all per-run maps below
	//---- raw vertices per TF per segment, and the segments below their local level
	std::map<std::pair<int,int>,std::pair<double,double>> vs;	// (run, segment) -> sum nvtx, events
	std::map<int,std::set<int>> vtxLow; std::map<int,double> vtxCut, vtxSig; std::map<int,std::vector<std::pair<int,double>>> vr;
	if (vtxdrop>0 || vtxdrop10>0){
		for (auto &p : files){
			TFile *f = TFile::Open(p); TTree *t = f ? (TTree*)f->Get("segCells") : 0;
			if (!t || !t->GetBranch("nvtx")){ printf("no segCells nvtx in %s: no vertex test for it\n",p.Data()); if (f) f->Close(); continue; }
			Int_t run, seg, nevt; Float_t nvtx; t->SetBranchStatus("*",0);
			for (const char* b : {"run","segment","nevt","nvtx"}) t->SetBranchStatus(b,1);
			t->SetBranchAddress("run",&run); t->SetBranchAddress("segment",&seg); t->SetBranchAddress("nevt",&nevt); t->SetBranchAddress("nvtx",&nvtx);
			for (Long64_t e=0;e<t->GetEntries();e++){ t->GetEntry(e); if (nevt>0){ auto &v = vs[{run,seg}]; v.first += nvtx; v.second += nevt; } }
			f->Close();
		}
		for (auto &p : vs) vr[piece(p.first.first,p.first.second)].push_back({p.first.second,p.second.first/p.second.second});
		for (auto &R : vr){
			auto &v = R.second; const int n = v.size(); std::vector<double> w;
			//---- noise of one segment, from neighbor differences (median, so steps and episodes do not count)
			std::vector<double> d, a; for (int i=0;i<n;i++){ a.push_back(v[i].second); if (i) d.push_back(fabs(v[i].second-v[i-1].second)); }
			double sig = 0; if (d.size()>10){ std::nth_element(d.begin(),d.begin()+d.size()/2,d.end()); std::nth_element(a.begin(),a.begin()+a.size()/2,a.end()); sig = d[d.size()/2]/0.6745/sqrt(2.)/a[a.size()/2]; }
			const double cut = std::max(vtxdrop,VTXNS*sig); vtxCut[R.first] = cut; vtxSig[R.first] = sig;
			if (vtxdrop<=0) continue;
			for (int i=0;i<n;i++){
				w.clear(); for (int j=std::max(0,i-VTXW);j<std::min(n,i+VTXW+1);j++) w.push_back(v[j].second);
				const int k = std::min((int)w.size()-1,(int)(VTXQ*w.size())); std::nth_element(w.begin(),w.begin()+k,w.end());
				if (v[i].second < (1.-cut)*w[k]) vtxLow[R.first].insert(v[i].first);
			}
		}
	}
	//---- band per run and view, LOW segments
	std::map<int,std::vector<std::pair<int,std::array<float,3>>>> byRun;
	for (auto &p : live) byRun[piece(p.first.first,p.first.second)].push_back({p.first.second,p.second});
	std::vector<TString> header; std::vector<std::pair<int,int>> low; int nvAll = 0, nmAll = 0;
	for (auto &R : byRun){
		std::array<double,3> thr;
		for (int a=0;a<3;a++){
			TH1D hb("hb","",1000,0.0,1.0); for (auto &s : R.second) hb.Fill(std::min(0.99999,(double)s.second[a]));	// full range (was 0.6-1: ana578B North ~0.556 fell below it)
			double mode = hb.GetBinCenter(hb.GetMaximumBin()), s1 = 0, s2 = 0; int n = 0;
			for (auto &s : R.second){ double v = s.second[a]; if (fabs(v-mode)<BANDW){ s1 += v; s2 += v*v; n++; } }
			double sig = n>1 ? sqrt(std::max(0.,s2/n-pow(s1/n,2))) : 0.;
			thr[a] = mode - std::max(LOWMIN,LOWNS*sig);
			header.push_back(Form("# band%s run %d view %s mode %.4f sigma %.4f thr %.4f",R.first%10?"2":"",R.first/10,a==0?"all":a==1?"S":"N",mode,sig,thr[a]));
		}
		int nl = 0, nv = 0, nm = 0;
		std::set<int> lowSeg, lowMean; for (auto &s : R.second){ bool l = false; for (int a=0;a<3;a++) if (s.second[a]<thr[a]) l = true; if (!l && vtxLow[R.first].count(s.first)){ l = true; nv++; } if (l) lowSeg.insert(s.first); }
		//---- second vertices/TF test: mean of VTXN neighbors among the segments still good
		const double cut10 = std::max(vtxdrop10,VTXNS*vtxSig[R.first]/sqrt((double)VTXN));
		if (vtxdrop10>0){
			std::vector<std::pair<int,double>> g; for (auto &v : vr[R.first]) if (!lowSeg.count(v.first)) g.push_back(v);
			const int n = g.size(); std::vector<double> w;
			for (int i=0;i<n && n>=5*VTXN;i++){
				const int a = std::min(std::max(0,i-VTXN/2),n-VTXN); double m = 0; for (int j=a;j<a+VTXN;j++) m += g[j].second/VTXN;
				w.clear(); for (int j=std::max(0,i-VTXW);j<std::min(n,i+VTXW+1);j++) w.push_back(g[j].second);
				std::nth_element(w.begin(),w.begin()+w.size()/2,w.end());
				if (m < (1.-cut10)*w[w.size()/2]) lowMean.insert(g[i].first);
			}
		}
		for (auto &s : R.second) if (lowSeg.count(s.first) || lowMean.count(s.first)){ low.push_back({R.first/10,s.first}); nl++; if (!lowSeg.count(s.first)) nm++; }
		printf("run %d%s: %d of %zu segments low (%.1f%%), %d of them by vertices/TF only (cut -%.1f%%), %d by the mean of %d neighbors only (cut -%.1f%%)\n",R.first/10,R.first%10?" second piece":"",nl,R.second.size(),100.*nl/R.second.size(),nv,100*vtxCut[R.first],nm,VTXN,100*cut10); nvAll += nv; nmAll += nm;
	}
	//---- write
	printf("%zu of %zu segments low, %d of them by vertices/TF only, %d by the mean of %d neighbors only\n",low.size(),live.size(),nvAll,nmAll,VTXN);
	if (!write){ printf("write = false: no bad_segments.txt written\n"); return; }
	for (auto &d : std::vector<TString>{prod}){
		gSystem->mkdir(ldir+"/"+d,true);
		TString fn = outfile[0] ? TString(outfile) : ldir+"/"+d+"/bad_segments.txt";	// outfile: a trial list next to the live one
		FILE *fo = fopen(fn.Data(),"w");
		fprintf(fo,"# run segment -- below the run's live-fraction band in any view (all/S/N): live < mode - max(%.3f, %.0f sigma), band = mode +- %.2f; or vertices/TF below the local level by more than max(%.0f%%, 5 sigma of the run), or their mean over %d neighbors by more than max(%.0f%%, 5 sigma/sqrt(%d))\n",LOWMIN,LOWNS,BANDW,100*vtxdrop,VTXN,100*vtxdrop10,VTXN);
		fprintf(fo,"# make_bad_segments.C(\"%s\"), %s cells, %zu of %zu segments; read by corral \"segveto\"\n",setlist,feeMode ? "FEE" : "generic",low.size(),live.size());
		for (auto &h : header) fprintf(fo,"%s\n",h.Data());
		for (auto &l : low) fprintf(fo,"%d %d\n",l.first,l.second);
		fclose(fo); printf("wrote %s\n",fn.Data());
	}
}
