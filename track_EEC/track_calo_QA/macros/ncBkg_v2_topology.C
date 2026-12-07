#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <cstdio>
// NC fraction in balanced dijets (partner and recoil > 0.6), data vs sim jet samples, raw 10-15
void ncBkg_v2_topology(){
  const char* D="/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
  const char* sn[8]={"data","jet10","jet12","jet20","jet30","jet40","jet50","mb"};
  double A[3][2][3]={}; // [data, simJ, simMB][class][region 0 all,1 partner&recoil>0.6, 2 no partner & recoil<0.2]
  for(int s=0;s<8;s++){
    TFile*f=TFile::Open(s==0?Form("%s/data_Jet10MBD_ana581.root",D):Form("%s/simPoly_%s_nopileup.root",D,sn[s]));
    double n=s?1.0/((TH1*)f->Get("h_sampleNorm"))->GetBinContent(1):1;
    TTree*t=(TTree*)f->Get("jet17"); int sd; float w,raw,rec,pp;
    t->SetBranchAddress("siDef",&sd);t->SetBranchAddress("w",&w);t->SetBranchAddress("rawPt",&raw);t->SetBranchAddress("recoil",&rec);t->SetBranchAddress("partPt",&pp);
    for(Long64_t i=0;i<t->GetEntries();i++){t->GetEntry(i); if(raw<10||raw>=15) continue; int c=(sd&3)?0:1; double ww=s?w*n:1;
      int r=(pp>0&&rec>0.6)?1:(pp<0&&rec<0.2)?2:-1;
      for(int k: (s==0? std::vector<int>{0} : s==7? std::vector<int>{2} : std::vector<int>{1,2})){ A[k][c][0]+=ww; if(r>0) A[k][c][r]+=ww; }}
  }
  const char*nm[3]={"data","sim jet","sim+MB"}; const char*rn[3]={"all","partner & recoil>0.6","no partner & recoil<0.2"};
  for(int r=0;r<3;r++){ printf("%-26s",rn[r]); for(int k=0;k<3;k++) printf("  %s NC frac %.4f (share of jets %.3f)",nm[k],A[k][1][r]/(A[k][0][r]+A[k][1][r]),(A[k][0][r]+A[k][1][r])/(A[k][0][0]+A[k][1][0])); printf("  [data N_NC %.0f]\n",A[0][1][r]); }
}
