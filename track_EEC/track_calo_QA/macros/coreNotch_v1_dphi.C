#include <TFile.h>
#include <TH3.h>
#include <cstdio>
// all-cut tracks |dEta|<R vs |dPhi| to the calo axis (h12_dPhi), Si jets, jets <25 and >=25; shape norm 0.2-0.4; data/sim
void coreNotch_v1_dphi(){
  const char* D="/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
  const char* sn[6]={"jet10","jet12","jet20","jet30","jet40","jet50"};
  TH3* S=nullptr; TFile*fd=TFile::Open(Form("%s/data_Jet10MBD_ana581.root",D)); TH3* Dh=(TH3*)fd->Get("h12_dPhi");
  for(auto n:sn){TFile*f=TFile::Open(Form("%s/simPoly_%s_nopileup.root",D,n)); double w=1.0/((TH1*)f->Get("h_sampleNorm"))->GetBinContent(1); auto h=(TH3*)f->Get("h12_dPhi"); if(!S){S=(TH3*)h->Clone("S");S->SetDirectory(0);S->Reset();} S->Add(h,w);}
  double pl[4]={0.5,1,2,4},ph[4]={1,2,4,50};
  for(int hi=0;hi<2;hi++) for(int p=0;p<4;p++){
    int y0=Dh->GetYaxis()->FindBin(pl[p]+1e-4),y1=Dh->GetYaxis()->FindBin(ph[p]-1e-4);
    TH1D *d=nullptr,*s=nullptr;
    for(int q=0;q<2;q++){ int z=(2+q)*2+hi+1; auto a=Dh->ProjectionX(Form("d%d%d%d",hi,p,q),y0,y1,z,z); auto b=S->ProjectionX(Form("s%d%d%d",hi,p,q),y0,y1,z,z); if(!d){d=a;s=b;} else {d->Add(a);s->Add(b);} }
    // fold |dphi|, 0.02 bins -> 0.04
    double dd[10]={},ss[10]={}, dn=0,sn2=0;
    for(int i=1;i<=d->GetNbinsX();i++){ double x=fabs(d->GetBinCenter(i)); int k=int(x/0.04); if(k<10){dd[k]+=d->GetBinContent(i); ss[k]+=s->GetBinContent(i);} if(x>0.2&&x<0.4){dn+=d->GetBinContent(i); sn2+=s->GetBinContent(i);} }
    printf("jet %s pT %.1f-%.0f |dphi| 0-0.4 data/sim:", hi?">=25":"<25 ", pl[p],ph[p]); for(int k=0;k<10;k++) printf(" %.3f",(dd[k]/dn)/(ss[k]/sn2)); printf("   (data N %.0f)\n",dd[0]);
  }
}
