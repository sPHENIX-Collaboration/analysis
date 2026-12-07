#include <TFile.h>
#include <TH3.h>
#include <cstdio>
// all-cut tracks vs dR to the calo axis (h12_dR), Si jets (cat si=1, role all), shape normalised to 0.2-0.4; data / sim
void coreNotch_v1_dr(){
  const char* D="/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
  const char* sn[6]={"jet10","jet12","jet20","jet30","jet40","jet50"};
  TH3* S=nullptr; TFile*fd=TFile::Open(Form("%s/data_Jet10MBD_ana581.root",D)); TH3* Dh=(TH3*)fd->Get("h12_dR");
  for(auto n:sn){TFile*f=TFile::Open(Form("%s/simPoly_%s_nopileup.root",D,n)); double w=1.0/((TH1*)f->Get("h_sampleNorm"))->GetBinContent(1); auto h=(TH3*)f->Get("h12_dR"); if(!S){S=(TH3*)h->Clone("S");S->SetDirectory(0);S->Reset();} S->Add(h,w);}
  printf("dR axis: %d bins %g-%g\n",Dh->GetNbinsX(),Dh->GetXaxis()->GetXmin(),Dh->GetXaxis()->GetXmax());
  double pl[4]={0.5,1,2,4},ph[4]={1,2,4,50};
  for(int p=0;p<4;p++){
    int y0=Dh->GetYaxis()->FindBin(pl[p]+1e-4),y1=Dh->GetYaxis()->FindBin(ph[p]-1e-4);
    auto d=Dh->ProjectionX(Form("d%d",p),y0,y1,3,4); auto s=S->ProjectionX(Form("s%d",p),y0,y1,3,4);
    int a=d->FindBin(0.2001),b=d->FindBin(0.3999); d->Scale(1/d->Integral(a,b)); s->Scale(1/s->Integral(a,b));
    printf("pT %.1f-%.0f data/sim (norm 0.2-0.4):",pl[p],ph[p]); for(int i=1;i<=d->FindBin(0.3999);i+=1) printf(" %.3f",s->GetBinContent(i)>0?d->GetBinContent(i)/s->GetBinContent(i):0); printf("\n");
  }
}
