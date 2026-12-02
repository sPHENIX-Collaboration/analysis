#include <TFile.h>
#include <TH2.h>
#include <cstdio>
void coreNotch_v1_pu(){
  const char* D="/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v16/merged";
  const char* fn[4]={"data_Jet10MBD_ana581","simPoly_mb_nopileup","simPoly_mb200_pileup200khz","simPoly_jet20_nopileup"};
  for(auto n:fn){
    TFile*f=TFile::Open(Form("%s/%s.root",D,n)); printf("== %s\n",n);
    auto U=(TH2*)f->Get("h_tpcNCandUnique_pt"); auto R=(TH2*)f->Get("h_tpcNCand_pt");
    if(U){int x0=U->GetXaxis()->FindBin(0.5001); auto u=U->ProjectionY("u",x0,U->GetNbinsX()+1); auto r=R->ProjectionY("r",x0,R->GetNbinsX()+1);
      u->Scale(1/u->Integral()); printf("  distinct Si cands: 0 %.3f 1 %.3f 2 %.3f 3 %.3f >=4 %.3f mean %.2f | candidate pairs mean %.2f\n",u->GetBinContent(1),u->GetBinContent(2),u->GetBinContent(3),u->GetBinContent(4),u->Integral(5,99),u->GetMean(),r->GetMean());}
    auto Q=(TH2*)f->Get("h_quality_lvl"); if(Q){ auto q=Q->ProjectionX("q",7,7); int b=q->FindBin(9.999); printf("  quality<10 among tracks passing up to n_TPC: %.3f (N %.0f)\n",q->Integral(0,b)/q->Integral(0,q->GetNbinsX()+1),q->GetEntries());}
    auto X=(TH2*)f->Get("h_pairXing_siTpc"); if(X){ // TPC crossing 0 row: Si crossing distribution
      int y0=X->GetYaxis()->FindBin(0.); auto s=X->ProjectionX("s",y0,y0); int x0=s->FindBin(0.); double t=s->Integral(0,s->GetNbinsX()+1);
      printf("  TPC-Si pairs with TPC crossing 0: Si crossing 0 %.3f, Si unset %.3f, other %.3f\n", s->GetBinContent(x0)/t, s->GetBinContent(s->GetNbinsX())/t, 1-(s->GetBinContent(x0)+s->GetBinContent(s->GetNbinsX()))/t);}
  }
}
