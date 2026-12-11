// truth N-/N+ of charged primaries (|eta| < 1.1) within R < 0.4 of truth jets (AntiKt_Truth_r04, |eta| < 0.7),
// events with |z_truth| < 10 and the sample's lead-truth-jet window; bins in jet pT x particle pT. Also inclusive |eta| < 1.
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4VtxPoint.h>
#include <jetbase/JetContainer.h>
#include <jetbase/Jet.h>
#include <ffaobjects/EventHeader.h>
R__LOAD_LIBRARY(libg4testbench.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libffaobjects.so)
void truthq(const char* sample, const char* Sample, int first, int nseg, float lo, float hi, const char* out){
  const char* D="/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/nopileup";
  auto *db=TDatabasePDG::Instance();
  // c[jb][pb][q]: jb 0 15-20 1 20-30 2 30-40 3 40-60; pb particle pT 2-5,5-10,10-20,20-50; q 0 neg 1 pos ; inc[pb][q] inclusive
  const double je[5]={15,20,30,40,60}, pe[5]={2,5,10,20,50}; double c[4][4][2]={}, inc[4][2]={}; double nj[4]={}; long nev=0;
  for(int s=first;s<first+nseg;s++){
    TFile a(Form("%s/trkrhit/run0029/%s/DST_TRUTH_pythia8_%s-0000000029-%06d.root",D,sample,Sample,s));
    TFile b(Form("%s/jets/run0029/%s/DST_TRUTH_JET_pythia8_%s-0000000029-%06d.root",D,sample,Sample,s));
    if(a.IsZombie()||b.IsZombie()) continue; auto ta=(TTree*)a.Get("T"), tb=(TTree*)b.Get("T"); if(!ta||!tb) continue;
    PHG4TruthInfoContainer* ti=nullptr; JetContainer* jc=nullptr; EventHeader *ea=nullptr,*eb=nullptr;
    ta->SetBranchStatus("*",0); for(auto n:{"DST#G4TruthInfo","DST#EventHeader"}) ta->SetBranchStatus(n,1);
    ta->SetBranchAddress("DST#G4TruthInfo",&ti); ta->SetBranchAddress("DST#EventHeader",&ea);
    tb->SetBranchStatus("*",0); for(auto n:{"DST#ANTIKT#TRUTH#AntiKt_Truth_r04","DST#EventHeader"}) tb->SetBranchStatus(n,1);
    tb->SetBranchAddress("DST#ANTIKT#TRUTH#AntiKt_Truth_r04",&jc); tb->SetBranchAddress("DST#EventHeader",&eb);
    const Long64_t n=std::min(ta->GetEntries(),tb->GetEntries());
    for(Long64_t i=0;i<n;i++){ ta->GetEntry(i); tb->GetEntry(i); if(!ti||!jc) continue;
      if(ea&&eb&&ea->get_EvtSequence()!=eb->get_EvtSequence()){ printf("seq mismatch seg %d\n",s); break; }
      float lead=0; for(auto j: *jc) if(j->get_pt()>lead) lead=j->get_pt();
      if(lo>0&&lead<lo) continue; if(hi>0&&lead>=hi) continue;
      auto *vtx=ti->GetPrimaryVtx(ti->GetPrimaryVertexIndex()); if(!vtx||std::abs(vtx->get_z())>10) continue; nev++;
      std::vector<std::array<float,4>> ch; // pt eta phi q
      auto r=ti->GetPrimaryParticleRange();
      for(auto it=r.first;it!=r.second;++it){ auto p=it->second; auto *pd=db->GetParticle(p->get_pid()); if(!pd) continue; int q=std::lround(pd->Charge()/3.); if(q==0) continue;
        TVector3 v(p->get_px(),p->get_py(),p->get_pz()); float pt=v.Pt(); if(pt<2) continue; float eta=v.Eta(); if(std::abs(eta)>1.1) continue; ch.push_back({pt,eta,(float)v.Phi(),(float)q});
        if(std::abs(eta)<1) for(int k=0;k<4;k++) if(pt>=pe[k]&&pt<pe[k+1]) inc[k][q>0]++; }
      for(auto j: *jc){ float pt=j->get_pt(), eta=j->get_eta(), phi=j->get_phi(); if(std::abs(eta)>0.7) continue; int jb=-1; for(int k=0;k<4;k++) if(pt>=je[k]&&pt<je[k+1]) jb=k; if(jb<0) continue; nj[jb]++;
        for(auto &x: ch){ float dp=TVector2::Phi_mpi_pi(x[2]-phi), de=x[1]-eta; if(dp*dp+de*de>0.16) continue; for(int k=0;k<4;k++) if(x[0]>=pe[k]&&x[0]<pe[k+1]) c[jb][k][x[3]>0]++; } } } }
  FILE* f=fopen(out,"w"); fprintf(f,"%s events %ld\n",sample,nev);
  for(int j=0;j<4;j++){ fprintf(f,"jet %g-%g n %g :",je[j],je[j+1],nj[j]); for(int k=0;k<4;k++) fprintf(f," %g %g",c[j][k][0],c[j][k][1]); fprintf(f,"\n"); }
  fprintf(f,"inc :"); for(int k=0;k<4;k++) fprintf(f," %g %g",inc[k][0],inc[k][1]); fprintf(f,"\n"); fclose(f); }
