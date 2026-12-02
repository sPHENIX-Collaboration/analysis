R__LOAD_LIBRARY(libcalo_io.so)
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfo.h>
// For each file: read HCALOUT calib towers every `stride` entries (plus the last one); if any
// sampled event is all-zero, rescan the whole file. Prints one line per file.
static bool allzero(TowerInfoContainer* c){ for(unsigned i=0;i<c->size();i++) if(c->get_tower_at_channel(i)->get_energy()!=0) return false; return true; }
void fscan(const char* list, const char* out, int stride=25){
  std::ifstream in(list); std::ofstream o(out); std::string f;
  while(std::getline(in,f)){
    if(gSystem->AccessPathName(f.c_str())){ o<<"MISSING "<<f<<"\n"; continue; }
    TFile* fc=TFile::Open(f.c_str()); TTree* t=fc?(TTree*)fc->Get("T"):nullptr;
    if(!t){ o<<"UNREADABLE "<<f<<"\n"; delete fc; continue; }
    TowerInfoContainer* c=0; t->SetBranchStatus("*",0); t->SetBranchStatus("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT*",1); t->SetBranchAddress("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT",&c);
    long n=t->GetEntries(); bool sus=false;
    for(long e=0;e<n && !sus;e+=stride){ t->GetEntry(e); if(c && allzero(c)) sus=true; }
    if(!sus && n>0){ t->GetEntry(n-1); if(c && allzero(c)) sus=true; }
    if(!sus){ o<<"OK "<<n<<" "<<f<<"\n"; }
    else { int nz=0,first=-1,last=-1; for(long e=0;e<n;e++){ t->GetEntry(e); if(c && allzero(c)){nz++; if(first<0) first=e+1; last=e+1;} }
      o<<"ZERO "<<n<<" "<<nz<<" "<<first<<" "<<last<<" "<<f<<"\n"; }
    o.flush(); delete fc;
  }
}
