#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libg4detectors_io.so)
R__LOAD_LIBRARY(libphg4hit.so)
class D:public SubsysReco{public: D():SubsysReco("D"){} int n=0;
 int process_event(PHCompositeNode*top) override{ auto*h=findNode::getClass<PHG4HitContainer>(top,"G4HIT_HCALOUT"); if(!h){std::cout<<"no node"<<std::endl; return 0;}
  int k=0; for(auto it=h->getHits().first;it!=h->getHits().second;++it){ auto*x=it->second; if(k++<4&&n<3) std::cout<<"layer "<<x->get_layer()<<" scint "<<x->get_scint_id()<<" ly "<<x->get_light_yield()<<" edep "<<x->get_edep()<<" eion "<<x->get_eion()<<" trk "<<x->get_trkid()<<" x0 "<<x->get_x(0)<<" x1 "<<x->get_x(1)<<" "<<x->GetName()<<std::endl;}
  std::cout<<"event "<<n<<" nhits "<<h->size()<<" layers "<<h->num_layers()<<std::endl; n++; return 0;}};
void dbg(){ auto*se=Fun4AllServer::instance(); auto*in=new Fun4AllDstInputManager("G4In"); in->AddListFile("tiletest/g4.list"); se->registerInputManager(in); se->registerSubsystem(new D()); se->run(4); se->End(); gSystem->Exit(0);}
