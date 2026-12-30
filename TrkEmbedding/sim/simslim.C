// [emb-slim] EMBTRUTHSLIM=1: copy of a pass-1 simulation file without the Geant4 hits and the hit -> Geant4 hit
// association that EMBTRUTH keeps for pass 2. The copy has the nodes of a file made without EMBTRUTH (Sync,
// EventHeader, G4TruthInfo, TRKR_HITSET). Prints "SIMSLIM events <in> | written <out>".
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libg4dst.so)
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllServer.h>
void simslim(const char* in, const char* out)
{
  Fun4AllServer* se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto* im = new Fun4AllDstInputManager("SIMIN", "DST", "TOP");
  im->fileopen(in);
  se->registerInputManager(im);
  auto* om = new Fun4AllDstOutputManager("SIMSLIM", out);
  for (const char* n : {"Sync", "EventHeader", "G4TruthInfo", "TRKR_HITSET"}) om->AddNode(n);
  se->registerOutputManager(om);
  se->run(0);
  se->End();
  delete se;
  auto entries = [](const char* f)
  {
    TFile F(f);
    TTree* t = F.IsZombie() ? nullptr : (TTree*) F.Get("T");
    return t ? t->GetEntries() : -1LL;
  };
  std::cout << "SIMSLIM events " << entries(in) << " | written " << entries(out) << std::endl;
  gSystem->Exit(0);
}
