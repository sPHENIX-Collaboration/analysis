// O+O seed-class stage, one track segment in ONE pass: silicon-seed table of the p+p data stage (NSiSeedTable, as in
// prod/data/Fun4All_NSiSeeds.C: same library, same two tracking inputs, same input-manager names) + event information
// (OoEvt.h) from the calorimeter DST that holds the MBD of the same events (event matching by the Sync node).
// Event-information modules and settings are those of the R_CP note code (v0pair/Fun4All_V0.C): MbdReco, GlobalVertexReco,
// MinimumBiasClassifier (species OO), CentralityReco (sum of all channels), CDB tag "newcdbtag".
// NSiSeedTable is registered FIRST: it sees every synchronised event even if a later module aborts the event.
#include <calotrigger/MinimumBiasClassifier.h>
#include <centrality/CentralityReco.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>
#include <nsiseedtable/NSiSeedTable.h>
#include <phool/recoConsts.h>
#include "OoEvt.h"
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libtrack_io.so)
R__LOAD_LIBRARY(libtrackbase_historic_io.so)
R__LOAD_LIBRARY(libglobalvertex_io.so)
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libffarawobjects.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libcentrality.so)
R__LOAD_LIBRARY(libNSiSeedTable.so)

void Fun4All_OoSeeds(std::string trkfile, std::string seedfile, std::string calofile, std::string outnss, std::string outev, int run, int seg, int nev = -1, std::string cdbtag = "newcdbtag")
{
  Fun4AllServer* se = Fun4AllServer::instance();
  se->Verbosity(0);
  recoConsts* rc = recoConsts::instance();
  rc->set_IntFlag("RUNNUMBER", run);
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", run);
  Fun4AllDstInputManager* in = new Fun4AllDstInputManager("DSTin");
  in->AddFile(trkfile);
  se->registerInputManager(in);
  Fun4AllDstInputManager* in2 = new Fun4AllDstInputManager("DSTseed");
  in2->AddFile(seedfile);
  se->registerInputManager(in2);
  Fun4AllDstInputManager* in3 = new Fun4AllDstInputManager("DSTcalo");
  in3->AddFile(calofile);
  se->registerInputManager(in3);
  NSiSeedTable* t = new NSiSeedTable();
  t->setOutputFilename(outnss);
  t->setIsMC(false);
  t->setSegment(seg);
  se->registerSubsystem(t);
  se->registerSubsystem(new MbdReco());
  se->registerSubsystem(new GlobalVertexReco());
  MinimumBiasClassifier* mb = new MinimumBiasClassifier();
  mb->setSpecies(MinimumBiasInfo::SPECIES::OO);
  se->registerSubsystem(mb);
  CentralityReco* cr = new CentralityReco();
  cr->set_sum_all_channels(true);
  se->registerSubsystem(cr);
  se->registerSubsystem(new OoEvt(outev, run, seg));
  se->run(nev);
  se->End();
  gSystem->Exit(0);
}
