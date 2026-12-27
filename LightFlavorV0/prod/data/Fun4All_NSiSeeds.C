// Event/vertex silicon-seed table (NSiSeedTable, src/nsiseedtable) from the tracking DSTs of one data segment:
// infile = DST_TRKR_TRACKS (tracks, vertices, GL1), seedfile = DST_TRKR_SEED (silicon seeds) when the tracks file has none.
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <nsiseedtable/NSiSeedTable.h>
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libtrack_io.so)
R__LOAD_LIBRARY(libtrackbase_historic_io.so)
R__LOAD_LIBRARY(libglobalvertex_io.so)
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libNSiSeedTable.so)

void Fun4All_NSiSeeds(std::string infile, std::string outfile, bool isMC, int seg, int nev = -1, std::string seedfile = "")
{
  Fun4AllServer* se = Fun4AllServer::instance();
  se->Verbosity(0);
  Fun4AllDstInputManager* in = new Fun4AllDstInputManager("DSTin");
  in->AddFile(infile);
  se->registerInputManager(in);
  // [lfv0] productions whose DST_TRKR_TRACKS has no silicon seeds (ana585_2026p006, ana591_2026p007): the matching
  // DST_TRKR_SEED segment is read by a second input manager (events are matched by the Sync node)
  if (!seedfile.empty())
  {
    Fun4AllDstInputManager* in2 = new Fun4AllDstInputManager("DSTseed");
    in2->AddFile(seedfile);
    se->registerInputManager(in2);
  }
  NSiSeedTable* t = new NSiSeedTable();
  t->setOutputFilename(outfile);
  t->setIsMC(isMC);
  t->setSegment(seg);
  se->registerSubsystem(t);
  se->run(nev);
  se->End();
  gSystem->Exit(0);
}
