// Luminosity counts from one CALOFITTING DST segment, written as one row of the TTree "lumi":
//   GL1 raw/live/scaled scalers and BCO of the first and last event,
//   recorded events per trigger bit in 6 |z| windows (MBD vertex rebuilt with MbdReco),
//   events per bunch number.
// Only the GL1 and MBD branches of the DST are read.
//
//   infile  : DST file name as in the FileCatalog (or a full path)
//   outfile : output ROOT file
//   nevents : 0 = all events
//   cdbtag  : CDB global tag of the MBD calibration (2025p012 for the pro001 DSTs)

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <frog/FROG.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>

#include <triggerlumicount/TriggerLumiCount.h>

#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>
#include <string>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libFROG.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libtriggerlumicount.so)

void Fun4All_TriggerLumiCount(const std::string &infile, const std::string &outfile, int run, int seg,
                       int nevents = 0, const std::string &cdbtag = "2025p012")
{
  FROG frog;
  const std::string path = frog.location(infile);

  // the MBD input is MbdRawContainer (pro001) or the two raw MBD packets (older productions)
  TFile *tf = TFile::Open(path.c_str());
  if (!tf || tf->IsZombie())
  {
    std::cout << "cannot open " << infile << std::endl;
    gSystem->Exit(1);
  }
  TTree *tt = (TTree *) tf->Get("T");
  const bool hasraw = tt && tt->GetBranch("DST#MBD#MbdRawContainer");
  tf->Close();

  Fun4AllServer *se = Fun4AllServer::instance();
  se->Verbosity(0);

  recoConsts *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", run);

  se->registerSubsystem(new FlagHandler());
  se->registerSubsystem(new MbdReco());
  se->registerSubsystem(new GlobalVertexReco());

  TriggerLumiCount *lc = new TriggerLumiCount(outfile);
  lc->SetLivetimeCheck(true);
  se->registerSubsystem(lc);

  Fun4AllDstInputManager *in = new Fun4AllDstInputManager("DSTin");
  in->BranchSelect("*", 0);
  in->BranchSelect("DST#Sync", 1);
  in->BranchSelect("DST#EventHeader", 1);
  in->BranchSelect("DST#PacketsKeep#14001", 1);  // GL1
  if (hasraw)
  {
    in->BranchSelect("DST#MBD#MbdRawContainer", 1);
  }
  else
  {
    in->BranchSelect("DST#PacketsKeep#1001", 1);
    in->BranchSelect("DST#PacketsKeep#1002", 1);
  }
  in->AddFile(path);
  se->registerInputManager(in);

  se->run(nevents);
  lc->EndSegment(run, seg);
  se->End();
  delete se;
  std::cout << "All done" << std::endl;
  gSystem->Exit(0);
}
