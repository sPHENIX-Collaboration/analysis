// MetaDataTree tutorial 1: jets from calibrated towers into a TTree, with the job's
// provenance tree written into the same file by MetaDataTreeWriter.
//
//   root -l -b -q 'Fun4All_JetMetaTest.C("DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00000.root", 200, "jets_calo001.root", "calo001")'
#pragma once
#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 00, 0)

#include <Calo_Calib.C>

#include <ffamodules/CDBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <fun4all/PHTFileServer.h>
#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>

#include <jetbackground/RetowerCEMC.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <jetmetatest/JetMetaTest.h>
#include <metadata/MetaDataTreeWriter.h>  // <-- the provenance writer

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libjetmetatest.so)
R__LOAD_LIBRARY(libmetadata.so)  // <-- the provenance writer
#endif

void Fun4All_JetMetaTest(const std::string &filename = "DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00000.root",
                         const int nevents = 200,
                         const std::string &outfile = "jets_calo001.root",
                         const std::string &cdbtag = "calo001",
                         const std::string &calibfile = "")  // optional: payloads from extract-cdb-info -r
{
  const auto [runnumber, segment] = Fun4AllUtils::GetRunSegment(filename);
  std::cout << "run " << runnumber << " segment " << segment << ", CDB tag " << cdbtag << std::endl;

  Fun4AllServer *se = Fun4AllServer::instance();
  recoConsts *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);
  rc->set_uint64Flag("TIMESTAMP", runnumber);

  // reproduce an old job exactly: take every payload from a file written by extract-cdb-info -r
  if (!calibfile.empty())
  {
    CDBInterface::instance()->ReadCalibrationsFromFile(calibfile);
  }

  Fun4AllInputManager *in = new Fun4AllDstInputManager("in");
  in->AddFile(filename);
  se->registerInputManager(in);

  // calorimeter calibration chain (gets its payloads from the CDB)
  Process_Calo_Calib();

  // MBD reconstruction + global vertex (the jets need a z vertex; MBD also reads CDB payloads)
  se->registerSubsystem(new MbdReco());
  se->registerSubsystem(new GlobalVertexReco());

  // R = 0.4 tower jets, no background subtraction (pp)
  RetowerCEMC *rcemc = new RetowerCEMC();
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1);
  rcemc->set_towerNodePrefix("TOWERINFO_CALIB");
  se->registerSubsystem(rcemc);

  JetReco *jetreco = new JetReco();
  jetreco->add_input(new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, "TOWERINFO_CALIB"));
  jetreco->add_input(new TowerJetInput(Jet::HCALIN_TOWERINFO, "TOWERINFO_CALIB"));
  jetreco->add_input(new TowerJetInput(Jet::HCALOUT_TOWERINFO, "TOWERINFO_CALIB"));
  jetreco->add_algo(new FastJetAlgo(Jet::ANTIKT, 0.4), "AntiKt_Tower_r04");
  jetreco->set_algo_node("ANTIKT");
  jetreco->set_input_node("TOWER");
  se->registerSubsystem(jetreco);

  // YOUR module: writes the jet tree to outfile through PHTFileServer
  JetMetaTest *jt = new JetMetaTest("JetMetaTest", outfile);
  jt->set_jet_node("AntiKt_Tower_r04");
  se->registerSubsystem(jt);

  // THE ONE LINE: provenance tree into the same file (same name as your module's file)
  se->registerSubsystem(new MetaDataTreeWriter("MetaDataTreeWriter", outfile));

  se->run(nevents);
  se->End();
  // close the PHTFileServer files before ROOT tears down its own (avoids a crash at exit)
  PHTFileServer::close();
  delete se;
  std::cout << "JOB COMPLETE" << std::endl;
  gSystem->Exit(0);
}
