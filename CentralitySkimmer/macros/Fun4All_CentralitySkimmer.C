// Makes a small tree with centrality information (MBD, sEPD, ZDC) from the calorimeter DSTs.
// Input: a DST_CALOFITTING file and the DST_ZDC_RAW file with the same run and segment.
// The minimum bias and centrality values come from the collaboration modules and the CDB payloads of the run.

#include <centralityskimmer/CentralitySkimmer.h>

#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloTowerDefs.h>
#include <caloreco/CaloWaveformProcessing.h>
#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityReco.h>
#include <epd/EpdReco.h>
#include <ffamodules/CDBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>
#include <phool/recoConsts.h>
#include <zdcinfo/ZdcReco.h>

#include <TSystem.h>

#include <iostream>
#include <string>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libcentrality.so)
R__LOAD_LIBRARY(libepd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libzdcinfo.so)
R__LOAD_LIBRARY(libcentralityskimmer.so)

// species: "pp", "OO" or "AA" (Au+Au)
void Fun4All_CentralitySkimmer(const int nEvents, const std::string &caloFile, const std::string &zdcFile,
                               const std::string &outFile, const std::string &dbtag, const std::string &species = "OO",
                               const int nSkip = 0, const bool minBiasOnly = false)
{
  Fun4AllServer *se = Fun4AllServer::instance();
  se->Verbosity(0);

  const auto [run, segment] = Fun4AllUtils::GetRunSegment(caloFile);
  if (Fun4AllUtils::GetRunSegment(zdcFile) != std::make_pair(run, segment))
  {
    std::cout << "ERROR: calo and ZDC files are not from the same run and segment" << std::endl;
    gSystem->Exit(1);
  }
  MinimumBiasInfo::SPECIES spec = MinimumBiasInfo::SPECIES::OO;
  if (species == "AA") spec = MinimumBiasInfo::SPECIES::AUAU;
  else if (species == "pp") spec = MinimumBiasInfo::SPECIES::PP;
  else if (species != "OO")
  {
    std::cout << "ERROR: unknown species " << species << std::endl;
    gSystem->Exit(1);
  }

  recoConsts *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", dbtag);
  rc->set_uint64Flag("TIMESTAMP", run);

  // same ZDC settings as the official Calo_Fitting.C
  auto *zdcTowers = new CaloTowerBuilder("ZDCBUILDER");
  zdcTowers->set_detector_type(CaloTowerDefs::ZDC);
  zdcTowers->set_builder_type(CaloTowerDefs::kPRDFTowerv4);
  zdcTowers->set_processing_type(CaloWaveformProcessing::FUNCFIT);
  zdcTowers->set_funcfit_type(2);
  zdcTowers->set_fixed_tau_from_cdb(true);
  zdcTowers->set_pileup_check(30, 0.05, 20, 2);
  se->registerSubsystem(zdcTowers);

  se->registerSubsystem(new MbdReco());
  se->registerSubsystem(new EpdReco());

  auto *zdc = new ZdcReco();
  zdc->set_zdc1_cut(0.0);
  zdc->set_zdc2_cut(0.0);
  se->registerSubsystem(zdc);

  se->registerSubsystem(new GlobalVertexReco());

  auto *minbias = new MinimumBiasClassifier();
  minbias->setSpecies(spec);
  se->registerSubsystem(minbias);
  auto *cent = new CentralityReco();
  // O+O: MBD charge summed over all 128 channels, no charge or time cut per tube. The other species keep the tube cuts.
  // isMB is not affected: MinimumBiasClassifier always uses the tube cuts.
  cent->set_sum_all_channels(spec == MinimumBiasInfo::SPECIES::OO);
  se->registerSubsystem(cent);

  auto *skim = new CentralitySkimmer(outFile);
  skim->set_segment(segment);
  skim->set_minbias_only(minBiasOnly);
  se->registerSubsystem(skim);

  auto *inCalo = new Fun4AllDstInputManager("DSTcalo");
  if (nSkip == 0) inCalo->AddFile(caloFile);
  se->registerInputManager(inCalo);
  auto *inZdc = new Fun4AllDstInputManager("DSTzdc");
  if (nSkip == 0) inZdc->AddFile(zdcFile);
  se->registerInputManager(inZdc);

  if (nSkip > 0)
  {
    // skipping works only on open files; a file added with AddFile is opened later, in run()
    inCalo->fileopen(caloFile);
    inZdc->fileopen(zdcFile);
    inCalo->skip(nSkip);
    inZdc->skip(nSkip);
  }
  se->run(nEvents);
  se->End();
  CDBInterface::instance()->Print();
  se->PrintTimer();
  delete se;
  std::cout << "All done" << std::endl;
  gSystem->Exit(0);
}
