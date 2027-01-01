#include <sstream>
// [emb-hf] SIMDPLUS with SIMDMODE=ks: one K0S -> pi+ pi- per event, decay length not truncated (KsGen.h KsDecayGen).
//   SIMPYTHIA=DP / KS: PYTHIA8 event with a D+- / K0S (pT > SIMPYTRIG_PTMIN, |y| < SIMPYTRIG_YMAX) decayed by PYTHIA
//   (card SIMPYCARD), truth side file SIMV0SIDE and truth file SIMPYTRUTH from the event record (PyDTruth.h, KsGen.h
//   PyKsTruth). From the heavy-flavour chain (sim1_emb9.C, sim1_ks.C).
// [emb-pysig] SIMPYTHIA=D0 / DS / LC / DST: the same with a D0, Ds+-, Lambda_c+- or D*+- (truth by PyCharmTruth.h).
// [emb-b] SIMDMODE=b0dp / bpd0: one B0 / B+- per event decayed by PYTHIA8 to D X (BDecayGen.h); SIMPYTHIA=B0D / BPD0:
//   PYTHIA8 b bbar event with a B0 / B+- (trigger on the B), truth of the D of its chain (PyCharmTruth.h modes b0dp, bpd0).
// [emb-v2l] sim1_2v.C + SIMRUN (run number for CDB/readout, default 79516) + SIMV0LXY: hand-decayed V0 with L_xy <=
//   SIMV0LXY cm (V0DecayGen.h, truth side file SIMV0SIDE)
// [emb-2v] copy of sim1_shift.C with SIMONLY=<pid> (one V0 per event)
// [emb2] pass 1: Geant4 single V0s (one K0S + one Lambda per event) -> digitised tracker hits; no reconstruction
#include <GlobalVariables.C>
#include <G4_Input.C>
#include <G4Setup_sPHENIX.C>
#include <Trkr_TpcReadoutInit.C>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDummyInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <phool/recoConsts.h>
#include <ffamodules/CDBInterface.h>
#include "VtxSetter.h"
#include "V0DecayGen.h"
#include "DDecayGen3.h"    // [emb-charm]  // [emb-v2l]
#include "BDecayGen.h"     // [emb-b] single B -> D X, decayed by PYTHIA8
#include "PyDTruth.h"      // [emb-hf] truth of PYTHIA D+- events
#include "KsGen.h"         // [emb-hf] KsDecayGen, PyKsTruth
#include "PyCharmTruth.h"  // [emb-pysig] truth of PYTHIA D0, Ds, Lambda_c, D*+- events
#include "SiG4Shift.h"     // [emb-shift] hit shift
#include "TpcG4Shift.h"    // [emb-align] TPC hit shift for an aligned-TPC reconstruction tag
#include <phpythia8/PHPy8ParticleTrigger.h>
R__LOAD_LIBRARY(libPHPythia8.so)
R__LOAD_LIBRARY(libphhepmc.so)  // [emb-hf] event record for PyDTruth / PyKsTruth
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
void sim1_v2l(int nEvents, const std::string& out, int seed = 1)
{
  auto* se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto* rc = recoConsts::instance();
  const int RUN = getenv("SIMRUN") ? atoi(getenv("SIMRUN")) : 79516;
  std::cout << "SIM1 run " << RUN << std::endl;
  rc->set_IntFlag("RUNNUMBER", RUN);
  rc->set_IntFlag("RANDOMSEED", seed);
  Enable::CDB = true;
  rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
  rc->set_uint64Flag("TIMESTAMP", RUN);
  TpcReadoutInit(RUN);
  TRACKING::streaming_mode = true;
  const std::string py =
      getenv("SIMPYTHIA")
          ? getenv("SIMPYTHIA")
          : "";  // [emb-py] "MB": PYTHIA8 inelastic (sample (d) card); "V0": same with the sample (d) V0/cascade trigger
  const char* hij =
      getenv("SIMHIJING");  // [emb-hij] HepMC file with the HIJING events selected for the chunk (sim/hijsel.py)
  if (hij)
  {
    Input::HEPMC = true;
    INPUTHEPMC::filename = hij;
    std::cout << "SIM1 HIJING events from " << hij << (py.empty() ? "" : " + PYTHIA8 ") << py
              << (py.empty() && getenv("SIMDPLUS") ? " + decay generator" : "") << std::endl;
  }
  if (!py.empty())
  {
    Input::SIMPLE = false;
    Input::PYTHIA8 = true;
    Input::VERBOSITY = 0;
    PYTHIA8::config_file[0] =
        getenv("SIMPYCARD")
            ? getenv("SIMPYCARD")
            : "pythia8_MB_Detroit_Tony_K0decay.cfg" /* run/job_emb.sh always sets SIMPYCARD (config/<card>) */;
    InputInit();
    if (py == "V0")
    {  // [pkg 20261209] trigger from env: SIMPYTRIG_PIDS (default "310 3122 -3122"), SIMPYTRIG_PTMIN (0.5), SIMPYTRIG_YMAX (1.1), SIMPYTRIG_ETAMAX (no cut)
      const double tpt = getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                   ty = getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1;
      std::vector<int> pids = {310, 3122, -3122};
      if (getenv("SIMPYTRIG_PIDS"))
      {
        pids.clear();
        std::istringstream ss(getenv("SIMPYTRIG_PIDS"));
        int p;
        while (ss >> p) pids.push_back(p);
      }
      auto* t = new PHPy8ParticleTrigger("V0trigger");
      t->SetPtLow(tpt);
      t->SetYHighLow(ty, -ty);
      t->SetStableParticleOnly(false);
      if (getenv("SIMPYTRIG_ETAMAX"))
      {
        const double te = atof(getenv("SIMPYTRIG_ETAMAX"));
        t->SetEtaHighLow(te, -te);
      }
      std::cout << "SIM1 PYTHIA8 V0 trigger pT>" << tpt << " |y|<" << ty
                << (getenv("SIMPYTRIG_ETAMAX") ? std::string(" |eta|<") + getenv("SIMPYTRIG_ETAMAX") : std::string(""))
                << " pids";
      for (int pid : pids)
      {
        t->AddParticles(pid);
        std::cout << " " << pid;
      }
      std::cout << std::endl;
      INPUTGENERATOR::Pythia8[0]->register_trigger(t);
      INPUTGENERATOR::Pythia8[0]->set_trigger_OR();
    }
    if (py == "DP" || py == "KS")
    {  // [emb-hf] XING_X=pythia_sig: events with a D+- (DP) or a K0S (KS); the card lets PYTHIA decay it (K pi pi, pi+ pi-)
      const double tpt = getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : (py == "DP" ? 1.5 : 0.5),
                   ty = getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1;
      auto* t = new PHPy8ParticleTrigger(py == "DP" ? "Dtrigger" : "Kstrigger");
      t->SetPtLow(tpt);
      t->SetYHighLow(ty, -ty);
      t->SetStableParticleOnly(false);
      if (py == "DP")
      {
        t->AddParticles(411);
        t->AddParticles(-411);
      }
      else
      {
        t->AddParticles(310);
      }
      INPUTGENERATOR::Pythia8[0]->register_trigger(t);
      INPUTGENERATOR::Pythia8[0]->set_trigger_OR();
      std::cout << "SIM1 PYTHIA8 " << (py == "DP" ? "D+-" : "K0S") << " trigger pT>" << tpt << " |y|<" << ty
                << std::endl;
    }
    if (py == "B0D" || py == "BPD0")
    {  // [emb-b] XING_X=pythia_sig with B0_Dplus / Bplus_D0: events with a B0 / B+- (pT, |y|); PYTHIA decays it (card: b bbar)
      const int tid = py == "B0D" ? 511 : 521;
      const double tpt = getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                   ty = getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1;
      auto* t = new PHPy8ParticleTrigger("Btrigger");
      t->SetPtLow(tpt);
      t->SetYHighLow(ty, -ty);
      t->SetStableParticleOnly(false);
      t->AddParticles(tid);
      t->AddParticles(-tid);
      INPUTGENERATOR::Pythia8[0]->register_trigger(t);
      INPUTGENERATOR::Pythia8[0]->set_trigger_OR();
      std::cout << "SIM1 PYTHIA8 trigger on pid +-" << tid << " pT>" << tpt << " |y|<" << ty << std::endl;
    }
    if (py == "D0" || py == "DS" || py == "LC" || py == "DST")
    {  // [emb-pysig] XING_X=pythia_sig with D0, Ds, Lambda_c, D*+-: events with the signal particle; the card lets PYTHIA decay it
      const int tid = py == "D0" ? 421 : (py == "DS" ? 431 : (py == "LC" ? 4122 : 413));
      const double tpt = getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                   ty = getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1;
      auto* t = new PHPy8ParticleTrigger("Charmtrigger");
      t->SetPtLow(tpt);
      t->SetYHighLow(ty, -ty);
      t->SetStableParticleOnly(false);
      t->AddParticles(tid);
      t->AddParticles(-tid);
      INPUTGENERATOR::Pythia8[0]->register_trigger(t);
      INPUTGENERATOR::Pythia8[0]->set_trigger_OR();
      std::cout << "SIM1 PYTHIA8 trigger on pid +-" << tid << " pT>" << tpt << " |y|<" << ty << std::endl;
    }
    if (getenv("SIMVTXFILE"))
      se->registerSubsystem(new VtxSetterPy(INPUTGENERATOR::Pythia8[0], getenv("SIMVTXFILE")));
    else
      Input::ApplysPHENIXBeamParameter(INPUTGENERATOR::Pythia8[0]);
    std::cout << "SIM1 PYTHIA8 " << py << " card " << PYTHIA8::config_file[0] << std::endl;
  }
  else if (hij && !getenv("SIMDPLUS"))
  {  // [emb-hij] XING_X=hijing_mb / hijing_v0: the HIJING event alone
    Input::SIMPLE = false;
    Input::VERBOSITY = 0;
    InputInit();
  }
  else if (getenv("SIMDPLUS") && getenv("SIMDMODE") && std::string(getenv("SIMDMODE")) == "ks")
  {  // [emb-hf] species Kshort_hf: one K0S -> pi+ pi- per event, pT flat in SIMPTMIN..SIMPTMAX, |y| < SIMYMAX
    Input::SIMPLE = false;
    Input::VERBOSITY = 0;
    InputInit();
    std::cout << "SIM1 single K0S -> pi+ pi-" << std::endl;
    se->registerSubsystem(new KsDecayGen(
        getenv("SIMVTXFILE") ? getenv("SIMVTXFILE") : "", getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "ksside.txt",
        getenv("SIMPTMIN") ? atof(getenv("SIMPTMIN")) : 0.4, getenv("SIMPTMAX") ? atof(getenv("SIMPTMAX")) : 3.2,
        getenv("SIMYMAX") ? atof(getenv("SIMYMAX")) : 1.1, seed));
  }
  else if (getenv("SIMDPLUS") && getenv("SIMDMODE") && (std::string(getenv("SIMDMODE")) == "b0dp" || std::string(getenv("SIMDMODE")) == "bpd0"))
  {  // [emb-b] species B0_Dplus / Bplus_D0: one B per event, pT flat in SIMPTMIN..SIMPTMAX, |y| < SIMYMAX, PYTHIA8 decay to D X
    Input::SIMPLE = false;
    Input::VERBOSITY = 0;
    InputInit();
    se->registerSubsystem(new BDecayGen(
        getenv("SIMVTXFILE") ? getenv("SIMVTXFILE") : "", getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "dside.txt",
        getenv("SIMPTMIN") ? atof(getenv("SIMPTMIN")) : 0.0, getenv("SIMPTMAX") ? atof(getenv("SIMPTMAX")) : 20.0,
        getenv("SIMYMAX") ? atof(getenv("SIMYMAX")) : 1.1, seed));
  }
  else if (getenv("SIMDPLUS"))
  {  // [emb-charm] open-charm decay (DDecayGen3, mode SIMDMODE): pT flat in SIMPTMIN..SIMPTMAX, |y| < SIMYMAX
    Input::SIMPLE = false;
    Input::VERBOSITY = 0;
    InputInit();
    se->registerSubsystem(new DDecayGen3(
        getenv("SIMVTXFILE") ? getenv("SIMVTXFILE") : "", getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "dside.txt",
        getenv("SIMPTMIN") ? atof(getenv("SIMPTMIN")) : 0.0, getenv("SIMPTMAX") ? atof(getenv("SIMPTMAX")) : 10.0,
        getenv("SIMYMAX") ? atof(getenv("SIMYMAX")) : 1.1, seed));
  }
  else if (getenv("SIMV0LXY") && getenv("SIMONLY"))
  {  // [emb-v2l]
    Input::SIMPLE = false;
    Input::VERBOSITY = 0;
    InputInit();
    se->registerSubsystem(new V0DecayGen(
        atoi(getenv("SIMONLY")), getenv("SIMVTXFILE") ? getenv("SIMVTXFILE") : "",
        getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "v0side.txt", getenv("SIMPTMIN") ? atof(getenv("SIMPTMIN")) : 0.5,
        getenv("SIMPTMAX") ? atof(getenv("SIMPTMAX")) : 3.0, atof(getenv("SIMV0LXY")), seed));
  }
  else
  {
    Input::SIMPLE = true;
    Input::VERBOSITY = 0;
    InputInit();
    auto* gen = INPUTGENERATOR::SimpleEventGenerator[0];
    if (getenv("SIMPIONS"))
    {
      gen->add_particles(211, atoi(getenv("SIMPIONS")));
      gen->add_particles(-211, atoi(getenv("SIMPIONS")));
    }  // [emb-shift] calibration
    if (getenv("SIMONLY"))
    {
      gen->add_particles(atoi(getenv("SIMONLY")), 1);
      std::cout << "SIM1 one V0 per event: pid " << getenv("SIMONLY") << std::endl;
    }  // [emb-2v]
    else
    {
      gen->add_particles(310, 1);
      if (!getenv("SIMNOLAM")) gen->add_particles(3122, 1);
      if (getenv("SIMLBAR")) gen->add_particles(-3122, 1);
    }  // [emb-scale2] anti-Lambda; [emb-big] SIMNOLAM drops the Lambda
    gen->set_vertex_distribution_function(PHG4SimpleEventGenerator::Gaus, PHG4SimpleEventGenerator::Gaus,
                                          PHG4SimpleEventGenerator::Gaus);
    gen->set_vertex_distribution_mean(-0.068, 0.134, -0.7);
    gen->set_vertex_distribution_width(0.002, 0.002, 7.0);
    gen->set_eta_range(-1.0, 1.0);
    gen->set_phi_range(-M_PI, M_PI);
    gen->set_pt_range(
        getenv("SIMPTMIN") ? atof(getenv("SIMPTMIN")) : 0.5,
        getenv("SIMPTMAX") ? atof(getenv("SIMPTMAX")) : 3.0);  // [emb-2v] SIMPTMIN  // [emb-big] SIMPTMAX (default 3.0)
    if (getenv("SIMVTXFILE"))
      se->registerSubsystem(
          new VtxSetter(gen, getenv("SIMVTXFILE")));  // [emb-prod] data-event vertices; must run before the generator
  }
  if (hij)
  {  // [emb-hij] afterburners of the official O+O production (MDC2 submit/OO_0_15fm/pass1: HIJING flip, Fermi motion).
    // Registered here, before the generators: the HepMC reader has already put the HIJING event on the node tree, a
    // PYTHIA8 signal event is not there yet. The standard Fermi-motion module stops the job on an event without
    // heavy-ion record, and the flip would also turn the PYTHIA event.
    se->registerSubsystem(new HIJINGFlipAfterburner());
    se->registerSubsystem(new FermimotionAfterburner());
    // the HIJING event goes to the same target vertex as the signal
    if (getenv("SIMVTXFILE"))
      se->registerSubsystem(
          new VtxSetterNext(INPUTMANAGER::HepMCInputManager, getenv("SIMVTXFILE"), INPUTHEPMC::EmbedId));
    else
      Input::ApplysPHENIXBeamParameter(INPUTMANAGER::HepMCInputManager);
  }
  InputRegister();
  if (py == "DP")  // [emb-hf] truth of the PYTHIA signal events; must run after the generator
    se->registerSubsystem(new PyDTruth(getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "dside.txt",
                                       getenv("SIMPYTRUTH") ? getenv("SIMPYTRUTH") : "dtruth.txt",
                                       getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 1.5,
                                       getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1));
  if (py == "B0D" || py == "BPD0")  // [emb-b] the D of the B decay chain, selection on the B
    se->registerSubsystem(new PyCharmTruth(py == "B0D" ? "b0dp" : "bpd0", getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "dside.txt",
                                           getenv("SIMPYTRUTH") ? getenv("SIMPYTRUTH") : "dtruth.txt",
                                           getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                                           getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1));
  if (py == "D0" || py == "DS" || py == "LC" || py == "DST")  // [emb-pysig]
    se->registerSubsystem(new PyCharmTruth(py == "D0" ? "d0" : (py == "DS" ? "ds" : (py == "LC" ? "lc" : "dstar")),
                                           getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "dside.txt",
                                           getenv("SIMPYTRUTH") ? getenv("SIMPYTRUTH") : "dtruth.txt",
                                           getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                                           getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1));
  if (py == "KS")
    se->registerSubsystem(new PyKsTruth(getenv("SIMV0SIDE") ? getenv("SIMV0SIDE") : "ksside.txt",
                                        getenv("SIMPYTRUTH") ? getenv("SIMPYTRUTH") : "kstruth.txt",
                                        getenv("SIMPYTRIG_PTMIN") ? atof(getenv("SIMPYTRIG_PTMIN")) : 0.5,
                                        getenv("SIMPYTRIG_YMAX") ? atof(getenv("SIMPYTRIG_YMAX")) : 1.1));
  Enable::PIPE = true;
  Enable::MVTX = true;
  Enable::INTT = true;
  Enable::TPC = true;
  Enable::MICROMEGAS = true;
  Enable::MAGNET = true;
  Enable::MVTX_CELL = true;
  Enable::INTT_CELL = true;
  Enable::TPC_CELL = true;
  Enable::MICROMEGAS_CELL = true;
  G4TPC::tpc_drift_velocity_sim = G4TPC::tpc_drift_velocity_reco;
  G4TPC::ArCF4Isobutane_drift_velocity = G4TPC::
      tpc_drift_velocity_reco;  // [emb2 fix] G4_TrkrSimulation.C::TPC() takes the gas-mixture value, not tpc_drift_velocity_sim
  if (getenv("SIMDIST"))
  {  // [emb2] apply the data's static TPC distortion to the simulated hits, so that the data static correction cancels it
    G4TPC::ENABLE_STATIC_DISTORTIONS = true;
    G4TPC::static_distortion_filename =
        getenv("SIMDISTFILE")
            ? std::string(getenv("SIMDISTFILE"))
            : CDBInterface::instance()->getUrl(
                  "TPC_STATIC_DISTORTION");  // [emb-prod] optional PHGarfield forward-transport map G4TPC::DISTORTIONS_USE_PHI_AS_RADIANS = true;  // the CDB distortion map stores phi in radians
    std::cout << "SIM1 static distortion ON: " << G4TPC::static_distortion_filename << std::endl;
  }
  std::cout << "SIM1 drift velocity " << G4TPC::tpc_drift_velocity_sim << std::endl;
  if (getenv("SIMALIGN"))
  {  // [emb2] simulate in the same silicon geometry as the data reconstruction
    Enable::MVTX_APPLYMISALIGNMENT = true;
    Enable::INTT_USEG4SURVEYGEOM = true;
    std::cout << "SIM1 MVTX misalignment + INTT survey geometry ON" << std::endl;
  }
  G4Init();
  G4Setup();
  if (getenv("SIMSHIFT"))
    se->registerSubsystem(
        new SiG4Shift(getenv("SIMSHIFT")));  // [emb-shift] move MVTX/INTT G4 hits to the aligned sensors
  if (getenv("SIMTPCSHIFT") && getenv("SIMTPCSHIFT")[0])
    se->registerSubsystem(new TpcG4Shift(getenv(
        "SIMTPCSHIFT")));  // empty = no TPC table for the tag (2026p005, SIMTPCSHIFTOVR=none)  // [emb-align] move TPC G4 hits by I*A^-1 of the TPC alignment
  Mvtx_Cells();
  Intt_Cells();
  TPC_Cells();
  Micromegas_Cells();
  if (hij)
    InputManagers();  // [emb-hij] registers the HepMC reader and opens the file
  else
    se->registerInputManager(new Fun4AllDummyInputManager("JADE"));
  auto* o = new Fun4AllDstOutputManager("SIMOUT", out);
  for (const char* n : {"Sync", "EventHeader", "G4TruthInfo", "TRKR_HITSET"}) o->AddNode(n);
  if (getenv("EMBTRUTH"))  // [emb-truth] hit -> G4 hit association and the tracker G4 hits, for reco/EmbTruth.h
    for (const char* n : {"TRKR_HITTRUTHASSOC", "G4HIT_MVTX", "G4HIT_INTT", "G4HIT_TPC"}) o->AddNode(n);
  se->registerOutputManager(o);
  se->run(nEvents);
  se->End();
  std::cout << "SIM1 done" << std::endl;
  delete se;
  gSystem->Exit(0);
}
