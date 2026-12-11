# Calorimeter analysis tutorial (Dec 2026)

A Fun4All module (`CaloTreeMaker`) and a macro that turn sPHENIX DSTs, data or simulation, into one flat TTree with:

| group | save function | branches | input node |
|---|---|---|---|
| event (always) | | `run event vtx_z has_vtx` | `EventHeader`, `GlobalVertexMap` |
| trigger | `saveTrigger(true)` | `gl1_scaled gl1_live gl1_bco trig_fired[i] trig_live[i] trig_prescale[i]` | `TriggerRunInfo`, GL1 packet 14001 (data) / LL1 emulator (sim) |
| towers | `saveTowers(true)` | `{emcal,ihcal,ohcal}_{e,t,eta,phi,ieta,iphi,good}` | `TOWERINFO_CALIB_{CEMC,HCALIN,HCALOUT}` |
| jets, R = 0.4 | `saveJets(true)` | `jet_{pt,pt_calib,e,eta,phi,e_emcal,e_ihcal,e_ohcal,ncomp}` | `AntiKt_TowerInfo_r04` |
| EMCal clusters | `saveClusters(true)` | `clus_{e,ecore,pt,eta,phi,chi2,prob,ntower}` | `CLUSTERINFO_CEMC` |
| topoclusters (3 layers) | `saveTopoClusters(true)` | `topo_{e,pt,eta,phi,e_emcal,e_ihcal,e_ohcal,ntower}` | `TOPOCLUSTER_ALLCALO` |
| MBD | `saveMBD(true)` | `mbd_{q,time,npmt}[2] mbd_zvtx mbd_t0 mbd_pmt_{q,t}[128]` | `MbdOut`, `MbdPmtContainer` |
| sEPD | `saveSEPD(true)` | `sepd_{e,t,arm,rbin,phibin} sepd_sum[2]` | `TOWERINFO_CALIB_SEPD` (data) / `TOWERINFO_CALIB_EPD` (sim) |
| ZDC (data only) | `saveZDC(true)` | `zdc_{e,r}[2] zdc_zvtx zdc_ch_{e,t}[16] smd_ch_{e,t}[32]` | `Zdcinfo`, `TOWERS_ZDC` |

Arrays `[2]` are (south, north). Groups are only booked when their save function is called. The file also holds
the `provenance` tree (`MetaDataTreeWriter`: input files, CDB payloads, software) and `trigger_names`, the
`std::vector<std::string>` that index `i` of the `trig_*` vectors refers to.

## Layout

```
src/     CaloTreeMaker.{h,cc}  the module; Makefile.am, configure.ac, autogen.sh to build it
macro/   Fun4All_CaloTreeMaker.C  the reconstruction chain + the module
         run_local.sh             run it locally / in an interactive session
         *.list                   example input lists (one file each)
```

## Build

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export MYINSTALL=$HOME/install            # anywhere you can write
mkdir -p build && cd build
../src/autogen.sh --prefix=$MYINSTALL
make install
```

## Run

```
cd macro
MYINSTALL=$HOME/install ./run_local.sh data 100   # -> calotree_data.root
MYINSTALL=$HOME/install ./run_local.sh sim 100    # -> calotree_sim.root
```

Data or simulation is picked from the run number of the first input file (simulation runs are < 1000):

- **Data**: one list of `DST_CALOFITTING` (or `DST_JETCALO`) files, CDB tag `calo004`. Make one with
  `CreateDstList.pl DST_CALOFITTING --dataset run2pp --tag ana509_2024p022_v001 --run <run>`.
- **Simulation**: `DST_CALO_CLUSTER`, `DST_TRUTH_JET` and `G4Hits` lists of the same segments, in the same order,
  CDB tag `MDC2`. There is no ZDC in these simulations; the triggers come from the trigger emulator.

Triggers are set in the macro with `setTriggers({...})`, by their name in `TriggerRunInfo`. A name that a run does
not have stays false, and the module prints the names that run has (the emulator in sim only has the plain
`"Jet N GeV"` / `"Photon N GeV"` triggers).

## Reading the tree

```
TFile f("calotree_data.root");
T->Draw("jet_pt_calib", "trig_fired[0] && abs(vtx_z) < 60 && abs(jet_eta) < 0.7");
T->Draw("topo_e_emcal / topo_e", "topo_e > 1");
provenance->Show(0);
```
