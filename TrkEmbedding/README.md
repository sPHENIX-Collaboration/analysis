# TrkEmbedding: embedding of simulated particles into sPHENIX run-3 p+p data

Simulated particles (π±, K±, p, p̄, K0S, Λ, Λ̄, open charm) or PYTHIA8 events are embedded at hit
level into real data events and reconstructed with the macros of the data production, with the TPC
dead-pad mask of the run. The package holds the code and the per-run input files that are not in the
CDB. **New here: go to [Quick start](#quick-start-generating-an-embedding-sample).**

- **Location-independent.** The job scripts take the package directory from their own location
  (Condor jobs: from the directory `condor_submit` is called in), so a clone runs from anywhere.
- **Site.** Written for SDCC: releases from `/opt/sphenix/core/bin/sphenix_setup.sh`, data DSTs read
  in place from `/sphenix/lustre01/sphnxpro/production/run3pp/physics/` (`DST_COMBINED` of
  ana581_2026p005, tracks of the production chosen with `REL_RECO`).
- **Reconstructions.** ana.591 + 2026p007 (default; per-run inputs for 105 p+p runs), ana.585 +
  2026p006 and ana.581 + 2026p005 (inputs for run 79516 only). O+O: ana.591 + 2026p007 inputs for
  runs 82690 and 82702.

## Contents

1. [Directory layout](#directory-layout)
2. [Quick start: generating an embedding sample](#quick-start-generating-an-embedding-sample)
3. [Configuration](#configuration)
   - [Outputs by `EMBTRUTH` mode](#outputs-by-embtruth-mode)
4. [Reconstruction release and CDB tag (pass 2)](#reconstruction-release-and-cdb-tag-pass-2)
5. [Per-run inputs for ana.591 + 2026p007](#per-run-inputs-for-ana591--2026p007)
   - [Preparing a run that is not in the list](#preparing-a-run-that-is-not-in-the-list)
   - [Diagnostic macros](#diagnostic-macros)
6. [What one chunk does](#what-one-chunk-does)
7. [Open charm](#open-charm)
   - [Samples of the heavy-flavour analyses](#samples-of-the-heavy-flavour-analyses)
8. [Input files that are not in the CDB](#input-files-that-are-not-in-the-cdb)

## Directory layout

| Directory | Content |
|---|---|
| `config/` | `emb.cfg` (default configuration), `prep_pp_ana591.cfg`, `prep_oo_ana591.cfg` (configuration of the per-run preparation, p+p and O+O), PYTHIA8 cards, centrality classes of the O+O HIJING sample (`hijing_oo_centrality.txt`), V0 cuts and binning |
| `run/` | `job_emb.sh` (one chunk), `emb.job` (Condor submit file), `mklist.sh` (chunk list of a run), `lists/` (chunk lists made with it, not tracked) |
| `sim/` | pass 1: Geant4 macro `sim1_v2l.C`, generators (`V0DecayGen.h`, `DDecayGen3.h`, `KsGen.h`), truth of PYTHIA signal events (`PyDTruth.h`, `PyCharmTruth.h`, `KsGen.h`), selection of HIJING events (`hijsel.py`), hit-shift classes |
| `reco/` | pass 2: hit merging `EmbMerge3.h`, cluster truth table `EmbTruth.h`, truth nodes and maps `EmbTruthNodes.h` and `EmbTruthMaps.h`, occupancy `HitOcc.h`, and one macro set per data production (`prod_ana591_2026p007/`, `prod_ana585_2026p006/`, `prod_ana581_2026p005/`) |
| `ana/` | vertex dump, single-track and V0 efficiency, charm truth matching, truth of the fitted tracks (`trkassign.C`) and candidate matching by clusters (`EmbTruthMatch.h`); `kfp/` = KFParticle macros |
| `maps/` | TPC distortion maps `fwd<run>_static_<tag>.root` and segment maps made in the clone (not tracked). Those of the prepared runs are on shared disk (`SHAREDIR`) |
| `tables/` | drift-velocity and merge-shift lines of runs prepared in the clone (not tracked). The tables of the prepared runs and the silicon and TPC hit-shift tables are on shared disk (`SHAREDIR`) |
| `masks/` | occupancy files and TPC dead-pad masks `tpcdead_<run>.txt` made in the clone (not tracked). The masks of the prepared runs are on shared disk (`SHAREDIR`) |
| `prep/` | per-run inputs of a new run: `job_prep.sh` + `prep.job` (occupancy, InitRun values, maps), mask and map-list tools |
| `diag/` | diagnostics run on chunk outputs (merge-shift measurement `dzdata.sh`, bias splits, cluster residuals) |
| `util/` | `localio.sh` (job I/O on the worker scratch disk), `HistogramTools.h` |

Outputs go to `out/<run>/<chunk tag>/` (or `EMBOUT` of the config), Condor logs to `run/logs/` and
`prep/logs/`. None of them is tracked.

**Code style.** The macros and headers written for this package follow the repository style with a
120-column limit (`TrkEmbedding/.clang-format`; `clang-format -style=file -i <file>`), the shell
scripts `shfmt -i 2 -ci -bn`, the Python tools `black -l 120`. The pass-2 macro sets, `ana/kfp/`,
`sim/G4Setup_sPHENIX.C`, `config/cuts.h` and `config/binning.h` keep the layout of the macros they
are copies of, so that a `diff` against the original shows only the embedding changes.

## Quick start: generating an embedding sample

Everything runs at SDCC with a normal sPHENIX account: the releases come from cvmfs, the data DSTs
are read in place, and there is nothing to compile. The commands are for bash. A sample is a set of
Condor jobs; each job ("chunk") embeds into NEV events of one data segment and writes one output
directory.

### 1. Get the package

Put the clone on a shared disk that the Condor workers see (`/sphenix/user/<you>`,
`/sphenix/tg/...`), not on `/tmp`: the jobs read the macros, maps and tables from the clone.

```bash
git clone -b 412-tracking-embedding https://github.com/sPHENIX-Collaboration/analysis.git   # drop -b once the branch is merged
cd analysis/TrkEmbedding
```

### 2. Choose a run that is prepared

The default reconstruction is ana.591 with CDB tag 2026p007. A run can be embedded when it has a
distortion map, a dead-pad mask and a merge-shift entry; these exist for 105 p+p runs, the runs of
the merge-shift table (shared directory, see [Per-run
inputs](#per-run-inputs-for-ana591--2026p007)):

```bash
T=$PWD; . util/shared.sh; shruns tables/tpcshift_2026p007.txt | tr '\n' ' '      # in the TrkEmbedding directory
```

For another run the job stops with `EMBJOB STOP: run <run> not in tables/tpcshift_2026p007.txt ...`;
make its inputs first ([Preparing a run that is not in the
list](#preparing-a-run-that-is-not-in-the-list)). For the other reconstructions (ana.585 + 2026p006,
ana.581 + 2026p005) only run 79516 has inputs ([Reconstruction release and CDB
tag](#reconstruction-release-and-cdb-tag-pass-2)).

### 3. Write a configuration

Copy the default and edit the copy (all variables: [Configuration](#configuration)).

```bash
cp config/emb.cfg config/my.cfg
```

| Sample | Lines to set in `config/my.cfg` |
|---|---|
| charged pions, 0.2–10 GeV/c | `SPECIES="pi+ pi-"`, `PTMIN=0.2`, `PTMAX=10` |
| K0S, Λ, Λ̄ (the default) | `SPECIES="Kshort Lambda Lambda_bar"` |
| D± → Kππ | `SPECIES="Dplus"`, `PTMIN_Dplus=0.0`, `PTMAX_Dplus=10` (see [Open charm](#open-charm) for the other modes) |
| PYTHIA8 minimum-bias events | `XING_X=pythia_mb` (`SPECIES` and the ranges are then not used) |
| output somewhere else | `EMBOUT=/shared/disk/my_sample` (default: `out/<run>/` in the clone) |

With several species in `SPECIES`, each chunk embeds one of them, rotating with (segment + chunk)
over the list.

### 4. Make the chunk list

One line per job: `run segment chunk`. `run/mklist.sh RUN [STEP] [NCHUNK]` writes the chunks
0..NCHUNK−1 of every STEP-th data segment of the run (defaults 10 and 5):

```bash
bash run/mklist.sh 81566 10 5 > run/lists/my_81566.txt      # 2,940 segments x 5 chunks; the counts are printed
head -200 run/lists/my_81566.txt > run/lists/my_81566_first200.txt
```

- A data segment has 1,000 events. Chunk c of a job with NEV events (default 200) takes events c×NEV
  to (c+1)×NEV−1, so NCHUNK × NEV must not exceed 1,000.
- Each event gets at most two particles: one at the crossing-0 vertex with the most tracks
  (minimum-bias triggered events only) and one at a vertex of crossings 1–359. Events without such a
  vertex are skipped. Particles in the efficiency denominator (vertex |z| < 10 cm) per 200-event π
  chunk: about 150 at crossings 1–359 in every run, and at crossing 0 about 90 (run 79516), 60
  (80913), 45 (81566) and 15 (81556, the highest rate). Size the list from that.
- For run 79516, `bash run/mklist.sh 79516 10 5` gives 18,915 chunks (every 10th segment).

### 5. Test one chunk before submitting many

Either on the node you are logged in to (5 events take 10–15 minutes):

```bash
bash run/job_emb.sh 81566 700 0 5 config/my.cfg       # run, segment, chunk, events, configuration
```

or as a two-line Condor list with `NEV=20` (next step). The chunk log
`out/<run>/<tag>/log_<tag>.txt` (tag = `w<species><run>_s<segment>_c<chunk>`) must end with
`EMBJOB END <tag> rc 0` and contain:
- `EMBJOB config ...`: the releases, CDB tag, map, tables and mask that were used;
- `EMBJOB TPC time-bin shift 8 (table ...)`;
- `PASS1 ... rc 0` twice (crossing 0 and crossings 1–359) and `PROD ... rc 0` for the two
  reconstruction steps;
- the summary of the species: `TRKEFF ... generated N | matched track N` (π, K, p), `EFFEMB ...`
  (V0) or `EFFD generated N | KFP candidates N | matched candidates N` (charm).

### 6. Submit

From `run/`: the jobs take the package location from the directory `condor_submit` is called in.

```bash
cd run; mkdir -p logs /tmp/log_$USER                  # Condor output files and the Condor user log
condor_submit emb.job LST=lists/my_81566_first200.txt CFG=config/my.cfg
```

- Options on the command line: `CFG=<configuration>` (absolute, or relative to the package; default
  `config/emb.cfg`), `NEV=<events per chunk>` (default 200), `MEM=` (default 4GB), `DISK=` (default
  4GB).
- **Cost** (π± chunks of 200 events on Condor): 2–3 h and about 90 MB per chunk for run 79516, 3–3.5
  h for 80913 and 81566, 4.5–7.5 h and about 180 MB for the high-rate run 81556. Charm chunks take
  longer (candidate step, see [Open charm](#open-charm)).
- **Data vertices.** By default the particles are placed at vertices of the production track file
  (`VTXSRC`, see [Configuration](#configuration)). Runs without production tracks in the chosen
  reconstruction (79516 for ana591_2026p007) get their data vertices from a pre-pass inside the job
  (`PREPASS` line in the log, about 12 minutes); nothing to set.
- All files of a chunk are written on the worker's scratch disk and copied to the output directory
  when the job ends, so a running job shows no output; follow it with `condor_q`.
- **Condor check of this layout** (2026-12-24): two chunks of 20 events with the default
  configuration, run 79516 segment 100 and run 81566 segment 700, submitted as above with `NEV=20`,
  ended with rc 0 after 42 and 26 minutes with 12 and 16 MB of output.

### 7. Check the result and resubmit what failed

A chunk is good when its log ends with `rc 0`. List the chunks of a list that are not:

```bash
cd run
while read r s c; do
  grep -qs "EMBJOB END.* rc 0" ../out/$r/w*${r}_s$(printf %05d $s)_c$c/log_*.txt || echo $r $s $c
done < lists/my_81566_first200.txt > lists/redo.txt       # with EMBOUT: replace ../out/$r by that directory
condor_submit emb.job LST=lists/redo.txt CFG=config/my.cfg
```

| Job return code | Meaning | Where to look |
|---|---|---|
| 2 | configuration or a missing input (map, mask, table, data DST) | the `EMBJOB STOP: ...` line in `run/logs/<run>_<seg>_<chunk>.out` or in the chunk log |
| 3 | `EMBJOB STOP: no events`: the chunk lies beyond the end of the segment | nothing to redo |
| 4 | pass 1 (simulation) failed | chunk log, `PASS1` lines |
| 5 | pass 2 (reconstruction) gave no output | chunk log, `PROD` lines |
| 6 | an analysis output is missing | chunk log |
| 1 | copying the outputs back failed (disk full or quota) | `run/logs/*.out` |

If every job ends within seconds with `EMBJOB STOP: no events` and ROOT prints
`fatal error: cannot open file '/gpfs/mnt/gpfs02/...'`, the GPFS02 file system is unavailable at the
site; wait and resubmit.

### 8. Use the output

One directory per chunk:

| File | Content |
|---|---|
| `log_<tag>.txt` | configuration, return code and time of every step, summary lines |
| `eff0_<tag>.root`, `effx_<tag>.root` | efficiency histograms for crossing 0 and crossings 1–359 (π, K, p and V0 species) |
| `kfp_pipi_<tag>.root`, `kfp_ppi_<tag>.root` | KFParticle candidates of the V0 species (data + embedded) |
| `kfp_<channel>_<tag>.root`, `dmatch_<tag>.root` | charm candidates and their truth matching ([Open charm](#open-charm)) |
| `emb_<tag>.root` | DST of the reconstructed events with the embedded particles (tracks, vertices, seeds): input for your own analysis |
| `side0_<tag>.txt`, `sidex_<tag>.txt` | truth of the embedded particles |
| `sim0_<tag>.root`, `simx_<tag>.root` | simulated hits before merging |
| `vtx0_<tag>.txt`, `vtxx_<tag>.txt`, `pairs_<tag>.root` | data vertices of the segment and the pairing of data events with simulated events |
| `hijsel_<tag>.txt` | HIJING modes: the events of the sample used by the chunk |
| `effv0x_<tag>.root`, `efftrkx_<tag>.root`, `sidev0x_<tag>.txt`, `sidetrkx_<tag>.txt` | PYTHIA and HIJING minimum-bias / V0 modes: V0 and single-track efficiency of the collision and their truth lists |
| `truth_<tag>.root` | with `EMBTRUTH` = 1, 2 or 3 (default 1): truth association by clusters, see [Outputs by `EMBTRUTH` mode](#outputs-by-embtruth-mode) |

Add the chunks and divide numerator by denominator:

```bash
hadd -f eff0_pip.root out/81566/wpip81566_*/eff0_*.root       # species key in the tag: pip, pim, Kp, Km, proton, antiproton, Kshort, Lambda, Lambda_bar
```
```cpp
// root -l eff0_pip.root        single tracks: den_ = generated, num_ = matched, numq_ = matched + quality cuts; vs pT, eta, y, phi
TH1* e = (TH1*) numq_vspT->Clone("eff"); e->Divide(numq_vspT, den_vspT, 1, 1, "B"); e->Draw();
```

- V0 files: `num_<species>_vs<variable>` / `den_<species>_vs<variable>` with species `K_S0`,
  `Lambda0`, `Lambda0bar`; `numw_` = with the full data cuts including the crossing window.
- The `_vtx` histograms count only particles placed at a found data vertex. The single-track files
  also hold the tree `gen` (one entry per generated particle) for other cuts or binning.
- What the matching and the cuts are: [What one chunk does](#what-one-chunk-does).

## Configuration

The default configuration file is `config/emb.cfg`. It uses bash syntax. The job reads it at start;
a different file can be passed as the 5th job argument.

| Key | Default | Meaning |
|---|---|---|
| `SPECIES` | `"Kshort Lambda Lambda_bar"` | particles to embed |
| `PTMIN`, `PTMAX` | 0.3, 6.0 | generated pT range in GeV/c |
| `YMIN`, `YMAX` | −1.1, +1.1 | generated rapidity range |
| `LXY` | 4.5 | V0 species: maximum true decay length L_xy in cm |
| `EMBOUT` | `out/<run>/` in the package | output directory of the sample |
| `SHAREDIR` | set in `util/shared.sh` | shared directory with the maps, masks and tables |
| `VTXSRC` | `prod` | where the target vertices come from |
| `VTXRECO` | the finder of the target vertices | vertex finder of pass 2 |
| `VTXPICK` | `list` | rule of the target pick at crossings 1–359 |
| `VTXMINTRK` | 2 | minimum track count of a target vertex |
| `XING_X` | `particle` | what is embedded at crossings 1–359 |
| `PY_CARD` | `Detroit_Tony` | PYTHIA8 card of the PYTHIA modes |
| `PY_SIG_CARD` | the card of the species | PYTHIA8 card of `pythia_sig` |
| `PY_PLACE` | `extra` | where the PYTHIA or HIJING event is put |
| `EMBNODATA`, `EMBDATAONLY` | off | reference samples (simulation only, data only) |
| `EMBTRUTH` | 1 (off with `EMBDATAONLY`) | truth association of the embedded particles: 0 = off, 1 = by clusters, see [Truth association by clusters](#truth-association-by-clusters); 2 = also the official truth maps, 3 = the same with full tracks kept, see [Truth association by the official maps](#truth-association-by-the-official-maps) |
| `EMBTRUTHSLIM` | off | 1 = with `EMBTRUTH`, the saved simulation files lose the Geant4 hits and the hit association after pass 2, see [Truth association by clusters](#truth-association-by-clusters) |
| `REL_RECO`, `DBTAG` | `ana.591`, 2026p007 | release and CDB tag of pass 2, see [Reconstruction release and CDB tag](#reconstruction-release-and-cdb-tag-pass-2) |
| `TPCDEAD` | `own` | dead-pad list, see [Per-run inputs](#per-run-inputs-for-ana591--2026p007) |

The keys in detail:

### Particles and kinematics

- **`SPECIES`:** the particles to embed. Choices:
  `pi+ pi- K+ K- Kshort proton antiproton Lambda Lambda_bar`, and the charm modes
  `Dplus D0 Dstar Ds Dplus_phipi Lc` (see [Open charm](#open-charm)).
  - `Kshort_hf` is the K0S of the heavy-flavour analyses, with its own generator, candidate
    selection and matching (see
    [Samples of the heavy-flavour analyses](#samples-of-the-heavy-flavour-analyses)).
  - With several species listed, each chunk embeds one of them. The species rotates with
    `(segment + chunk) % N` over the list.
  - Default: `"Kshort Lambda Lambda_bar"`.
- **`PTMIN`, `PTMAX`:** generated pT range in GeV/c, flat in pT. Default 0.3–6.0.
- **`YMIN`, `YMAX`:** generated rapidity range, flat in y. Default −1.1 to +1.1.
- **Per-species overrides:** `PTMIN_<key>`, `PTMAX_<key>`, `YMIN_<key>`, `YMAX_<key>`, with
  `<key>` = `pip`, `pim`, `Kp`, `Km`, `proton`, `antiproton`, `Kshort`, `Lambda`, `Lambda_bar`.
- **`LXY`:** V0 species only, the maximum true decay length L_xy in cm. Default 4.5. The V0
  efficiency is for L_xy ≤ LXY.

### Output and shared inputs

- **`EMBOUT`:** output directory of the sample, on a shared disk; the chunk directories are written
  directly into it. Default: `out/<run>/` in the package.
- **`SHAREDIR`:** shared directory with the maps, segment maps (`maps/`), dead-pad masks (`masks/`),
  hit-shift tables and per-run tables (`tables/`). Default:
  `/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared` (`util/shared.sh`). A file in
  `maps/`, `masks/` or `tables/` of the clone is used first.

### Target vertices

- **`VTXSRC`:** where the data vertices come from at which the particles are placed.
  - `prod` (default): the vertex map of the production `DST_TRKR_TRACKS` of the segment, made with
    `PHSimpleVertexFinder`. A segment without that file gets the pre-pass of `simple`.
  - `simple`: a pre-pass in the job, the track-fit macro on the production seeds of the chunk's
    events, with `PHSimpleVertexFinder`. It gives the production vertices back (20 events of run
    81566: identical target lists).
  - `ivf`: the same pre-pass with the Acts iterative vertex finder (`PHActsIterativeVertexFinder`,
    settings of `Trkr_Reco.C`). ana.591 macros only; with another release the job stops (rc 2).
  - The pre-pass adds about 10 minutes to a chunk (run 81566).
- **`VTXRECO`:** the vertex finder of pass 2, `simple` or `ivf`. Default: the finder of the target
  vertices, i.e. `simple` for `VTXSRC=prod` and `simple`, `ivf` for `VTXSRC=ivf`.
  - The job stops (rc 2) if `VTXRECO` names the other finder: the particle would sit at a vertex of
    one finder in an event reconstructed with the other.
  - The data production used `PHSimpleVertexFinder`. A sample made with `ivf` applies only to data
    re-vertexed with the iterative finder.
  - The chunk log names both:
    `EMBJOB data vertices from <file> | VTXSRC=..., <finder> | pass 2 vertex finder (VTXRECO=...): <finder>`.
- **`VTXPICK`:** rule of the random target pick at crossings 1–359, `list` (default), `score` or
  `weight`.
  - `list`: entry `floor(u·N)` of the list of the N vertices with at least 2 tracks, `u` fixed per
    event. Any vertex added to or dropped from the list can change the pick.
  - `score`: every vertex gets a pseudo-random score from the event number, its crossing and its z
    in 1 cm bins; the highest score wins. The pick changes only if the winning vertex itself appears
    or disappears.
  - `list` and `score` are uniform over the vertices. With the production vertices against those of
    the iterative finder (run 81566, segment 700, 60 events), the same vertex is picked in 29 events
    with `list` and in 52 with `score`.
    - `weight`: as `score`, but the score u of a vertex with n tracks becomes u^(1/n), so that a
      vertex is picked with a probability proportional to its track count within the event. This is
      closer to where K0S are found in data: in run 81566 (4.8 million K0S candidates at crossings
      1–359, side bands subtracted; targets from 30 segments) 8.4% of the K0S sit on 2-track
      vertices, against 25.9% of the uniform targets and 11.0% of the weighted ones; the mean track
      count is 7.6, 5.1 and 7.1. The pick can change when the track count of the winning vertex or
      of a competing one changes.
  - The three rules give different targets; keep one setting within a sample.
- **`VTXMINTRK`:** minimum track count of a target vertex, in both crossing classes. Default 2, i.e.
  every vertex. The count is that of the data vertex before embedding; events without such a vertex
  get no particle and are not in the efficiency denominator. With 3, the 2-track vertices (21% of
  the targets at crossings 1–359, 13% at crossing 0; their efficiency is under [What one chunk
  does](#what-one-chunk-does)) are no longer used: at crossings 1–359 another vertex of the event is
  picked, at crossing 0 the event gets no particle.

### PYTHIA mode

- **`XING_X`:** what is embedded at crossings 1–359.
  - `particle` (default): one particle of the chunk's species, as at crossing 0.
  - `pythia_mb`: a PYTHIA8 inelastic p+p event at 200 GeV.
  - `pythia_v0`: a PYTHIA8 event with at least one trigger particle.
  - In `pythia_mb` and `pythia_v0`, strange hadrons are left to Geant4 to decay.
  - `pythia_sig`: a PYTHIA8 event that contains the chunk's species (`Dplus`, `D0`, `Ds`, `Lc`,
    `Dstar` or `Kshort_hf`), decayed by PYTHIA. It is the one PYTHIA mode that uses `SPECIES`; see
    [Samples of the heavy-flavour analyses](#samples-of-the-heavy-flavour-analyses).
- **`PY_CARD`:** the PYTHIA8 card for `pythia_*`.
  - `Detroit_Tony` (default): `config/pythia8_MB_Detroit_Tony_K0decay.cfg`, the Detroit tune.
  - `CR2ALICE`: `config/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg`, Monash with the ALICE QCD-based
    colour reconnection (mode 1, junctions on) and ALICE-tuned string parameters.
  - Any other value is taken as a card file name in `config/` or as an absolute path.
  - For a non-default card, the card name is added to the chunk tag (e.g. `wPYmbCR2ALICE79516_s…`),
    so samples with different cards do not overwrite each other.
  - **With `pythia_*`, nothing is embedded at crossing 0, and
    `SPECIES`/`PTMIN`/`PTMAX`/`YMIN`/`YMAX` are not used.**
- **`PY_TRIG_PIDS`, `PY_TRIG_PTMIN`, `PY_TRIG_YMAX` (and optional `PY_TRIG_ETAMAX`):** the
  `pythia_v0` trigger, i.e. any of these PDG ids above the pT threshold and within |y| (and |η| if
  set). Default: K0S, Λ, Λ̄, pT > 0.5 GeV/c, |y| < 1.1, no η cut.
- **`PY_TRK_PTMIN`, `PY_TRK_PTMAX`, `PY_TRK_YMAX`:** the range of charged primaries counted in the
  PYTHIA single-track efficiency. Default 0.2–6 GeV/c, |y| < 1.1.
- **`PY_SIG_CARD`:** the card of `pythia_sig`, a file in `config/` or an absolute path. Default:
  the card of the species, listed in
  [Samples of the heavy-flavour analyses](#samples-of-the-heavy-flavour-analyses). A card given
  here is added to the chunk tag.
  `PY_CARD` is not used in this mode.
- **`PY_PLACE`:** where the PYTHIA event of any `pythia_*` mode is put.
  - `extra` (default): as an additional collision (`ana/vtxdumppy.C`). The crossing is drawn
    uniformly among the filled bunches in 1–359, the position is that of a random data vertex of
    the segment with at least 6 tracks (of any event). Crossing and position do not depend on the
    vertices of the event; `VTXPICK` and `VTXMINTRK` are not used. The pick is fixed per event.
    The vertex of the PYTHIA event is then found from its own tracks, as for a real collision.
  - `vertex`: on top of a data collision, at a data vertex of the event in crossings 1–359,
    picked as for a particle (`VTXPICK`, `VTXMINTRK`). The data collision adds a second
    underlying event at the same point.
  - `vertex` was the default until 2026-12-28: samples made before without the key used it.
  - With `XING_X=particle` the key is not used; the job stops (rc 2) for an explicit `extra`.
- **`EMBTRUTH`** (default 1) works in every PYTHIA mode, with 1, 2 and 3, see
  [Truth association by clusters](#truth-association-by-clusters).

### HIJING modes (O+O)

For O+O runs, `XING_X` can put an event of the official O+O HIJING sample at crossings 1–359. The
modes are for O+O only: the job stops (rc 2) for a p+p run.

- **`XING_X`:**
  - `hijing_mb`: one HIJING event.
  - `hijing_v0`: one HIJING event with at least one trigger particle (`PY_TRIG_PIDS`,
    `PY_TRIG_PTMIN`, `PY_TRIG_YMAX`, as for `pythia_v0`; `PY_TRIG_ETAMAX` is not used).
  - `hijing_sig`: a HIJING event plus one decay of the chunk's species from the package generator
    at the same vertex. `SPECIES` is an open-charm species or `Kshort_hf`; kinematic range, truth
    and analysis are those of the species.
  - `hijing_pysig`: a HIJING event plus a PYTHIA8 event that contains the chunk's species, at the
    same vertex. Species, card and trigger are those of `pythia_sig`.
  - In `hijing_mb` and `hijing_v0`, `SPECIES`/`PTMIN`/`PTMAX`/`YMIN`/`YMAX` are not used, and the
    chunk makes the outputs of `pythia_mb`: KFParticle, the V0 efficiency and the single-track
    efficiency of the charged primaries (`PY_TRK_*`), with truth from the Geant4 truth.
  - Nothing is embedded at crossing 0 in any of the four modes.
- **`HIJ_CENT`:** centrality class `"lo-hi"` in whole percent, default `"0-100"`.
- **`HIJ_CENTBY`:** what the class is cut on.
  - `mbd` (default): the MBD centrality of the event, determined as for data. Every event of the
    sample has a centile from the official simulation of the sample (run 35, full detector): the
    MBD output of that simulation, passed through `MinimumBiasClassifier` (species O+O, simulation
    calibration, CDB tag `MDC2`) and `CentralityReco`. A class holds the events with
    lo < 100 × centile ≤ hi.
  - Only events that pass the minimum-bias selection have a centile (85.5% of the sample). The
    others are never embedded with `mbd`, also for `"0-100"`.
  - The HIJING event is an additional collision: its class says how the MBD would classify that
    collision, not the class of the triggered data event.
  - `b`: percentiles of the sample's impact-parameter distribution
    (`config/hijing_oo_centrality.txt`, from 100,000 events). These are generator-level classes,
    not the centrality of the data. This was the meaning of `HIJ_CENT` until 2026-12-28.
  - The centile tables (`hijing/hijing_oo_mbd_<NN>.txt.gz`, one per HepMC file) are on shared disk,
    see [Per-run inputs for ana.591 + 2026p007](#per-run-inputs-for-ana591--2026p007). Without them the
    job stops (rc 2).
- **`HIJ_B`:** impact-parameter range `"bmin-bmax"` in fm, used instead of `HIJ_CENT` when set.
- **`HIJ_DIR`:** directory of the HepMC sample. Default
  `/sphenix/lustre01/sphnxpro/mdc2/sHijing_HepMC/OO` (100 files, 0–15 fm).
- **Placement:** `PY_PLACE` as for the PYTHIA modes; the default is `extra` (an additional
  collision).
- **Events of a chunk:** `sim/hijsel.py` reads the sample from a file and an offset that follow
  from run, segment and chunk, and keeps the first events in the class (and with the trigger).
  The list is saved as `hijsel_<tag>.txt` (file, event, impact parameter, charged multiplicity
  in |η| < 1.1, trigger particles; with `HIJ_CENTBY=mbd` also the centile).
- **Simulation:** the events go through the HIJING flip and Fermi-motion afterburners, as in the
  official O+O production; no flow and no added strangeness. Strange hadrons are left to Geant4
  to decay. In `hijing_pysig` the afterburners act on the HIJING event only.
- **Chunk tag:** `wHJmb`, `wHJv0`, `wHJsig<species>` or `wHJpy<species>`, followed by the class
  (`m0t10` for `HIJ_CENT="0-10"` by MBD centrality, `c0t10` by impact parameter, `b…` for
  `HIJ_B`), e.g. `wHJmbm0t1082690_s00912_c0` and `wHJmbc0t1082690_s00912_c0`.
- **`EMBTRUTH`** (default 1) works in every HIJING mode, with 1, 2 and 3, see
  [Truth association by clusters](#truth-association-by-clusters). With 2 or 3 the embedded DST
  also holds the Geant4 hits of the whole collision: 5.6 or 7.9 times larger in `hijing_mb` 0–10%.
- **Status:** tested with 5-event chunks of run 82690 (2026-12-28). No efficiency is quoted yet.

### Reference samples

- **Reference samples from the same chain: `EMBNODATA`, `EMBDATAONLY`** (in the config or the
  environment; default off, `0` or a commented line = off; the job stops if both are set).
  - **`EMBNODATA=1`, simulation only.** The embedded hits are merged as usual, so the crossing, the
    INTT timing, the MVTX strobe, the dead-pad mask and the dead INTT ladders still come from the
    data event. Then every data hit is removed, and the reconstruction and the efficiency step run
    on the embedded particles alone. An embedded hit on the same pixel, strip or pad-time bin as a
    data hit is removed with it (1–2% of the embedded hits in the tests). Chunk log:
    `EMBJOB EMBNODATA=1: simulation only ...` and
    `EMBMERGE3 EMBNODATA: removed data hits N ; embedded hits lost with them M`.
  - **`EMBDATAONLY=1`, data only.** No simulation and no embedded hits: the data events of the chunk
    are reconstructed by the same pass-2 macros. Output: the track DST `emb_<tag>.root`, the vertex
    lists and the log; no efficiency or KFParticle step. `SPECIES` and the pT / rapidity ranges are
    not used (the species still appears in the chunk name).
  - **Tests** (2026-12-24, run 79516 segment 100, this checkout, one chunk each, interactive):

    | setting | events | result |
    |---|---|---|
    | both set | 5 | job stops at once, `EMBJOB STOP: EMBNODATA and EMBDATAONLY are both set` |
    | both `0`, π± | 5 | normal embedding: matched 3 of 4 (crossing 0), 3 of 4 (crossings 1–359) |
    | `EMBDATAONLY=1`, π± | 5 | rc 0; no pass 1, no efficiency files |
    | `EMBDATAONLY=1`, `XING_X=pythia_mb` | 5 | rc 0; no pass 1, no analysis files |
    | `EMBNODATA=1`, `XING_X=pythia_mb` | 20 | rc 0; 46 of 63 charged primaries matched to a track (0.73); 3,535,273 data hits removed, 1,493 embedded hits lost with them |
    | `EMBNODATA=1`, π± | 20 | rc 0, but matched only 1 of 9 (crossing 0) and 0 of 16 (crossings 1–359) |
    | `EMBNODATA=1`, `EMBTIER2=1`, π± | 20 | rc 0; matched 7 of 9 (crossing 0) and 15 of 16 (crossings 1–359) |

  - **`EMBNODATA` with single particles needs `EMBTIER2=1`.** Before TPC clustering,
    `TpcCrossingFinder` gives every TPC track candidate a crossing and a tier: 0 or 1 if the
    crossing has a silicon vertex, 2 if it is known only from the INTT timing. `Tpc_PolyClusterizer`
    accepts tiers 0 and 1 by default, so a candidate in a crossing without silicon vertex gets no
    clusters and no TPC seed. A silicon vertex needs two silicon tracks: an isolated embedded
    particle never has one, a PYTHIA collision usually does, and in the normal embedding the
    particle sits at a data vertex. `EMBTIER2=1` (config or environment; `[emb-ref]` in `job_emb.sh`
    and `reco/prod_ana591_2026p007/poly_emb591.C`, ana.591 macros only) sets the accepted tier to 2.
    Same 20 events and seeds: TPC seeds 2 → 33 (silicon seeds 31 in both), matched pions 1 → 22 of
    25 (7 of 9 at crossing 0, 15 of 16 at crossings 1–359; 19 pass the quality cuts). This is NOT
    the production setting: the production reconstructs no TPC track in a crossing without silicon
    vertex, so an efficiency made with `EMBTIER2=1` is that of a different reconstruction. Without
    it the job writes a warning into the chunk log. The data-only output was not compared with the
    production tracks of the same events.
  - **Simulation-only samples of the PYTHIA and HIJING modes.** `EMBNODATA=1` works with every
    `XING_X` mode; add it to the config of the mode and give the sample its own `EMBOUT` (the chunk
    tag does not change, so the chunks would overwrite the embedded ones of the same run). Crossing,
    INTT timing, MVTX strobe, dead masks and vertex positions still come from the data run; nothing
    is put at crossing 0 in these modes. The event of the mode has its own silicon vertex, so
    `EMBTIER2` is not needed. Examples (on top of `config/emb.cfg`):

    | sample | run | keys |
    |---|---|---|
    | PYTHIA V0 | p+p, e.g. 79516 | `XING_X=pythia_v0` (or `pythia_mb`), `PY_TRIG_*` as needed, `EMBNODATA=1`, `EMBOUT=...` |
    | PYTHIA charm | p+p | `XING_X=pythia_sig`, `SPECIES=Dplus` (or `D0`, `Ds`, `Lc`, `Dstar`, `Kshort_hf`), `PY_TRIG_PTMIN=...`, `EMBNODATA=1`, `EMBOUT=...` |
    | HIJING V0 | O+O, e.g. 82690 | `XING_X=hijing_v0` (or `hijing_mb`), `HIJ_CENT="lo-hi"`, `EMBNODATA=1`, `EMBOUT=...` |
    | HIJING charm | O+O | `XING_X=hijing_pysig` (HIJING + PYTHIA charm event) or `hijing_sig` (HIJING + one generated decay), `SPECIES=...`, `HIJ_CENT="lo-hi"`, `EMBNODATA=1`, `EMBOUT=...` |

    For charm, do not use the single-particle species (`SPECIES=Dplus` with `XING_X=particle`) with
    `EMBNODATA`: an isolated decay has no silicon vertex and needs `EMBTIER2=1`, which is not the
    production reconstruction (above).

    Tests (2027-01-01, checkout `d69b59c9c`, interactive, one 5-event chunk each; p+p run 79516
    segment 100, O+O run 82690 segment 21; `EMBTRUTH=1`, `HIJ_CENT="0-100"`, `SPECIES=Dplus` for the
    charm modes, `PY_TRIG_PTMIN=0.5`):

    | `XING_X` | result |
    |---|---|
    | `pythia_v0` | rc 0, 736 s; 897,717 data hits removed, 549 embedded hits lost with them; charged primaries 24 of 29 matched to a track (0.83), truth match 24; 7 primary K0S, 2 Λ, 2 Λ̄ in Geant4, 1 in the V0 fiducial charged channel, no candidate |
    | `pythia_sig` | rc 0, 687 s; 897,717 data hits removed, 1,301 embedded hits lost; 5 generated D±, no KFParticle candidate with the production cuts |
    | `hijing_v0` | rc 0, 846 s; 2,842,904 data hits removed, 1,255 embedded hits lost; charged primaries 54 of 81 matched (0.67), truth match 57; 1 K0S and 1 Λ in the V0 fiducial charged channel, the Λ found and matched |
    | `hijing_pysig` | rc 0, 817 s; 2,842,904 data hits removed, 4,277 embedded hits lost; 5 generated D±, no KFParticle candidate |

    The four modes run through simulation, reconstruction, candidates and truth. Five events show
    neither a V0 nor a charm efficiency; in particular no D± candidate was found (D± pT from
    0.5 GeV/c, production cuts), so the charm candidate step on simulation-only events is not yet
    checked on a matched candidate.

### Outputs by `EMBTRUTH` mode

Each mode adds to the one before; what a lower mode writes is not changed.

| `EMBTRUTH` | added outputs | file sizes |
|---|---|---|
| 0 (off) | the outputs of the species and mode ([8. Use the output](#8-use-the-output)); kinematic matches only (`TRKEFF`, `EFFEMB`, `EFFD` lines) | – |
| 1 (default) | **`truth_<tag>.root`**: trees `ctruth` (cluster ↔ particle), `ptruth` (embedded primaries), `struth` (secondaries with clusters), `tassign` (truth particle of every fitted track). **Single-track efficiency** (`eff0_`/`effx_`, `efftrkx_`): `gen` branches `tid`, `pnm`/`pni`/`pnt`, `cn`/`cnm`/`cni`/`cnt`, `ctot`, `csame`, `cq`, `crpt`. **V0 efficiency** (`eff0_`/`effx_` of the V0 species, `effv0x_`): histograms `numc_*`. **Charm / `Kshort_hf`** (`dmatch_`): `gen.dtrk`, `cand.cmatched`, `cand.cgen`. **Log:** `EMBTRUTH events`, `TASSIGN`, `TRKEFFC`, `EFFEMBC`, `EFFDC`. The embedded DST and `kfp_*` do not change | simulation files keep the Geant4 hits (3–5% larger, central HIJING 2.6×) unless `EMBTRUTHSLIM=1`; truth file 70 kB (200 single particles) to about 1 MB (100 HIJING events) per chunk |
| 2 | **Embedded DST**: `SvtxPHG4ParticleMap`, `PHG4ParticleSvtxMap`, `G4TruthInfo`, `G4HIT_MVTX`/`INTT`/`TPC`, `TRKR_HITTRUTHASSOC`; the tracks stay slim (as with 0). **`kfp_*`**: KFParticle truth branches `track_N_true_*`. **Log:** `EMBTRUTHNODES`, `EMBTRUTHMAPS`. The QA KFParticle histograms of the track-fit stage are empty | embedded DST +2–6% (single particles), 5.6× (central HIJING) |
| 3 | as 2, with full tracks in the embedded DST (`SvtxTrack_v4`, seed pointers, per-cluster states); KFParticle selects slightly differently on them | embedded DST 3.5–4× (single particles), 7.9× (central HIJING) |

Details: [Truth association by clusters](#truth-association-by-clusters) (1) and
[Truth association by the official maps](#truth-association-by-the-official-maps) (2, 3).

### Truth association by clusters

`EMBTRUTH=1` adds the association of the official truth evaluation, fitted track → seed → cluster →
hit → Geant4 hit → particle, next to the kinematic matches of the efficiency macros. It is the
default (2026-12-31): without the key, or with it empty, a chunk runs with `EMBTRUTH=1` and the log
says so (`EMBJOB EMBTRUTH not set: 1`); `EMBTRUTH=0` turns it off. It works with every species and
`XING_X` mode and with the three macro sets; with `EMBDATAONLY` (no simulation) the default is off
and an explicit 1, 2 or 3 stops the job (rc 2). With the key off nothing changes; with it on, the
tracks, candidates and kinematic results are those of a job without it.

- **Pass 1** keeps `TRKR_HITTRUTHASSOC` and the MVTX, INTT and TPC Geant4 hits in the simulation
  files (3–5% larger).
- **Merge** (`reco/EmbMerge3.h`): every embedded hit that reaches the data hit container is recorded
  with the simulation hit it came from. The merge changes the hit keys (MVTX strobe, INTT time
  bucket, TPC time bin), drops masked hits and adds to existing data hits, so the keys of the
  simulation cannot be used after it.
- **Pass 2** (`reco/EmbTruth.h`, after the clustering of the seeding macro) writes
  `truth_<tag>.root`, about 70 kB per 200-event chunk:
  - `ctruth`: one entry per cluster and particle with a hit in it. `seq` = data event, `src` = 0
    (crossing-0 particle) or 1 (crossings 1–359), `trkid` = Geant4 track id (positive: primary,
    negative: secondary), `ckey` = cluster key, `det` = 0 MVTX, 1 INTT, 2 TPC.
  - `ptruth`: one entry per embedded primary: momentum, hits kept by the merge (`hm`, `hi`, `ht`)
    and clusters with one of its hits (`nm`, `ni`, `nt`).
  - `struth`: one entry per secondary (Geant4 track id < 0) with at least one cluster: parent,
    pid, momentum and production point, clusters (`nm`, `ni`, `nt`). Decay daughters of Geant4
    decays (strange hadrons of PYTHIA and HIJING) are secondaries.
- **Truth of the fitted tracks** (`ana/trkassign.C`, after pass 2): adds the tree `tassign` to the
  truth file, one entry per fitted track with a cluster of an embedded particle: `track_id`
  (`SvtxTrackMap` key = KFParticle `track_N_track_ID`), `src`, `trkid` of the particle with most
  clusters on the track's silicon and TPC seeds, `n` (its clusters there), `tot` (all clusters of
  the track). Log line `TASSIGN`.
- **Efficiency** (`ana/trkeff.C`): for each generated particle, the fitted track with most of its
  clusters, counted on the silicon and the TPC seed of the track.
  - New branches of the `gen` tree: `tid`; `pnm`, `pni`, `pnt` (clusters of the particle in the
    event); `cn` = `cnm` + `cni` + `cnt` (its clusters on that track); `ctot` (all clusters of that
    track); `csame` (1 = the track of the kinematic match); `cq`; `crpt`.
  - The chunk log gets a `TRKEFFC` line. The `TRKEFF` line, the histograms and the other branches
    are those of a job without the key.
- **Candidates** (`ana/EmbTruthMatch.h`, used by `ana/effemb3t.C`, `ana/effD2.C`, `ana/effKs.C`):
  a candidate is matched by clusters when each of its daughter tracks takes more than half of its
  clusters from a different daughter of the same generated decay (the generated daughter is found
  in `ptruth`, then `struth`, by pid and momentum within 1%). Added next to the kinematic match:
  - V0 (`effemb3t.C`, V0 species and the PYTHIA / HIJING V0 efficiency): histograms `numc_*` and
    an `EFFEMBC` line per species (generated, both daughters in the truth table, matched by
    clusters, kinematically, both).
  - Open charm and `Kshort_hf` (`effD2.C`, `effKs.C`): `gen.dtrk` (G4 ids of the daughters),
    `cand.cmatched` and `cand.cgen`, and an `EFFDC` line.
  - A generated decay in an event without a target vertex is not merged and has no truth entry
    (counted in "generated", not in "in the truth table"); so is a decay whose daughters leave no
    hit.

Check on run 81566 (8 π± chunks of 200 events, 2026-12-28). Cluster match = more than half of the
track's clusters come from the particle.

| | generated | kinematic match | cluster match | both | kinematic only | cluster only |
|---|---|---|---|---|---|---|
| crossing 0 | 369 | 298 (0.808) | 328 (0.889) | 298 | 0 | 30 |
| crossings 1–359 | 1,203 | 932 (0.775) | 979 (0.814) | 928 | 4 | 51 |

- The two matches name the same track for all but one of the pions matched both ways.
- Of the tracks with at least one cluster of the pion, 326 of 342 (crossing 0) and 961 of 1,044
  take more than 90% of their clusters from it.
- 67 of the 81 cluster-only tracks have a pT off by more than 15%: the kinematic match misses
  mis-measured tracks, mostly at high pT (above 4 GeV/c at crossing 0 it finds 102 of 140 pions,
  the cluster match 120).
- 143 of 1,530 pions have no TPC cluster. 76 of them never reach the TPC (no Geant4 hit there). The
  other 67 reach it, but none of their hits ends in a cluster; 29 of these are at the central
  membrane (pions that cross it inside the TPC: 18 of 62). Not understood.
- 1.5% of the embedded hits have no Geant4 hit: TPC noise hits of the simulation that pass the zero
  suppression of the merge.

In the PYTHIA and HIJING modes the collision is the second simulation input (`src` = 1), and the
`[x] TRKEFFC` line and the branches belong to the single-track efficiency of the collision.
Check with 5-event chunks (2026-12-29): with the key on, the fitted tracks and the kinematic
efficiency are those of the same chunk without it (2,046 of 2,046 tracks, `hijing_mb` 0–10%).

| mode | run | generated | kinematic match | majority of a track's clusters | same track |
|---|---|---|---|---|---|
| `hijing_mb` 0–10% | 82690 | 231 | 160 | 178 | 155 |
| `hijing_v0` | 82690 | 237 | 170 | 201 | 169 |
| `pythia_mb` | 81566 | 14 | 9 | 11 | 9 |
| `pythia_v0` | 81566 | 23 | 15 | 16 | 14 |

- The simulation file of the collision keeps the Geant4 hits: 2.6 times larger in `hijing_mb`
  0–10% (30 MB instead of 11 MB for 5 events). The truth table is 0.16 MB, the embedded DST is
  unchanged, the peak memory 3.6 GB instead of 3.5 GB.
- **`EMBTRUTHSLIM=1`** (config; default off; with `EMBTRUTH` = 1, 2 or 3, the job stops (rc 2)
  otherwise): after pass 2, `sim/simslim.C` writes each simulation file again with only the nodes
  of a file made without `EMBTRUTH` (`Sync`, `EventHeader`, `G4TruthInfo`, `TRKR_HITSET`). The copy
  replaces the file only if it has the same number of events; otherwise the full file is kept and
  the log gets a warning. The log gets an `EMBTRUTHSLIM` line per file (events, bytes before and
  after). Pass 2 without `EMBTRUTH` can be rerun from the slim file; with `EMBTRUTH` it needs pass
  1 again.

### Truth association by the official maps

`EMBTRUTH=2` does everything `EMBTRUTH=1` does and also fills the truth maps of the official
evaluation, so that tools that read them work on the embedded DST: `SvtxTruthRecoTableEval` (g4eval)
runs in the fit stage, and KFParticle does its truth matching. It works with every species and
`XING_X` mode and with the three macro sets; with `EMBDATAONLY` the job stops (rc 2). With the key
off nothing changes. `EMBTRUTH=3` is the same with the full tracks kept in the embedded DST.

- **Seeding stage** (`reco/EmbTruthNodes.h`, last module): puts the truth of the embedded particles
  on the node tree of the data event, from the record the merge keeps and the truth nodes of the two
  simulation files.
  - `G4TruthInfo`: particles and vertices of both files. Track ids of the crossing 1–359 file are
    moved by ±1,000,000 (both files count from 1).
  - `G4HIT_MVTX`, `G4HIT_INTT`, `G4HIT_TPC`: the Geant4 hits behind the embedded hits that the merge
    kept.
  - `TRKR_HITTRUTHASSOC`: merged hit → Geant4 hit.
- **Fit stage** (`reco/EmbTruthMaps.h`):
  - The fitter makes full tracks without per-cluster states: the table module follows the seed
    pointers of a track, which slim tracks do not have.
  - `SvtxTruthRecoTableEval` fills `SvtxPHG4ParticleMap` (track → particles) and
    `PHG4ParticleSvtxMap` (particle → tracks).
  - `EmbSlim` then replaces every track by its slim copy, made as the fitter makes slim tracks, so
    the DST holds the tracks of a job without the key.
  - With `EMBTRUTH=3` the fitter keeps the per-cluster states and no slim copies are made: the DST
    holds the full tracks (`SvtxTrack_v4`, seed pointers, states).
  - The chunk log gets an `EMBTRUTHMAPS` line (tracks, tracks with a truth particle).
- **Embedded DST:** the two maps, `G4TruthInfo`, the three Geant4 hit nodes and `TRKR_HITTRUTHASSOC`
  are added.
- **KFParticle** (`ana/kfp/Fun4All_charm_KFP.C` for the open-charm species,
  `ana/kfp/HF_selections_Oct26.C` for the V0 species): `doTruthMatching` is on. The candidate trees
  get the `track_N_true_*` branches (particle id, momentum, production vertex, true primary
  vertex).

Checks on run 81566, segment 700 (2026-12-28), key on against key off:

| | key off | `EMBTRUTH=2` | `EMBTRUTH=3` |
|---|---|---|---|
| π⁺, 5 events: fitted tracks | 1,365 | 1,365, equal in every field | 1,365, equal in id, charge, momentum, crossing, χ², ndf |
| K0S (`Kshort_hf`), 40 events: KFParticle candidates | 126 | 126, equal in mass, decay length, daughter pT and η | 124 |
| embedded DST, π⁺ / K0S | 2.74 / 15.3 MB | 2.80 / 16.3 MB (+2.3% / +6.0%) | 9.49 / 63.4 MB |

- `EMBTRUTH=2` is the form for productions. `EMBTRUTH=3` is for tools that need the full track
  objects; it costs a DST 3.5–4 times larger, and KFParticle selects slightly differently on full
  tracks (124 against 126 candidates in the K0S chunk; cause not traced).
- Full tracks without per-cluster states give no KFParticle candidate at all; that form is not
  offered.
- K0S, 40 events (both keys): 6 candidates have both daughters from one true decay vertex; the
  kinematic match of `ana/effKs.C` finds 5 of them. The sixth is a K0S that decays at r = 15 cm,
  with a 0.11 GeV/c daughter outside the φ window.
- D⁰, 80 events (`EMBTRUTH=3` form): 25 candidates by truth and 25 by the kinematic match, the same
  ones; in 5 of them K and π are swapped relative to the truth.
- The decay daughters of the package generators are Geant4 primaries, so a candidate has no true
  mother (`true_track_history_PDG_ID` = 0). Daughters of one decay are recognised by their common
  true production vertex.
- KFParticle prints `no truth particle for this track (ghost)` for data tracks and
  `can't find PHHepMCGenEventMap`; both are harmless here.
- The production QA KFParticle of the track-fit stage runs before `EmbSlim` and sees full tracks
  without states with `EMBTRUTH=2`: it finds no candidate (QA histograms of that stage only; the
  analysis KFParticle runs on the embedded DST).
- Embedded DST in central HIJING (`hijing_mb` 0–10%, 5 events): 2.9 MB without the key and with
  1, 16.2 MB with 2, 22.8 MB with 3 (the Geant4 hits of the whole collision).

## Reconstruction release and CDB tag (pass 2)

Pass 2 must use the same release and CDB global tag as the data reconstruction the efficiency is
meant for, and the simulation (pass 1) must match that tag's `TRACKINGALIGNMENT` and TPC field
inputs. A mismatch gives a charge-asymmetric pT bias (π⁺ up, π⁻ down).

- **Selection.** `REL_RECO` in the config chooses the release; `DBTAG` overrides the default tag of
  that release. `run/job_emb.sh` sets `DBT` from them and passes it as `dbtag` to the pass-2 macros,
  which do `rc->set_StringFlag("CDB_GLOBALTAG", dbtag)`.

  | `REL_RECO` | default tag | pass-2 macro set in `reco/` | production tracks (vertex dump) |
  |---|---|---|---|
  | `ana.591` | 2026p007 | `prod_ana591_2026p007/` (`poly_emb591.C`, `jobc_emb591.C`) | ana591_2026p007_v001 |
  | `ana.585` | 2026p006 | `prod_ana585_2026p006/` (`poly_emb585.C`, `jobc_emb585.C`) | ana585_2026p006_v001 |
  | `ana.581` | 2026p005 | `prod_ana581_2026p005/` (`poly_emb3.C`, `jobc_emb.C`) | ana581_2026p005_v001 |

  Each set holds the embedding versions of the seeding and track-fit macros of that data production
  (changes marked `[emb]`). The seeding macro of ana585_2026p006 is identical to the ana591_2026p007
  one; the track-fit macros differ. `RECO_MACROS=<set>` in the config runs another set in the
  release: `REL_RECO=ana.585` with `RECO_MACROS=ana581_2026p005` (plus `DBTAG`) is how the ana.585
  results quoted below were made, before the ana585_2026p006 set was added (2026-12-24). Check of
  the new set: one chunk (run 79516, segment 100, 5 events, π⁺) reconstructed under ana.585 with tag
  2026p006 through `prod_ana585_2026p006` and through `prod_ana581_2026p005` gives identical tracks
  (370 of 370). Per-run inputs for 2026p006 (map, hit-shift tables) exist for run 79516 only; there
  is no merge-shift table for this tag (script default 7).

- **Inputs chosen from the tag** (by `job_emb.sh`; the job stops if a table of the tag is missing,
  rather than running with a wrong geometry):
  - silicon hit shift `tables/shift_table_<run>_<tag>.txt` (`sim/SiG4Shift.h`). The hit-shift tables
    are looked for in `tables/` of the clone and then of the shared directory;
  - TPC hit shift `tables/tpc_shift_table_<run>_<tag>.txt` (`sim/TpcG4Shift.h`, one transform per
    Acts TPC surface, 48 layers × 144 × 2 sides). 2026p005 has no TPC alignment and no table.
    2026p006 and 2026p007 move the TPC surfaces by ~3 mm RMS (up to 5.5 mm);
  - static distortion map `fwd<run>_static_<tag>.root`, looked for in `maps/` of the clone and then
    in `maps/` of the shared directory `SHAREDIR`;
  - tables of another run with `SHIFT_RUN` (default 79516); `SIMSHIFTOVR` / `SIMTPCSHIFTOVR`
    (`none` = no TPC shift) / `SIMDISTOVR` for tests.
  - The chosen tables and map are printed in the `EMBJOB config` line of the chunk log; pass 1
    prints `SIG4SHIFT` and `TPCG4SHIFT` summaries.
- **How the inputs were made.**
  - Tables: Acts surface transforms dumped for the ideal geometry (zero local alignment file) and
    for each tag; silicon table fitted per sensor as before (the 2026p005 rebuild reproduces
    `shift_table_79516_2026p005.txt` exactly); TPC: D = I·A⁻¹ per surface, applied to the G4 TPC
    hits before digitisation so the aligned reconstruction puts them back at their true position.
  - Maps: `prep/fwdmapr.C` (forward drift with `PHGarfieldForwardTransport`, run via
    `prep/job_prep.sh` mode `fwd`) with the CM field, kEff and IFC offset averaged over 5 InitRun
    segments. `fwd79516_static_2026p006.root` = the ana.585 map (the PolySeeding inputs of 2026p006
    equal those of 2026p005); `fwd79516_static_2026p007.root` uses the ana.591 second-order inputs
    (EField3D_v2 + static field, p007 frames).
  - ana.591 maps need `prep/FwdStatic591.h`: `PHGarfieldForwardTransport` switches second-order mode
    off in `InitRun` and its `ForwardDrift` has no static-field term, while the ana.591
    reconstruction corrects for `Tpc_PolySeeding_StaticEField3D` (+ its kEff part). `FwdStatic591.h`
    loads the static maps after `InitRun` (`FWDLOADSTATIC=1`) and drifts with a copy of
    `ForwardDrift` that adds the static field (`FWDREPLICA=2`; `FWDREPLICA=1` reproduces the library
    map bin by bin). `job_prep.sh` sets both for `REL_RECO=ana.591`. The static field changes the
    map by ≈ 0.09 cm RMS in r·φ (up to 0.7 cm). Also set from the ana.591 reco `InitRun`:
    `FWDCMF0/1` (CM-field factors) and `FWDSKREF` (CDB base side-0 kEff of the static kEff field);
    `job_prep.sh` has the 79516 values (1.0013996, 1.0009003, 1.40651), other runs must pass them.
- **Validation** (run 79516, π⁺/π⁻, 16 chunks, mean pT_reco/pT_true − 1 at 4–6 GeV/c, crossing 0 /
  crossings 1–359):
  - ana.585 + 2026p005: ≈ +1% for both charges (reference);
  - **ana.585 + 2026p006: validated**, π⁺ +1.2 / +0.9%, π⁻ −0.8 / +0.5% (±0.4%). Without the p006
    tables the same setup gives π⁺ +5.6%, π⁻ −1.5%;
  - **ana.585 + 2026p007: validated** (p007 tables, first-order p007 map): π⁺ −0.2 / −0.1%, π⁻ −0.2
    / +1.5% (±0.6–0.9%, 8 chunks);
  - **ana.591 + 2026p007 (second order on, as in production): validated** with the static-field map
    (numbers of 2026-12-17: map without the TPC survey position, merge shift 7; current maps and
    shift: [Per-run inputs for ana.591 + 2026p007](#per-run-inputs-for-ana591--2026p007)): π⁺ −0.1 /
    −0.1%, π⁻ +0.5 / +0.8% (±0.3–0.5%), resolution 0.060–0.076, matched + quality 0.75–0.77. The
    previous map without the static field gave π⁺ +2.3 / +2.7%, π⁻ −2.0 / −2.2%. The small π⁻
    crossing 1–359 excess (+0.8–1.5%, ≈ 2σ) appears in every release/tag and is not map related.
- **Known issue.** The 2026p006 INTT alignment moves a few INTT sensors by up to 35 mm / 1.1 rad
  (2026p007 is sane, ≤ 4 mm).
- **Diagnostics** (environment, default off): `EMBTIER2` (pass 2 accepts TPC tracks in crossings
  without silicon vertex, see [Reference samples](#reference-samples)), `EMBNODRIFTCORR` (ana.591
  pass 2 without CDB t0 / drift velocity), `EMBNOSECOND` (ana.591 pass 2 without second-order
  corrections), `EMBRECONODIST`, `KEEPCLUS` (keep `TRKR_CLUSTER`).
- **O+O.** Runs 82690 and 82702 have ana.591 + 2026p007 inputs in the shared directory (2026-12-27):
  one map each with the TPC survey position (list `prep/fwd591oo.lst`), a dead-pad mask, drift
  velocity 0.0076101 cm/ns and merge shift 8, set by analogy with p+p. They were made with the
  sequence of [Preparing a run that is not in the list](#preparing-a-run-that-is-not-in-the-list),
  with `config/prep_oo_ana591.cfg` (`SYSTEM=oo`) in place of `prep_pp_ana591.cfg` and
  `run/mklist.sh RUN STEP NCHUNK oo` for the segment lists. With `SYSTEM=auto` (default of
  `emb.cfg`) a job finds the O+O data by itself; the PYTHIA modes are p+p only, the
  [HIJING modes](#hijing-modes-oo) are for O+O. Check with π± chunks
  of 200 events (8 chunks for 82690, 7 for 82702): matched fraction 0.810 at crossing 0 and 0.751 at
  crossings 1–359 for 82690, 0.722 and 0.718 for 82702 (p+p runs: 0.84–0.86 and 0.79–0.80);
  data-matched merge shift 8.5–8.6 and 8.6–8.7; charge-odd pT bias above 2 GeV/c −0.08 ± 0.18% and
  −0.48 ± 0.22%. A 200-event chunk takes 5–11 h (p+p: 2–4 h). There are no O+O inputs for the other
  two reconstructions.

## Per-run inputs for ana.591 + 2026p007

The 105 p+p runs prepared so far (79475–81609; 22 of them added on 2026-12-25, 13 on 2026-12-26, 26
on 2026-12-27) each need their own drift velocity, distortion map(s), merge time shift and dead-pad
mask. None of these inputs is in the repository. The maps (about 1.2 MB each), the segment maps, the
masks (0.2–0.3 MB each), the hit-shift tables and the two per-run tables (drift velocity, merge
shift) are on shared disk, in `/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared` (`maps/`,
`masks/`, `tables/`, read-only; default set in `util/shared.sh`, `SHAREDIR` in the configuration
selects another directory). `job_emb.sh` takes a file from `maps/`, `masks/` or `tables/` of the
clone if it exists there and from the shared directory otherwise. A run is looked up in a per-run
table of the clone first and in the shared table second. `config/shared_inputs.md5` lists the shared
files with their checksums, except the two per-run tables, which grow with every new run
(`cd <shared directory>; md5sum -c <clone>/TrkEmbedding/config/shared_inputs.md5`); the items below
say how each kind is rebuilt.

- **MBD centile tables of the O+O HIJING sample, `hijing/hijing_oo_mbd_<NN>.txt.gz`** (100 files,
  one per HepMC file, 1.7 MB each)**.** One line per event: event number, impact parameter, two
  unused columns, minimum-bias flag, centile (a fraction), MBD vertex z, MBD charge north and
  south, hit PMTs north and south. Made from the official simulation of the sample
  (`/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/OO_0_15fm/nopileup/{mbdepd,global}/run0035`,
  10,000 files of 1,000 events; file s holds events (s mod 100) × 1000 + 1 onward of HepMC file s /
  100, checked with the impact parameter) with `prep/hijcent.sh K <output directory>` for K = 0…99
  (macro `prep/hijcent.C`), a few minutes per file. 8,545,693 of the 10,000,000 events are
  minimum-bias.
- **Drift velocity, `tables/vdrift_<tag>.txt` of the shared directory** (2026p007: all prepared
  runs; 2026p005 and 2026p006: run 79516 only, 0.0073840 cm/ns)**.** CDB value per run
  (`TpcReadoutInit`, made with `prep/vdtab.C`):

  | Run | Drift velocity (cm/ns) |
  |---|---|
  | 79509 | 0.0074273 |
  | 79510 | 0.0074359 |
  | 79511 | 0.0074135 |
  | 79512 | 0.0074036 |
  | 79513 | 0.0073970 |
  | 79514 | 0.0073901 |
  | 79515 | 0.0073928 |
  | 79516 | 0.0073840 |
  | 79528 | 0.0073272 |
  | 79529 | 0.0073430 |
  | 79530 | 0.0073383 |
  | 79563 | 0.0073688 |
  | 79567 | 0.0073750 |
  | 79571 | 0.0073526 |
  | 79572 | 0.0073660 |
  | 79597 | 0.0073560 |
  | 79599 | 0.0073458 |
  | 79600 | 0.0073554 |
  | 79627 | 0.0073730 |
  | 79653 | 0.0073916 |
  | 79656 | 0.0073920 |
  | 79709 | 0.0074109 |
  | 79711 | 0.0074089 |
  | the other 82 runs | 0.0076101 |

  `job_prep.sh fwd` passes it to `fwdmapr.C` (`vsim`), which turns drift time into the map's z
  distortion, and stops for an ana.591 run that is not in the table. The simulation drifts with the
  run's CDB velocity, so a map built with another velocity has a z scale error: TPC-seed η −
  silicon-seed η = −(Δv/v)·tanh η, an η-dependent charge-odd pT bias of about ±2%, and a merge shift
  that looks run dependent (15 instead of 8).
- **Maps, `maps/fwd<run>_static_2026p007*.root` of the shared directory** (119 maps **with the TPC
  survey position**: 55 rebuilt 2026-12-22/23, 22 added 2026-12-25, 15 on 2026-12-26, 27 on
  2026-12-27). Rebuild with `condor_submit prep.job LST=$PWD/fwd591pp.lst` in `prep` (about 1 h).
  The two O+O maps (82690, 82702) are in addition, with their lines in `fwd591oo.lst`. List line:
  `fwd RUN CM K0 K1 IFCS CFG NAME CMF0 CMF1 SKREF`, with the values read from the ana.591 reco
  `InitRun` of each run (`job_prep.sh init RUN SEG CFG`; `prep/newruns.py list CFG "" RUN...` prints
  the lines from the `prep/logs/initrun_*` files). Runs whose kEff samples span more than 6% (79656,
  79733, 79853, 80858, 80859, 80878, 80891, 81556, 81600) have several kEff-bin maps `_k<j>`; the
  segment map `fwd<run>_2026p007_segmap.txt` (`seg_first seg_last map`, from `newruns.py segmap`;
  kept next to the maps and looked for in the same way) tells `job_emb.sh` which one a segment uses.
  - **TPC survey position (`[emb-tilt]` in `fwdmapr.C`, default on since 2026-12-24; `FWDTILT=0`
    switches it off).** The reconstruction's drift model (`PHGarfield`, `use_survey_geometry`)
    samples the magnetic field with the TPC at its survey position (rotation about x −0.298 mrad,
    about y +1.483 mrad, offset −1.68/−0.34/−7.14 mm, from `G4_TrkrSimulation.C`). The standalone
    map builder has no node tree, so `fwdmapr.C` sets the position by hand. Maps without it displace
    embedded TPC clusters transversally by up to 1.2–1.4 mm at the central membrane and give a
    charge-odd pT bias (π⁺ − π⁻)/2 = A(η) sin φ with A up to ±5.5% at 4–6 GeV/c, invisible in a
    φ-integrated closure. With the survey position (7 runs, 16 or 8 chunks each): cluster
    displacement ≤ 0.12 mm, sin φ coefficient within ±0.4% in every pT bin, efficiency unchanged.
    The maps of the other tags (`fwd79516_static_2026p005.root`, `fwd79516_static_2026p006.root`)
    were NOT rebuilt and still lack it.
- **TPC merge time shift, `tables/tpcshift_2026p007.txt` of the shared directory**
  (`run shift basis`; time bins added to every embedded TPC hit in `EmbMerge3.h`). `job_emb.sh`
  takes, in this order: `TPCSHIFT=` in the config, argument 6, the table of the CDB tag, 7 for tags
  without a table. A run missing from an existing table stops the job. Each of the tags 2026p005,
  2026p006 and 2026p007 has a table; those of 2026p005 and 2026p006 list run 79516 only, with 7 (the
  value used before these tables existed; not re-measured with the data-matched method). The chunk
  log prints `EMBJOB TPC time-bin shift N (source)`. **All 105 p+p runs and the two O+O runs use
  8.**
  - Basis: the shift at which embedded pions have the same TPC-cluster z relative to the
    silicon-seed line as DATA tracks of the same events (`diag/dzdata.sh`, macros `cldat.C` +
    `dzana.C`, on existing chunk outputs). Measured on 13 runs: 8.2–8.6 in every run, mean 8.4, the
    same for the 795xx runs and the later ones. The 22 runs added on 2026-12-25 (8 π chunks each, 16
    for 79566) give 8.4–8.6 for 79528–79567 and 7.6–8.3 for 79859–80015. The 13 runs added on
    2026-12-26 (8 π chunks each) give 8.0–8.5 for 79658–79733 and 7.7–8.0 for 79828–79910. The 5
    runs 79599–79656 added on 2026-12-27 (8 π chunks each) give 8.3–8.8; 79599 and 79600 are at
    8.7–8.8, closer to 9 than to 8. The 6 runs 79511–79597 added on 2026-12-27 (8 π chunks each)
    give 7.9–8.8; 79597 is at 8.7–8.8, closer to 9 than to 8. The 3 runs 79509–79852 added on
    2026-12-27 (8 π chunks each) give 7.9–8.2. The 7 runs 79479–79829 added on 2026-12-27 (8 π
    chunks each) give 7.7–8.0. The 5 runs 79475–79732 added on 2026-12-27 (8 π chunks each) give
    7.8–8.3. The earlier target "embedded TPC-seed z0 − silicon-seed z0 = 0" (`tsdz2.C`; gave
    7.5–7.7) is wrong: data tracks are not at zero (clusters 0.3–0.45 cm off the silicon line at the
    seeding step).
  - 79516, 79529, 79571, 79572 were at 7 until 2026-12-23; samples of these runs made before used 7,
    about 1.4 bins off the data.
  - The shift is an integer, so about 0.4 time bins (0.17 cm) remain in every run. Runs without
    embedded chunks (about 30) are set to 8 by analogy. Re-measure with `dzdata.sh` after any map
    rebuild; a diagnostic macro that builds the tracking geometry must set `G4TPC::sampa_tzero_bias`
    (0 at the seeding step, release default −65 ns at the track fit; `dzdata.sh` env `DZBIAS`).
- **Dead-pad masks, `masks/tpcdead_<run>.txt` of the shared directory:** every run of the shift
  table has one (5 occupancy segments spread over the produced segments, then `prep/mkmask.py`;
  `prep/masks21.sh [dry]` does this for all runs of the table that lack a mask).
  - `TPCDEAD=cdb` in the config (default `own`) uses instead the CDB `TPC_DEADCHANNELMAP` payload of
    the run, converted once with `prep/cdbdead.sh [tag] [runs]` into
    `masks/cdb/tpcdead_<run>_<tag>.txt` (not in the repository); the job stops if the file is
    missing. Use it for data reconstructed with `TpcHitPruner`; the ana591_2026p007 production was
    reconstructed without it. On 79516 the two lists (20,564 / 22,080 pads) give the same efficiency
    within 0.1%.
- **Validation** (π⁺/π⁻, 16 chunks per run, survey-position maps, shift 8):

  | | 79516 | 80913 |
  |---|---|---|
  | TPC clusters − silicon line, embedded, south / north | +0.21 / −0.23 cm | +0.13 / −0.18 cm |
  | same, data tracks of the same events | +0.30 / −0.33 cm | +0.30 / −0.24 cm |
  | efficiency, matched / + quality | 0.816 / 0.754 | 0.787 / 0.737 |
  | charge-odd pT bias (π⁺ − π⁻)/2, pT > 2 GeV/c, averaged over φ | −0.10 ± 0.10% | −0.21 ± 0.11% |

  79516 at shift 7 gave 0.833 / 0.768 and −0.40 ± 0.10%.
- **Not understood:** a φ-independent charge-odd bias at |η| > 0.5 (about −0.7% at η > 0.5 and −0.5%
  at η < −0.5, pT > 2 GeV/c, 14 samples, mostly at shift 8; 79516 at shift 8 shows −0.2 ± 0.2%), and
  a rotation of the embedded TPC clusters about z of 0.2–0.3 mrad.
- **Not validated:** the runs without embedded chunks. O+O is checked with the π± chunks only (no
  K0S, Λ or charm sample); the lower matched fraction of 82702 is not understood.

### Preparing a run that is not in the list

The sequence used for the 105 runs (ana.591 + 2026p007, p+p). Steps 1–5 take about 1 h per run
(occupancy jobs 10–15 min, one map about 45 min); the check of step 6 takes about 3 h more. All
commands are given from the package directory unless stated. The sequence was run as written here,
in a fresh export of the package, for run 79566 on 2026-12-25.

1. **Drift velocity.** In ana.591: `root -l -b -q 'prep/vdtab.C("runs.txt","vd_new.txt")'` with the
   run numbers in `runs.txt`; append the lines of `vd_new.txt` to `tables/vdrift_2026p007.txt` in
   the clone: `grep -v '^#' vd_new.txt >> tables/vdrift_2026p007.txt`. The file need not exist
   before and holds only the runs prepared in the clone; the scripts look a run up there first and
   in the shared table second.
2. **Occupancy and InitRun values.** Write a list with five lines
   `occ <run> <segment> 300 config/prep_pp_ana591.cfg`, for five segments spread over the whole run
   (not neighbouring segments: readout channels switch on and off during a run), and submit it from
   `prep/`: `mkdir -p logs /tmp/log_$USER; condor_submit prep.job LST=<list>` (about 30 min). Each
   job writes `masks/occ_<run>_<seg>.txt` and `prep/logs/initrun_<run>_<seg>.txt`; a good job has
   `occ rc 0 | initrun rc 0` in the first line of the latter.
3. **Dead-pad mask.** `python3 prep/mkmask.py masks/tpcdead_<run>.txt masks/occ_<run>_*.txt`.
4. **Distortion map.** `python3 prep/newruns.py list config/prep_pp_ana591.cfg "" <run>` prints,
   among information lines, the `fwd ...` line(s) of the run from the InitRun logs. Put the `fwd`
   lines in a list and submit it with `prep.job` (35–50 min per map). If it prints several lines
   (`_k0`, `_k1`, ...: the space-charge scale varies by more than 6% in the run), also write the
   segment map: `python3 prep/newruns.py segmap "" <run> > maps/fwd<run>_2026p007_segmap.txt`. The
   map job writes `maps/<name>.root` in the clone. `job_emb.sh` looks in the clone before the shared
   directory, for maps, segment maps and masks alike, so the files made in steps 3 and 4 are used as
   they are; nothing has to be copied.
5. **Merge shift.** Add a line `<run> 8 <comment>` to `tables/tpcshift_2026p007.txt` in the clone
   (same rule as for the drift velocity; 8 for every run measured so far).
6. **Check.** Run about 16 chunks of 200 pions on segments spread over the run (2–3 h per chunk,
   about 100 MB each):

   ```bash
   sed 's/^SPECIES=.*/SPECIES="pi+ pi-"/' config/emb.cfg > config/chk.cfg
   bash run/mklist.sh <run> <N/8> 2 > run/lists/chk_<run>.txt      # N = segments of the run (mklist.sh prints it)
   cd run; mkdir -p logs /tmp/log_$USER; condor_submit emb.job LST=lists/chk_<run>.txt CFG=config/chk.cfg; cd ..
   ```

   When the jobs have ended (every `out/<run>/*/log_*.txt` has `EMBJOB END ... rc 0`):

   - *Matched efficiency*, summed over the chunks (`[0]` = crossing 0, `[x]` = crossings 1–359):

     ```bash
     grep -h "TRKEFF " out/<run>/*/log_*.txt | awk '{for(i=1;i<=NF;i++){if($i=="(|z|<10)")g[$1]+=$(i+1); if($i=="track")m[$1]+=$(i+1)}}
       END {for (x in g) printf "%s generated %d matched %d (%.3f)\n", x, g[x], m[x], m[x]/g[x]}'
     ```

     0.72–0.84 in the runs done; run 79566 gave 0.845 at crossing 0 and 0.775 at crossings 1–359
     (0.792 together). The other 21 runs added on 2026-12-25 gave 0.849 and 0.786 summed over the
     runs (0.796–0.885 and 0.757–0.813 per run). The 13 runs added on 2026-12-26 gave 0.852 and
     0.793 (0.808–0.885 and 0.773–0.817 per run). The 5 runs 79599–79656 added on 2026-12-27 gave
     0.859 and 0.794 (0.840–0.891 and 0.768–0.815 per run). The 6 runs 79511–79597 added on
     2026-12-27 gave 0.855 and 0.802 (0.840–0.872 and 0.794–0.828 per run). The 3 runs 79509–79852
     added on 2026-12-27 gave 0.855 and 0.791 (0.852–0.862 and 0.787–0.796 per run). The 7 runs
     79479–79829 added on 2026-12-27 gave 0.837 and 0.789 (0.814–0.863 and 0.770–0.804 per run). The
     5 runs 79475–79732 added on 2026-12-27 gave 0.869 and 0.807 (0.839–0.904 and 0.795–0.814 per
     run).
   - *Drift velocity* (η of the TPC seed minus η of the silicon seed must not depend on |η|):

     ```bash
     ls -d $PWD/out/<run>/wpip* > pip.list; ls -d $PWD/out/<run>/wpim* > pim.list
     source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591; export EMBSYS=pp
     root -l -b -q 'diag/trkdiag2.C("pip.list","diag_pip.root",0)'      # and the same for pim
     root -l -b -q 'diag/tsdeta.C("diag_pip.root","pip")'
     ```

     The `TSDZETA` line gives the mean difference in four |η| bins; all were within ±0.0015 in
     run 79566.
   - *Merge shift* (about 25 s per chunk on the login node; needs the chunk directories in
     `diag/clres/l<name>.list`):

     ```bash
     mkdir -p diag/clres; cat pip.list pim.list > diag/clres/l<run>.list
     DZOUT=r<run> bash diag/dzdata.sh "<run>:<run>"                     # log diag/dzdata/r<run>.txt, ends with FINDZ
     ```

     Take the `clusters-Si line` values of the four `DZD <run>_b0` lines: D = data, E = embedded,
     per side. The matching shift is `shift used + (D − E)_south / bin` and
     `shift used − (D − E)_north / bin`, with bin = 56.8813 ns × drift velocity (0.433 cm at
     0.0076101 cm/ns). Run 79566 gave 8.57 (south) and 8.45 (north) with the table value 8, inside
     the 8.2–8.6 of the measured runs.

The silicon and TPC hit-shift tables of run 79516 are used for all runs (`SHIFT_RUN`); the 2026p007
alignment payloads were the same for every p+p run checked. `prep/masks21.sh` does steps 2 and 3 for
all runs of the shift table that have no mask.

### Diagnostic macros

The macros in `diag/` run on the chunk outputs.

| Macro | Purpose |
|---|---|
| `trkdiag2.C` | tree of embedded particles with matched track, TPC-seed and silicon-seed z0/η |
| `dzdata.sh` | data-matched merge shift, see above |
| `tsdz2.C` | TPC − silicon seed z0 per side; coarse shift only |
| `tsdeta.C` | η difference vs \|η\|, the drift-velocity check |
| `sidec.C` | silicon seed found / used |
| `bsplit2.C` | charge-odd and charge-even pT bias by pT, η, silicon content |
| `clres.C` + `clresana.C` | cluster position minus the true helix of embedded pions, rigid-body fit per detector region; `clres.C` runs at the release-default SAMPA bias |
| `resplot2.C` | pT closure plot |
| `trkcmp.C` | track-by-track comparison of two outputs |

## What one chunk does

Command: `run/job_emb.sh RUN SEG CHUNK NEV [CONFIG] [SHIFT]`.

**Events and particles.** One chunk takes NEV data events of one segment, skipping CHUNK×NEV events.
Into every event it embeds two particles of the chunk's species:
- **Crossing 0:** one particle at the crossing-0 vertex with the most tracks, in bit-12 events.
- **Crossings 1–359:** one particle at a random vertex with at least 2 tracks (pick rule:
  `VTXPICK`).
  - Matched fraction of single pions against the track count of the target (22 runs of 2026-12-25,
    27,916 pions): 0.773 ± 0.005 for 2-track targets (21% of the targets), 0.789 ± 0.003 for three
    or more tracks, flat above. Without the 2-track targets the average rises from 0.785 to 0.789.

**Steps.**
1. **Vertex dump** (`REL_ANA`). `ana/vtxdump2.C` writes the data vertices of the segment to `vtx0_*`
   and `vtxx_*`. `VTXSRC` sets their source: the production track file, or a pre-pass (`REL_RECO`)
   with either vertex finder.
2. **Pass 1** (`REL_SIM`). `sim/sim1_v2l.C` with the generator `V0DecayGen.h` runs once for each
   crossing set and writes `sim0_*` and `simx_*`. Truth goes to the side files `side0_*` and
   `sidex_*`.
   - **π±, K±, p, p̄:** one Geant4 primary at the vertex. Geant4 handles the physics, including π/K
     decays in flight.
   - **K0S, Λ, Λ̄:** decayed by hand into the charged channel (π⁺π⁻, pπ⁻, p̄π⁺), with true L_xy ≤
     LXY.
   - **Geant4 settings:**
     - the CDB conditions and TPC readout of the run;
     - the static TPC distortion map of the pass-2 tag (see above);
     - silicon and TPC hits shifted to the alignment of the pass-2 tag (`SiG4Shift.h`,
       `TpcG4Shift.h`).
3. **Pass 2** (`REL_RECO`, its CDB tag and the macro set of that data production, see above).
   - **Merge:** the seeding macro of the set (`poly_emb*.C`) merges the simulated hits into the data
     with `EmbMerge3.h`, including:
     - TPC pedestal 74.4 ADC, ZS thresholds 10/20/20 ADC, time-bin shift from
       `tables/tpcshift_<tag>.txt` (8 for the 2026p007 p+p runs; 7 for run 79516 with 2026p005 and
       2026p006);
     - **masking:**
       - embedded TPC hits on the dead pads listed in `masks/tpcdead_<run>.txt` are dropped;
       - embedded INTT hits on half-ladders with no data hits in the current and previous 30 events
         are dropped.
   - **Tracking:** the track-fit macro of the set (`jobc_emb*.C`) reconstructs the tracks and writes
     the embedded DST `emb_*`. Its vertex finder is set by `VTXRECO` (default
     `PHSimpleVertexFinder`, as in the production).
4. **Analysis** (outputs `eff0_*` for crossing 0 and `effx_*` for crossings 1–359).
   - **π±, K±, p, p̄: single-track efficiency** (`ana/trkeff.C`, `REL_ANA`).
     - **Match:** a generated particle is matched to the closest fitted track (`SvtxTrackMap`) with
       the same charge, |Δφ| < 0.03, |Δη| < 0.03 and |pT/pT_true − 1| < 0.15.
     - **Quality:** MVTX ≥ 1, INTT ≥ 1 and TPC ≥ 20 clusters, counted on the silicon seed and the
       TPC seed the track was made of (the seed ids of the fitted track, `trkseed()` in the macro).
       - Until 2026-12-28 the counts came from the combined seed closest to the track in direction.
         That is the track's own TPC seed for 87% and its own silicon seed for 34% of the tracks
         (92,406 fitted tracks with pT > 0.5 GeV/c of run 81566), so the "+ quality" efficiency
         came out too low. Same 8 π± chunks with the old and the new counting: 0.715 → 0.748 at
         crossing 0 (264 → 276 of 369) and 0.711 → 0.739 at crossings 1–359 (855 → 889 of 1,203);
         the matched tracks are the same.
       - The "+ quality" numbers quoted elsewhere in this README were made with the old counting.
     - **Histograms** (true variables): `den_`, `num_` (matched) and `numq_` (matched + quality) vs
       pT, η, y and φ. The `_vtx` versions contain only particles placed at a found data vertex.
     - **Tree:** `gen`, one entry per generated particle, with the match, reco kinematics, cluster
       counts and track crossing.
     - **Denominator:** |z_vtx| < 10 cm.
     - **With `EMBTRUTH=1`:** also the fitted track with most clusters of the particle, see
       [Truth association by clusters](#truth-association-by-clusters).
   - **K0S, Λ, Λ̄: V0 efficiency.**
     - **KFParticle** (`REL_ANA`): `ana/kfp/Fun4All_HF_Polyseed.C` + `HF_selections_Oct26.C` (data
       macros, no momentum-scale correction), writing `kfp_pipi_*` and `kfp_ppi_*`.
     - **Efficiency:** `ana/effemb3t.C`. Truth comes from the side files and the cuts/binning from
       `config/cuts.h` and `config/binning.h`.
       - Fiducial region: 0.3 < pT < 6 GeV/c, |y| < 0.5, |η| < 1. The generated range must cover it.
       - Histogrammed vs pT, η, y, φ, decay time and decay length.
   - **PYTHIA mode (`XING_X = pythia_*`):** truth is taken from the Geant4 truth of the simulated
     PYTHIA event by `ana/g4side.C`, written as side files `sidev0x_*` and `sidetrkx_*`.
     - `sidev0x_*`: primary K0S/Λ/Λ̄ that Geant4 decayed into the charged channel.
     - `sidetrkx_*`: primary π±, K±, p, p̄.
     - Outputs:
       - KFParticle: `kfp_pipi_*`, `kfp_ppi_*`. No file is written if there is no candidate.
       - V0 efficiency (`effemb3t.C`): `effv0x_*`.
       - Single-track efficiency of the charged primaries (`trkeff.C`): `efftrkx_*`.
     - The efficiency macros accept several particles per event.

**Output.** Everything goes to `out/<RUN>/<tag>`, with tag `w<key><RUN>_s<seg>_c<chunk>`. All
outputs, including the sim and embedded DSTs, are written on the worker's scratch disk and copied
there at the end of the job by `util/localio.sh`.

## Open charm

Species `Dplus`, `D0`, `Dstar`, `Ds`, `Dplus_phipi`, `Lc`.

The `Dplus` mode (D± → Kππ) is described first; it is the one validated against the heavy-flavour
chain.

`SPECIES="Dplus"` embeds one D⁺ or D⁻ (50/50) per target vertex, as for the other species one at
crossing 0 and one at crossings 1–359.

- **Generator** (`sim/DDecayGen3.h`, from the heavy-flavour embedding chain): flat in pT
  (`PTMIN`..`PTMAX`) and rapidity (|y| < `YMAX`; the job stops unless `YMIN = -YMAX`), exponential
  decay time (cτ 311.8 µm), Kππ three-body phase space. The three daughters are Geant4 primaries at
  the decay point. Typical setting: `PTMIN_Dplus=0.0`, `PTMAX_Dplus=10`.
- **Candidates** (`ana/kfp/Fun4All_charm_KFP.C`): KFParticle_sPHENIX of the release (`REL_ANA`), no
  private library. Settings and cuts are those of the heavy-flavour data production ("prod" cut set
  of X. Dong's `Fun4All_run3pp_KFP.C`): daughters and primary vertex from one crossing, no PID,
  track pT > 0.5 GeV/c, MVTX ≥ 2, TPC ≥ 20, track-to-vertex DCA > 0.005 cm, pair DCA < 0.03 cm,
  vertex χ²/ndf < 10, DIRA > 0.95, mass 1.70–2.05 GeV/c², vertex volume < 0.1 cm³. Change cuts with
  `export KFP_CHARM_CUTS="Dplus:trkPt=0.5,trkPVDCA=0.01"` in the config.
- **Truth matching** (`ana/effD2.C`): a candidate is matched when its three tracks match the
  generated daughters (|Δφ| < 0.03, |Δη| < 0.03, |ΔpT/pT| < 0.15).
- **Outputs per chunk**, besides the usual ones: `kfp_Dplus_<tag>.root` (tree `DecayTree`),
  `dmatch_<tag>.root` (trees `gen`: one entry per generated D with its kinematics, crossing mode and
  the data-vertex flag `vok`; `cand`: one entry per candidate, friend of `DecayTree`), `side0_` /
  `sidex_<tag>.txt` (truth). Log: `KFP (Dplus, release ... library) rc 0`, `CHARMCUTS ...`,
  `EFFD generated N | KFP candidates N | matched candidates N | generated D with >=1 matched candidate N (fraction)`.
  That fraction is raw: it includes D without a found data vertex. For an efficiency per host vertex
  use the `gen` tree (`vok == 1`).
- **Cost:** pass 1 (Geant4 of the three daughters) took 17 s per event and pass in the interactive
  test; the candidate step takes 238 s (run 81566) to 833 s (run 81556, high rate) for 250 events,
  against 68 and 165 s with the patched library.
- **Validation against the heavy-flavour chain** (2026-12-24):
  - *Candidate step alone*, rerun on 8 existing embedded chunks of that chain (5 of run 81566, 3 of
    run 81556; 4,000 generated D): every one of its 255 candidates is reproduced with identical mass
    and pT. The release finds 4 more (259 in total), of which 1 more is matched to a generated D
    (177 against 176). The patched library applies a single-track preselection before the
    combinatorics, which removes these few.
  - *Whole chain*, one chunk of 25 events (run 81566, segment 700) with the pass-1 seed of the
    corresponding heavy-flavour chunk (`EMBSEED`): the 50 generated D are identical, and the 5
    candidates are the same 5 that chain has in these events, with identical mass and pT (5
    matched).
- **Other modes** (same generator, candidate macro and truth matching as `Dplus`; particle and
  antiparticle 50/50):

  | `SPECIES` | Decay (and c.c.) | KFParticle channel, candidate file | Test: candidates / matched; mean matched mass (GeV/c²) |
  |---|---|---|---|
  | `D0` | D⁰ → K⁻π⁺ | `D0`, `kfp_D0_<tag>.root` | 37 / 8; 1.857 (4 with the right K/π assignment), 1.743 (4 with K and π swapped) |
  | `Dstar` | D*⁺ → D⁰π⁺ (prompt), D⁰ → K⁻π⁺ | `Dstar`, `kfp_Dstar_<tag>.root` | 14 / 2; D⁰ 1.833, ΔM 0.1460 |
  | `Ds` | Ds⁺ → φπ⁺, φ → K⁺K⁻ | `Ds`, `kfp_Ds_<tag>.root` | 4 / 4; 1.956 (φ 1.019) |
  | `Dplus_phipi` | D⁺ → φπ⁺, φ → K⁺K⁻ | `Ds` (its mass window contains the D⁺), `kfp_Ds_<tag>.root` | 7 / 7; 1.868 (φ 1.015) |
  | `Lc` | Λc⁺ → pK⁻π⁺ (phase space) | `Lc`, `kfp_Lc_<tag>.root` | 1 / 0 with the production cuts; 2948 / 4, 2.293 with loose cuts |

  - **Test** (2026-12-24): one chunk of 25 events per mode (run 81566, segment 700, 50 generated
    decays, pT 4–10 GeV/c), all rc 0. It shows that each mode runs through generator,
    reconstruction, candidates and matching; it is not an efficiency. The heavy-flavour chain has no
    sample of these modes in the ana.591 setup, so there is no candidate-by-candidate comparison as
    for `Dplus`.
  - **Cuts.** `Ds`, `Dplus_phipi` and `Lc` use the same cut table as `Dplus` (log line `CHARMCUTS`,
    override `KFP_CHARM_CUTS`). `D0` and `Dstar` use the functions `makeD0` and `makeDstar` of the
    heavy-flavour macro with its "prod" cut set (D*: log line `DSTARCUTS`, override
    `KFP_DSTAR_CUTS`). D* candidates get the right-sign and wrong-sign masses and ΔM as extra
    branches (`ana/kfp/dstar_skim.C`) and are kept if either ΔM is below 0.20 GeV/c²
    (`KFP_DSTAR_MAXDM`).
  - **K/π assignment.** The truth matching compares tracks only, not the mass hypothesis. In the
    `D0` test each matched D⁰ had one candidate, and for 4 of 8 it is the one with K and π swapped
    (mass lower by about 0.1 GeV/c²; daughter pT reco/true 0.997 on average, so not a momentum-scale
    effect). Select the assignment with `track_<i>_PDG_ID` against `pid` of the `gen` tree.
  - **Λc.** With the production cuts (every daughter more than 50 µm from the primary vertex, cτ 60
    µm) the test chunk has no matched candidate. The candidate step rerun with loose cuts
    (`KFP_CHARM_CUTS="Lc:trkPt=0.2,minMVTX=1,minTPC=10,trkPVDCA=0.0,`
    `maxPairDCA=0.1,maxVtxChi2=50,minDIRA=0.0,maxVtxVol=10,mLo=2.0,mHi=2.6"`) gives the matched
    candidates of the table.
- **Limits.** One chunk of 25 events per mode for the whole chain; no Condor batch yet. For data
  candidates made with the patched library the release efficiency is higher by the preselection loss
  above (1 of 177 matched D in the 8 chunks). `EMBSEED=<n>` in the config fixes the pass-1 seed
  (diagnostic; the default seed depends on run, segment and chunk).

### Samples of the heavy-flavour analyses

Three options make the K0S and PYTHIA samples of the heavy-flavour chain
(`HeavyFlavor/pp/ana591_p007/code/ks` and `code/py`) with this package. None of them changes a
sample that does not set it.

- **Species `Kshort_hf`:** one K0S → π⁺π⁻ per target vertex, as for the other species one at
  crossing 0 and one at crossings 1–359.
  - **Generator** (`sim/KsGen.h`, class `KsDecayGen`): flat in pT (`PTMIN`..`PTMAX`) and rapidity
    (|y| < `YMAX`; the job stops unless `YMIN = -YMAX`), isotropic decay, exponential decay time
    (cτ 2.6844 cm). The decay length is NOT truncated and `LXY` is not used; this is the difference
    to the species `Kshort`. Typical setting: `PTMIN_Kshort_hf=0.4`, `PTMAX_Kshort_hf=3.2`.
  - **Candidates:** channel `Ks` of `ana/kfp/Fun4All_charm_KFP.C` with the release KFParticle. The
    selection is the K0S one of the heavy-flavour data production (`makeKshort` of X. Dong's
    macro, "prod" cut set): track pT > 0.1 GeV/c, TPC ≥ 20, no silicon requirement,
    track-to-vertex DCA > 0.05 cm, pair DCA < 0.5 cm, vertex χ²/ndf < 20, DIRA > 0.9, mass
    0.40–0.60 GeV/c², vertex volume < 0.1 cm³.
  - **Truth matching:** `ana/effKs.C`, which is `effD2.C` with the φ of a daughter compared at
    three points (the decay point and the closest approach of its helix to the production vertex
    for either sense of rotation), because a K0S decays centimetres from the vertex.
  - **Outputs:** `kfp_Ks_<tag>.root`, `dmatch_<tag>.root`, `side0_` / `sidex_<tag>.txt`; the log
    lines are those of the charm species.
- **`XING_X=pythia_sig`:** one PYTHIA8 p+p event with the chunk's species at crossings 1–359,
  nothing at crossing 0.
  - `SPECIES` must be `Dplus`, `D0`, `Ds`, `Lc`, `Dstar` or `Kshort_hf`; with another species the
    job stops (rc 2).
  - **Trigger:** the signal particle (either charge) with pT > `PY_TRIG_PTMIN` and |y| <
    `PY_TRIG_YMAX`. `PY_TRIG_PIDS` and `PY_TRIG_ETAMAX` are not used.
  - **Card** (`PY_SIG_CARD`): by default the card of the species, all with the Detroit tune and the
    signal particle forced into one channel. PYTHIA decays it, not Geant4.

    | `SPECIES` | card | forced decay |
    |---|---|---|
    | `Dplus` | `config/pythia8_MB_Detroit_Dpm_Kpipi.cfg` | D± → K∓π±π± |
    | `D0` | `config/pythia8_MB_Detroit_D0_Kpi.cfg` | D⁰ → K∓π± |
    | `Ds` | `config/pythia8_MB_Detroit_Ds_phipi.cfg` | Ds± → φπ±, and every φ → K⁺K⁻ |
    | `Lc` | `config/pythia8_MB_Detroit_Lc_pKpi.cfg` | Λc± → pK∓π± |
    | `Dstar` | `config/pythia8_MB_Detroit_Dstar_D0pi.cfg` | D*± → D⁰π±, and every D⁰ → K∓π± |
    | `Kshort_hf` | `config/pythia8_MB_Detroit_K0S_pipi.cfg` | K0S → π⁺π⁻ |

  - **Truth** from the PYTHIA event record (`sim/PyDTruth.h` for `Dplus`, `sim/PyCharmTruth.h` for
    `D0`, `Ds`, `Lc` and `Dstar`, `PyKsTruth` of `sim/KsGen.h` for `Kshort_hf`):
    `sidex_<tag>.txt` with one signal particle per event in the layout of the single-particle side
    files, and `truthx_<tag>.txt` with the charged final-state particles of the event (π, K, p,
    e, μ with pT > 0.1 GeV/c and |η| < 1.5) and one summary line per event.
  - **Analysis:** candidates and truth matching of the species, as above or as in
    [Open charm](#open-charm). The V0 and single-track efficiencies of the other PYTHIA modes are
    not made.
  - Chunk tag `wPYsig<species><run>_s<seg>_c<chunk>`.
- **`PY_PLACE=extra`** (the default): the PYTHIA event as an additional collision, see
  [PYTHIA mode](#pythia-mode). The heavy-flavour samples use it together with `pythia_sig`.

**Test.** 25-event chunks of run 81556, segment 109, made with the pass-1 seeds of the
heavy-flavour chunks (`EMBSEED`), against those chunks (250 events): single K0S, PYTHIA K0S with
`PY_PLACE=extra` (pT > 0.5 GeV/c), PYTHIA D± with `PY_PLACE=extra` (pT > 1.5 GeV/c). In all three
the truth files of the 25 events and the target lists are identical, and the candidates of those
25 events are the same in both chunks: 170, 185 and 1, each with the same mass and pT. The
heavy-flavour chunks used a patched KFParticle library; the package uses the release.
5-event chunks of `Dplus` and of `pythia_v0` gave the same logs and text outputs before and after
the additions. No sample has been produced with these options yet.

### B mesons decaying to D

Two species put a B meson whose decay chain contains the D of the `D0` or `Dplus` analysis; the D is
reconstructed and truth-matched as for that species, and the B is recorded with it (non-prompt D).

| `SPECIES` | B (and c.c.) | kept decay chains | D decay (and c.c.) | KFParticle channel |
|---|---|---|---|---|
| `B0_Dplus` | B⁰ / B̄⁰ | those with a D± | D⁺ → K⁻π⁺π⁺ | `Dplus`, `kfp_Dplus_<tag>.root` |
| `Bplus_D0` | B⁺ / B⁻ | those with a D⁰ / D̄⁰ | D⁰ → K⁻π⁺ | `D0`, `kfp_D0_<tag>.root` |

- **Single-particle mode** (`XING_X=particle`, `sim/BDecayGen.h`): one B per target vertex, as for
  the other species one at crossing 0 and one at crossings 1–359; B⁰ or B̄⁰ (B⁺ or B⁻) 50/50, flat in
  pT (`PTMIN_<species>`..`PTMAX_<species>`) and rapidity (|y| < `YMAX`; the job stops unless
  `YMIN = -YMAX`).
  - PYTHIA8 decays the B with its decay table (D through D*, D**, ... included), the D forced into
    the channel above. A decay whose chain has no such D is thrown away and the B decayed again (log:
    `BDECAYGEN ... decays per accepted B`).
  - PYTHIA decays every particle with cτ₀ ≤ 1 mm, as the PYTHIA cards of the package (K⁰ → K⁰S/K⁰L at
    once); K⁰S, hyperons, charged π and K go to Geant4. Every final-state particle except neutrinos is a
    Geant4 primary at its production point.
  - B⁰–B̄⁰ mixing is PYTHIA's (`ParticleDecays:mixB`, x_d = 0.776). PYTHIA keeps the id of the B as
    produced and gives the daughters of an oscillated B status 92 (log: `BDECAYGEN ... B mixed`). The
    side file and `bpid` hold the flavour at production.
    The side file keeps the flavour at production.
  - Typical setting: `PTMIN_B0_Dplus=0`, `PTMAX_B0_Dplus=20` (same keys for `Bplus_D0`).
- **PYTHIA mode** (`XING_X=pythia_sig`, or `hijing_pysig` in O+O): one PYTHIA8 p+p event per
  crossing 1–359 from the cards `config/pythia8_bbbar_Detroit_B0_Dpm_Kpipi.cfg` and
  `config/pythia8_bbbar_Detroit_Bp_D0_Kpi.cfg`: Detroit tune, `HardQCD:hardbbbar` (massive
  gg, qq̄ → bb̄; the underlying event is that of a hard bb̄ collision), B decays of the PYTHIA table,
  the D forced as above.
  - **Trigger** on the B: B⁰ / B̄⁰ (B±) with pT > `PY_TRIG_PTMIN` and |y| < `PY_TRIG_YMAX`.
  - **Truth** (`sim/PyCharmTruth.h`, modes `b0dp`, `bpd0`): the D of the chain of the highest-pT such B
    (nearest B ancestor through D*, ...); D not from such a B are skipped (counted in the
    `PYCHARMTRUTH` line). Events whose B has no such D have no side-file line.
  - Mixing: PYTHIA's, as in the single-particle mode. The HepMC record does not mark an oscillated
    B (no B⁰ → B̄⁰ entry, status 1 / 2 only), so `bpid` is the flavour at production and an event
    does not tell whether its B oscillated.
  - Chunk tag `wPYsigB0_Dplus<run>_s…`, `wPYsigBplus_D0<run>_s…`.
- **Side file:** the D line of the charm species (D momentum, D decay point, D proper time, L_xy of the
  D decay point from the primary vertex, the K and π) plus 9 columns: pid of the B (at production),
  B momentum, B decay point, B proper time (ps), L_xy of the B decay point.
- **`gen` tree** of `dmatch_<tag>.root`: the branches of the charm species plus `bpid`, `bpt`, `by`,
  `bt` (ps), `blxy` (cm); `pt`, `y`, `lxy` are those of the D. Only B species have these branches.
- **`hijing_sig`** takes the B species too (the single-B generator with the HIJING event); not tested.

## Input files that are not in the CDB

The files of the prepared runs are in the shared directory (`SHAREDIR`, default in
`util/shared.sh`), in the same sub-directory as in the package. A file of the same name in the clone
is used first; a run is looked up in a per-run table of the clone first and in the shared table
second. `<tag>` is the CDB tag of the reconstruction (2026p005, 2026p006 or 2026p007). Maps, masks
and per-run table lines exist for the prepared p+p runs with 2026p007 and for run 79516 with
2026p005 and 2026p006. The hit-shift tables exist for run 79516 and are used for all runs
(`SHIFT_RUN`).

| Kind | File | Used by | Where |
|---|---|---|---|
| TPC distortion map | `fwd<run>_static_<tag>.root`; runs with several maps: `fwd<run>_static_<tag>_k<j>.root` and the segment map `fwd<run>_<tag>_segmap.txt` | pass 1: `sim/sim1_v2l.C` applies it as the static TPC distortion of the simulated hits | `maps/` |
| Dead-pad mask | `tpcdead_<run>.txt` | pass 2: `reco/EmbMerge3.h` drops the embedded TPC hits on these pads | `masks/` |
| Silicon hit-shift table | `shift_table_<run>_<tag>.txt` | pass 1: `sim/SiG4Shift.h` moves the MVTX and INTT hits to the alignment of the tag | `tables/` |
| TPC hit-shift table | `tpc_shift_table_<run>_<tag>.txt` (none for 2026p005, which has no TPC alignment) | pass 1: `sim/TpcG4Shift.h` moves the TPC hits to the alignment of the tag | `tables/` |
| Merge time shift, per-run table | `tpcshift_<tag>.txt` | pass 2: `run/job_emb.sh` reads the time-bin shift of the run for `reco/EmbMerge3.h` | `tables/` |
| Drift velocity, per-run table | `vdrift_<tag>.txt` | map building: `prep/job_prep.sh fwd` passes it to `prep/fwdmapr.C` | `tables/` |
| V0 cuts and binning | `cuts.h`, `binning.h` (includes `util/HistogramTools.h`) | analysis: `ana/effemb3t.C` | `config/`, in the repository |
