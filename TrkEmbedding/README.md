# Single-particle embedding into run-3 p+p data, run 79516, with dead-channel masking (package of 2026-12-09)

This directory has everything needed to embed π±, K±, p, p̄, K0S, Λ and Λ̄ into run 79516: the code, plus the input files that are not in the CDB.

- Every path in the scripts points into this directory.
- The data DSTs are read in place from `/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001/` (`DST_COMBINED` + `DST_TRKR_TRACKS`).
- `MD5SUMS.txt` lists every file.

## Configuration: `emb/emb.cfg`

The file uses bash syntax. The job reads it at start; a different file can be passed as the 5th job argument.

- **`SPECIES`:** the particles to embed. Choices: `pi+ pi- K+ K- Kshort proton antiproton Lambda Lambda_bar`.
  - With several species listed, each chunk embeds one of them. The species rotates with `(segment + chunk) % N` over the list.
  - Default: `"Kshort Lambda Lambda_bar"`.
- **`PTMIN`, `PTMAX`:** generated pT range in GeV/c, flat in pT. Default 0.3–6.0.
- **`YMIN`, `YMAX`:** generated rapidity range, flat in y. Default −1.1 to +1.1.
- **Per-species overrides:** `PTMIN_<key>`, `PTMAX_<key>`, `YMIN_<key>`, `YMAX_<key>`, with `<key>` = `pip`, `pim`, `Kp`, `Km`, `proton`, `antiproton`, `Kshort`, `Lambda`, `Lambda_bar`.
- **`LXY`:** V0 species only, the maximum true decay length L_xy in cm. Default 4.5. The V0 efficiency is for L_xy ≤ LXY.
- **`XING_X`:** what is embedded at crossings 1–359.
  - `particle` (default): one particle of the chunk's species, as at crossing 0.
  - `pythia_mb`: a PYTHIA8 inelastic p+p event at 200 GeV.
  - `pythia_v0`: a PYTHIA8 event with at least one trigger particle.
  - In both PYTHIA modes, strange hadrons are left to Geant4 to decay.
- **`PY_CARD`:** the PYTHIA8 card for `pythia_*`.
  - `Detroit_Tony` (default): `config/pythia8_MB_Detroit_Tony_K0decay.cfg`, the Detroit tune.
  - `CR2ALICE`: `config/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg`, Monash with the ALICE QCD-based colour reconnection (mode 1, junctions on) and ALICE-tuned string parameters.
  - Any other value is taken as a card file name in `config/` or as an absolute path.
  - For a non-default card, the card name is added to the chunk tag (e.g. `wPYmbCR2ALICE79516_s…`), so samples with different cards do not overwrite each other.
  - **With `pythia_*`, nothing is embedded at crossing 0, and `SPECIES`/`PTMIN`/`PTMAX`/`YMIN`/`YMAX` are not used.**
- **`PY_TRIG_PIDS`, `PY_TRIG_PTMIN`, `PY_TRIG_YMAX` (and optional `PY_TRIG_ETAMAX`):** the `pythia_v0` trigger, i.e. any of these PDG ids above the pT threshold and within |y| (and |η| if set). Default: K0S, Λ, Λ̄, pT > 0.5 GeV/c, |y| < 1.1, no η cut.
- **`PY_TRK_PTMIN`, `PY_TRK_PTMAX`, `PY_TRK_YMAX`:** the range of charged primaries counted in the PYTHIA single-track efficiency. Default 0.2–6 GeV/c, |y| < 1.1.

## What one chunk does (`emb/emb3/job_emb.sh RUN SEG CHUNK NEV [CONFIG] [SHIFT=7]`)

**Events and particles.** One chunk takes NEV data events of one segment, skipping CHUNK×NEV events. Into every event it embeds two particles of the chunk's species:
- **Crossing 0:** one particle at the crossing-0 vertex with the most tracks, in bit-12 events.
- **Crossings 1–359:** one particle at a random vertex with at least 2 tracks.

**Steps.**
1. **Vertex dump** (ana.581). `emb/allv/vtxdump2.C` writes the data vertices of the segment to `vtx0_*` and `vtxx_*`.
2. **Pass 1** (ana.585). `emb/v2l/code/sim1_v2l.C` with the generator `V0DecayGen.h` runs once for each crossing set and writes `sim0_*` and `simx_*`. Truth goes to the side files `side0_*` and `sidex_*`.
   - **π±, K±, p, p̄:** one Geant4 primary at the vertex. Geant4 handles the physics, including π/K decays in flight.
   - **K0S, Λ, Λ̄:** decayed by hand into the charged channel (π⁺π⁻, pπ⁻, p̄π⁺), with true L_xy ≤ LXY.
   - **Geant4 settings:**
     - the run-79516 CDB and TPC readout;
     - the static TPC distortion map `emb/lut/fwd79516_static.root`;
     - silicon hits shifted to the data alignment, using `emb/shift/shift_table_79516.txt` (`SiG4Shift.h`).
3. **Pass 2** (ana.581, same release as the data production `ana581_2026p005_v001`).
   - **Merge:** `emb/emb3/poly_emb3.C` merges the simulated hits into the data with `EmbMerge3.h`, including:
     - TPC pedestal 74.4 ADC, ZS thresholds 10/20/20 ADC, time-bin shift 7;
     - **masking:**
       - embedded TPC hits on the dead pads listed in `emb/mask/tpcdead_79516.txt` are dropped;
       - embedded INTT hits on half-ladders with no data hits in the current and previous 30 events are dropped.
   - **Tracking:** `emb/code/prod581/jobc_emb.C` reconstructs the tracks and writes the embedded DST `emb_*`.
4. **Analysis** (outputs `eff0_*` for crossing 0 and `effx_*` for crossings 1–359).
   - **π±, K±, p, p̄: single-track efficiency** (`emb/v2l/code/trkeff.C`, ana.581).
     - **Match:** a generated particle is matched to the closest fitted track (`SvtxTrackMap`) with the same charge, |Δφ| < 0.03, |Δη| < 0.03 and |pT/pT_true − 1| < 0.15.
     - **Quality:** MVTX ≥ 1, INTT ≥ 1 and TPC ≥ 20 clusters, counted on the track's silicon and TPC seeds.
     - **Histograms** (true variables): `den_`, `num_` (matched) and `numq_` (matched + quality) vs pT, η, y and φ. The `_vtx` versions contain only particles placed at a found data vertex.
     - **Tree:** `gen`, one entry per generated particle, with the match, reco kinematics, cluster counts and track crossing.
     - **Denominator:** |z_vtx| < 10 cm.
   - **K0S, Λ, Λ̄: V0 efficiency.**
     - **KFParticle** (ana.585): `emb/code/kfp/Fun4All_HF_Polyseed.C` + `HF_selections_Oct26.C` (data macros, no momentum-scale correction), writing `kfp_pipi_*` and `kfp_ppi_*`.
     - **Efficiency:** `emb/v2l/code/effemb3t.C`. Truth comes from the side files and the cuts/binning from `config/cuts.h` and `config/binning.h`.
       - Fiducial region: 0.3 < pT < 6 GeV/c, |y| < 0.5, |η| < 1. The generated range must cover it.
       - Histogrammed vs pT, η, y, φ, decay time and decay length.
   - **PYTHIA mode (`XING_X = pythia_*`):** truth is taken from the Geant4 truth of the simulated PYTHIA event by `emb/v2l/code/g4side.C`, written as side files `sidev0x_*` and `sidetrkx_*`.
     - `sidev0x_*`: primary K0S/Λ/Λ̄ that Geant4 decayed into the charged channel.
     - `sidetrkx_*`: primary π±, K±, p, p̄.
     - Outputs:
       - KFParticle: `kfp_pipi_*`, `kfp_ppi_*`. No file is written if there is no candidate.
       - V0 efficiency (`effemb3t.C`): `effv0x_*`.
       - Single-track efficiency of the charged primaries (`trkeff.C`): `efftrkx_*`.
     - The efficiency macros accept several particles per event.

**Output.** Everything goes to `emb/out/<RUN>/<tag>`, with tag `w<key><RUN>_s<seg>_c<chunk>`. All outputs, including the sim and embedded DSTs, are written on the worker's scratch disk and copied there at the end of the job by `condor/localio.sh`.

## Input files that are not in the CDB

- **`emb/lut/fwd79516_static.root`:** static TPC distortion map for run 79516, used in pass 1.
- **`emb/shift/shift_table_79516.txt`:** per-sensor MVTX/INTT hit shift (data alignment vs simulation geometry), from run 79516.
- **`emb/mask/tpcdead_79516.txt`:** TPC dead-pad map: 20,500 pads (12.9%), built from 5 segments spread over the run.
- **`config/cuts.h`, `config/binning.h`:** cuts and binning of the V0 efficiency. `binning.h` includes `util/HistogramTools.h`.

## How to run

```bash
P=/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209
vi $P/emb/emb.cfg                            # species, pT and rapidity ranges
mkdir -p /tmp/log_$USER                      # Condor user log directory on the submit host
cd $P/emb/emb3
condor_submit emb.job LST=lists/all_79516.txt
```

**Chunk list.** `lists/all_79516.txt` has lines of `run segment chunk`. It covers every 10th segment present in both DST types, with chunks 0–4 of 200 events, for 3,783 segments and 18,915 chunks in total.

**Smoke test first.** Use a copy of `emb.job` with fewer events (change `200` in `Arguments`) and a one- or two-line list. Each log `emb/out/79516/<tag>/log_<tag>.txt` should end with `EMBJOB END ... rc 0` and show:
- `EMBMERGE3 mask: INTT event memory 30, TPC dead pads 20500`;
- the `V0DECAYGEN` line with the species and ranges;
- the `TRKEFF` (charged species) or `EFFEMB` (V0 species) summary lines.

**Cost.** About 3 CPU-h per 200-event chunk (estimated from the earlier V0 production), with a 4 GB memory request.

**Releases.** ana.585 for the simulation and KFParticle; ana.581 for the reconstruction of the embedded events and the track efficiency.
