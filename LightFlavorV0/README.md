# LightFlavorV0: K0S, Λ, Λ̄ spectra and ratios in sPHENIX run-3 p+p

Analysis chain of the light-flavour V0 measurement in p+p at 200 GeV: K0S, Λ, Λ̄ spectra,
(Λ+Λ̄)/2K0S and Λ̄/Λ versus pT and multiplicity class (silicon seeds, nSiSeeds), and the comparison
with STAR (PRC 75, 064901). Selection s7 (topological cuts + data dE/dx PID cut for Λ, Λ̄).

- **Code and configuration only.** Outputs go to shared disk (`LFV0_OUT`), one directory per result set.
  Nothing is written into the clone; ROOT libraries are built in a node-local work directory.
- **Location-independent.** The scripts take the package directory from their own location.
- **Result sets.** A result set is one reconstruction + its inputs (`config/sets/<set>.cfg`). Sets never
  overwrite each other.
- **Site.** Written for SDCC (releases from `/opt/sphenix/core/bin/sphenix_setup.sh`).

## Status

| Part | State |
|---|---|
| Analysis stages (correction, cut-variation systematics, toys, budget, tables, plots) | in the package; set `ana581_2026p005` reproduces the note of 2026-12-27 (see [Acceptance test](#acceptance-test)) |
| Production stages: data (KFParticle candidates + seed table), embedding (V0 efficiency, PYTHIA vertex efficiency), crossing-0 simulation | job scripts and Condor files in `prod/` (see [Production stages](#production-stages)); written for ana.591 + 2026p007 |
| Fill jobs and derived inputs (data fills, efficiency mixture, vertex-efficiency file, PID efficiency, cut-variation fills, mass fits) | **not in the package yet**; the scripts that made them for `ana581_2026p005` are listed in `docs/CHAIN.md` |
| Result set `ana591_2026p007` (17 runs) | configuration only, inputs not produced |

## Production stages

The production stages make the candidates and simulation samples the analysis stages start from. They run on HTCondor,
read their inputs in place, write outputs and logs in the job's scratch directory and copy them to
`$LFV0_OUT/<set>/` at the end of the job. Release, production tag and input locations are in `config/sets/<set>.cfg`.

| Stage | Job | What one job does | Output under `$LFV0_OUT/<set>/` |
|---|---|---|---|
| data | `prod/data/job_data.sh` | for each segment of its list: seed table (`NSiSeedTable`) and KFParticle K0S → ππ, Λ → pπ candidates from `DST_TRKR_TRACKS` + `DST_TRKR_SEED` | `data/run_<run>/{nss,pipi_reco,ppi_reco,logs}/` |
| V0 embedding | TrkEmbedding `run/job_emb.sh` with `prod/emb/v0.cfg` | one chunk: K0S, Λ or Λ̄ embedded in data events at crossing 0 and at crossings 1–359, reconstruction, KFParticle, efficiency histograms | `emb/v0/<chunk>/` |
| PYTHIA embedding | same job with `prod/emb/pyv0_{det,cra}.cfg`, `pymb_{det,cra}.cfg` | one chunk: PYTHIA8 events (with a V0, or inelastic) embedded at crossings 1–359 → vertex efficiency | `emb/pyv0_det/<chunk>/`, ... |
| crossing-0 simulation | `prod/x0/job_x0.sh` | one file of PYTHIA8 inelastic events, full simulation and reconstruction, per-event vertex tree | `x0/<card><mask>_<run>/`, `x0/pe/` |

The embedding is done by the TrkEmbedding package of the same clone (`../TrkEmbedding`, or `EMBTOP`); this package only
provides the configuration of each sample. At submission `scripts/prod_submit.sh emb` makes a frozen, read-only copy of
TrkEmbedding (`scripts/emb_snapshot.sh`: the files tracked by git, in `$SETDIR/condor/emb/snap/TrkEmbedding_<commit>_<md5>`)
and the jobs run that copy, so a later change of TrkEmbedding does not reach jobs that are running or waiting; one copy is
shared by all submissions of the same content. TrkEmbedding must have no uncommitted change (`LFV0_SNAPDIRTY=1` copies the
working tree anyway; `LFV0_EMBLIVE=1` runs the package in place). The commit and the copy are written to `logs/submit.txt`.
The configurations `prod/emb/*.cfg` and `config/` of this package are read in place by each job when it starts.

```bash
cd LightFlavorV0
bash scripts/build_nss.sh                                   # once per release: NSiSeedTable -> $LFV0_OUT/install/<release>
# data: job list of a run (10 segments per job), then submit
bash prod/data/mklist.sh 79516 10 > /tmp/$USER/d79516.txt
bash scripts/prod_submit.sh data /tmp/$USER/d79516.txt
# embedding: chunk list "run segment chunk" from TrkEmbedding, then submit one sample
bash ../TrkEmbedding/run/mklist.sh 79516 10 5 > /tmp/$USER/e79516.txt
bash scripts/prod_submit.sh emb /tmp/$USER/e79516.txt SAMPLE=v0
# crossing-0 simulation: list lines "segment card(det|cra) mask(m|u) run-of-the-masks"
bash scripts/prod_submit.sh x0 my_x0_list.txt NEV=1000
```

`LFV0_DRYRUN=1 bash scripts/prod_submit.sh ...` prints the `condor_submit` command without submitting.

Notes

- **Seeds file.** In `ana591_2026p007` the tracks DST has no clusters and no silicon seeds. Without the `DST_TRKR_SEED`
  segment the candidates have hit counts 0 and dE/dx −1 (the selection needs both), so the data job reads both files
  (`SEEDDST=1` in the set).
- **Crossing-0 simulation and the conditions tag.** The simulation runs with the `MDC2` tag, whose Acts material map and
  geometry configuration were replaced on 2026-12-15. The data productions still use the previous files, so the job pins
  them and stops (rc 5) if the simulation log does not show the pinned files.
- **Kinematic ranges.** The embedded V0s are generated from pT 0 (`PTMIN=0.0` in `prod/emb/v0.cfg`; no pT threshold in the PYTHIA
  filter, `PY_TRIG_PTMIN=0.0` in `prod/emb/pyv0_*.cfg`). The "V0 event" of the vertex efficiency is an event with a primary K0S, Lambda or
  Lambda-bar of pT > `V0EVPT` (set config; 0.2 in `ana591_2026p007`, unset = 0.3) and |eta| < 1: `prod/x0/pyev.C` reads it as `PYEV_V0PT`. The lowest edge of the spectra is a setting of the set: `PTKMIN` (K0S) and `PTLMIN` (Lambda, Lambda-bar),
  exported as `CV_PTKMIN`, `CV_PTLMIN` and read by `macros/effcls4.C` (`EFFCLS4_BINS=star`); unset = 0.3 and 0.6 (`ana581_2026p005`).
  `ana591_2026p007`: K0S from 0.2, Lambda and Lambda-bar from 0.4 GeV/c. The integrals stay 0.6-4.5 GeV/c. NOT extended below 0.6 GeV/c:
  the bins `CV::PB` of the cut variations, the signal-window fractions and the PID-efficiency table, the pion dE/dx band below
  p = 0.2 GeV/c, the systematic budget and the tables.
- **Rapidity and eta.** Candidates: V0 |y| <= 0.5 and |eta| <= 1, daughters |eta| <= `ETADAU`. Yields are per unit y in |y| < 0.5. Below pT 0.25
  (K0S) and 0.55 GeV/c (Lambda) the V0 |eta| cut removes part of |y| < 0.5 (Lambda at pT 0.4: 23%). `ana591_2026p007` therefore takes the
  efficiency denominator without |eta| requirement (`DENETA=0` -> `EMBEFF_DENETA`, `macros/embeff.C`), so the efficiency corrects for it;
  unset = denominator with |eta| <= 1 (the definition of `ana581_2026p005`, whose bins start above these values).
- **Daughter pT cut.** `PTDAU` of the set (`CV_PTDAU`, `macros/cutvars.h`; unset = 0.2 GeV/c): `ana591_2026p007` uses 0.15 GeV/c for
  K0S, Lambda and Lambda-bar, in data and efficiency.
- **Daughter η cut.** In `ana591_2026p007` both V0 daughters must have |η| ≤ 1 (`ETADAU=1.0` in the set; `scripts/env.sh` exports it
  as `CV_ETADAU`, read by `macros/cutvars.h`). `ana581_2026p005` has no daughter η cut.
- **V0 efficiency.** `scripts/embeff.sh <sample>` computes the efficiency from the saved embedding chunks with `macros/embeff.C`, which
  selects the candidates with the same `macros/cutvars.h` as the data (so a cut of the set is applied to both by construction) and
  counts a matched candidate in its reconstructed pT bin whatever its generated pT. Output: `$SETDIR/eff/<sample>_{0,x}.root`.
  The efficiency files written by the TrkEmbedding job itself (`eff0_*`, `effx_*`) use TrkEmbedding's own cut strings and are not used.
  Not connected to the correction stage yet (per-run mixture, see `docs/CHAIN.md`).
- A job that ends with `rc` ≠ 0 in its log (`... END ... rc`) has not produced a complete output; resubmit its list line.

## Directory layout

| Directory | Content |
|---|---|
| `config/` | `lfv0.cfg` (defaults: output location, normalisation, settings of the correction macro), `tags.cfg` (result tags and variations), `sets/<set>.cfg` (inputs of a result set), run lists |
| `scripts/` | one script per stage, `run_analysis.sh` (all analysis stages), `accept.sh` (acceptance test), `env.sh` (sourced by all) |
| `macros/` | ROOT macros and headers: `effcls4.C` (data fill, class counts, correction), `xsec0.C` (cross sections, STAR comparison), `vtxcls.C`, `nb12.C`, `combeff.C`, `cutsys6.C`, `pideff7.C`, `masschk.C`, cuts and binning |
| `python/` | toys (`vtxtoy.py`), budget (`sysbud.py`), tables (`mk_*.py`), figures (`clsplot.py`, `sysplot5.py`, `sysplot6.py`, `bmnsi.py`) |
| `prod/` | production stages: `data/` (job, macros, job lists), `emb/` (TrkEmbedding configurations of the samples), `x0/` (crossing-0 simulation), Condor files `data.job`, `emb.job`, `x0.job` |
| `src/nsiseedtable/` | Fun4All module `NSiSeedTable` (event / vertex table with silicon-seed counts and GL1 information), built by `scripts/build_nss.sh` |
| `util/` | `rootslot.sh` (limits the ROOT processes run at the same time on a login node), `localio.sh` (Condor jobs: write in the job's scratch directory, copy to the shared disk at the end) |
| `docs/` | `CHAIN.md`: the full chain, stage by stage, with the inputs each stage needs and where they came from |

## Quick start

```bash
cd LightFlavorV0
export LFV0_SET=ana581_2026p005          # result set (default: ana591_2026p007)
setsid nohup bash scripts/run_analysis.sh > /dev/null 2>&1 &      # about 25 min on a login node
cat $LFV0_OUT/$LFV0_SET/logs/run_analysis.txt                     # progress; ends with RUN END
```

Single stages, in order: `correct.sh [tag ...]`, `cutsys.sh`, `toys.sh [N]`, `budget.sh`, `tables.sh`,
`plots.sh`. Each checks its inputs first and returns non-zero on failure. The plots need a python with
matplotlib: run `scripts/setup_python.sh` once (makes `$LFV0_OUT/venv`) or set `LFV0_PYPLOT`.

## Configuration

`config/lfv0.cfg` (every value can be set in the environment instead):

| Variable | Default | Meaning |
|---|---|---|
| `LFV0_SET` | `ana591_2026p007` | result set |
| `LFV0_OUT` | `/sphenix/tg/tg01/hf/yezhenyu/Hadronization/LightFlavorV0_out` | output root on shared disk |
| `LFV0_SCRATCH` | `/tmp/${USER}_lfv0` | node-local work directories |
| `LFV0_NROOT` | 2 | ROOT processes at the same time on the login node |
| `SMBD`, `SINEL` | 24.0, 42 mb | normalisation of crossing 0 (bit 12) and of crossings 1–359 |
| `ENV_BASE` | | settings of the correction macro common to all tags |
| `NTOY` | 60 | toys of the vertex-efficiency file |

`config/tags.cfg`: one line per tag (Λ fill, vertex file, changes of `ENV_BASE`). `s7` is the result;
`s7va`, `s7n25`, `s7n35`, `s6`, `s6p3`, `s6p5`, `s5`, `s6t` feed the systematic budget; `s6v` is the
selection without the PID cut.

`config/sets/<set>.cfg`: release, run list, label, and the input files of the analysis stages (data fills,
class counts, V0 efficiencies, vertex efficiencies, feed-down, signal-window fractions, PID efficiency,
cut-variation fills, bit-12 count).

## Outputs of a result set (`$LFV0_OUT/<set>/`)

| Path | Content |
|---|---|
| `logs/cls4m_<tag>.txt`, `logs/xs0_<tag>.txt` | correction and cross-section logs (the numbers) |
| `figures/xs0_<tag>/` | ROOT figures and `cls4m_<tag>_{yields,ratios}.root` |
| `logs/cutsys6.txt`, `logs/vtxtoy.txt`, `logs/vtxtoy/` | cut-variation systematics, toy summary, toy files |
| `sys/sysbud.json`, `sys/sysbud.txt` | systematic budget, per bin and integrated |
| `analysis_note/tables/` | LaTeX tables and number macros |
| `sys/`, `cls/`, `bmnsi/` | final figures (png) |
| `logs/provenance.txt`, `logs/inputs_md5.txt` | per stage run: date, host, release, ROOT version, package commit; checksums of the inputs |

## Acceptance test

`scripts/accept.sh` compares the outputs of a set with reference outputs named in its configuration
(`REF_*`). For `ana581_2026p005` the reference is the analysis of the note of 2026-12-27: for the ten
tags the correction logs and the cross-section lines, the cut-variation log, the 61 toy vertex files
and the toy summary, `sysbud.json`, and ten table files. Every item must differ in 0 lines; the only
normalisation is the file-name prefix `18runs_mix_` of the reference, which the package dropped (it
appears in the logs and in one table caption). The figures (png) are not compared.
The result of the last run is in `logs/accept.txt` of the set.

## Changes with respect to the scripts the note was made with

The macros and python scripts are the ones of the note, with these changes only:
include paths (headers are in `macros/`); file names without the `18runs_mix_` prefix; the label of the
run sample in figures and captions comes from `LABEL` of the set (`LFV0_LABEL`); `mk_cls7.py` uses the
python of the release.
