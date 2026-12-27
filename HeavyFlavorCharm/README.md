# HeavyFlavorCharm: open-charm (D±) yields against collision rate in sPHENIX run-3 p+p, with embedding

Analysis package of the D± → Kππ rate-dependence study in p+p at 200 GeV (release ana.591, CDB tag 2026p007): charm-hadron and K0S yields
per reconstructed vertex against the collision rate, embedding of simulated D± and K0S into data events (made with the `TrkEmbedding` package of
this repository), and data-against-embedding comparisons. It replaces the collection of scripts the analysis note was made with; laid out like
`LightFlavorV0`.

## Status (2026-12-27)

The package is being filled stage by stage. A stage is in the package once the acceptance test shows that it reproduces, byte for byte, the
outputs the analysis note was made with.

| Stage | Script | In the package | Content |
|---|---|---|---|
| Event counts, D± yields per run and by pT | `scripts/dpyield.sh` | yes | file list, events per file, per-run yield per vertex, three event classes |
| D± yields against split vertices | `scripts/dpsplit.sh` | yes | classes with the vertices of a crossing merged within 0–3 cm |
| K0S mass histograms and fixed-width yields per run | `scripts/ksrate.sh` | yes | event classes, cut sets, decay-length split |
| K0S yields per run, free widths | `scripts/ksfree.sh` | yes | fits of the K0S peak per run, event class and cut set |
| D± yields of rate groups, free widths | `scripts/dpfree.sh` | yes | D± high-rate / low-rate ratio from group fits |
| K0S data against embedding, bin by bin | `scripts/kscmp.sh` | yes | peak, share of the signal per bin, ratio of the runs |
| K0S variable distributions and hit counts | `scripts/ksvars.sh` | yes | 32 variables, two rapidity cuts, four samples, two runs |
| Vertex counts per run from the track DSTs; vertex lookups of candidates | – | not yet | Condor stages |
| D0, D*, K0S-mass probes | – | not yet | Condor stages |
| K0S embedding efficiencies | `scripts/embks.sh` | yes | chunk bookkeeping, efficiency per class and bin, ratio of the runs, vertex efficiency |
| PYTHIA D± embedding | `scripts/embpy.sh` | yes | D± efficiency, vertex / track efficiency, mass peaks against data |
| Vertices per embedded collision | `scripts/vpc.sh` | yes | converts a ratio per generated collision into one per reconstructed vertex |
| Single-D± embedding efficiencies and mass peaks | – | not yet | |
| Embedding samples | – | not yet | will be `TrkEmbedding` configurations in `prod/emb/` |
| Numbers and tables of the note | – | not yet | `python/` |

`docs/CHAIN.md` lists, for every stage, the macros, the script of the earlier analysis it replaces and the reference outputs.

## Directory layout

| Directory | Content |
|---|---|
| `config/` | `hfc.cfg` (defaults: output root, result set, release), `sets/<set>.cfg` (inputs of a result set), `accept_<set>.md5` (reference checksums of the acceptance test) |
| `scripts/` | one script per stage, `run_analysis.sh` (all analysis stages), `accept.sh` (acceptance test), `env.sh` (sourced by all) |
| `macros/` | ROOT macros and headers; copies of the macros of the earlier analysis (origin and checksums in `docs/macros_origin.txt`) |
| `docs/` | `CHAIN.md` (stages, macros, references), `macros_origin.txt` |

## Quick start

```bash
cd HeavyFlavorCharm
bash scripts/accept.sh            # all analysis stages of the set note_p7 + comparison with the reference (about 50 minutes on a login node)
bash scripts/accept.sh note_p7 "ksfree dpfree"   # only some stages
bash scripts/ksvars.sh mytag      # one stage; output in $HFC_OUT/<set>/ksvars_mytag/
HFC_SET=<set> bash scripts/run_analysis.sh mytag
```

Every stage writes into a new directory `$HFC_OUT/<set>/<stage>[_<tag>]/` and stops if it exists. The stage log `<stage>.log` in that directory
ends with `<STAGE> DONE` or `<STAGE> STOP`. The macros are copied into the output directory and compiled there; nothing is written into the package.

## Configuration

- `config/hfc.cfg`: `HFC_OUT` (output root), `HFC_SET` (result set), `HFC_REL` (release). A value set in the environment wins.
- `config/sets/<set>.cfg`: the inputs of one analysis pass (data file lists, sample segments, embedding chunk lists, normalisation files, reference
  simulation). A new data production or new embedding samples are a new set, never an edit of an existing one.
- Result set `note_p7`: the inputs of the analysis note of 2026-12-27 (X. Dong's `charm591/prodfull` KFParticle files; K0S embedding samples of
  2026-12-25/26 made with the earlier heavy-flavour job scripts).

Limits of the present macros: the K0S comparison macros are written for the two runs 81556 (high rate) and 80908 (low rate); the rate groups of
`dpfree.sh` are cut at 10, 13 and 17 vertices per event.

## Acceptance test

`scripts/accept.sh [set]` runs the analysis stages into new directories and compares each result file with its checksum in
`config/accept_<set>.md5`. For `note_p7` these are the checksums of the files in the `logs/` directory of the analysis note (for the
summaries of the embedding stages without their date lines). The log
`$HFC_OUT/<set>/accept_<tag>.txt` ends with `ACCEPT PASSED: n of n result files identical to the reference` or `ACCEPT FAILED: ...`.

## Changes with respect to the scripts the note was made with

- One script per stage with the inputs taken from the result set, instead of drivers with fixed paths; the checks of the old drivers against earlier
  output directories are replaced by the acceptance test.
- Only the last version of each macro is kept (`kvf11.C`, `kvn2.C`, `kscf2.C`, `kvd4.C` / `kve4.C` / `kvm4.C`).
- `macros/dp8.C`, `dp9.C`, `dp9c.C`, `dp9d.C`, `dp9f.C`: the header `c9.h` is included from the macro directory, and the path stem of the momentum-scale maps can be replaced with the
  environment variable `HFC_NNMAP7`.
- `macros/vpc.C`: the directory with the input files is taken from the environment variable `HFC_VPC_TOP` (one line). No other macro is changed.
- The summaries of `embks.sh` and `embpy.sh` hold result lines only; start and end times are in the stage logs.
