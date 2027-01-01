# HeavyFlavorCharm: open-charm (D±) yields against collision rate in sPHENIX run-3 p+p, with embedding

Analysis package of the D± → Kππ rate-dependence study in p+p at 200 GeV (release ana.591, CDB tag 2026p007): charm-hadron and K0S yields
per reconstructed vertex against the collision rate, embedding of simulated D± and K0S into data events (made with the `TrkEmbedding` package of
this repository), and data-against-embedding comparisons. It replaces the collection of scripts the analysis note was made with; laid out like
`LightFlavorV0`.

## Status (2026-12-28)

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
| D0, D*, K0S-mass probes: fits | `scripts/probes.sh` | yes | from slim trees |
| Condor steps: slim trees of the probes; vertex counts, segment samples and vertex lookups from the track DSTs | `scripts/prod.sh` | yes | see [Condor steps](#condor-steps) |
| Data of a production with one file per run (X. Dong's second production) | `scripts/data.sh`, set `v2` | no reference: new data | link directory under the file names of the first production; see [Configuration](#configuration) |
| K0S embedding efficiencies | `scripts/embks.sh` | yes | chunk bookkeeping, efficiency per class and bin, ratio of the runs, vertex efficiency |
| Single-D± embedding | `scripts/embdp.sh` | yes | chunk bookkeeping, D± efficiency, momentum bias of the daughters and its table, track quality, mass peaks against data |
| PYTHIA D± embedding | `scripts/embpy.sh` | yes | D± efficiency, vertex / track efficiency, mass peaks against data |
| Vertices per embedded collision | `scripts/vpc.sh` | yes | converts a ratio per generated collision into one per reconstructed vertex |
| Embedding samples | `scripts/emb.sh` | yes (Condor step; the four samples made 2026-12-28) | the four samples of the note as `TrkEmbedding` configurations (`prod/emb/`) |
| Numbers and tables of the note | `scripts/tables.sh` | yes | the note's table scripts on the result files of the stages; see [Numbers and tables](#numbers-and-tables) |

`docs/CHAIN.md` lists, for every stage, the macros, the script of the earlier analysis it replaces and the reference outputs.

## Directory layout

| Directory | Content |
|---|---|
| `config/` | `hfc.cfg` (defaults: output root, result set, release), `sets/<set>.cfg` (inputs of a result set), `accept_<set>.md5` (reference checksums of the acceptance test), `tables_map.txt` (stage result file → log file of the note, for `tables.sh`) |
| `scripts/` | one script per stage, `run_analysis.sh` (all analysis stages), `accept.sh` (acceptance test), `env.sh` (sourced by all) |
| `prod/` | `job.sh` (the job of every Condor step) and `prod.job` (submit description); `emb/<sample>.cfg` (`TrkEmbedding` configurations of the embedding samples) and `emb.job` |
| `macros/` | ROOT macros and headers; copies of the macros of the earlier analysis (origin and checksums in `docs/macros_origin.txt`) |
| `tables/` | the table scripts of the note (`mk_p7*.py`, unchanged copies) and `runmk.py` (runs one and lists the files it reads) |
| `docs/` | `CHAIN.md` (stages, macros, references), `macros_origin.txt` |

## Quick start

```bash
cd HeavyFlavorCharm
bash scripts/accept.sh            # all analysis stages of the set note_p7 + comparison with the reference (about 60 minutes on a login node)
bash scripts/accept.sh note_p7 "ksfree dpfree"   # only some stages
bash scripts/ksvars.sh mytag      # one stage; output in $HFC_OUT/<set>/ksvars_mytag/
HFC_SET=<set> bash scripts/run_analysis.sh mytag
```

Every stage writes into a new directory `$HFC_OUT/<set>/<stage>[_<tag>]/` and stops if it exists. The stage log `<stage>.log` in that directory
ends with `<STAGE> DONE` or `<STAGE> STOP`. The macros are copied into the output directory and compiled there; nothing is written into the package.

## Condor steps

The analysis stages run on a login node. Six inputs of theirs are made by reading many files, on HTCondor, with `scripts/prod.sh`:

| Kind | One job | Product (name it in the result set) |
|---|---|---|
| `d0slim`, `dstslim`, `ksmslim` | one candidate file → slim tree | `slim.txt` → `D0_SLIM`, `DST_SLIM`, `KSM_SLIM` (stage `probes`) |
| `vtxcount` | 50 track-DST segments → vertices per segment | `vcnt_runs.txt` → `VCNT_RUNS` (stages `dpyield`, `probes`) |
| `vtxsample` | the 200-segment sample of one run → vertices per segment | `lists/s_<run>.txt`, `runs.txt`, `dvs_s.txt` → `KS_SEGLIST_DIR`, `KS_RATE_RUNS`, `KS_NORM_DVS` |
| `vtxlookup` | the D± candidates of one run with more than one vertex in the crossing → those vertices | `dvc_all.txt` → `DVC_ALL` (stage `dpsplit`) |

```bash
bash scripts/prod.sh d0slim prep t1      # new directory, compiled macro, job list, submit file; "condor_submit -dry-run" check; nothing submitted
bash scripts/prod.sh d0slim test t1      # one job on this node; its text output is compared with the earlier analysis
bash scripts/prod.sh d0slim submit t1    # condor_submit (HFC_DRYRUN=1: print the command only)
bash scripts/prod.sh d0slim collect t1   # after the jobs: completeness check and the product
```

`bash scripts/prod.sh <kind> local <tag>` takes the place of `submit` where the jobs are short: it runs them on the login node, one after the
other (the slim jobs of a production with one candidate file per run take seconds each). The slim macros of `d0slim` and `dstslim` are `D0_SLIM_MAC` and
`DST_SLIM_MAC` of the set (defaults `d0slim.C`, `dstslim.C`).

The job directory is `$HFC_OUT/<set>/prod_<kind>_<tag>/`; the jobs run its own copy of `prod/job.sh` and its own compiled macro. Memory
requests are those of the earlier analysis (3072 MB for the slim jobs, 2048 MB for the DST jobs).

## Embedding samples

The embedding samples are made by the `TrkEmbedding` package of this repository (its `run/job_emb.sh`, unchanged) with one configuration of this
package per sample, on HTCondor, with `scripts/emb.sh`:

| Sample | Configuration | Content | Replaces (earlier analysis) |
|---|---|---|---|
| `dplus` | `prod/emb/dplus.cfg` | one D± → Kππ at the crossing-0 vertex and one at a vertex of crossings 1–359 of each data event; flat in pT (0–10 GeV/c), \|y\| < 1.1 | `emb8v8t_dplus` |
| `pydplus` | `prod/emb/pydplus.cfg` | a PYTHIA8 event with a D± → Kππ (pT > 1.5 GeV/c, \|y\| < 1.1) per data event, as an additional collision | `emb9py_dplus` |
| `ks` | `prod/emb/ks.cfg` | one K0S → π⁺π⁻ at each of the two vertices; flat in pT (0.4–3.2 GeV/c), \|y\| < 1.1; decay length not truncated | `emb10ks/ks` |
| `pyks` | `prod/emb/pyks.cfg` | a PYTHIA8 event with a K0S → π⁺π⁻ (pT > 0.5 GeV/c, \|y\| < 1.1) per data event, as an additional collision | `emb10ks/pyks` |

The options behind them (species `Kshort_hf`, `XING_X=pythia_sig`, `PY_PLACE=extra`) are described in the `TrkEmbedding` README, section
"Samples of the heavy-flavour analyses". All four use release ana.591 with CDB tag 2026p007 and the release KFParticle.

```bash
export HFC_SET=note_p7e
bash scripts/emb.sh ks prep t1       # new directory, configuration, chunk list; seed and submit-file checks; nothing submitted
bash scripts/emb.sh ks test t1       # one chunk of 5 events on this node (about 15 minutes), compared with the same events of the earlier chunk
bash scripts/emb.sh ks submit t1     # frozen copy of TrkEmbedding into the job directory, then condor_submit (HFC_DRYRUN=1: print only)
bash scripts/emb.sh ks collect t1    # after the jobs: chunks.txt (finished chunks), missing.txt, totals
bash scripts/emb.sh ks compare t1    # candidates of every chunk against the same chunk of the earlier sample (compare.log)
bash scripts/emb.sh ks view t1       # the chunks under the names of the earlier samples, for the analysis stages
```

- **Chunks.** The result set names them: `EMB_SRC_<sample>` (chunk directories of an earlier sample; the same run, segment and chunk numbers are
  made) or `EMB_LIST_<sample>` (a file with lines `run segment chunk`), and `EMB_NEV` events per chunk. In the set `note_p7e` these are the chunks
  of the note's samples: 60 (`dplus`; runs 81556, 80908, 81566), 800 (`pydplus`; 81556, 80908), 160 (`ks`) and 160 (`pyks`), 250 events each.
- **Seeds.** The configurations set the pass-1 seed convention of the earlier analysis (`EMBSEED`), so a chunk holds the same generated events
  as the earlier chunk of the same run, segment and chunk number. `prep` checks this against the logs of the earlier chunks.
- **Frozen package copy.** `submit` exports the last commit of `TrkEmbedding` (`EMBTOP`, default: the package next to this one) into the job
  directory (`pkg/`) at the moment of submission and submits the jobs with that copy. The jobs read nothing else of `TrkEmbedding`: commits made
  after the submission do not reach them, and the checkout is free while they run. The commit and the time of the copy are in `pkg_commit.txt`
  and `submit.log`. Uncommitted changes of `TrkEmbedding` are not in the copy; their number is printed. `test` makes its own copy in
  `test/<time>/pkg/`; `prep` only reads the package for its checks. A job directory is submitted once: to submit again, prepare a new tag.
- **Job directory** `$HFC_OUT/<set>/emb_<sample>_<tag>/`: `pkg/` and `pkg_commit.txt` (from `submit`), `<sample>.cfg`, `emb.job`, `jobs.txt`, `chunks/<chunk>/` (the outputs of
  `TrkEmbedding`: `kfp_<channel>_<chunk>.root`, `dmatch_`, `side0_` / `sidex_`, `truthx_`, `vtx0_` / `vtxx_`, `emb_`, `log_`), `condor/`, `test/`.
- **Memory requests** are those of the earlier analysis: 8192 MB (`dplus`, `pydplus`), 5120 MB (`ks`, `pyks`).
- **Tests of 2026-12-27** (no sample has been made yet). One 5-event chunk per sample of run 80908 through `scripts/emb.sh test`: the truth
  files of the 5 events and the target lists are identical to the earlier chunks for all four; the candidates of those events are the same
  (`ks` 10, `pyks` 7; `dplus` and `pydplus` none on either side). 25-event chunks of run 81556 with the same configurations: see the
  `TrkEmbedding` README.
- **Analysis stages on these samples.** The stages `embks`, `embpy`, `kscmp` and `ksvars` and their macros read the chunk names of the earlier
  samples (`<name><run>_s<segment>_c<chunk>/` with `kfpP_<name>_` and `dmatchP_` files, logs with `EMB6JOB END` and `P EFFD` lines). `view` makes
  `$HFC_OUT/<set>/embview_<tag>/<sample>/run<run>/` with the finished chunks under those names (links to the files; the log is copied with those
  line starts), so the stages and macros are used unchanged. The result set `note_p7f` points the stages to the view of tag `t1227`.
- **Samples of 2026-12-28** (set `note_p7e`, tag `t1227`; 1,180 chunks, all ended with rc 0; 5,281 h of wall time, 257 GB) against the samples
  of the note, chunk by chunk with the same seeds (`compare`):
  - `ks` and `pyks`: the same candidates, 178,395 and 183,598, none only in one of the two samples.
  - `dplus` and `pydplus`: every candidate of the note's samples is there (1,818 and 14,395), plus 27 and 449 more. The note's samples were made
    with a patched KFParticle library with a preselection; these with the release.
- **Stages on the samples of 2026-12-28** (set `note_p7f`, tag `a1`; `embdp` in set `note_p7g`, tag `b1`) against the outputs the note was made with:
  - `embdp` (single D±): generated D± with a matched candidate 479, 365 and 468 of 10,000 in runs 81566, 81556 and 80908 (note: 477, 363, 465).
    The tree of the matched daughter tracks gives the same momentum-bias tables, azimuthal fits, track-quality and matching lines (0 differing
    lines). After the analysis cuts the same candidates are selected (276, 258, 209) and all mass-fit lines are those of the note; with the
    production cuts alone peak positions and widths move by at most 0.4 of their errors. With these bias tables `embpy` gives the result lines
    of `note_p7f`.
  - identical files: `kscmp` (2 of 2), `ksvars` (9 of 9), `vpc` (1 of 1), `embks` `pyeff_<run>.txt` (2 of 2) and `kseff_<sample>_<run>.txt` (4 of
    4). `embks/summary.txt` differs in its four bookkeeping lines (wall times, map names).
  - `embpy`: generated D± with a matched candidate 2,917 instead of 2,905 (run 81556) and 3,052 instead of 3,044 (run 80908), i.e. efficiencies
    0.0292 and 0.0305 instead of 0.0290 and 0.0304 for all generated. After the analysis cuts the same candidates are selected (1,302 and 1,149;
    with the one-vertex class 1,013 and 792), and the mass tables of these two selection levels are those of the note. With the production cuts
    alone the peak positions and widths move by less than their errors.

## Combined trend over all merged runs

Draws D±, D0, D* and K0S per vertex against vertices per event for every run of the result sets at once
(the note's 30 runs of set `p3` plus the runs of set `v2x`), with one peak shape for all runs. Driver used for
the 69- and 75-run passes: `hermes_tmp/hfc_v2_1228/vy1.sh` / `vy2.sh` in the ana591_p007 tree (output
`all3/`, `all4/`); the steps, in order:

| step | code | input → output |
|---|---|---|
| D± per run, one shape | `macros/dp9.C` on the concatenated file and count lists of all sets | `dp/dp9.txt` |
| D± trend: line and constant fits, bins, groups | `macros/dp9trend.C`, table `scripts/mktab.py` | `dp/dp9trend.txt`, `dp/tab_trend.tex` |
| D0, D* probes, high-rate runs of the set | `macros/d0fit2.C`, `macros/dstfit2.C` (`HFC_HI_RUNS`) | `d0/`, `dst/` |
| K0S per vertex, second production | `macros/ksrate3.C` (re-applies the first production's skim) + `macros/evfrac.C` (fraction of events with `eventNumber % 10 == 0` in the sample segments), fits `macros/ksfit3.C` | `ks/ksfree.txt`, `ks/evf.txt` |
| K0S per vertex per run, classes E1_LA / E0_LA | `scripts/ks_trend.py ksfree dvs groups evf out "label"` | `ks/ks_all_*.txt`, `ks/ks_all_summary.txt` |
| embedding overlay | `scripts/ovl5.py summary out kseff_*.txt` (K0S embedding efficiencies of all embedded runs, scaled at 80908 to the data fit) | `ks/emb_E1.txt` |
| figures | `macros/trendplot.C` (data by group + line), `trendplot2.C` (+ embedding points), `trendplot3.C` (+ a straight-line fit per embedding set, slope, chi2/ndf and y(20)/y(5) written on the figure) | `*.png` |

Input lines: `trendplot*.C` data `run group x y ey`, embedding `set x y ey` (set 1 drawn shifted by `dx1`).
K0S embedding efficiencies come from `macros/kseff.C`; see the change log for its sample-name fix.

## Configuration

- `config/hfc.cfg`: `HFC_OUT` (output root), `HFC_SET` (result set), `HFC_REL` (release). A value set in the environment wins.
- `config/sets/<set>.cfg`: the inputs of one analysis pass (data file lists, sample segments, embedding chunk lists, normalisation files, reference
  simulation). A new data production or new embedding samples are a new set, never an edit of an existing one.
- Result set `note_p7`: the inputs of the analysis note of 2026-12-27 (X. Dong's `charm591/prodfull` KFParticle files; K0S embedding samples of
  2026-12-25/26 made with the earlier heavy-flavour job scripts).
- Result set `note_p7c`: `note_p7` with the six Condor products taken from `scripts/prod.sh` passes of this package (tag `PROD_TAG`,
  default `c1`); it must give the results of `note_p7`.
- Result set `note_p7e`: `note_p7c` plus the definition of the four embedding samples for `scripts/emb.sh` (`EMB_SRC_<sample>`, `EMB_NEV`). The
  analysis stages of this set still read the embedding samples of `note_p7`.
- Result set `note_p7f`: `note_p7e` with the stages `embks`, `embpy`, `vpc`, `kscmp` and `ksvars` on the embedding samples of `scripts/emb.sh`
  (tag `EMB_TAG`, default `t1227`). Run them in this order with the tag `EMB_ANA` (default `a1`): the later ones read the outputs of the earlier
  ones. The momentum-bias tables of `embpy` (`PY_BIAS_LO`, `PY_BIAS_HI`) are still those of the note.
- Result set `note_p7g`: `note_p7f` with the stage `embdp` on the single-D± sample of `scripts/emb.sh` and with its momentum-bias tables in
  the mass step of `embpy` (tag `EMB_DPANA`, default `b1`; run `embdp`, then `embpy`). The other stages do not depend on the bias tables and are
  those of `note_p7f`.
- Result set `v2`: the data of X. Dong's second production (`charm591_v2/output/v2all/merged`, one file per run and channel) with the Condor
  products from the track DSTs and the embedding of `note_p7g`. `DATA_TAG=<d> scripts/data.sh <d>` links the merged runs under the file names of
  the first production (the per-event file is `KFP_EventInfoLite`); then the stages with the tag `V2_TAG`. No acceptance list. Known so far
  (16 of the 30 runs, 2026-12-28): the D± candidates of the first production are all in it with identical values, and it has more events in
  five runs, whose additional candidates need vertex lookups before `dpsplit` ends (`prod.sh vtxlookup` on the candidate list `cand_e1.txt` of a first
  `dpsplit`: all candidates of the set are looked up, none taken over; then `dpsplit` again with `V2_LOOKUP=<tag of the lookup>`; see
  `config/sets/v2.cfg`); the K0S and Λ files hold only the
  events with `eventNumber % 10 = 0` and no skim, i.e. a tenth of the K0S candidates of the first production, so they are linked apart
  (`links_prescaled/`, keys `DATA_PRESCALED`, `KS_HITS_DIR`; for hit counts only) and the K0S stages are not run in this set: the K0S results
  are those of the first production (sets `note_p7c`, `note_p7f`); the D0 channel is cut at daughter
  pT 0.5 GeV/c, so the D0 probe uses `d0slim2.C` / `d0fit2.C` (`D0_SLIM_MAC`, `D0_FIT_MAC`, cut set A5); the D* probe uses `dstslim2.C`
  (`DST_SLIM_MAC`; right-sign candidates as in the first production); the K0S-mass probe is not run (`PROBES="d0 dst"`). The stage `tables` is not for this set.
- Result set `v2x`: the merged runs of that production that are not among the 30 runs of the note, with their own vertex counts
  (`prod.sh vtxcount`), the note's rule for high-rate runs applied to them, and vertex lookups for all candidates; order and caveats
  (momentum-scale map of another period for the runs 79477-80015) in `config/sets/v2x.cfg`.
- Result set `v2u`: the 74 runs of sets `v2` and `v2x` that pass the data-quality check of 94 runs (data-quality note version 3; 20 runs
  excluded). No Condor stage is redone: the inputs (vertex counts, vertex lookups, D0 / D* slim lists of `v2` p3 and `v2x` x6) are
  restricted to the 74 runs in `$HFC_OUT/v2u/inputs_<U_TAG>`; high-rate runs by the note's rule (>= 17 vertices per event); order
  `data dpyield probes dpsplit dpfree`, no K0S stages; details in `config/sets/v2u.cfg`.

Limits of the present macros: the K0S comparison macros are written for the two runs 81556 (high rate) and 80908 (low rate); the rate groups of
`dpfree.sh` are cut at 10, 13 and 17 vertices per event.

## Numbers and tables

`scripts/tables.sh [tag]` makes the LaTeX number macros and tables of the rate sections of the note (`numbers_p7rate.tex`, `numbers_p7b.tex`,
`numbers_p7c.tex`, `numbers_p7e.tex` and 22 `tab_p7*.tex`) with the note's own scripts, which are copied unchanged into `tables/`. The scripts read a
`logs/` directory laid out like the note's; the stage builds it in its output directory: the files a stage of this package makes are the result
files of the result set (`config/tables_map.txt`, 41 files), all others are links to the files of the note. `tables.log` lists, for every file the
scripts open, where it comes from.

- Set `note_p7` (acceptance): the 26 files are identical to those of the note. The scripts read 116 log files; 36 of them are made by the stages
  of this package, 80 are the note's: driver logs with which the scripts check that a step ended, lists collected from the Condor steps (vertex
  counts, slim-tree counts, merge parts), and studies that are not in the package (embedding in the earlier setups, the survey-position test of one run, low-pT embedding, vertex-finder test, K0S variable passes before the last
  one, dead-channel map). `logs_read_note.txt` in the output directory names them.
- The summaries of `embks` and `embpy` carry no end marker and error count (these are in the stage logs), but the table scripts ask for them:
  `tables.sh` adds the two lines from the log of the stage (fourth column of `tables_map.txt`) and stops if the stage did not end with `DONE`.
- For another result set the tables hold the numbers of that set where a stage of the package made the file, and the numbers of the note
  elsewhere. `TAB_SRC_<stage>=<directory>` takes the files of a stage from another directory, `TAB_SRC_<stage>=note` keeps the note's.
- Not in the package: the scripts of the sections before the rate study (`mktables.py`, `block_*.py` of the note) and the LaTeX build.

## Acceptance test

`scripts/accept.sh [set]` runs the analysis stages into new directories and compares each result file with its checksum in
`config/accept_<set>.md5`. The Condor steps are tested with the set `note_p7c`: a full pass of the six kinds (622 jobs, 5.5 h of wall time
in total), then `scripts/accept.sh note_p7c "dpyield dpsplit ksrate probes kscmp ksvars"`. For `note_p7` the references are the checksums of the files in the `logs/` directory of the analysis note (for the
summaries of the embedding stages without their date lines). The log
`$HFC_OUT/<set>/accept_<tag>.txt` ends with `ACCEPT PASSED: n of n result files identical to the reference` or `ACCEPT FAILED: ...`.

## Changes with respect to the scripts the note was made with

- One script per stage with the inputs taken from the result set, instead of drivers with fixed paths; the checks of the old drivers against earlier
  output directories are replaced by the acceptance test.
- Only the last version of each macro is kept (`kvf11.C`, `kvn2.C`, `kscf2.C`, `kvd4.C` / `kve4.C` / `kvm4.C`).
- `macros/dp8.C`, `dp9.C`, `dp9c.C`, `dp9d.C`, `dp9f.C`: the header `c9.h` is included from the macro directory, and the path stem of the momentum-scale maps can be replaced with the
  environment variable `HFC_NNMAP7`.
- `macros/trk.C` is new (loads the libraries of a track DST, then compiles or runs a macro); it replaces `rundvtxcnt.C`.
- The Condor steps are six kinds of one script (`scripts/prod.sh`) with one job script; the split-vertex job of the earlier analysis (sample and
  lookup in one job per run) is two kinds.
- `macros/vpc.C`: the directory with the input files is taken from the environment variable `HFC_VPC_TOP` (one line). No other macro is changed.
- The summaries of `embks.sh` and `embpy.sh` hold result lines only; start and end times are in the stage logs.
- `embdp.sh` is the analysis part of the drivers `embana.sh`, `tiltgo.sh` and `tiltgo2.sh` for the three runs in one directory; the mass macros get
  the bias tables and chunk lists by file name, so their output names no directory.
- The embedding samples are made by the `TrkEmbedding` package with configurations of this package (`scripts/emb.sh`) instead of the job scripts
  `job_emb8s1222.sh`, `job_emb9pyb.sh` and `job_emb9ks.sh`; candidates with the release KFParticle instead of the patched library (`KFP_PRESEL`).
- `macros/embcand.C` and `macros/embcands.C` are new (candidates of two chunks compared in an event range; of a list of chunk pairs).
- `macros/kseff.C`: the sample name (`ks`, `pyks`) is the text of the chunk-directory name before the first digit; before 2026-12-29 it was the text before the first '8', which gave 0 KFP candidates for run 79516 without an error (check `KSINFO ... KFP candidates` > 0).
