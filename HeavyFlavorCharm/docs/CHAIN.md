# HeavyFlavorCharm: stages, macros and references

Earlier analysis = the scripts in `HeavyFlavor/pp/ana591_p007/code` (work directory `W` of the result set `note_p7`); note = `HeavyFlavor/pp/notes/dplus_note`
(its `scripts/p7*/` hold the collected copies of the macros, its `logs/p7*/` the outputs the numbers of the note are read from).

## Stages in the package

| Stage | Macros | Replaces (earlier analysis) | Reference outputs (note) |
|---|---|---|---|
| `dpyield` | `xcount.C`, `dp9.C`, `dp9plot.C`, `dp8.C`, `dp9c.C`, `c9.h`, `c6.h` | `code/p6run.sh` (first part) | `logs/p7/xin_counts_v3.txt`, `files.txt`, `dp9b.txt`, `dp8lo.txt`, `dp8hi.txt`, `dp9c.txt` |
| `dpsplit` | `dp9d.C`, `dvsfit.C` | `code/p6run.sh` (second part) | `logs/p7/dvsfit.txt`; `cand_e1.txt` of the work directory |
| `ksrate` | `ksrate2.C`, `ksfit.C` | `code/ksrjob2.sh` (Condor, one job per run) + a fit by hand | `logs/p7/ksfit2.txt`; `ksr2_all.txt` of the work directory |
| `probes` | `d0fit.C`, `dstfit.C`, `ksmfit.C` | fit parts of `code/go1222.sh`, `dstgo.sh`, `ksmgo.sh` | `logs/p7/d0fit.txt`, `dstfit.txt`, `ksmfit_mass.txt` |
| `ksfree` | `ksfit3.C` | `code/ksfreego.sh` | `logs/p7c/ksfree.txt`, `ksfit3_fixed.txt` |
| `dpfree` | `dp9f.C`, `c9.h`, `c6.h` | `code/dp9fgo.sh` | `logs/p7d/dp9f.txt`, `dp9f_fixed.txt`, `groups.txt` |
| `kscmp` | `kscb.h`, `kscd.C`, `ksce.C`, `kscf2.C` | `code/ks/cmp/kscgo.sh` + `kscfig.sh` | `logs/p7c/kscmp.txt`, `norm.txt` |
| `ksvars` | `kscb.h`, `kvb.h`, `kvb2.h`, `kvb4.h`, `kvd4.C`, `kve4.C`, `kvm4.C`, `kvf11.C`, `kvn2.C` | `code/ks/cmp/kvgo7.sh` + `kvgo8.sh` + `kvngo2.sh` | `logs/p7h/cmp_y05.txt`, `cmp_y05_alt.txt`, `cmp_y10.txt`, `cmp_y10_alt.txt`, `cmp_nocut.txt`, `hit_y05.txt`, `hit_y05_alt.txt`, `hit_y10.txt`, `hit_y10_alt.txt` |

| `embks` | `kseff.C`, `pyeff.C` | `code/ks/ksall.sh` + `ksvtx.sh` | `logs/p7b/ks_summary.txt`, `ks_vtx_81556.txt`, `ks_vtx_80908.txt` (without their date lines) |
| `embdp` | `effcmp.C`, `trkdiag4.C`, `biassplit2.C`, `tq.C`, `tsd4.C`, `bphi.C`, `bphi2.C`, `embmass3.C`, `embmass4.C` | analysis parts of `code/embana.sh`, `tiltgo.sh`, `tiltgo2.sh` | `logs/p7/embana_sv.txt`, `embsv_bphi.txt`, `embsv_mass3_sel{0,1}.txt`, `embsv_mass4_sel{0,1}.txt` (mass files without the directories of the bias tables); `bpt_<run>.txt` of the work directory |
| `embpy` | `effcmp.C`, `pyeff.C`, `embmass4.C` | `code/py/pyall.sh` | `logs/p7b/py_summary.txt` (without its date lines), `py_mass4_sel0.txt`, `py_mass4_sel1.txt`, `py_mass4_sel2.txt` |
| `vpc` | `vpc.C` | `scripts/p7vpc.sh` of the note | `logs/p7b/vpc.txt` (VPC lines) |
| `tables` | `tables/mk_p7rate.py` (with `mk_p7dpf_block.py`, `mk_p7embcore.py`), `mk_p7b.py`, `mk_p7c.py`, `mk_p7e.py` | the same scripts in `scripts/` of the note | `analysis_note/tables/numbers_p7*.tex`, `tab_p7*.tex` (26 files) |

`macros/lh.C` (are the hit-count leaves of a list of KFParticle files filled?) is a helper without a stage.

Not carried over from the old drivers: their comparisons with earlier output directories (`kv1`, `kvm2`, `kv9`, `kvn1`), the comparison of the group
fits with `dp8.C`, and the printed cross-checks of `kscgo.sh` against `ksrate2.C` and `kseff.C`. The acceptance test takes their place.

## Condor steps (`scripts/prod.sh`, `prod/job.sh`)

| Kind | Macros | Replaces (earlier analysis) | Outputs of the earlier analysis (compared by `prod.sh <kind> test`) |
|---|---|---|---|
| `d0slim` | `d0slim.C` | `code/d0job.sh`, submit part of `go1222.sh` | `output/d0p/logs/d0_<run>_<part>.txt` |
| `dstslim` | `dstslim.C` | `code/dstjob.sh`, submit part of `dstgo.sh` | `output/dstp/logs/dst_<run>_<part>.txt` |
| `ksmslim` | `ksmslim.C` | `code/ksmjob.sh`, submit part of `ksmgo.sh` | `output/ksm/logs/ksm_<run>_<part>.txt` |
| `vtxcount` | `dvtxcnt.C`, `trk.C` | `code/vcntjob.sh`, `rundvtxcnt.C`, vertex part of `dp9b.sh` | `output/vcnt/out/v_<n>.txt` |
| `vtxsample` | `dvtxsplit.C` (mode 0), `trk.C` | `code/mkdvs.sh`, `dvsjob.sh` | `output/dvs/out/s_<run>.txt` |
| `vtxlookup` | `dvtxsplit.C` (mode 1), `trk.C` | `code/mkdvs.sh`, `dvsjob.sh` | `output/dvs/out/c_<run>.txt` |

A slim tree is a ROOT file and is not compared byte by byte; its count line is. Acceptance of a full pass: `collect` of the six kinds in the
set `note_p7c`, then the analysis stages that read the products (`dpyield`, `dpsplit`, `ksrate`, `probes`, `kscmp`, `ksvars`) against the
references of `note_p7`. Pass of 2026-12-27 (tag `c1`): all 622 job outputs equal those of the earlier analysis, except the lookup list of
run 80878, which holds the 12 candidates of the sixth merge part that the earlier analysis looked up in a second pass; 24 of 24 result files
identical.

## Embedding samples (`scripts/emb.sh`, `prod/emb/`, `prod/emb.job`)

One job = one chunk of `TrkEmbedding` `run/job_emb.sh` with the configuration of the sample; the package copy the jobs read is exported from the
last `TrkEmbedding` commit into the job directory by the submit step, at the moment of submission (`pkg/`, `pkg_commit.txt`).

| Sample | `TrkEmbedding` options | Replaces (earlier analysis) | Reference sample (note) |
|---|---|---|---|
| `dplus` | `SPECIES="Dplus"`, `XING_X=particle` | `code/emb6/job_emb8s1222.sh` | `output/emb8v8t_dplus/run{81556,80908,81566}` |
| `pydplus` | `SPECIES="Dplus"`, `XING_X=pythia_sig`, `PY_PLACE=extra`, `PY_TRIG_PTMIN=1.5` | `code/py/job_emb9pyb.sh` | `output/emb9py_dplus/run{81556,81556b,80908,80908b}` |
| `ks` | `SPECIES="Kshort_hf"`, `XING_X=particle` | `code/ks/job_emb9ks.sh` (mode `ks`) | `output/emb10ks/ks/run{81556,80908}` |
| `pyks` | `SPECIES="Kshort_hf"`, `XING_X=pythia_sig`, `PY_PLACE=extra`, `PY_TRIG_PTMIN=0.5` | `code/ks/job_emb9ks.sh` (mode `pyks`) | `output/emb10ks/pyks/run{81556,80908}` |

A sample is not byte-identical to its reference: the candidates are made with the release KFParticle and the file names differ. What is checked is
chunk by chunk with the same pass-1 seed: truth files, target lists and the candidates of the same events (`scripts/emb.sh test`,
`macros/embcand.C`), and for a whole sample with `scripts/emb.sh compare` (`macros/embcands.C`). State of 2026-12-28: the four samples are made
(set `note_p7e`, tag `t1227`); the K0S samples hold the candidates of the note's samples, the D± samples those and 27 / 449 more. The analysis
stages read a sample through `scripts/emb.sh view`; set `note_p7f` (README, "Embedding samples").

## Stages not yet in the package (collected macros in the note's `scripts/` directory)

| Stage | Where the earlier code is |
|---|---|
| Single-D± embedding in the earlier setups (`emb8v8`, nominal TPC position) and the survey-position test of run 80908 | `scripts/p7/` (`embana.sh`, `tiltgo.sh`, `embmass2.C`) |
| Low-pT single-D± embedding and vertex-finder test | `scripts/p7b/` (`lowptgo.sh`, `ivf/`) |
| Numbers and tables of the sections before the rate study | `scripts/mktables.py`, `block_*.py` |

## Known items

- The `EMBJOBS` lines of `embdp` and `embpy` name the reference of the seed comparison `emb8v8` (the text of the earlier drivers); the sample
  compared with is `EMB_DP_SEEDREF` of the set. For a sample read through `scripts/emb.sh view` their `maps` field is empty.
- Set `note_p7`: `EMB_DP_SEEDREF` is the superseded sample `output/emb8v8_dplus` (only its chunk logs are read).

- `macros/dvtxsplit.C` holds the path of the `ana591_2026p007_v001` track DSTs (function `dst`); `vtxcount` takes it from `DST_TRK_DIR` of the set.
- In the set `note_p7` the vertex lookups `$DVC_ALL` are those of the earlier analysis (made in two passes, the second for the sixth merge part).
- `macros/c6.h` holds the path of the momentum-scale maps of the 2026p006 production (not used by `dp9f.C`).
- The probe fit macros `d0fit.C` and `dstfit.C` have the note's high-rate runs built in; `d0fit2.C` and `dstfit2.C` (sets `v2`, `v2x`) take
  `$HI_RUNS` of the set (exported by `probes.sh` as `HFC_HI_RUNS`). `macros/dp9trend.C` is not a stage macro yet.
- `dpfree.sh` selects the run lines of the per-run table with `grep '^[0-9]'` (until 2026-12-29 `'^8'`, which dropped runs 79xxx; the same
  lines for the sets of the note).

## Second production (set `v2`)

Not part of the acceptance test (no reference). `scripts/data.sh` makes the link directory; `macros/d0slim2.C` is `d0slim.C` with the `_nHits`
leaves and gives the slim tree of `d0slim.C` on a file of the first production; `macros/dstslim2.C` is `dstslim.C` in the same way; `macros/d0fit2.C` is `d0fit.C` plus the cut set A5 and two
more starting points of the all-run fit (a line `D0M` names a fit taken from another start), and gives the lines of `d0fit.C` wherever no
other start is better. `scripts/probes.sh` fits the probes named in `PROBES` with the D0 macro `D0_FIT_MAC`; the defaults are
those of the note.
