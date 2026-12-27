# HeavyFlavorCharm: stages, macros and references

Earlier analysis = the scripts in `HeavyFlavor/pp/ana591_p007/code` (work directory `W` of the result set `note_p7`); note = `HeavyFlavor/pp/notes/dplus_note`
(its `scripts/p7*/` hold the collected copies of the macros, its `logs/p7*/` the outputs the numbers of the note are read from).

## Stages in the package

| Stage | Macros | Replaces (earlier analysis) | Reference outputs (note) |
|---|---|---|---|
| `ksfree` | `ksfit3.C` | `code/ksfreego.sh` | `logs/p7c/ksfree.txt`, `ksfit3_fixed.txt` |
| `dpfree` | `dp9f.C`, `c9.h`, `c6.h` | `code/dp9fgo.sh` | `logs/p7d/dp9f.txt`, `dp9f_fixed.txt`, `groups.txt` |
| `kscmp` | `kscb.h`, `kscd.C`, `ksce.C`, `kscf2.C` | `code/ks/cmp/kscgo.sh` + `kscfig.sh` | `logs/p7c/kscmp.txt`, `norm.txt` |
| `ksvars` | `kscb.h`, `kvb.h`, `kvb2.h`, `kvb4.h`, `kvd4.C`, `kve4.C`, `kvm4.C`, `kvf11.C`, `kvn2.C` | `code/ks/cmp/kvgo7.sh` + `kvgo8.sh` + `kvngo2.sh` | `logs/p7h/cmp_y05.txt`, `cmp_y05_alt.txt`, `cmp_y10.txt`, `cmp_y10_alt.txt`, `cmp_nocut.txt`, `hit_y05.txt`, `hit_y05_alt.txt`, `hit_y10.txt`, `hit_y10_alt.txt` |

| `embks` | `kseff.C`, `pyeff.C` | `code/ks/ksall.sh` + `ksvtx.sh` | `logs/p7b/ks_summary.txt`, `ks_vtx_81556.txt`, `ks_vtx_80908.txt` (without their date lines) |
| `embpy` | `effcmp.C`, `pyeff.C`, `embmass4.C` | `code/py/pyall.sh` | `logs/p7b/py_summary.txt` (without its date lines), `py_mass4_sel0.txt`, `py_mass4_sel1.txt`, `py_mass4_sel2.txt` |
| `vpc` | `vpc.C` | `scripts/p7vpc.sh` of the note | `logs/p7b/vpc.txt` (VPC lines) |

`macros/lh.C` (are the hit-count leaves of a list of KFParticle files filled?) is a helper without a stage.

Not carried over from the old drivers: their comparisons with earlier output directories (`kv1`, `kvm2`, `kv9`, `kvn1`), the comparison of the group
fits with `dp8.C`, and the printed cross-checks of `kscgo.sh` against `ksrate2.C` and `kseff.C`. The acceptance test takes their place.

## Stages not yet in the package (collected macros in the note's `scripts/` directory)

| Stage | Where the earlier code is |
|---|---|
| Event counts and vertex counts per run (Condor) | `scripts/p7/` (`dvtxcnt.C`, `dvsjob.sh`, `dvsfit.C`, `dp9b.sh`) |
| D± mass histograms and per-run yields (Condor) | `scripts/p7/` (`dp8.C`, `dp9.C`, `dp9c.C`, `dp9d.C`, `p6run.sh`) |
| D0 and D* probes, K0S mass, K0S rate histograms (Condor) | `scripts/p7/` (`d0*`, `dst*`, `ksm*`, `ksrate2.C`, `ksrjob2.sh`) |
| Single-D± embedding efficiencies and mass peaks, low-pT and vertex-finder tests | `scripts/p7/` (`embana.sh`, `embmass*.C`, `bphi*.C`, `trkdiag*.C`), `scripts/p7b/` (`ivf/`, `lowptgo.sh`) |
| Embedding samples | job scripts of the earlier analysis; to become `TrkEmbedding` configurations |
| Numbers and tables | `scripts/mk_p7*.py` |

## Known items

- `macros/c6.h` holds the path of the momentum-scale maps of the 2026p006 production (not used by `dp9f.C`).
- `dpfree.sh` selects the run lines of the per-run table with `grep '^8'` (run numbers 8xxxx); a set with runs 79xxx needs another rule.
