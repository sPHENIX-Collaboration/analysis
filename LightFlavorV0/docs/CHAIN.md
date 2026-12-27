# The chain, stage by stage

State of 2026-12-27. "Package" = runs from this package. "Legacy" = made by scripts under
`LightFlavorRatios/hermes_tmp` (`T`) on SDCC that are not ported yet; the files they made are the inputs of set
`ana581_2026p005`.

| # | Stage | Makes | Code | State |
|---|---|---|---|---|
| 1 | KFParticle on data (K0S → ππ, Λ → pπ per segment) | candidate ntuples | `LightFlavorRatios/macros/data` (`Fun4All_HF_Polyseed_NN.C`) | legacy |
| 2 | silicon-seed tables per segment | nSiSeeds per vertex, GL1 | legacy nss tables | legacy |
| 3 | data fills | `FK`, `FL_*` (signal and sideband histograms per class), `NSS` (collisions per class), `NB12` | `effcls4.C` (`effcls4_fill`, `effcls4_nss`), `nb12.C`; Condor wrappers `T/emb/code/job_{ec4,c4nss,nb12}.sh`, `T/emb/cls4m/sel7/job_s7.sh` | macros in the package, wrappers legacy |
| 4 | V0 embedding (two V0 per data event, masked, no NN) and its KFParticle pass | V0 efficiency files per run / INTT period | `T/emb/allv/job_{emb,kfp}_2v.sh` (old embedding layout) | legacy; to be driven through `TrkEmbedding` |
| 5 | efficiency mixture | `EFFDIR/mixU_{0,x}.root` | `combeff.C`, `T/emb/note/scripts/mixprep.sh` | macro in the package, driver legacy |
| 6 | PYTHIA embedding (MB and V0-triggered) and vertex trees | vertex-efficiency trees, crossings 1–359 | `T/emb/pynss/pyall/code` (`pyev.C`) | legacy; to be driven through `TrkEmbedding` |
| 7 | crossing-0 simulation (PYTHIA8 inelastic, full reconstruction, pinned Acts material map) | vertex/trigger-efficiency trees, crossing 0 | `T/inelp/code/job_inelp.sh` | legacy |
| 8 | vertex efficiency per class | `VTX` | `vtxcls.C` (`VTXCLS_SEL=1`) | macro in the package, driver legacy |
| 9 | feed-down, signal-window fractions, PID efficiency | `FD`, `FWIN`, `PID7EFF_H` | `T/embmain/yield_and_ratios`, `masschk.C`, `pideff7.C` | macros in the package (except feed-down), drivers legacy |
| 10 | cut-variation fills (data and embedding, N-1) | `CV_K`, `CV_L`, `CV_EMBDIR` | `T/emb/cls4m/cutv6` | legacy |
| 11 | correction, cross sections | `logs/{cls4m,xs0}_<tag>.txt`, figures | `scripts/correct.sh` | package |
| 12 | cut-variation systematics | `logs/cutsys6.txt` | `scripts/cutsys.sh` | package |
| 13 | vertex-efficiency toys | `logs/vtxtoy.txt` | `scripts/toys.sh` | package |
| 14 | budget, tables, figures | `sys/sysbud.json`, tables, png | `scripts/{budget,tables,plots}.sh` | package |

## Settings of the tags (stage 11)

Common: `EFFCLS4_BINS=star SMOOTH=1 POOLL=1 POOLR=1 FWINSM=1 SEL=1 FWIN=<file>`.
The variation tags were made on 2026-12-15 without a kept driver; their settings were recovered on
2026-12-27 by reproducing the kept logs (0 differing lines each):

| Tag | Λ fill | Change |
|---|---|---|
| `s6` | no PID cut | none |
| `s6p3`, `s6p5` | no PID cut | `EFFSYS=1 SMPOL=3` / `SMPOL=5` (order of the efficiency smoothing fit) |
| `s5` | no PID cut | without `POOLR` (ε(Λ)/ε(Λ̄) shape per crossing set) |
| `s6t` | no PID cut | `EFFSYS=1 DUMP=1 TOYS=200` (embedding statistics) |

In set `ana581_2026p005` these five use the vertex file of 2026-12-15 (`VTX_VAR`, loose-finder sample):
they enter the budget only as relative variations.
