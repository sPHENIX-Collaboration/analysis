# trackCaloQA v21 plan: a track-level silicon-sharing cleanup and what it costs (drafted 2026-11-25, not built)

## Where v20 left it

The extra close all-cut track pairs in data (x5 the scaled sim at R_L < 0.02, x1.5 at 0.02-0.05) were found to be
almost entirely pairs whose two tracks use the same Si seed (35% of the excess at R_L < 0.05) or different Si seeds
sharing 3-5 Si clusters (64%). Pairs with no shared silicon agree with sim at every R_L. The TPC parts of the two
tracks never share a cluster, so the favoured picture is one particle's Si tracklet attached to two TPC seeds, one of
which belongs to a neighbouring particle. The TPC-Si seed residuals are about three times wider in data (RMS 0.022 vs
0.008 in phi, 0.011 vs 0.004 in eta) with the same matching code, and about a third of the excess pairs contain a TPC
seed starting at layer ~23. Removing the shared-silicon *pairs* brings data/sim to ~1, but a pair selection cannot be
used in the EEC, which needs a list of tracks. The result was sent to the tracking group on 2026-11-25 (deck
https://claude.ai/artifact/2tzpV5z9Xtaf3m7uxJqqLq).

It was decided (2026-11-25) to stay with the ana581 reconstruction and not to build the newer Si seeding / matching
code, because of the disk and build cost of a second coresoftware area and the risk of mixing versions.

## Question for v21

Can the shared-silicon artefact be removed at the track level, so that the EEC track list is clean, and what does
that removal cost in real tracks? The sim is used to measure the cost, since its truth tells whether a removed track
was a duplicate of a kept one, a real neighbouring particle carrying the wrong silicon, or something else. Two smaller
questions ride along: where the wide TPC-Si residuals in data come from (sector, z, pT, run), and what the TPC seeds
beginning at layer ~23 are.

## A. Track-level cleanup variants

All variants start from the all-cut tracks with pT > 0.5 (the v20 C0 set) and act on the whole event. Tracks are
grouped by shared silicon: two tracks are linked if their Si seeds share >= N Si clusters (the same Si seed counts as
sharing all of them), and groups are the connected components (union-find), so chains of three or more are handled.
In each group of two or more, one track is kept and the others removed, except in T5.

| variant | link threshold | kept track |
|---|---|---|
| T0 | - | all (nominal, = v20 C0) |
| T1 | >= 2 shared Si clusters | lowest chi2/ndf |
| T2 | >= 2 | smallest TPC-Si seed mismatch (hypot of dphi, deta between the two seeds) |
| T3 | >= 2 | most TPC clusters |
| T4 | >= 1 | lowest chi2/ndf (looser link, as T1) |
| T5 | >= 2 | none: every member of a group is removed |

The >= 2 threshold follows v20: the excess sits at 3-5 shared clusters, while pairs sharing a single cluster are only
mildly enhanced and more likely to be two real particles crossing a common pixel. T4 tests that choice. T5 is the
upper bound on what the cleanup can remove and the lower bound on what it keeps.

T4 in words: the same rule as T1 (in each group keep only the track with the lowest chi2/ndf), but two tracks are
already linked when their Si seeds have a single cluster in common, instead of two. Its groups therefore contain
everything in the T1 groups plus pairs that touch in only one MVTX or INTT cluster, and the groups can be larger,
because one shared cluster can chain tracks together. In v20, close pairs (R_L < 0.05) sharing exactly one Si
cluster were 0.0026 per jet in data against 0.0014 in scaled sim, against 0.0024 vs 0.0003 for exactly two and
~0.03 vs ~0.003 for 3-5. T4 shows whether the single-cluster pairs carry part of the artefact (data/sim flattens
further than T1) or are mostly real neighbours (T4 costs more efficiency in sim without improving data/sim).

## B. What each variant does (data and sim)

- Pairs per good jet vs R_L for every variant, unweighted and EEC-weighted, by jet raw-pT bin (as h20_eecRL), and the
  data/sim shape ratio normalised at R_L 0.1-0.2. Success means the ratio is flat to R_L ~ 0.012 for T1-T3.
- Tracks per good jet vs pT and vs distance to the jet axis, per variant: the single-track cost in data, to be
  compared with the same in sim.
- Fraction of all-cut tracks in good-jet cones that are in a shared-silicon group, data vs sim, vs pT and vs the
  number of tracks in the jet.

## C. What the removed tracks are (sim truth)

Using the existing kinematic matching (closest match, one-to-one match, and the all-charged-particle search for
secondaries), each removed track is classed as:

1. duplicate: matched to the same truth particle as the kept track of its group (correct removal);
2. real neighbour: matched to a different charged primary (a real particle lost, carrying wrong silicon);
3. secondary: matched only to a secondary (conversion or decay product);
4. unmatched.

And per variant, against charged truth primaries pT > 0.5 within R < 0.4 of the matched truth jet:

- single-track efficiency vs truth pT and vs distance to the nearest truth charged neighbour (the cost should be
  concentrated at small neighbour distance);
- truth-pair efficiency vs truth R_L (both members matched, as h19_truthRL) and the reco/truth EEC ratio vs R_L.

The kept-track choice (T1 vs T2 vs T3) matters most in class 2: when a real neighbour carries the wrong silicon,
its momentum may still be closer to the truth than the track whose silicon it borrowed. The pT response of kept
tracks in groups (reco pT / truth pT) is filled per variant to see which choice keeps the better-measured track.

## D. Origin of the wide TPC-Si residuals (data and sim)

For crossing-0 tracks pT > 0.5 with both seeds, everywhere and in jet cones, at all cuts:

- q*dphi and deta (TPC seed minus Si seed) vs TPC side x sector (24 bins), vs track z0, vs pT, vs eta;
- data only: vs run (mean and RMS per run).

Mean offsets as well as widths are kept: a sector- or z-dependent mean points to alignment or distortion
corrections, a run dependence to time-dependent calibration, a pT dependence to the relative momentum scale of the
two seeds.

## E. TPC seeds starting at layer ~23

For all-cut tracks in jet cones: the first TPC layer (layLo) vs TPC side x sector, vs run (data), and vs z0; the
fraction with layLo >= 20 in data and sim; their residuals and shared-silicon rate compared with full-length seeds.
If they concentrate in a few sectors or runs, they likely trace a dead or masked inner TPC module.

## Samples and cost

Same samples and job scripts as v20 (data Jet10 + MBD ana581, 3632 jobs in 8 merge chunks; sim jet10-50 no pile-up,
6000 jobs), output in `trackCaloQA_v21/`. The additions are event-level bookkeeping on tracks already built for v20
(Trk20 carries the Si cluster keys, chi2, seeds, sector, layLo and the truth match), so the cost should stay at the
v20 level (~2 min / 500 data events, 3.1 GB RSS). The t20 tree is kept, with the per-track variant decisions added
as bits, so close pairs can still be examined individually. Unchanged rules: unique output paths, keep newcdbtag,
no make install while jobs run, chmod +x new scripts, merge with mergeTrackCaloQA.C.

## Decision points (for the user before building)

1. The >= 2 shared-cluster threshold as nominal, with >= 1 as the check (T4)?
2. Is T5 (remove whole groups) worth carrying, or is it obviously too costly for the EEC?
3. Run dependence of the residuals: per-run mean and RMS (cheap), or full per-run distributions (larger files)?
4. Section E: keep it in v21, or leave it for the tracking group?

Decided 2026-11-25 (user): >= 2 nominal with T4 (>= 1) as the check; keep T5 as a bound; residuals vs run as
per-run mean and RMS only; keep section E in v21.

## What each outcome would mean

- T1-T3 flatten the data/sim ratio and the sim cost is small (efficiency loss of a few per cent, concentrated at
  small neighbour distance and reproduced in sim): adopt the best of T1-T3 as the EEC track selection, and correct
  its small-R_L efficiency with the sim.
- They flatten the ratio but the sim cost is large or differs between data and sim (e.g. many class-2 removals):
  the cleanup trades a fake-pair excess for a real-pair deficit, and the small-R_L region of the EEC would need a
  dedicated systematic or a lower R_L limit.
- They do not flatten the ratio: the artefact is not confined to groups linked through shared clusters (e.g. wrong
  silicon from a seed with no shared clusters), and the next step is a direct TPC-Si residual cut.
- Residuals depend strongly on sector or z: report to the tracking group as a likely distortion or alignment issue
  in ana581, and consider a per-sector residual cut as an alternative cleanup.

## Not in v21

- New reconstruction code or reprocessing (decided against, see above).
- Refitting removed tracks TPC-only to recover the real neighbour particle.
- Pile-up simulation (v19 showed the 200 kHz pile-up sim does not reproduce the data silicon load).

## Implementation (2026-11-25)

- Source backup `src_backup_20261125_preV21/` (with mergeTrackCaloQA.C). `Trk20` gains `keep21` (bit v = kept by Tv)
  and `grp21` (0 no shared Si cluster with any C0 track, 1 at most one, 2 in a >= 2 group); t20 gains `keep21[2]`,
  `grp21[2]`.
- `fillV21` runs just before `fillV20` on the same per-track records. Links: same Si seed id, or >= N shared Si-seed
  cluster keys; union-find groups over all C0 tracks of the event. T2 mismatch = hypot(dphi, deta) between the TPC and
  Si seeds; T3 ties broken by chi2/ndf.
- h21_eecRL (variants 0-5, 6 = sim truth), h21_trkPt, h21_trkR, h21_grp, h21_grpN; sim: h21_rmClass (removed in-cone
  tracks: same truth particle as the group's kept track, for T5 as any other member / other primary / no primary
  match; the planned secondary/unmatched split is folded into "no primary match"), h21_eff (one-to-one matched and
  kept, vs truth pT and nearest truth charged-primary distance), h21_truthRL, h21_resp; h21_resSec/Z/Pt/Eta
  (crossing-0 all-cut tracks, both seeds), h21_run (per-run sums of residuals, tails and layLo >= 20; data only, sim
  runs fall outside the axis), h21_layLo, h21_layZ, h21_layRes. TPC side and sector are those of the seed's
  outermost cluster.
- Job scripts `macros/full_v21/` (V21BASE), sim runlist `runlist_trackCaloQA_sim_v21.list` (= v20).

## Tests (2026-11-25, scratchpad v21test)

| test | events | wall time | RSS | v21 output |
|---|---|---|---|---|
| data 79510 seg 20400 | 500 | 2:13 | 3.10 GB | 18 in-cone C0 tracks, 2 in a >= 2 group; T1-T4 remove 1, T5 2; the one close pair (R_L < 0.05) gone in T1-T5; run 79510 RMS q dphi 0.020, deta 0.011, layLo >= 20 frac 0.12 |
| jet20 seg 0 | 300 | 5:25 | 4.08 GB | T1-T4 remove 1 track (6.3e4 weighted), T5 2; truth eff T0 0.509 -> T1 0.504; truth pairs filled |

## Submitted 2026-11-25

- Data cluster 694053 (3632 jobs), sim cluster 694055 (6000 jobs, jet10-50).
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v21/`. Still to write: merge_v21.sh, plotV21.C. No
  `make install` while these jobs run.

## Results (2026-11-25; merged `trackCaloQA_v21/merged/`, `plotV21.C` -> `v21_plots.pdf`, `v21_png/`, `plotV21.log`)

All six merges complete, provenance OK (data 3632 files, 49775 good jets; sim 6 x 1000). Sim is reweighted to the data
good-jet raw-pT spectrum.

**The cleanup works on the pair excess.** Data/sim shape (normalised at R_L 0.1-0.2) at R_L 0.01-0.02 / 0.02-0.05 goes
from 4.78 / 1.44 (T0) to 0.97 / 1.07 (T1), 0.95 / 1.07 (T2), 0.96 / 1.07 (T3), 0.93 / 1.01 (T4), 0.97 / 1.08 (T5);
EEC-weighted from 5.05 / 1.23 to 0.83 / 1.10 (T1). The per-jet-bin ratios after T1 scatter around 1 (0.9-1.3,
statistics-limited above 20 GeV). T1, T2 and T3 are indistinguishable on pairs; T4 and T5 buy nothing more.

**What it removes.** T1 removes 90% of the data pairs at R_L 0.01-0.02 (sim 45%) and 2.6% of in-cone data tracks
(sim 0.27%); 5.1% of in-cone data C0 tracks are in a >= 2 group against 0.54% in sim. It also removes 7% of data pairs
at R_L 0.1-0.2 (sim 0.6%), i.e. the removed data tracks also form wide pairs; data/sim at R_L 0.1-0.2 moves 0.738 ->
0.691. T5 removes 5.1% of data tracks, T4 3.4%.

**Sim cost (T1).** Removed in-cone tracks: 22% duplicates of the kept track (41% at pT 0.5-1, 4% above 4 GeV), 31%
another primary, 46% no primary match. Truth track efficiency 0.5630 -> 0.5623 overall, 0.416 -> 0.395 (-5%) for
neighbour distance < 0.02, unchanged above 0.05. Truth-pair efficiency relative to T0: 0.78 at R_L 0.01-0.02, 0.99 at
0.02-0.05 (EEC-weighted 0.76 / 0.99). T4: 0.69 / 0.95, T5 as T1. The T0 sim reco/truth itself drops from 0.36 at R_L
0.1-0.2 to 0.29 at R_L 0.01-0.05 after T1 (two-track efficiency), while T0 shows a sim duplicate bump at R_L < 0.02.

**Kept-track choice.** pT response of kept tracks from groups: T1 RMS 0.023 (|r-1| > 0.1: 0.6%), T2 0.023 (0.7%), T3
0.028 (1.5%), T0 0.031 (2.2%); ungrouped tracks 0.018 (0.3%). T1 (lowest chi2/ndf) is the choice.

**Caveat.** Data removes ten times more tracks than sim, so the sim measures the cost only if data removals are of the
same mix. The flat data/sim ratio after T1 cannot by itself separate "fakes gone" from "fakes partly gone, real pairs
partly lost".

**Residuals (D).** Data RMS is 2.2-2.5x sim everywhere: q dphi 0.020-0.030 by side x sector (worst side 0 sectors 3,
8, 9 and side 1 sectors 7-11), no z0 dependence, flat in pT in data (0.026 -> 0.023 from 0.5-1 to > 4 GeV) while sim
narrows (0.0125 -> 0.0061); deta data 0.012 -> 0.0098 vs sim 0.0074 -> 0.0024. A pT-independent floor (~0.022 in
phi, ~0.010 in eta) points to TPC-Si alignment or distortion corrections, not scattering. Means are small (q dphi
-0.0017, deta -0.0007). Per run: 795xx runs RMS 0.0215-0.0226 (tail |q dphi| > 0.02 31-34%), 815xx runs 0.0249-0.0259
(40-43%).

**First TPC layer (E).** 11% (outside cones) / 13% (in cones) of data all-cut TPC seeds start at layer >= 20, almost
all at layer 23 (first layer of the middle TPC module), against 3% in sim. The fraction is sector-specific: side 0
sector 10 44%, side 1 sectors 2, 7, 11 27-35%, side 1 sectors 6, 8 14-21%, side 0 sector 4 13%, ~5% elsewhere; flat in
z0; 9-12% in 795xx runs, 12-15% in 815xx. This traces inner-module (R1) readout missing in those sectors. Those seeds
have slightly wider residuals (0.027 vs 0.024) but are not much more often in Si-sharing groups (2.6% vs 2.2%).

**Conclusion.** Adopt T1 (>= 2 shared Si clusters or same Si seed, keep lowest chi2/ndf) as the EEC track selection,
with the sim-derived small-R_L pair-efficiency correction (0.78 at R_L 0.01-0.02) and a systematic for the data/sim
difference in removal rate. Report to tracking: the pT-independent residual floor, the run-period dependence and the
R1 sectors.
