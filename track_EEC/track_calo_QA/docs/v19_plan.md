# trackCaloQA v19 plan: close-pair losses in jet cores (drafted 2026-11-24, not built)

## Where v18 left it

- With the full MB sample, data and sim agree on all-cut tracks per jet in jets with a charged core (0.98 at raw 10-15,
  0.96 at raw 15-30) and on the spectrum shape within ~10%, limited by 20 MB jets.
- The no-charged jets are collision jets that look like the low-truth MB jets, not non-collision background (`ncBkg_v2`).
- **New lead (user, 2026-11-24):** C.W. Robertson's O+O slides (20 Nov 2026) find same-event track pairs lost at
  |dphi| 0.1-0.4, |deta| < 1. Neighbouring TPC seeds are offered the same silicon seed by `PHSiliconTpcTrackMatching`;
  the track fitted with the neighbour's Si hits fails the fit (~3%) or chi2/ndf < 10 (~2%). TPC seeds and the matching
  itself show no notch. Our data is the same ana581 production with the same chi2/ndf < 10 cut, and our sim runs the
  same matching code (`Tracking_Reco_SiTpcTrackMatching_run2pp`, pp mode: dphi window +-0.15, dx/dy 3 cm, pT-dependent
  deta/dz, crossing search 2-30 cm in z).
- **What `coreNotch_v1` found with existing histograms:**
  - Distinct Si candidates per TPC seed (pT > 0.5): data 3.7 (42% have >= 4); sim jet samples 1.2-1.5; MB with
    200 kHz pile-up 0.9. Only 13% of data candidates are at crossing 0 (sim 93-96%).
  - chi2/ndf < 10 pass rate falls from 0.95 far from jets to 0.875 at the jet axis in data; flat in sim (0.73-0.80).
  - Sim close-pair efficiency in jets falls from 0.60 (nearest charged neighbour ~0.25 away) to 0.45 below 0.05. The
    kinematic truth matching is not one-to-one, which can only hide losses, so this is a lower bound on the sim loss.
  - Data has 25-35% fewer core tracks (|dphi| < 0.15, pT > 1) than sim in jets < 25 GeV, but this is mixed with the
    low-truth jet population; the existing histograms cannot separate the two.
- **Why it matters for the EEC:** a pair loss enters the EEC at small R_L directly, even when single-track counts per
  jet agree. With ~4x more Si candidates in data, a sim-based correction would likely under-correct.

## Question for v19

At which reconstruction stage are close pairs of TPC seeds in jet cores lost, how does the loss depend on the pair
separation (dphi, deta, R_L), and does data lose more than sim? Each stage is compared with the seed pairs themselves,
so the jet-population mix (low-truth jets) drops out.

## v19 additions (h19_*, one trackCaloQA instance)

### Definitions

- **Probe seeds (stage 0):** TPC seeds with pT > 0.5, |eta| < 1.1, >= 20 TPC clusters, |z0 - z_lead vtx| < 2 cm and
  transverse DCA to the beam line < 1 cm (the O+O selection).
  - No crossing requirement: the existing "vertex TPC seed" level needs a crossing-0 Si candidate, which already depends
    on the matching.
  - Caveat: in data, seeds from nearby crossings with z0 shifted by < 2 cm can enter. Checked with the perpendicular
    region and with event-wide pairs away from jets.
- **Stages per probe seed** (cumulative):
  1. has >= 1 Si candidate (SvtxTrackSeedContainer pair);
  2. has a crossing-0 Si candidate;
  3. has a fitted SvtxTrack (`get_tpc_seed_id` == seed index);
  4. track at crossing 0, at the lead vertex, passing DCA;
  5. + n_INTT, n_MVTX, n_TPC;
  6. + chi2/ndf < 10 (= all analysis cuts).
  - Also each cut after stage 3 on its own, as in v18.
- **Region:** probe seeds with |eta - eta_jet| < 0.4 and |dphi_jet| < 1.0 of a selected jet with a charged core
  (siDef & 3 != 0). The long phi strip gives a reference at large pair |dphi| (> 0.6) outside the matching window, as
  in the O+O baseline. A perpendicular strip (phi_jet + pi/2) is the low-density control.
- **Classes:**
  - pair pT class: min pT of the pair 0.5-1, 1-2, > 2;
  - jet raw pT 10-15, 15-20, 20-30, >= 30 (good jets only; the c17 bins), on every jet-related histogram (A-E; see
    "Jet pT split" below);
  - charge combination (like / unlike) at stages 0 and 6 only.

### A. Pair stage scan in jet strips (main result)

- `h19_pair`: pairs of probe seeds in the same jet strip, both reaching stage s.
  - Axes: |dphi_pair| (40 bins, 0-2); |deta_pair| (8 bins, 0-0.8); stage (0-6) x pT class x jet bin (84 bins).
  - Same for the perpendicular strip (`h19_pairPerp`).
- Plot: pair survival S_s(dphi, deta) = pairs at stage s / pairs at stage 0, normalised at |dphi| > 0.6, for data and
  sim. The notch is a dip at |dphi| < 0.3. The stage where the dip appears is where pairs are lost, and data vs sim at
  that stage is the answer.

### B. Shared Si candidates and wrong Si seeds

- `h19_pairShare`: pairs at stage 0.
  - Axes: |dphi|, |deta|, and (shares any Si candidate 0/1) x (pair outcome at stage 6: both kept, one lost, both lost) x
    pT class x jet bin.
- Per fitted track:
  - Is its Si seed also a candidate of another probe seed within the strip?
  - Is its Si seed also the Si seed of another fitted track (two tracks built on one Si seed)?
- Per lost seed (stage 3 or 6 fails), when a neighbour inside the window was kept:
  - Do its candidates include the kept neighbour's own Si seed?
  - Was it fitted with that seed?
  - The pp version of the O+O displays.
- `h19_siOcc`: Si seeds per event by own crossing (0, non-zero, unset) and candidates per probe seed by candidate
  crossing, data vs sim vs pile-up sim. This tests why data has ~4x more candidates.

### C. Single-seed efficiency vs nearest neighbour (reco only, no truth)

- `h19_seedNN`: probe seeds; axes are the distance to the nearest other probe seed (dR_NN and |dphi|_NN with
  |deta| < 0.9), the stage reached, and pT class x region (jet strip in each of the 4 jet bins, or outside all jets).
- The event-wide version (outside jets) can be filled in MB and pile-up sim, which have few jets.

### D. EEC-level bias

- `h19_pairRL`: pairs of probe seeds within R = 0.4 of the jet axis.
  - Axes: R_L (log bins 0.01-0.8), stage, jet bin.
  - Filled twice: unweighted, and with the EEC weight pT1 pT2 / pT_jet^2.
- Ratio of the stage-6 to the stage-0 weighted EEC vs R_L, data and sim. This is the track-level EEC distortion from
  reconstruction, measured directly.
  - It does not include TPC seeding losses (the O+O study found none at the seed level).

### E. Sim truth pair efficiency

- Truth charged primaries pT > 0.5 in truth jets, pairs vs truth R_L, both matched to stage-6 tracks.
- Split by truth jet pT (10-15, 15-20, 20-30, 30-40, >= 40), and separately by the raw pT bin of the matched reco jet,
  so E can be compared bin by bin with D.
- Replace the many-to-one kinematic match with a one-to-one greedy match (smallest normalised (dpT, deta, dphi)
  first), so close pairs cannot share one track.
- This is the efficiency an unfolding would use. Comparing it with D in sim checks that D measures the same thing.

### Jet pT split

- Every jet-related histogram (A, B, C in jets, D, E) is split by jet raw pT: 10-15, 15-20, 20-30, >= 30 GeV, the
  same bins as the jet class c17. E is also split by truth jet pT.
- The jet bins are an axis or a slot in the class axis, so the plots can show each bin or merge them; none is filled
  only inclusively.
- Only event-level quantities stay inclusive: the event-wide part of C, and the Si-seed counts per event in B
  (`h19_siOcc`).
- Statistics: data has ~4200 jets at raw 15-20, ~700 at 20-30 and ~20 at >= 30. The >= 30 bin is mainly for sim and
  will be merged with 20-30 for data plots if it is too thin.

## Samples and cost

- **Data:** the same 3632 jobs (ana581 + JETCALO). Pair loops run over probe seeds in jet strips, tens per jet, so the
  CPU cost is negligible against tracking I/O. Expect v18 CPU and memory (3.1 GB).
- **Sim jet samples:** 6 x 1000 jobs, as v18 (~5-6 min per 300 events, 4.1 GB).
- **MB, no pile-up:** not needed for A-E (self-normalised), so it is not rerun.
- **MB, 200 kHz pile-up (Detroit 200 kHz, run 29, 10000 segments; TRKR_HIT, TRUTH, CALO_CLUSTER, MBD exist):**
  - Event-wide C and the candidate counts (B) with pile-up.
  - With the 9.5 GeV jet pre-filter it would also roughly double the low-truth jets (~20 more), with pile-up.
  - 1000 jobs, ~20 min each as v18 MB.
- **Output:** `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v19/` (new, nothing overwritten). Data merged in 8
  parallel chunks with `mergeTrackCaloQA.C`.
- **Plots:** `macros/plotV19.C`.
- No `make install` while jobs run. Back up `src/` to `src_backup_<date>_preV19` before editing. New job scripts
  `chmod +x`. Keep `newcdbtag`.

## Decision points

1. **Probe-seed vertex cut:** the O+O |z0 - z_vtx| < 2 cm and DCA_xy < 1 cm (proposed), or our existing 2 cm z cut only.
2. **Pile-up MB sample:** add the 1000 Detroit 200 kHz jobs (proposed: yes; it is the only sim with out-of-time Si
   seeds, and it adds low-truth jets).
3. **Truth matching for E:** one-to-one kinematic (proposed; cheap), or cluster-level truth association (exact, but
   needs the hit-truth maps through our own clustering and more CPU).
4. **A matching-fix test in sim** (optional, v19b): rerun the jet20 sim with a narrower dphi window or one Si seed per
   TPC seed, to see how much of the loss a reconstruction change would recover. Only possible in sim, since data uses
   the production tracks.

## What each outcome would mean

- **Notch at stage 3 or 6, deeper in data than sim:**
  - The O+O mechanism is the data/sim difference in jet cores.
  - Correct the EEC at small R_L with a data-driven pair-survival map (stage 6 / stage 0 from A or D), or take the
    data/sim difference as a systematic.
  - Raise it with the tracking group with our numbers (one-to-one matching, narrower window, refit fallback).
- **Notch at the same stage and depth in data and sim:** the loss is modelled; the unfolding corrects it. The jet-core
  deficit then comes from the jet population (low-truth jets), which more low-truth sim addresses.
- **No notch, but the data core deficit persists in single seeds:** the loss is before matching (TPC seeding or
  clustering in dense cores). Look at TPC seed merging or cluster sharing next.
- **Pile-up sim reproduces the data candidate count:** pile-up Si seeds are the extra candidates, and a pile-up sim is
  needed for the correction. If not, look for noise Si seeds or a difference in the production matching settings.

## Not in v19 (offline or later)

- INTT hole mask and dropping run 79510; INTT efficiency 0.97 as a systematic.
- Quality cut: the overall chi2 scale differs (sim worse everywhere). A and D compare each sample with itself, but
  the absolute cut is not equivalent; a percentile-matched cut is a later check.
- Trigger emulation with calibrated sim (patch scale) for the region below calibrated 20 GeV.

## Implementation (2026-11-24)

- **Source:** `src/trackCaloQA.{h,cc}`; the source before v19 is in `src_backup_20261124_preV19` (with the sim and merge
  macros). `bookV19()`, `fillV19()`, `fillV19Truth()` are at the end of `trackCaloQA.cc`; structs `Probe19`, `Jet19` in
  the header.
- **Stages, as built (6, not 7):** 0 probe, 1 >= 1 Si candidate, 2 fitted SvtxTrack (by `get_tpc_seed_id`), 3 + crossing
  0, lead vertex and DCA, 4 + n_INTT, n_MVTX, n_TPC, 5 + quality. "Has a crossing-0 Si candidate" is not a stage: in pp
  mode a track can get crossing 0 from the TPC, so it would cut tracks that pass every analysis cut. The candidate
  crossings are kept per probe in `h19_candX`.
- Probe seeds are collected in the seed loop (candidate lists from SvtxTrackSeedContainer, distinct Si seeds sorted);
  `TrkExtra` gains the track's TPC and Si seed indices.
- `fillV19` runs in the v17 block (after the per-jet loop, with each selected jet's raw pT bin, d1/d2 class and
  calorimeter radius for the detector-eta strip selection), and also in events without a selected jet (event-wide
  `h19_siOcc`, `h19_candX`, `h19_seedNN` region 4), for MB and pile-up sim.
- Truth (E): `oo19` = one-to-one greedy match (same box as kinMatch: |deta| < 0.01, |dphi| < 0.02, |pT ratio - 1| < 0.2;
  smallest normalised distance first); `kin19` = the existing many-to-one `found[kTrk]`.
- **Samples:** sim adds `mb200` (Detroit 200 kHz pile-up, all events, segments 0-999 in 250 jobs of 4) and `mb200f`
  (same sample, raw-jet pre-filter 9.5 GeV, MB truth stitching truth lead jet < 10, all 10000 segments in 1000 jobs of
  10). Output `trackCaloQA_v19/simPoly_mb200_pileup200khz`, `simPoly_mb200f_pileup200khz_jetfilt`.
- **Jobs:** `full_v19/` (scripts chmod +x); sim runlist `runlist_trackCaloQA_sim_v19.list` = 6000 jet jobs + 250 mb200
  + 1000 mb200f; data the same 3632-job golden list.

## Tests (2026-11-24, scratchpad v19test)

| test | events | wall time | RSS | notes |
|---|---|---|---|---|
| data 79510 seg 20400 | 500 (115 selected) | 2:36 | 3.12 GB | 263 probe seeds, 38 strip pairs; all h19_* filled except perp pairs (10 jets) |
| jet10 seg 0 | 300 | 6:01 | 4.06 GB | 498 probes; h19_truthRL filled |
| mb200 seg 0 | 200 | 7:25 | 4.17 GB | event-wide histograms only (no jets), as intended |

- Probe seeds per selected data event ~2.3, consistent with v18 (94% of crossing-0-paired TPC seeds in jet cones are
  within 2 cm of the vertex; status-0 seeds only 36%, the rest out of time).
- Data probes: distinct Si candidates 3.1, crossing-0 pairs 2.7 per probe; jet10 sim 1.3; mb200 1.2.
- Stage fractions (data / jet10): reach all cuts 0.51 / 0.67; no Si candidate 0.07 / 0.09.
| mb200f segs 250-259 | 10000 (1 passes the filter) | 1:02:39 | 4.23 GB | 1 selected jet; time is input reading of the pile-up DSTs |

## Submitted 2026-11-24

- Data cluster 662972 (3632 jobs), sim cluster 662973 (7250 jobs: 6000 jet, 250 mb200, 1000 mb200f).
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v19/`.
- mb200f costs ~1 h per job (~1000 CPU-hours in all) for ~1 jet per 10000 events; it can be removed from the queue
  (`condor_rm 662973 -constraint 'Args =?= ...'`) if the cost is not wanted.
- Merge: sim with `hadd_trackCaloQA.sh` style merging via `mergeTrackCaloQA.C`; data in 8 parallel chunks as in v18.
- Still to write: `plotV19.C`.
- No `make install` while these jobs run.

## Results (2026-11-24)

- **Merge:** `trackCaloQA_v19/merge_v19.sh` (data in 8 chunks, then merged; all provenance checks OK; no empty or failed
  files). Merged files in `trackCaloQA_v19/merged/`. Plots: `plotV19.C` -> `v19_plots.pdf`, `v19_png/`, numbers in
  `plotV19.log`. Close-pair checks: `v19_closePairs_dup{,2,3}.C`.
- **Statistics:** data 45k / 4.0k / 689 / 20 good jets in raw 10-15 / 15-20 / 20-30 / >= 30; 157k stage-0 strip pairs at
  10-15. The >= 30 data bin (162 pairs) is not usable. The pile-up samples have no jets above raw 15 and very few
  in total, so they are used only for event-wide quantities.
- **Si occupancy is not pile-up:** data has 64 / 691 / 854 Si seeds per event at own crossing 0 / non-zero / unset;
  200 kHz pile-up sim has 16 / 49 / 46 (jet-filtered: 37 / 47 / 62). Distinct Si candidates per probe are 3.9 in data
  against 1.3 (jet sim) and 1.2-1.45 (pile-up). Sim pile-up at 200 kHz does not reproduce the data Si-seed load by an
  order of magnitude.
- **Stage plateaus (pairs at |dphi| 0.6-2, data / sim):** Si candidate 0.83 / 0.85; fitted 0.65 / 0.81; crossing 0 +
  vertex + DCA 0.51 / 0.71; + hits 0.45 / 0.67; + quality 0.41 / 0.47. Data loses most at the fit and the crossing
  assignment; sim loses most at the quality cut (its chi2 scale is worse, as known).
- **No O+O-type notch beyond sim:** S_5 / plateau at |dphi| < 0.3 is 0.94 in data and 0.86 in sim. Both dip to ~0.91-0.93
  at |dphi| 0.2-0.35, but inside the matching window (|dphi| < 0.15) data recovers to ~0.96 while sim keeps falling to
  ~0.72 in the first bin. At stages 3-4 data even rises above 1 at |dphi| < 0.15. Same in every jet bin and pT class.
- **Close pairs survive better in data than in sim, through shared Si seeds:**
  - Of the closest stage-0 pairs (|dphi| < 0.05, |deta| < 0.1), 65% share a Si candidate in both data and sim. In data
    P(both kept | shared) = 0.56 against 0.27 not shared; in sim 0.32 against 0.29. 80% of the both-kept closest pairs
    in data share a Si candidate.
  - Fitted strip probes whose Si seed is used by >= 2 tracks: data 21% (pass all cuts 0.37), sim 11% (pass 0.095).
    Probes fitted with a kept neighbour's own Si seed pass all cuts at 0.42 in data and 0.085 in sim.
  - So two TPC seeds built on one Si seed are usually killed by the quality cut in sim, but both often survive in data.
- **EEC effect (pairs within R 0.4, raw 10-30, stage 5 / stage 0):** unweighted, data 0.59 / 0.61 / 0.52 / 0.41 / 0.38
  / 0.37 in R_L < 0.02 / -0.03 / -0.05 / -0.1 / -0.2 / -0.4; sim 0.24 / 0.29 / 0.32 / 0.35 / 0.40 / 0.42. EEC-weighted,
  data 0.67 ... 0.41 (rising to small R_L), sim 0.012 / 0.055 / 0.17 / 0.25 / 0.30 / 0.33.
  - Shapes normalised at R_L 0.1-0.2: data all-cut track pairs at R_L < 0.03 are 1.4-1.8x the sim all-cut pairs and
    ~1.7x the sim truth pair shape (before any efficiency). Data stage-0 seed pairs follow the truth shape (0.009 vs
    0.008 at R_L < 0.013), sim seed pairs are 2x truth there (duplicate TPC seeds in sim, then removed).
  - The excess is in both like- and unlike-sign closest pairs (S_5 / plateau 1.18 and 1.10), so it is not only
    split-track duplicates.
  - Sim truth (E): the one-to-one and many-to-one pair efficiencies differ by < 10% (the many-to-one bias is small);
    the EEC-weighted truth pair efficiency falls from ~0.34 at R_L 0.2-0.4 to 0.22 at < 0.03 (truth jet 10-15) and from
    0.20 to 0.07 at >= 40 GeV. The probe-seed D in sim falls much faster at small R_L because the sim stage-0 pairs
    include duplicate seeds; D and E agree only above R_L ~0.1.
- **Single-seed efficiency vs nearest neighbour (C):** data flat (0.64 at dR_NN < 0.05, 0.66 at > 0.2); sim falls from
  0.72 to 0.51. Same away from jets.
- **Conclusion:** the pp data has no extra close-pair loss from the Si-TPC matching. Instead, close track pairs survive
  better in data than in sim, mainly pairs built on a shared Si seed, and data has ~1.5x more all-cut track pairs at
  R_L < 0.05 than sim relative to R_L 0.1-0.2. Whether these are real pairs that sim loses or extra (wrong-Si /
  duplicate / conversion) pairs in data cannot be decided from the v19 histograms. That is the question for v20: per
  close all-cut track pair, same Si seed?, shared TPC clusters, pT ratio, charge, DCA, TPC sector / z-half of each seed.
