# trackCaloQA v20 plan: what are the extra close track pairs in data? (drafted 2026-11-24, built and submitted 2026-11-24)

## Where v19 left it

- There is no O+O-type close-pair loss in pp data. At all cuts, seed pairs at |dphi| < 0.3 survive at 0.94 of their
  large-|dphi| rate in data and 0.86 in sim. Inside the Si matching window (|dphi| < 0.15), data recovers while sim
  keeps falling.
- Close seed pairs survive better in data when they share a Si candidate:
  - P(both kept | shared) is 0.56 in data and 0.32 in sim.
  - A track whose Si seed is used by >= 2 tracks passes all cuts at 0.37 in data and 0.095 in sim.
  - A probe fitted with a kept neighbour's own Si seed passes at 0.42 in data and 0.085 in sim.
- Shapes normalised at R_L 0.1-0.2: at R_L < 0.05, data has ~1.4-1.8x more all-cut track pairs than sim, and ~1.7x the
  sim truth pair shape. Data seed pairs (stage 0) follow the truth shape, so the excess appears between seeding and
  the final cuts. It is present in like-sign (x1.18) and unlike-sign (x1.10) closest pairs.
- Data has ~1600 Si seeds per event (64 at own crossing 0) against ~110 in the 200 kHz pile-up sim, and 3.9 Si
  candidates per TPC seed against 1.3.
- This bears directly on the track EEC: an excess of close pairs in data that sim does not have would appear as a
  small-R_L enhancement that an unfolding with this sim would not remove.

## Question for v20

Are the extra close all-cut pairs in data real particle pairs that sim reconstructs worse, or extra tracks that
exist only in data? For extra tracks, which kind are they, and does a simple offline cleanup remove them without
biasing sim closure?

## Hypotheses and their signatures

| hypothesis | Si seed | TPC clusters | charge | pT ratio | other |
|---|---|---|---|---|---|
| H1 split TPC seed: one particle, two TPC seeds, both on its Si seed | same | disjoint layer ranges or shared clusters | same | ~1 | R_L < 0.02; each seed shorter than a full track |
| H2 wrong Si: two particles, one fitted with the neighbour's Si seed | same | distinct, both full length | either | any | large TPC-Si mismatch and worse chi2 for one track; its DCA follows the neighbour |
| H3 photon conversion e+e- | distinct or same | distinct | opposite | any | small opening angle, low m_ee, dE/dx in the electron band, low pT |
| H4 out-of-time pair given crossing 0 | non-zero or unset Si crossing | distinct | either | any | Delta z0 between members; Si own crossing != 0 |
| H5 real pairs that sim loses | distinct | distinct | either | any | good quality on both; in sim, the close truth pairs are lost |

H1, H2 and H4 call for a reconstruction-level cleanup. H3 calls for a conversion veto, or for correcting with a sim
whose material and conversion rate is validated. H5 means the sim close-pair efficiency is wrong and needs a
data-driven correction.

## v20 additions (h20_*, t20 tree, one trackCaloQA instance)

### A. Close-pair tree `t20` (main result)

- **Entries:**
  - every pair of all-cut tracks (stage 5) within R 0.4 of a good jet axis with R_L < 0.1;
  - a 10% prescaled control sample of such pairs at R_L 0.1-0.4;
  - every pair of probe seeds with R_L < 0.05, whatever stage they reach, so lost pairs can be compared.
- **Expected size:** data has ~0.04 all-cut pairs at R_L < 0.05 per jet, so a few x 10^4 entries in all; tens of MB.
- **Per pair:**
  - event: run, event, crossing;
  - jet: raw pT, jet bin, class (d1/d2), eta, phi;
  - geometry: R_L, dphi, deta, Delta z0;
  - Si: same Si seed (0/1), number of shared Si clusters;
  - TPC: number of shared TPC clusters, overlap of the two TPC layer ranges;
  - e+e- hypothesis: invariant mass and opening angle (3D, at the DCA);
  - weights: like/unlike sign, EEC weight pT1 pT2 / pT_jet^2.
- **Per member:**
  - momentum: pT, eta, phi, q for the track, the TPC seed and the Si seed;
  - fit: chi2/ndf, ndf, n_MVTX, n_INTT, n_TPC, TPC first/last layer, TPC side (z sign) and sector of the outermost
    cluster;
  - dE/dx (existing `calcDedx`), DCA_xy, DCA_z;
  - crossings: track, Si seed and TPC seed;
  - Si seed: tracks using it, Si candidates of the TPC seed, and the TPC-Si mismatch (dphi, deta, d(q/pT) between the
    TPC seed and the Si seed);
  - stage reached (for the probe-pair entries).
- **Sim per member:**
  - the truth particle under the many-to-one kinematic match and the one-to-one match (v19 `oo19`), and from cluster
    truth if it is available (decision 1);
  - its pT, PID, whether it is primary, and the parent PID (photon -> conversion);
  - per pair: same truth particle (duplicate), two distinct particles, or one or both unmatched (fake).

### B. Pair categories with full statistics (`h20_pairCat`)

- All-cut pairs within R 0.4 of good jets.
- Axes: R_L (v19 log bins); category; jet bin x charge combination x EEC weighting.
- Categories: same Si seed; shared Si clusters but a different seed; shared TPC clusters; disjoint.
- Gives the category mix of the excess vs R_L, data vs sim, without the tree's prescale.

### C. Offline cleanups evaluated in place (`h20_eecRL`)

- EEC-weighted and unweighted pairs vs R_L per jet bin, for each cleanup variant:
  - C0: nominal all cuts (= v19 stage 5);
  - C1: one track per Si seed, keeping the lowest chi2/ndf;
  - C1b: the same, keeping the smallest TPC-Si mismatch;
  - C2: C1 + no shared TPC clusters (keep the track with more TPC clusters);
  - C3: C1 + conversion veto (unlike-sign, m_ee < 0.05 GeV, opening angle < 0.05, both members dE/dx-compatible with
    electrons).
- Sim also fills the truth-level track EEC of the same jets (charged pT > 0.5, R 0.4 around the truth jet matched to
  the reco jet), so each cleanup gets a closure ratio reco / truth vs R_L.
- **Answer it gives:** a cleanup that brings the data/sim ratio at R_L < 0.05 to ~1 while leaving the sim closure
  unchanged at R_L > 0.1 is a candidate for the EEC analysis. One that also moves sim closure at small R_L is
  removing real pairs.

### D. TPC-Si match quality of shared Si seeds (`h20_siMatch`)

- For every track (all cuts and fitted):
  - TPC-Si dphi, deta and d(q/pT);
  - whether its Si seed is shared, and if so whether it is the winner or loser by chi2.
- Split by data/sim, jet strip vs away from jets, and pT class.
- Wrong-Si tracks (H2) should show a broad mismatch on the loser side; split seeds (H1) should not.

### E. Si-seed load (`h20_siSeed`, event-level, cheap)

- Si seeds per event by own crossing, n_MVTX / n_INTT composition, pT and z0.
- A first look at why data has ~15x the Si seeds of the pile-up sim: noise-like (MVTX-only, low pT, flat z0) vs
  collision-like.
- Not the main question, but the wrong-match probability scales with it.

### Jet pT split

- As in v19, everything jet-related is split by raw pT 10-15, 15-20, 20-30, >= 30, and E-type truth comparisons by
  the matched reco jet bin.

## Samples and cost

- **Data:** the same 3632 jobs. The tree and pair loops add little to the v19 cost (2.6 min / 3.1 GB per test job).
- **Sim:** jet10-50, 6 x 1000 jobs, no pile-up.
  - The close-pair study is self-normalised, so the MB samples are not needed.
  - The pile-up samples gave no usable jets in v19 (mb200f cost ~1000 CPU-hours for ~36 jets), so they are not rerun.
- **Output:** `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v20/` (new); merged with `mergeTrackCaloQA.C`, data
  in 8 chunks. The merge macro must also chain `t20` (it already chains the provenance tree; extend it to any
  TTree).
- **Plots:** `macros/plotV20.C`; tree-level studies in a separate `close20.C`.
- Back up `src/` to `src_backup_<date>_preV20` before editing. No `make install` while jobs run. New job scripts
  `chmod +x`. Keep `newcdbtag`.

## Decision points

1. **Cluster-level truth in sim:**
   - Kinematic matching cannot tell a split-seed duplicate from two close particles, which is what H1 vs H5 needs.
   - Cluster truth needs `G4TPC::DO_HIT_ASSOCIATION = true` (TRKR_CLUSTERHITASSOC) and reading `TRKR_HITTRUTHASSOC`
     from the truth DST, which the sim macro currently deselects. The G4 hit containers must also be present to map
     hits to particles; that has to be checked.
   - Proposed: a one-job cost test on jet20; adopt it if CPU and memory grow by < 30%, otherwise kinematic only.
2. **Winner criterion for C1:** chi2/ndf (proposed) vs smallest TPC-Si mismatch vs most TPC clusters. C1b is booked
   so two of them can be compared from one run.
3. **Tree scope:** jets only (proposed), or also pairs away from jets as a jet-independent control. The perpendicular
   strip of v19 already gives the low-density reference.
4. **Pile-up samples:** drop (proposed).

## What each outcome would mean

- **Same-Si-seed pairs make up the excess, and C1 removes it with sim closure unchanged (H1/H2):**
  - Data keeps two tracks on one Si seed where sim does not, probably because the data fit errors are looser (data
    chi2 is lower overall).
  - Adopt C1 in the EEC analysis.
  - Report to tracking: one track per Si seed in the ambiguity resolution.
- **Unlike-sign low-mass electron-like pairs (H3):** a conversion veto in the EEC selection, and a check of the
  material and conversion rate in sim.
- **Pairs with out-of-time Si seeds (H4):** tighten the crossing requirement on the Si seed itself, not only the
  track crossing.
- **Disjoint, good-quality pairs, with close truth pairs lost in sim (H5):** the sim close-pair efficiency is too low.
  A data-driven pair-survival correction would be needed, or the sim reconstruction settings checked against the
  production ones.

## Not in v20

- Why data has ~1600 Si seeds per event: production Si seeding settings, MVTX noise, strobe length. E gives a first
  look only.
- A sim rerun with the production matching window or a different ambiguity resolution (v19 decision 4).
- INTT hole mask, run 79510, quality-cut percentile matching, trigger emulation (unchanged from v19).

## Implementation (2026-11-24)

- **Source:** `src/trackCaloQA.{h,cc}`; the pre-v20 source is in `src_backup_20261124_preV20` (with the sim and merge
  macros). `bookV20()` and `fillV20()` are at the end of `trackCaloQA.cc`; struct `Trk20` and the tree buffer `T20`
  are in the header. `Jet19` gains `cls` (d1 + 2 d2).
- **Decision 1 resolved: kinematic truth only.** The sim truth DST has `TRKR_HITTRUTHASSOC` but no G4 hit
  containers, and `DST_TRUTH_RECO` holds only the CA-track maps, so reco clusters cannot be traced to particles.
  Each track records:
  - the closest many-to-one kinematic match and the number of truth particles in the box (`nKin`);
  - the one-to-one match;
  - for tracks without a primary match, the closest of all charged G4 particles (secondaries included), with PID,
    primary flag and parent PID, which identifies conversions and decays.
  A split-seed duplicate shows up as `sameT == 1` (both members on one particle) with `nKin` 1 on each member.
- **Decisions 2-4 as proposed:** C1 keeps the lowest chi2/ndf, C1b the smallest TPC-Si (dphi, deta) mismatch; the tree
  holds pairs in jets only; no pile-up samples.
- **Changes from the plan:**
  - C2 drops the shorter track when two tracks share >= 30% of the smaller TPC cluster list.
  - The C3 conversion veto uses unlike-sign, m_ee < 0.05 GeV and a 3D opening angle < 0.05, without a dE/dx
    requirement, since the data and sim dE/dx scales differ. dE/dx is kept in the tree for offline use.
  - Pair categories (`h20_pairCat`, `t20.cat`), first match wins: 0 same TPC seed, 1 same Si seed, 2 shared Si
    clusters, 3 >= 3 shared TPC clusters, 4 disjoint. t20 probe pairs with at most one fitted track are 5 (share a Si
    candidate) or 6 (do not).
  - The sim truth EEC (variant 5) uses charged primaries pT > 0.5 within R 0.4 of the truth jet within dR 0.3 of the
    reco jet, weighted with the reco jet raw pT like the reco variants.
- **t20 types:**
  - 0: all-cut track pairs R_L < 0.1;
  - 1: R_L 0.1-0.4, prescaled 1 in 10 (w x 10);
  - 2: probe-seed pairs R_L < 0.05.
- **Merge:** `mergeTrackCaloQA.C` now also chains `t20`.
- **Jobs:** `full_v20/` (scripts chmod +x); sim runlist `runlist_trackCaloQA_sim_v20.list` = the 6000 jet10-50 jobs of
  v19.

## Tests (2026-11-24, scratchpad v20test)

| test | events | wall time | RSS | v20 output |
|---|---|---|---|---|
| data 79510 seg 20400 | 500 | 2:00 | 3.10 GB | 13 C0 cone pairs, 2 t20 entries (one same-Si-seed like-sign pair at R_L 0.017, pT 0.53 / 2.38: wrong-Si-like) |
| jet20 seg 0 | 300 | 5:33 | 4.09 GB | 145 C0 cone pairs, 39 t20 entries; truth fields filled (5 members matched to secondaries) |

- Cost is unchanged from v19. Data gives ~2 t20 entries per 10 jets, so the full sample should give ~10^4.

## Submitted 2026-11-24

- Data cluster 664278 (3632 jobs), sim cluster 664279 (6000 jobs, jet10-50).
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v20/`.
- Still to write: `plotV20.C` (h20_*) and `close20.C` (t20). No `make install` while these jobs run.

## Results (2026-11-25)

Merged in `trackCaloQA_v20/merged/` (`merge_v20.sh`, data in 8 chunks, all provenance OK; t20: data 12691 entries, sim 5.5 M).
Plots: `plotV20.C` -> `v20_plots.pdf`, `v20_png/`, `plotV20.log`; `close20.C` -> `close20.pdf`, `close20_png/`, `close20.log`.
In close20 the sim is reweighted to the data good-jet spectrum (raw-pT bins) and scaled by k = 0.729 so that the all-cut pairs per jet at
R_L 0.1-0.2 agree; "excess" = data - k sim.

The extra close all-cut pairs in data are found to be almost entirely pairs whose two tracks share silicon. At R_L < 0.02 the data have
5.0 times k sim (0.029 vs 0.0058 pairs per jet), at 0.02-0.05 1.5 times, at 0.05-0.1 1.16 times. Split by pair category, the disjoint pairs
(no common Si seed or Si cluster) agree with k sim to within a few per cent in every R_L bin (R_L < 0.02: 0.0027 vs 0.0026), and about 99%
of the excess at R_L < 0.05 sits in the "same Si seed" (35%) and "shared Si clusters" (64%) categories, in like- and unlike-sign pairs about
equally. The excess pairs share 3-5 Si clusters, i.e. essentially the whole Si tracklet (different Si seed objects built from the same
hits, or the same seed), have |dz0| < 0.04 cm, n_MVTX = 3, mostly n_INTT = 2, |deta| < 0.004, and lie in the same TPC side and sector. Their
TPC parts are disjoint (no shared TPC clusters at all) and long (n_TPC 26-46). For one member the TPC-seed q/pT differs from the Si-seed
q/pT by more than 100% in more than half of the excess, and a large share of them have a TPC seed beginning at layer 23 (outer two TPC
modules only). The picture favoured is H2: one particle's Si tracklet is attached to two TPC seeds, one of which belongs to a different
particle; the fit is pulled to the common Si hits at small radius, so a pair at finite opening angle is reconstructed at R_L ~ 0.01.
H1 (split TPC seeds) is excluded by the absence of shared TPC clusters; H3 (conversions) is a minor part (sim: 5% of R_L < 0.02 pairs have
a conversion e+- member; the unlike-sign excess m_ee peaks at 0.02-0.04, which is just what any R_L < 0.05 pair with these momenta gives).

Supporting observations: the TPC-Si seed match in data is three times wider than in sim (RMS q dphi 0.023 vs 0.008; 32% of all-cut tracks
in jet cones have |q dphi| > 0.02, sim 2.6%; RMS deta 0.011 vs 0.004), so the matching window has to be wide and neighbouring Si tracklets
are within reach in a jet core; 15% of in-cone all-cut data tracks share their Si seed with another track (sim 3.7%). Of the data Si seeds
only 3% carry crossing 0 (sim 68%). In sim, 53% of the same-Si-seed close pairs are one truth particle (duplicates), which the "one per
Si seed" cleanup removes correctly.

Cleanups (unweighted pairs per jet, data/sim shape normalised at R_L 0.1-0.2, at R_L 0.01-0.03 / 0.03-0.05): C0 4.06 / 1.31,
C1 3.19 / 1.26, C1b 3.19 / 1.26 (choice of the kept track does not matter), C2 identical to C1 (no track pairs share TPC clusters, so it is
a null test), C3 3.31 / 1.13 (the m_ee/angle veto removes 61-70% of all close unlike-sign pairs in data and sim alike: not selective, not
recommended). C1 removes only the same-Si-seed part; the larger shared-Si-cluster part survives. The natural cleanup is therefore a
cluster-level one ("one track per set of shared Si clusters", or drop the track with the larger TPC-Si mismatch when two tracks share
>= 2 Si clusters). From the t20 categories, removing both shared-Si categories brings data/k sim at R_L < 0.05 to 1.02. Sim reco C0 /
truth shape at R_L < 0.05 is 0.94-1.08 (unweighted), so sim reco does not have this artefact at a visible level.

Probe-seed pairs R_L < 0.05 (type 2): both fitted 0.83 (data) / 0.82 (sim), both at all cuts 0.56 / 0.29; 35% / 43% share a Si candidate.
The extra all-cut survival of close pairs in data seen in v19 is the same phenomenon.

Next (v21 candidate): implement the Si-cluster cleanup (C4) in the module, apply it to the EEC track selection, and re-check the R_L
shape and the single-track efficiency it costs; look at the layer-23 TPC seeds (inner module missing) and at whether a tighter
TPC-Si match window (after the data TPC-Si residual offset is understood) removes the wrong attachments at source.
