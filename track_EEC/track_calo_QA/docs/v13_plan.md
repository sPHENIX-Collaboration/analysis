# trackCaloQA v13 plan (drafted 2026-11-21, from the v12 results)

Output in a new directory, trackCaloQA_v13. Source backup src_backup_<date>_preV13. Nothing from v12 or earlier is overwritten.
Plots show only the crossing-0 and all-cuts levels, except the cut-tracing pages. Plot macro: plotV13.C, a copy of plotV12.C plus the new pages.

## What v12 found (macros/v12_plots.pdf)
1. **Data and sim jets are at different raw energies.**
   - Data jets in the 15-20 GeV calibrated bin are mostly 10-14 GeV raw, because the jet energy correction is about x1.3.
   - Sim reco jets get correction factor 1 (MDC2_ana.559 has no JES payload), so every selected sim jet is above 15 GeV raw.
   - At equal raw pT, the data/sim gap in the positive Δφ peak mostly closes. The peak/mirror ratio for positive 0.75-2 GeV tracks:

     | raw jet pT [GeV] | data | sim |
     |---|---|---|
     | 11 | 5.8 | no sim jets |
     | 15 | 2.6 | 1.58 |
     | 17 | 2.25 | 1.56 |
     | 19 | 1.85 | 1.55 |

     Sim negative tracks are at 1.2.
   - The no-Si fraction still differs about 5x at equal raw pT: about 0.17 in data vs 0.02 in sim, for OHCal fraction > 0.7 and raw 15-17 GeV.
2. **Global φ offset between calo jets and tracks in data.**
   - For 3-8 GeV tracks, the mean Δφ (track - jet) averaged over both charges is +0.038 rad in data and +0.012 in sim.
   - It is flat in jet η, jet φ and jet pT.
   - It grows with the jet's OHCal fraction: data +0.027 to +0.054, sim +0.007 to +0.013.
   - There is no offset in η.
3. **The near-axis deficit is an axis effect.**
   - Around the calo axis, data/sim at ΔR < 0.04 is 0.55 for positive tracks and 0.84 for negative ones.
   - Around the charged-track axis it is about 1.0.
   - Sim tracking efficiency is flat vs the distance to the nearest charged particle, so two-track separation is not involved.
4. **The no-Si jet definition depends on the axis.**
   - The tracks of no-Si jets pile up at ΔR 0.40-0.45, just outside the R = 0.4 cone used for the Si-seed test.
   - There is also a bump in the no-Si fraction at jet φ ≈ 0 (28% vs about 20%).
5. **Isolated tracks.**
   - The OHCal tail (E/p > 1) is about 4% for positive and 2% for negative tracks, in both data and sim. The tile-angle effect is in the sim geometry.
   - Data positive tracks respond like sim positive tracks.
   - In the bent window, positive tracks are not proton-enriched (dE/dx).
6. **Vertex choice.**
   - 14.8% of data events have two or more crossing-0 vertices.
   - In 4.3%, the busiest vertex is not the MBD-closest one. In those events the jet's tracks come from the busiest vertex: Si-seeded jets have 1.37 tracks with p > 0.5 in the cone with it, vs 0.07 with the MBD-closest vertex.
7. **Tag and probe.**
   - No-Si fraction at 15-20 GeV: tag 12.5%, probe 8.5%, untagged 23%.
   - Pairs where neither jet has a Si seed are 1.5% of pairs, about 3x what independent jets would give.

## 1. Same jet energy scale in data and sim (top priority)
- **Main selection: raw jet pT in both data and sim.**
  - New option `setJetSelectRaw(bool)`. The jet pT cut and every jet-pT axis then use the matched raw jet (`AntiKt_Tower_r04`, already linked through `JetAxis::rawId`).
  - Default raw threshold: 10 GeV.
  - Raw jet pT bins for the h12-style axes: 10-12, 12-15, 15-20, 20-30, 30+.
  - Keep the calibrated pT as an extra axis on the per-jet basics (spectrum, no-Si fraction), so v12 can still be compared.
- **Sim jet10 sample, so sim reaches raw 10 GeV.**
  - `js_pp200_signal/nopileup/*/run0029/jet10` exists: 20000 trkrhit segments, plus calocluster, mbdepd and jets.
  - Before submitting:
    - find its generator filter and cross section from the Jet Structure TG stitching table;
    - set the truth-jet windows so that jet10 + jet12 + ... stitch without overlap. Jet12 currently starts at truth 14 GeV.
  - Check the stitching on the truth leading-jet spectrum (smooth across the boundaries) before using sim at raw < 15 GeV.
- **Cross-check: data JES applied to sim.**
  - Copy the data JES_Calibration_EMfrac_v2 payload locally and pass it to sim JetCalib with `set_CalibFile`.
  - This is only a cross-check, because the data JES includes the data/sim response difference.
  - Produced in the same sim jobs as a second calibrated jet node (`AntiKt_Tower_r04_calibData`), filled only in the per-jet basics.
- **Data trigger efficiency at raw 10-14 GeV.**
  - This range is in the Jet10 turn-on.
  - Compare the trigTurnOn.C efficiency (MB-triggered data, patch scale 0.73) vs raw jet pT, and add a page showing it.
  - Jets on the turn-on are biased toward upward OHCal fluctuations. That is a candidate for part of the data-only excess, so separate the jets that fire the trigger themselves (tag) from the rest at each raw pT.

## 2. Calo-to-track φ offset
- **Measure it per calorimeter with isolated tracks.**
  - Project the track (v12 `project()`) to the EMCal, IHCal and OHCal radii.
  - Take the energy-weighted φ centroid of the 5x5 towers around the projected point.
  - Fill the centroid minus the projected φ vs track pT (1-8 GeV) and charge, with axes for tower iφ (64 bins), η (4 bins) and calorimeter.
  - Use the charge average, so the bending modeling cancels. The charge difference checks the field model.
- **Static geometry check (standalone, no jobs).**
  - Dump the φ bounds and center of every tower for EMCal, IHCal and OHCal from the data geometry (CDB/RawTowerGeom, run 79510) and from the sim geometry (sim DST).
  - Compare tower 0 and the per-sector offsets.
  - Measure in the sim geometry where a tilted OHCal tile sits at mid-depth vs the tower's assigned φ center. This tests whether the -11.2° tilt, combined with a geometry that assigns the tower φ at the inner radius, could give the measured ~0.04 rad.
- **Correction option: `setCaloPhiOffset(em, ih, oh)`.**
  - Fill the jet-level histograms both with the measured offsets subtracted and without, so the correction can be judged directly.
  - The jet φ correction is the energy-fraction-weighted sum of the three offsets.
  - Duplicate only the histograms that matter: h12_dPhi, h12_dR, h12_bend, h12_axisOff and the no-Si fraction (jetPt and jetEtaPhi).

## 3. No-Si definition that does not depend on the axis
- Fill the Si-class axis three ways:
  - crossing-0 Si seed within R = 0.4 of the calo axis (v12);
  - within R = 0.6;
  - within R = 0.4 of the offset-corrected and bending-aware axis.
- The bending-aware axis: move each track's φ to where it would hit the OHCal before matching (φ - q·0.47/pT, as in `project()`).
- Then show the no-Si fraction, its OHCal fraction and its charged fraction for each definition.
- If the 5x data/sim gap survives all three, the no-Si jets are not an axis artifact.
- Also look at the φ ≈ 0 bump: no-Si fraction vs jet φ at 1/64 binning (OHCal tower size), to see whether it lines up with towers or with TPC sectors.

## 4. Vertex choice
- New option `kVtxBusiest`: the crossing-0 vertex with the most listed tracks within 6 cm of the MBD.
- Run the data jobs with the nominal choice (MBD-closest), as in v12.
- Fill the reduced `h_xVtx_*` set as now, and add the no-Si fraction and the positive-track bend window for both choices.
- If the 4.3% of events change the no-Si fraction measurably, switch the nominal choice in v14.

## 5. Tag/probe
- Keep the v12 categories, with raw jet pT on the axes, so tag/probe/untagged are compared at the same raw energy.
- Add the event-level class: crossing-0 Si seeds anywhere in the event (0 or >= 1). This tests the 3x correlation of no-Si pairs. Events with no crossing-0 Si seed at all point to an out-of-time collision or a vertexing failure, not a jet effect.

## 6. Kept from v12 unchanged
- Charge-ratio histograms, dE/dx, isolated-track response, charged jets, provenance, vertex/DCA cuts, and the `fit_final` timing payload.
- Fix the dE/dx proton-band estimate:
  - normalize per run (h12_dedxRun);
  - fit the pion and proton bands at p 0.4-0.9 GeV instead of applying one cut, because data bands are wider than sim.
  - The data MIP is 192 (sim 246).

## Results of the two standalone checks (2026-11-21; scratch code in the session scratchpad geo/)
### Sim jet10 sample (section 1)
- **Inputs:** `js_pp200_signal/nopileup/{trkrhit (TRUTH + TRKR_HIT), calocluster, mbdepd, jets}/run0029/jet10` has 10000 segments of 1000 events, segments 000000-009999.
- **Cross section,** from PHGenIntegral in the DST_TRUTH run node (30 files):
  - jet10: 4.009e6 pb.
  - jet12: 1.476e6 pb, matching the 1.4903e6 already used.
  - jet20 spot check: 6.6e4 pb, matching 6.26e4.
- **Leading truth jet (R = 0.4, |η| < 0.7) spectra, 30k events each, normalized by cross section:**

  | Truth pT [GeV] | jet10 / jet12 |
  |---|---|
  | 12-13 | 1.10 (jet12 not yet fully efficient) |
  | 13-20 | 0.93-1.12, mean about 1.0 |

  - jet10 is complete from 10 GeV upward. The bin-to-bin falloff is the same at 10-11/11-12 (1.59) as at 11-12/12-13 (1.67).
  - Below 10 GeV, jet10 has only a filter tail: events passed by a jet outside |η| < 0.7.
- **Stitching for v13:** jet10 truth [10, 14) with xsec 4.009e6 pb, recoMax -1 (check the weight outliers in the first test). The jet12-50 windows are unchanged.
- **Raw jet response in sim** (h_jetResp, v12; reco jets at factor 1):
  - 0.76 on the plateau (truth > 25 GeV), resolution about 11%.
  - The truth 10-20 GeV bins are biased up by the v12 reco > 15 selection.
  - A raw 10 GeV reco jet comes from truth of about 13 GeV on average. Truth 10 GeV gives raw 7.6 +- 0.9.
  - So with truth >= 10, sim is complete for raw >= about 10.5 GeV, and incomplete by a few % at most in raw 10-10.5.
  - **Decision:** raw threshold 10 GeV, with the first bin flagged on the plots. Use raw >= 11 for any quantitative data/sim number.
- **Data raw jet pT of the v12-selected jets:** 10-12 GeV 59%, 12-14 24%, 14-16 9%, >= 16 about 7%.
  - v13 selects on raw pT >= 10 directly, so jets that are raw >= 10 but calibrated < 15 GeV are added. Expect more data jets than v12.
- **Job count:** about 1000 jet10 segments (1M events), the same as each other sample. Its cross section is 2.7x jet12's, so per-event weights stay close.

### Calo tower φ geometry (section 2)
- **Data and sim reconstruction use the same calo_geo payload:** `.../calo_geo/28/11/28111ce66a8e820e84f73d16c509ae7c_calogeo_v3.root`, for newcdbtag at 79510 and for MDC2_ana.559 at 29.
  - So the data-only φ offset is not a difference between geometry files. It is a difference between the real detector (or its channel map, or the tracking) and the G4 model that the shared map was built for.
- **Tower φ grids** (RawTowerGeomContainer_Cylinderv1, 64 φ bins of 0.0982 rad for the HCals):

  | | Tower 0 φ center [rad] | Radius [cm] | Thickness [cm] |
  |---|---|---|---|
  | IHCal | -0.0045 | 115.0 | 25.0 |
  | OHCal | -0.0250 | 177.4 | 96.9 |
  | EMCal (256 bins of 0.0245) | -0.0859 | 93.5 | |

  - The OHCal grid is rotated -0.0205 rad relative to the IHCal grid. That is presumably the tile-tilt compensation.
  - The retowered EMCal bins (4 EMCal towers each) do not line up with the IHCal bin edges: EMCal 0-3 cover [-0.098, 0], IHCal bin 0 covers [-0.054, 0.044]. Data and sim share this, so it is not the source either.
- **Tile tilt:** a tile tilted 11.23° to radial moves in φ with depth by 0.017-0.022 rad at r = 2.0 m, 0.038-0.043 at 2.26 m (mid-depth) and 0.066-0.070 at 2.74 m (outer), depending on whether it starts at r = 1.77 or 1.83 m.
  - The measured data - sim offset for OHCal-heavy jets is 0.041 rad. That is twice the -0.0205 grid rotation, and also about the mid-depth tilt drift.
  - So a sign or reference-radius difference in how the real OHCal tilt maps to towers would give the right size.
  - **Hypothesis to test in v13:** the real OHCal sits about +0.04 rad (0.4 tower) from where the shared map puts it. The isolated-track centroid per calorimeter decides this, separately from a tracking rotation (which would give the same offset in all three calorimeters).
  - EM-dominated jets (OHCal fraction < 0.2) still show about 0.020 rad of data - sim offset. That is more than their OHCal energy can carry (<= 0.2 x 0.04), so there is also an EMCal or tracking component of about 0.015-0.02 rad.

## Notes
- **Memory:** v12 jobs took about 3.6 GB in data and 4.0 GB in sim. The extra histograms are small. The second calibrated jet node in sim and the jet10 jobs need a short memory test.
- **Statistics:** data has 45.9k selected events. A raw threshold of 10 GeV keeps all of them. A raw threshold of 15 GeV keeps 10% of the jets, so it is only a cross-check.
- **Build order:**
  1. the geometry check (section 2) and the jet10 stitching check (section 1) first, both standalone;
  2. then the code;
  3. test on data 79510/20400 and sim jet10 / jet30 (300 events);
  4. submit.

## Build and submission (2026-11-21)
- **Source:** backup in src_backup_20261121_preV13. New code: bookV13() and h13_* (see the header).
- **Options:**
  - `setJetSelectRaw`;
  - `setCalJetNodeName`;
  - `setCaloPhiOffset`;
  - vertex choice `kVtxBusiestNearMbd` (not used in these jobs).
- **Raw-pT selection:**
  - With raw selection, the jb5 axes become raw 10-12-15-20-30-60.
  - The 45 x 1 GeV jet-pT axes start at 10 GeV.
  - The high-jet split moves to raw 15 GeV.
  - The bend histograms use jets with raw pT < 22 GeV.
- **Isolated-track loop:** extended to pT < 8. The v12 isolated-track fills keep pT < 5.
- **Data job settings:** raw >= 10, phi offsets (EMCal 0.020, IHCal 0.020 assumed, OHCal 0.041) for the corrected-axis histograms only, fit_final payload (full_v13 copy).
- **Sim job settings:**
  - raw >= 10, no phi offsets;
  - a second JetCalib with the frozen data JES payload (full_v13/JES_Calibration_EMfrac_v2_data.root, md5 92c6050686fab2e7818f7dec0c95ddaa) writes `AntiKt_Tower_r04_calibData`, which feeds h13_calRaw;
  - jet10 truth window [10, 14), xsec 4.009e6 pb.
- **v12 copies:** the v12 macros are saved as full_v12/Fun4All_trackCaloQA_{data,simPoly}_v12.C.
- **Tests:**
  - Data 79510/20400, 500 events: RSS 3.1 GB.
  - Sim jet10 and jet30, 300 events each: RSS 4.0 GB.
  - Every h13 histogram filled.
  - Calibrated/raw is about 1.45 at raw 10 GeV in data and sim (data-JES node).
- **Submitted:**
  - Data cluster 648865: 3632 jobs.
  - Sim cluster 648866: 6000 jobs, 1000 each for jet10-50 (runlist_trackCaloQA_sim_v13.list).
  - Output: /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v13.

## v13 results (2026-11-21)
Merged in trackCaloQA_v13/merged (jet10 added to hadd_trackCaloQA.sh); all 3632 data + 6000 sim files, provenance OK. Plots: macros/plotV13.C -> macros/v13_plots.pdf (34 pages).
- **Raw selection works:** data and sim now overlap at raw 10-15 GeV. The data JES payload gives the same calibrated/raw in data and sim (1.45 at raw 10.5, 1.38 at 15.5).
  Raw spectrum shape data/sim (normalized at raw 15-30): 1.66 at raw 10.5, 1.35 at 11.5, 1.18 at 12.5, ~1.0 from raw 14 -> data has an extra population at threshold.
- **Isolated-track centroids: no 0.04 rad calorimeter offset.** Charge-averaged phi_centroid - phi_proj, data vs sim: EMCal -0.006 vs -0.001, IHCal -0.001 vs 0.000,
  OHCal -0.004..-0.009 vs -0.003..-0.005. Data-sim ~ -0.005 rad, flat in tower iphi and eta, same sign as the jet effect but ~8x smaller. Eta centroid offsets < 0.004.
  The charge half-difference (projection bending residual) is the same in data and sim (~+0.007). -> the tile-tilt / geometry hypothesis is ruled out; the jet-level
  phi offset comes from which energy enters the jets, not from where towers are.
- **Corrected axis (provisional offsets 0.020/0.020/0.041):** Si-jet data/sim at dR < 0.04 goes from 0.77/0.73 (+) to 0.98/0.99, and 1.03/0.94 (-) to 0.96/0.94;
  a + excess at dR 0.25-0.35 remains (1.2 vs 1.3 before). The correction is an empirical jet-population correction, not a geometry fix.
- **Positive-track OHCal population (issue 4), raw 10-12:** a + track (0.5-3 GeV) projects to the OHCal lead tower in 13.6% of data Si jets vs 4.7% sim
  (- tracks 4.4% vs 3.3%); in no-Si jets 8.2% vs 0.6%. Lead tower is OHCal in 62% (data Si) vs 39% (sim). Bent/mirror window around the corrected axis, + tracks
  0.75-1.5 GeV, vs jet OHCal fraction 0-0.2 ... 0.8-1: data 2.0, 2.1, 2.6, 5.6, 9.3; sim 1.6, 1.7, 1.7, 1.7, 1.4. Raw-pT dependence (bent/mirror +): data 5.3 at raw 11,
  3.1 at 13, 2.6 at 15; sim 1.7 flat.
- **Si definitions (no-Si fraction, raw 10-15 / 15-20 / 20+):** R 0.4: data 21.2/9.8/7.6%, sim 3.1/2.1/1.4%. R 0.6: data 13.6/6.4/5.1%, sim 1.9/1.3/0.8%.
  R 0.4 bend+offset corrected: data 25.5/11.6/8.5%, sim 4.3/2.8/1.8% (worse: low-pT seeds shifted by their full bending leave the jet; jet membership follows the
  vertex direction, not the seed's own deposit). No-Si fraction rises with OHCal fraction (data 0.15 -> 0.38). Jet phi structure: max at phi ~0-0.3, min near -1.
- **Event Si class:** only 0.6% of data no-Si jets (0.1% sim) are in events without any crossing-0 Si seed -> no-Si jets are not from out-of-time-only events.
  Tag-probe pairs: both Si 85.7% data vs 97.8% sim; neither 1.4% vs 0.02%.
- **Charged fraction of no-Si jets:** data 0.05-0.08 vs sim 0.02-0.05 (R 0.4 / bend-corrected def).
