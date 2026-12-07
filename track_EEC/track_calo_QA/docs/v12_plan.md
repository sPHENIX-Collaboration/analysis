# trackCaloQA v12 plan (drafted 2026-11-20; build only after the v11_halo jobs finish)

Output in a new directory, trackCaloQA_v12_*. Source backup src_backup_<date>_preV12. Nothing from v11 or earlier is overwritten.

Plots show only the crossing-0 and all-cuts levels. The exception is the cut-tracing pages; the histograms keep every level.

## Jet categories used everywhere
- **Si class:** with a crossing-0 Si seed (pT > 0.5) in the cone, or without one. "Inclusive" is the sum of the two, formed in the plot macro.
- **Role (not exclusive; one jet can be both tag and probe):**
  - all jets;
  - tag: the jet's own patch E_T > threshold;
  - probe: the other patch, not overlapping the jet cone, > 15 GeV;
  - untagged: the jet is neither a tag nor a probe.
  - Sim patches are scaled by 0.73, configurable, as in trigTurnOn.C.
- **Jet pT bins:** 15-20, 20-25, 25-30, 30-40, 40-60 GeV.

## 1. Basic QA by Si class x role
Each of these is booked for every Si class x role:
- Jet pT spectrum.
- eta-phi map.
- OHCal and EMCal fractions.
- Charged pT sum / jet pT.
- Track pT spectra by charge, in three places: the jet cone, the perpendicular cone, and event-wide.
- Positive/negative ratio vs pT.
- dphi and deta to the jet axis, by charge, vs track pT.
- Radial profile by charge.

## 2. Tag and probe
- **Pair category** for back-to-back tag-probe pairs:
  - both with a Si seed;
  - both without one;
  - tag with, probe without;
  - tag without, probe with.
  - Booked vs tag pT and probe pT, plus the per-jet QA from section 1 for each category.
- **Dijet balance** (probe pT / tag pT) and dphi, data vs sim.
- **Charged pT sum / calo pT** for tag, probe and untagged jets.

## 3. Positive-track excess
- **Where:** event-wide (transverse region) and in the jet cone.
- **Dependence of the +/- ratio:** pT, eta, phi, vertex z, run, and GEM current.
- **Seed type:** TPC+Si, TPC seed only, Si seed only. For TPC+Si tracks, the charge is taken from the TPC seed.
- **Seed vs final track, by charge:**
  - Seed pT.
  - pT_track/pT_seed for the TPC seed and for the Si seed.
  - The change in q/pT from each seed to the final track. A charge-odd mean shift means a curvature bias.
- **Si-TPC matching:** the match dphi, split by charge.
- **Sim truth:** the +/- ratio as the physics reference.
- **Cut tracing:** the +/- ratio at every cut level.

## 4. Positive dphi > 0 peak at ~1 GeV
- **The fit:** mean dphi vs 1/pT for each charge:
  - a slope of 0.47 means the OHCal radius;
  - a constant offset means misalignment;
  - a slope that is odd in charge means a curvature bias.
- **Splits:** jet eta, jet phi, OHCal fraction, seed type, role, Si class.

## 5. Track deficit near the axis
- deta and dphi profiles by charge, kept separate.
- The radial profile around a charged-track axis (pT-weighted mean of tracks in the cone) instead of the calo axis.
- In sim, `h_tc_dR_pt` vs `h_t_dR_pt` (already booked) separate axis smearing from tracking efficiency.
- New: track efficiency vs dR to the nearest other truth charged particle. This tests two-track separation and cluster merging.

## Additional checks
### A. Isolated-track calo response
- Isolated tracks are projected to the EMCal, IHCal and OHCal radii.
- At each projected point: tower E in a 3x3 window / p, by charge, vs pT, eta, phi, and the track's position within the OHCal tower in phi.
- Also vs the track's crossing angle to the tile plane, computed from the bend direction, R, and the -11.23 deg tilt. This tests the tilt idea directly. The tilt is in the sim geometry, so sim is the control.
### B. Jets dominated by one particle
- For each jet, take the track whose projected OHCal hit is closest to the lead tower.
- Record that track's charge and pT, and the lead-tower E / p.
- Recompute the track yields with these jets removed.
### C. Axis offset vs jet charge
- Calo axis - charged axis (dphi) vs the jet's net track charge, data vs sim.
### D. Charged-only jets
- Anti-kT R = 0.4 on tracks, using crossing-0 and all-cuts tracks.
- Spectrum per event, data vs sim, independent of the calorimeter.

## Why is the positive excess stronger in data than in sim? (added 2026-11-20)
### E. Raw jet energy axis (tests the JES / calibration difference)
- Data jets get the JES correction; sim reco jets use a factor of 1.
- Add raw (uncalibrated) jet E as an axis to the key per-jet histograms:
  - the Si-class fraction;
  - the +/- ratio in the cone;
  - the dphi peak by charge;
  - OHCal fraction.
- Compare data and sim at the same raw jet E, and at the same raw E and OHCal fraction.
- If the data/sim gap in the positive excess closes, the stronger excess comes from how the jets are calibrated and selected, not from the detector.
### F. TPC dE/dx of tracks in the dphi peak (tests a proton excess over PYTHIA)
Recipe, tested 2026-11-20 on data 79510 segment 0 (300 events) and sim jet12 (100 events). Test code is in the scratchpad: dedx/DedxTest.C, run.C, simDedx.C.
- **Link from track to TPC seed:** `TpcTrackSeedContainer->get(track->get_tpc_seed_id())`. This matches the track's charge 100% of the time and the TPC seed pT / track pT ratio averages 1.03.
  - Don't use `track->get_tpc_seed()`: it is null in the data DSTs.
  - Don't use the track id as an index into SvtxTrackSeedContainer: that gives the wrong seed (charge agreement 52%).
  - Tracks have only one state, so there are no cluster keys on the track itself.
- **Clusters:**
  - Data: node `TRKR_CLUSTER_SEED`, which is in DST_TRKR_TRACKS. All seed clusters were found.
    - Fun4All_trackCaloQA_data.C currently turns this node off (`BranchSelect("DST#TRKR#TRKR_CLUSTER_SEED", 0)`), so v12 must turn it back on. Check how much this slows the jobs.
  - Sim: the in-job `TRKR_CLUSTER`. The tracks' seed ids are set there as well.
- **Geometry:** the `TPCGEOMCONTAINER` node (PHG4TpcGeomContainer) provides each layer's radius and thickness. It is present in both data and sim; no ACTS is needed.
- **Formula,** as in TpcSeedsQA::calc_dedx:
  - per cluster, ADC / thickness x cos(r / 2R) x cos(atan(slope));
  - over the TPC clusters, the mean of the lowest 70%;
  - require at least 20 TPC clusters (about 35 on average).
- **Normalization:** the ADC scale differs between data and sim (minimum-ionizing peak about 220 in data, 260 in sim). Divide by the pion peak at p = 0.4-0.6 GeV and plot dE/dx / MIP. In data, normalize per run, because the gain varies.
- **Separation:** the proton band is clear in data for positive tracks up to p of about 0.9-1.0 GeV. Data bands are wider than sim. At 1-1.5 GeV, where the dphi excess is, protons merge with pions, so only a statistical band fit is possible there.
- **Histograms (dE/dx/MIP vs p, by charge):**
  - all-cuts tracks event-wide, and in the cone;
  - in the +0.47/pT peak window vs outside it;
  - by Si class;
  - by DCA_xy bin, to look for secondary protons knocked out of material, which would be positive only.
- **First hint (all tracks, no cuts):**
  - data has +/- = 1.26 (16820/13319);
  - sim has 1.01 (875/865);
  - data has a strong proton band for positive tracks and a weak antiproton band for negative ones.
  - Material or beam-gas secondaries (protons) are a candidate for the general positive excess (issue 3). The DCA split above tests this.
### G. Light model (tests the sim tile response; only after E controls the calibration)
- The isolated-track response from check A, compared data vs sim at the same crossing angle and pT, looking at the shape of the tail, not just the mean.
- Bins: crossing angle 0-3 deg, 3-8 deg, >8 deg, and the other-charge control.
- Also split by the impact point's position within the OHCal tower in phi.

## H. Provenance: MetaDataTree (added 2026-11-20, from D. Lis's tutorial of 2026-11-19)
Available in the "new" release: `metadata/MetaDataTree.h`, `libmetadata.so`, and the command-line tools `check_provenance`, `extract-cdb-info` and `cdb-frozen-tag-check`. Tested 2026-11-20 with the scratchpad test module on data 79510 segment 0:
- one entry per job;
- tree version 4, tag newcdbtag, timestamp 79510;
- 22 payloads listed, and the input DST listed;
- merging two copies with `TTree::MergeTrees` gives 2 entries, and `check_provenance` reports OK.

Changes for v12:
- **Writing the tree:** call `MetaDataTree::Make()` in `trackCaloQA::End()`, after the histograms are written:
  ```
  outfile->cd(); if (TTree *prov = MetaDataTree::Make()) prov->Write();
  ```
  - Include `<metadata/MetaDataTree.h>` and add `-lmetadata` to the library's link flags in src/Makefile.am.
  - Do NOT register MetaDataTreeWriter with the same file name: trackCaloQA opens its output with `new TFile`, and the tutorial and header warn that two TFiles writing one file corrupt it. MetaDataTreeWriter is only for modules that write through PHTFileServer.
  - The tree records every payload the job used, including the local TimingCut payload loaded with `ReadCalibrationsFromFile`, plus every input file with its run and segment. Data and sim both get it; the sim payloads use timestamp 29.
- **Merging:** mergeTrackCaloQA.C currently keeps only TH1-derived objects, so it would silently drop the tree. Extend it to gather each input's `provenance` tree and write `TTree::MergeTrees` of them to the merged file. That gives one entry per job.
- **After merging:** run `check_provenance merged/*.root` and save the output next to the merge logs. It catches jobs that picked up different payloads for the same run, which can happen with newcdbtag while calibrations are being uploaded.
  - `cdb-frozen-tag-check` only applies with a frozen tag; we use newcdbtag.
  - Decided 2026-11-20: v12 keeps newcdbtag, so it stays comparable with v4-v11. calo001 is not used.
- **Side finding:** the track DSTs carry a `TPC_DEDX_FITPARAM` payload, the production dE/dx calibration. Check whether it gives the expected pion/kaon/proton bands for check F.

## I. Vertex selection and DCA cuts (user request 2026-11-20)
- **No vertex merging.** Each crossing-0 SvtxVertex is used on its own; `setVertexMergeDz` and the merging loop are removed.
- **Vertex choice:** the crossing-0 vertex closest in z to the MBD vertex, required within 6 cm, as now.
  - The second-closest crossing-0 vertex is the sub-lead reference.
- **Track membership:** a track belongs to a vertex only if the vertex lists it (`SvtxVertex::begin_tracks()`). This replaces the current |DCA_z| < 2 cm proximity association.
  - `get_vertex_id()` is always 0 in ana581.
  - The kAssocDca / kAssocId options go.
- **DCA cuts:** |DCA_xy| < 0.5 cm and |DCA_z| < 0.2 cm to the chosen vertex (currently 2 cm and 1 cm).
- **Diagnostics to keep:**
  - tracks passing every cut by DCA but missing from the vertex list (count, nMvtx, nIntt);
  - the dz between the chosen vertex and the nearest other crossing-0 vertex, so that split collisions stay visible;
  - DCA_xy and DCA_z distributions with a range wide enough to show the old cuts.
- **Events where the MBD-closest vertex is not the busiest (user request 2026-11-20):** these are events whose MBD-closest crossing-0 vertex is not the one with the most tracks in its list.
  - **Reduced set (revised 2026-11-20, replacing the two full copies).** In these events only, a small set of `h_xVtx_*` histograms is filled for both choices.
    - Each histogram gets a last axis: 0 = nominal (MBD-closest), 1 = busiest. Both choices are filled on the same events.
    - Tracks count only at the all-cuts level, with each vertex's own track list and the same DCA cuts.
    - Histograms (jet pT bins as in section 1; Si class with/without where marked):
      1. `h_xVtx_nCone`: tracks with pT > 0.5 in the jet cone and in the perpendicular cone, vs jet pT, by Si class.
      2. `h_xVtx_chFrac`: charged pT sum / jet pT, vs jet pT, by Si class.
      3. `h_xVtx_dEtaDPhi`: deta vs dphi of tracks with pT > 0.5 to the jet axis. Shows whether the vertex's tracks follow the jet, i.e. whether that vertex is the jet's collision.
      4. `h_xVtx_dPhi_pt[charge]`: dphi vs track pT for |deta| < R, by charge. Shows the positive-track dphi > 0 peak.
      5. `h_xVtx_dR_pt`: radial profile vs track pT.
      6. `h_xVtx_trkPt[charge]`: event-wide track pT spectrum by charge.
      7. `h_xVtx_dca`: DCA_xy vs DCA_z to the reference vertex, before the DCA cut.
    - Everything else (seed matching, tower QA, dE/dx, the h_ns_* QA) is filled with the nominal vertex only.
  - **Diagnostics for those events:**
    - |z_closest - z_MBD| vs |z_busiest - z_MBD|;
    - number of listed tracks in the closest vertex vs in the busiest;
    - z_busiest - z_closest;
    - all the above also filled for events where the two are the same vertex, as a reference.
  - **How often:** in v10 data (merged vertices) this was 3.8% of events; another 9.1% had two or more vertices with the closest also the busiest, and 87.1% had one vertex. Sim has no pile-up and 0%, so this is a data-only comparison.
- **Expected effect (measured 2026-11-20):**
  - v10 merged, all-cuts tracks: |DCA_xy| < 0.5 keeps 99.4% in data and 99.1% in sim at pT 0.2-0.5 GeV, and essentially 100% above 1 GeV. |DCA_z| < 0.2 keeps 97.6% in data and 98.7% in sim, flat in eta. The data DCA_z RMS is 0.087 cm against 0.062 cm in sim.
  - Merging only changed the vertex count in 1.5% of data events and 0.1-0.2% of sim events. 12% of data events have two or more separate crossing-0 vertices (pile-up); sim has essentially none.
  - Vertex lists (data, 79510 segment 0, 500 events) are valid: every listed track exists in the track map, and no track is in two vertices. Of the tracks that pass all the v12 cuts by DCA to the chosen vertex, 98.0% are in its list. The other 2% are mostly tracks with only 2 MVTX clusters (70% of them), which the vertex finder appears not to use.

## J. Jet timing calibration: the dijet-selected fit_final payload (user request 2026-11-20)
- **Payload:** v12 data uses `jetTimingCalib/macros/fit_final/OHCAL_JET_TIME_FracCorr_Fit_Run25_pp.root` (md5 02a89039387048b1c79083481ab43080).
  - It is the pol4 fit to 1.41M dijets: -0.30595 + 1.24796x - 13.4313x^2 + 21.1483x^3 - 12.3116x^4.
  - 97.7% of dijets pass both cuts, and t_corr - t_MBD is 0.14 ns.
- **What v8-v11 used:** the top-level `jetTimingCalib/macros/OHCAL_JET_TIME_FracCorr_Fit_Run25_pp.root` (md5 e2a0a0327287d40c245a373f3336df52, dated 2026-11-19 09:39).
  - That file is the stray inclusive pol5 that the jetTimingCalib notes say not to send.
  - The two curves agree to within 0.1 ns up to an OHCal fraction of 0.6 (-1.49 vs -1.42 ns), but differ by 2.7 ns at 0.9 (-5.41 vs -2.72 ns).
  - So the v8-v11 timing cut was miscalibrated for OHCal-heavy jets, exactly the population under study. Compare the v12 timing-cut rejection with v8 (5.4% of events) and look at how it changes for OHCal-heavy jets.
- **Freezing the payload:** at build time, copy the payload into the v12 job directory (for example `full_v12/OHCAL_JET_TIME_FracCorr_Fit_Run25_pp_fitfinal_pol4.root`). Check the md5 above, and point the job script's last argument at that copy, so a later refit can't change v12.
  - The local-CDB loading in Fun4All_trackCaloQA_data.C (dump, append, ReadCalibrationsFromFile) stays as it is.
  - The MetaDataTree (section H) will record the payload path in every job.

## Notes
- **Binning:** keep it coarse. The number of histograms grows by about 2 x 4 x (pT bins).
- **Build:** `make install` only after v11 finishes. The jobs load the installed library.
