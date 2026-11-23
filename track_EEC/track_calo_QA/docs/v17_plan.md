# trackCaloQA v17: are the no-Si jets bad, and can the calorimeter tell? (built, run and analysed 2026-11-23)

## Where v16 left it

Data selected jets with no crossing-0 Si seed (pT > 0.5, R < 0.4): 0.21 / 0.10 / 0.08 at raw 10-15 / 15-20 / 20-30
(sim jet samples 0.03 / 0.02 / 0.01). Their TPC-seed excess over the perp cone is at the vertex (0.87 per jet at raw
10-15, sim no-Si 0.13). About 0.5 per jet of that excess is TPC seeds paired with a crossing-0 Si candidate, which the
jet test still does not count; sim no-Si jets have 0.02. Pile-up, beam-gas and a second collision are excluded.
Sim no-Si jets are neutral (70% have no charged primary > 0.5 GeV).

Two open questions:

- **A. Si side:** why the Si partner fails the jet test.
- **B. Calo side (user, 2026-11-23):**
  - Are these jets bad, meaning fake or mis-measured calo energy rather than real jets that lost their Si seed?
  - Does the jet spectrum still agree with sim once they are removed?
  - Can calo-only quantities flag them?

## Calo-side checks already done (do not repeat as histograms; they go into the tree below)

| check | version | result for no-Si vs Si (data) |
|---|---|---|
| jet time | v8 | same |
| OHCal fraction | v8, v10 | 0.61 vs 0.50 (sim 0.37); OHCal frac < 0.6 takes no-Si 0.21 -> 0.14 at 20% sim loss |
| lead tower in OHCal; lead > 50% of E | v10 | 78% vs 61% (sim 36%); 31% vs 16% (sim 6%) |
| hot towers, chi2, MBD charge, run | v10 | normal / same / flat |
| shape (eta/phi RMS), halo strip, time gradient | v11 | same; halo <= 1% |
| OHCal single-tower cut (lead / 3x3 >= 0.95) | v15 | removes 16-30% of no-Si |
| eta-phi map | v9 | uniform |

Every check so far was one variable at a time. Conclusion from v10: "no single cut keeps 95% of Si jets and removes more than
~10% of no-Si". Nobody has tried a combination of variables, measured the jet energy against its charged content, or checked
the triggering patch or the EMCal clusters.

## v17 additions

### A. Si partner of the paired TPC seeds (as agreed)

For each in-cone TPC seed (pT > 0.5, |z0 - zvtx| < 10) whose pair crossing is 0, in no-Si and Si jets, data and sim:

- the Si partner's own crossing (0 / non-zero / unassigned);
- its INTT and MVTX cluster counts;
- Si-only pT / TPC pT, and Si-only pT / matched-track pT;
- Si eta - TPC eta, Si phi - TPC phi;
- the Si partner's own dR to the jet axis;
- which jet-test condition it fails (crossing, pT, cone; more than one allowed).

Alternative jet Si definitions, the fraction of jets failing each, data vs sim:

- (d1) current: Si seed with own crossing 0, pT > 0.5, in the cone;
- (d2) a TPC seed paired at crossing 0 in the cone (TPC pT > 0.5, TPC direction);
- (d3) an SvtxTrack with crossing 0 and >= 1 MVTX cluster in the cone (track pT, any vertex);
- (d4) d1 with no Si pT cut.

If d2 or d3 bring data close to sim, the jet is real and the problem is the Si-seed level. That would answer A and partly B.

### B1. Is the jet energy consistent with its charged content? (the key "bad jet" test)

A fake or upward-fluctuated calo jet carries too little charged pT for its calo energy. A real jet that only lost its Si seed
does not. Per selected jet, use TPC seeds at the vertex (|z0 - zvtx| < 10, pT > 0.5) because they do not depend on Si:

- charged fraction f_ch = (sum pT in the cone - sum pT in the perp cone) / raw jet pT. v16 had no perp sum and no z0 window,
  so its 0.40 vs 0.69 is background-contaminated.
- f_ch vs raw pT, by Si class (d1 and d2), data vs sim. Sim gives the expected distribution for real jets, including its
  low-f_ch tail of neutral jets.
- Also the leading-seed pT and the charged-axis offset from the calo axis.

How to read it:

- f_ch of no-Si jets close to data Si jets and sim at the same raw pT: they are real jets.
- f_ch strongly shifted down: the calo energy is too high. The excess would be OHCal-heavy, which v10 already hints at.

### B2. Dijet balance and recoil

- For events with a back-to-back partner (|dphi| > 2.7, partner raw > 5): x_J and pT balance, with the no-Si jet as one
  side, compared with Si-Si pairs and sim.
- Calo energy that is too high would show up as an x_J shift. Only ~2.4% of no-Si jets have a partner (~260 jets), so this
  is a cross-check.
- Also the event-level recoil: vector sum of the vertex TPC seeds pT against the jet. Real jets are balanced by the charged
  recoil about as in sim; fake energy is not.

### B3. Trigger

- Does the no-Si jet overlap the Jet10 trigger patch that fired?
- Its patch sum vs raw jet pT, data vs sim (emulated). Trigger primitives in the DST are to be checked; the fallback is the
  GL1 scaled/live bits only.
- If no-Si jets are mostly jets above a patch that fired on a single OHCal tower, that is a calo-side handle.

### B4. More calo quantities (new, not in earlier versions)

- **EMCal clusters in the cone** (CLUSTERINFO_CEMC, if in the calo DST; check in the test):
  - number of clusters, leading cluster E;
  - leading cluster shower-shape / photon probability;
  - fraction of the jet's EMCal E in the leading cluster.
  - Purpose: photon-dominated (pi0) jets vs hadronic, and a data/sim neutral-content check (H3 in data).
- **Longitudinal continuity:**
  - per jet, energy in OHCal towers with nothing in the IHCal and EMCal towers in front of them (within dR 0.1);
  - IHCal/OHCal ratio of the lead column.
  - Hadron showers start early; a deep-only deposit is a neutral hadron, a late-starting shower or noise.
- **Tower time spread inside the jet:**
  - energy-weighted time RMS per layer;
  - time of the lead tower minus the jet's other towers.
  - v8 only looked at the jet mean time.
- **Raw tower status bits**, from the container that has them (v15: get_isGood() is always true in the calibrated one):
  - hot, bad chi2, bad time, not instrumented, zero-suppressed, saturated / recovered;
  - the energy share of flagged towers per jet.
- **Tower multiplicity above 0.1 / 0.5 / 1 GeV per layer**, and the energy in the hottest 1 and 2 towers / jet energy.

### B5. Per-jet tree for a multivariate calo-side discriminant

A small TTree with one entry per selected jet (data ~55k jets, sim weighted), so that combinations can be studied offline
without more grid runs. Contents:

- **Jet and event:** raw pT, eta, phi, calibrated pT, run, event, bunch, rate, z_MBD, z_vtx, MBD charge N/S, event track
  count, sim weight.
- **Calo (B4 and earlier):**
  - E fractions EM/IH/OH;
  - tower counts per layer; lead tower layer/E/fraction/time/chi2/ieta/iphi; lead / 3x3; front energy;
  - eta/phi RMS; time RMS per layer; flagged-tower energy share;
  - EMCal cluster variables; trigger patch overlap and patch sum.
- **Tracking:**
  - Si class under d1-d4; n status 0/1/2 vertex TPC seeds in cone and perp; f_ch (B1);
  - all-cut track count and sum pT; leading TPC seed pT.
- **Sim truth:** matched truth jet pT, n charged primaries, neutral-hadron and photon energy fractions in the cone.

Offline (macros/v17_calo.C):

- ROC of each calo variable and of a combination (likelihood ratio or a small BDT, TMVA) for separating data no-Si jets from
  data Si jets.
- Constraint: the cut must keep >= 95% of sim jets (all classes) and of data Si jets.
- Checks: whether the selected no-Si jets look like a separate population, and whether the same cut applied to sim keeps the
  data/sim agreement.

### B6. Does the spectrum still look right without them?

Raw (and calibrated) jet pT spectra per selected event, data vs sim (jet samples + MB), with:

1. all jets;
2. jets failing d1 removed, in data AND sim;
3. jets failing d2 (or d3) removed;
4. jets removed by the best calo-side cut from B5.

For each: the data/sim shape, normalised at raw 15-30, and how it changes at raw 10-15 vs v15 (0.97 +- 0.13 at 10.5 with MB).

- If removing them flattens data/sim and the cut in sim removes little, they behave as a bad population.
- If data/sim gets worse, they were filling a real part of the spectrum.
- Also the per-jet track deficit (all-cut tracks data/sim vs raw pT) under 2-4, to see what each choice does to the
  original problem.

**Truth reference (user, 2026-11-23).** Every B6 spectrum is also compared with the PYTHIA truth jet spectrum, so we can see
whether a selection reproduces the truth shape after calibration.

- **Truth spectrum:**
  - all truth jets (R 0.4, same |eta| acceptance as the reco jets), sim jet samples + MB stitched as for reco, weighted;
  - in every sim event before any reco selection, and also in the selected events, to separate event-selection effects from
    jet-selection effects;
  - plus, for each selection 1-4, the truth spectrum of the truth jets matched (dR < 0.3) to the surviving reco jets. This
    shows which truth jets a cut removes; a good cut takes out a flat fraction or almost nothing in sim.
- **Two versions of every comparison, data and sim on the same page:**
  - **Raw:** raw reco pT, data and sim, with the truth spectrum overlaid. The raw response is ~0.76, so raw and truth do not
    line up. This version shows the sim raw/truth ratio and whether data follows the same shape.
  - **Corrected:** the data JES payload applied to data AND to sim. The sim node AntiKt_Tower_r04_calibData (v13+) already
    holds sim jets with the data calibration, and the same jet selections are applied there. Corrected data and corrected sim
    are compared with truth.
- **Ratios:**
  - corrected sim / truth: the closure, i.e. what a perfect detector + selection would give, including resolution migration on
    a steep spectrum and the selection's truth-level effect;
  - corrected data / truth;
  - corrected data / corrected sim.
  - A selection passes if corrected data / truth follows corrected sim / truth within errors at raw >= 10 (calibrated ~13+). It
    fails if it bends the shape where the no-Si jets live (raw 10-15).
- **Normalisation:** data has no absolute luminosity here, so all spectra are shapes, normalised to the integral at corrected
  pT 20-35 GeV (also tried at 15-25 to check stability), per selected event.
- **Trigger turn-on:** data is Jet10-triggered and sim is not. The corrected-data/truth comparison below the plateau is
  limited by the turn-on, which v7 found not to be the deficit. For a plateau-only comparison, mark where the v7 emulated
  turn-on in sim reaches 95%.
- **Inputs:**
  - new histograms h17_truthSpec (truth pT x event-selection stage x sample);
  - h17_recoSpec (raw pT and corrected pT x selection 1-4 x Si class);
  - h17_matchSpec (matched truth pT x selection x survives);
  - the tree also stores the corrected pT and the matched truth pT, so B6 can be redone offline for any new cut from B5.

## Samples and cost

- Same data (3632 jobs, one instance) and sim (6 x 1000 jet, 200 MB) as v16. The pile-up sample is not needed again.
- Cost: the tree is ~55k data entries x ~80 floats (~20 MB merged); histograms as v16. The EMCal cluster and trigger-primitive
  nodes need a DST check first. Expect v16 CPU and memory.
- Plot: macros/plotV17.C (A, B1, B2, B3, B4 histograms) and macros/v17_calo.C (tree: ROC, multivariate, B6 spectra; B6 can
  run on the tree alone).

## Decision points

- d3 definition: SvtxTrack crossing 0 with >= 1 MVTX, or the full all-cuts list minus DCA?
- B5 classifier: a likelihood ratio of a few variables (transparent), or a BDT (stronger, harder to defend)?
- Whether to keep the B6 "best calo cut" as an analysis cut or only as a diagnostic.

## What each outcome would mean

- f_ch normal and d2/d3 close to sim: the jets are real; fix the jet Si class (A); no calo cut needed.
- f_ch low and a calo discriminant works: a bad-calo population; adopt the calo cut and check the spectrum (B6).
- f_ch low and no calo discriminant: a mis-measured-energy population the calorimeter can't isolate. The Si/TPC requirement
  (d2) would then be the practical rejection, with its efficiency taken from sim.

## Implementation (2026-11-23)

- **Source:** `src/trackCaloQA.{h,cc}`; the source before v17 is in `src_backup_20261123_preV17`.
  - `bookV17` books the h17_* histograms (names and axes in the header) and the `jet17` tree.
  - A v17 block sits after the v16 block in the v12 per-jet section.
  - Hooks:
    - the first crossing-0 Si partner of each TPC seed (own crossing, INTT/MVTX clusters, pT, eta, phi), saved in the seed loop;
    - the visible truth particles' type (charged, photon or neutral hadron);
    - the event-max trigger patch;
    - the truth spectrum in every event passing the sample cuts.
- **Decision-point defaults (as proposed; nobody objected):**
  - d3 is a crossing-0 SvtxTrack with >= 1 MVTX cluster and pT > 0.5.
  - The classifier is built offline from the tree, so likelihood or BDT can be chosen later.
  - The calo cut stays a diagnostic.
- **B3:** uses the existing offline 8x8 patch emulation, the same in data and sim. Trigger primitives are not in DST_JETCALO.
- **B4 clusters:**
  - Data: CLUSTERINFO_CEMC from Calo_Calib.C.
  - Sim: the production CLUSTERINFO_CEMC. The sim macro used to switch that branch off with BranchSelect; it is now read (+16 MB RSS).
- **Status bits:** from TOWERINFO_CALIB_* (CaloTowerStatus). Each bit is stored as the jet energy share of towers with that bit set.
- **Merging:** `mergeTrackCaloQA.C` now also chains the `jet17` tree. The entry weight `w` is the cross section; divide offline by
  the sample's processed events (h_sampleNorm bin 1).

## Tests (2026-11-23, scratchpad v17test)

| test | events | wall time | RSS | notes |
|---|---|---|---|---|
| data 79510 seg 20400 | 500 | 1:57 | 3.13 GB | all h17_* filled, 10 tree entries; d1-d4 patterns 15, 14 and 6 seen |
| jet10 seg 0 | 300 | 4:32 | 4.08 GB | truth spectrum, matched spectrum, truth content and clusters filled |

- The Si-partner failure codes fill in both data and sim. In sim many Si partners already have own crossing != 0, so the
  data/sim comparison of h17_spFail is the measurement.
- Merge test: jet17 is chained correctly.

## Submitted 2026-11-23

- Data cluster 648880 (3632 jobs, ana581 + JETCALO, one instance). The first submission (648878/648879) was held at start because the sed-made scripts were not executable; removed, chmod +x, resubmitted.
- Sim cluster 648881: 6200 jobs = 6 x 1000 jet10-50 plus 200 MB, no pile-up (`runlist_trackCaloQA_sim_v17.list`).
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v17/`.
- Merge with `./hadd_trackCaloQA.sh /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v17`.
- Still to write: `plotV17.C` (histograms) and `v17_calo.C` (tree: ROC / classifier / B6 spectra vs truth).

## v17 results (2026-11-23)

Merged: `trackCaloQA_v17/merged/`; all provenance OK. The data merge was split into 8 parallel chunks
(`trackCaloQA_v17/dataChunks/`): one serial merge of 3632 files was read-latency bound (~6 h); 8 parallel chunks took 15 min.
Plots: `v17_plots.pdf` (`plotV17.C`, 13 pages) and `v17_calo_v2.pdf` (`v17_calo.C`, 19 pages). `v17_calo.pdf` is a first pass,
superseded: it included the MB sample in the spectra and had no tie handling in the AUC.

**Sim MB caveat.** Events with a leading truth jet < 10 GeV (MB sample only) give ~50% of the sim weight at raw 10-15, from
7 selected jets (±40%). All sim curves below use the jet samples only, so sim at raw 10-15 is incomplete. A jet5-type sample
(leading truth 5-10) with real statistics is needed for any raw 10-15 data/sim statement.

### A. The Si side: two populations inside "no-d1"

| raw 10-15 (sim jet samples) | data | sim |
|---|---|---|
| lacks d1 | 0.212 | 0.031 |
| lacks d2 | 0.171 | 0.075 |
| lacks d3 / d4 | 0.214 / 0.113 | 0.085 / 0.020 |
| lacks d1, has d2 ("Si-partner jets") | 0.093 | 0.003 |
| lacks d1 and d2 ("no-charged jets") | 0.119 | 0.028 |

(15-20: lacks d1 0.098 vs 0.021; d1&d2 0.037 vs 0.019.)

- **Si partner of in-cone vertex TPC seeds paired at crossing 0** (raw 10-30), own crossing 0 / non-zero / unset:
  - data no-d1 jets: 0.11 / 0.37 / 0.52;
  - data d1 jets: 0.70 / 0.16 / 0.14;
  - sim no-d1 jets: 0.54 / 0.002 / 0.46;
  - sim d1 jets: 0.97 / 0.000 / 0.03.
- "unset" = Si seeds with 0 INTT clusters (MVTX-only), the same in data and sim. **"Non-zero own crossing" exists only in
  data**: 76% of INTT-bearing partners in data no-d1 jets and 18% in data d1 jets, vs ~0 in sim. In data the INTT-based Si-seed
  crossing is often non-zero although the pairing puts the track at crossing 0.
- The failure mix (raw 10-15, data no-d1): own crossing only 0.38, crossing + pT ≤ 0.5 0.42, pT only 0.08, direction only 0.03.
  The direction (Si momentum resolution) is a minor cause.
- Si-only pT / TPC pT: data no-d1 has a spike at ~0 (38% of partners, sim no-d1 7%).
- So the d1 definition loses real jets in data because of the INTT crossing assignment (and Si-only pT ~0). That is the
  ~0.09 "Si-partner jets", a reconstruction effect not in sim.

### B1. Charged content (vertex TPC seeds, cone - perp)

| f_ch mean (frac < 0.1) | raw 10-15 | 15-20 | 20-30 |
|---|---|---|---|
| data no-d1 | 0.22 (0.49) | 0.35 (0.31) | 0.46 (0.17) |
| data d1 | 0.53 (0.11) | 0.63 (0.06) | 0.61 (0.04) |
| sim no-d1 | 0.21 (0.57) | 0.21 (0.57) | 0.20 (0.57) |
| sim d1 | 0.67 (0.06) | 0.63 (0.06) | 0.61 (0.07) |
| data no-d2 | 0.08 (0.77) | 0.15 (0.67) | 0.13 (0.57) |
| sim no-d2 | 0.13 (0.70) | 0.12 (0.73) | 0.10 (0.76) |

- The data "no-charged" jets (lacking d1 and d2) have f_ch ~0, like sim neutral jets. Sim no-d1 jets: truth charged
  fraction 0.14, neutral hadrons 0.86 of the visible pT (sim d1: 0.42).
- Data no-d1 jets have less charged recoil (0.23 vs 0.41 for d1; sim no-d1 0.53) and less often a dijet partner (17% vs 35%;
  sim no-d1 40%). Partnered no-d1 x_J is normal (0.75 vs 0.80).
- So the excess "no-charged" jets (data 0.12 vs sim 0.03 at raw 10-15) are calo energy with no charged particles and little
  recoil: upward-fluctuated or fake calo jets, or neutral-hadron jets in excess of PYTHIA. The MB caveat matters here:
  the missing sim component is exactly the low-truth, upward-fluctuated jets.

### B3, B4. Calorimeter

- Trigger: own patch / event max ≥ 0.99 for 97% of data no-d1 and 93% of d1 jets. The jet is the trigger jet either way.
  The emulated trigger in sim lowers sim no-d1 at raw 10-12 (0.033 -> 0.023), so trigger selection does not create the
  excess. The data no-d1 fraction is 0.21 whether or not the jet's own patch is above threshold.
- Data no-d1 vs d1 (raw 10-15):
  - hottest tower / E: 0.42 vs 0.34 (sim 0.32 / 0.28);
  - deep-only OHCal E / E: 0.14 vs 0.08 (sim 0.06 / 0.05);
  - EMCal clusters: 1.8 vs 2.6 (sim 3.0 / 3.3);
  - IHCal fraction ~0 more often.
- Time RMS, t_lead - <t>, flagged towers and cluster prob are the same. The no-d1 differences fade at raw 15-30.

### B5. Calo-only identification: weak

- Best single variable (raw 10-15): IHCal fraction > 0.004 (i.e. any IHCal energy).
  - It rejects 18% of no-d1 (26% of no-charged) at 95% d1 efficiency; sim keeps 98.8%.
  - Next best: top-2 towers / E, OHCal fraction, deep-only E, all 13-17%.
- 19-variable likelihood ratio (d1 vs no-charged, trained on even events, tested on odd), at 95% d1 efficiency:

  | raw bin | AUC | no-charged rejected | all no-d1 rejected | sim jets kept |
  |---|---|---|---|---|
  | 10-15 | 0.74 | 19% | 15% | 99.8% |
  | ≥ 15 | 0.64 | 15% | 10% | 94.5% |

- There is no clean calorimeter signature. The no-charged jets overlap the normal calorimeter phase space: an OHCal-heavier,
  single-tower-heavier tail, not a separate population.

### B6. Spectra vs truth (sim jet samples, normalised at calibrated 20-35)

- **Closure and trigger:**
  - Calibrated sim / truth = 1.00 ± 0.02 at 20-35 and rises to 1.1-1.3 above 40 (resolution on the steep spectrum).
  - Calibrated data / truth follows it: 1.03, 0.94, 0.96, 1.07 at 20-35.
  - Emulated trigger in sim (event-max patch ≥ 10.05 = data 1st percentile): 95% efficient only from calibrated 20 GeV.
    Below that, data is turn-on limited.
- **Calibrated data / sim, by selection:**

  | cal. pT | all | d1 | d2 | d3 | d1 or d2 | calo LR |
  |---|---|---|---|---|---|---|
  | 14-16 | 1.44 | 1.24 | 1.28 | 1.25 | 1.31 | 1.32 |
  | 16-18 | 1.43 | 1.28 | 1.31 | 1.29 | 1.34 | 1.34 |
  | 20-23 | 1.02 | 1.01 | 1.01 | 1.01 | 1.01 | 1.01 |

  - Above 20 every selection gives data / sim ≈ 1 within errors. The no-Si jets are a ~7-9% flat fraction there (data, vs
    1.5-2% sim), so removing them changes the normalisation, not the shape.
  - Below 20 the excess of data over (incomplete, untriggered) sim is only partly removed by any selection.
- **Matched-truth survival** (sim):
  - d1: 95-99.7% (flat above 14);
  - d2 / d3: 90-97%;
  - calo LR: 99.5% at 10-14 falling to 97% above 20.
- **All-cut tracks per jet, data / sim** (raw 10 / 12 / 14 / 16):
  - all jets: 0.67 / 0.83 / 0.91 / 0.95;
  - d1 required: 0.82 / 0.94 / 0.98 / 1.03;
  - d1 or d2: 0.76 / 0.88 / 0.93 / 0.97.
  - Removing the no-d1 jets removes most of the original 12-18 GeV track deficit (partly by construction, since d1 is a
    track requirement).

### Conclusions

1. About 45% of the data no-d1 jets at raw 10-15 (all of the excess at ≥ 15) are real jets with charged particles at the
   vertex. They fail d1 because in data the INTT-based crossing of their Si seeds is non-zero, and the Si-only pT is often
   ~0. This is a data-only Si-seed crossing / pT issue. Fix the jet Si class, e.g. d2 or "d1 or d2", rather than cut on the
   calorimeter.
2. The rest (data 0.12 vs sim 0.03 of raw 10-15 jets) have no charged content and little recoil: bad or upward-fluctuated
   calo jets, concentrated at raw 10-15. The calorimeter only partly flags them (likelihood ratio 19% at 95%). The sim
   comparison at raw 10-15 is limited by the missing low-truth (MB) component.
3. Above the trigger plateau (calibrated ≥ 20) the jet spectrum matches truth closure with or without these jets.

### Next

- A jet5 (leading truth 5-10) sim sample with real statistics: it settles the raw 10-15 data/sim spectrum, the sim no-charged
  fraction, and whether upward-fluctuated low-truth jets look like the data no-charged jets.
- INTT crossing in data: check the Si-seed crossing of crossing-0 tracks vs run / INTT timing. The 16% non-zero own crossing
  in data d1 jets says this is general, not specific to these jets.
- Trigger scale: data own patch at raw 10-15 is 12.1 vs sim (x 0.73) 9.1; the 0.73 patch scale from v7 was derived with
  uncalibrated sim and should be redone.
