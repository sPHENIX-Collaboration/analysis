# trackCaloQA v18: where do the Si-partner jets lose their tracks, and more low-truth sim (built and submitted 2026-11-23)

## Where v17 left it

The data jets lacking a crossing-0 Si seed (d1) are two populations (raw 10-15, data vs sim jet samples):

- **Si-partner jets** (lack d1, have d2), 0.093 vs 0.003:
  - They have charged particles at the vertex: vertex TPC seeds paired with a Si seed at crossing 0.
  - Their Si partners' own crossing is non-zero in data only: 37% of the partners, against 0.2% in sim.
  - 52% of the partners have no INTT cluster (MVTX-only). In d1 jets: data 14%, sim 3%.
- **No-charged jets** (lack d1 and d2), 0.12 vs 0.03: f_ch ~0, little recoil. The calorimeter flags only ~20% of them.

All-cut tracks per jet, data / sim, at calibrated 14-16 / 18-20 / 20-23 GeV:

| selection | 14-16 | 18-20 | 20-23 |
|---|---|---|---|
| all jets | 0.67 | 0.84 | 0.90 |
| d1 | 0.82 | 0.95 | 0.98 |
| d1 or d2 | 0.75 | 0.88 | 0.92 |

Requiring d1 agrees better only because it drops the jets whose tracks are lost. The data-only jet efficiency (0.88 vs 0.98 at
raw 14-16) then moves into the jet selection. The question for v18 is which track cut removes the Si-partner jets' tracks, and
whether that loss can be measured as a data/sim track efficiency instead of being cut around.

**Hypothesis to test (not checked):**
- The tracks of these jets pass the crossing-0 level, because the track crossing is the pairing's.
- They then fail n_INTT >= 1 (cut order: crossing 0 -> lead vertex -> DCA -> n_INTT >= 1 -> n_MVTX >= 2 -> n_TPC -> quality),
  because their Si seed has no INTT cluster.
- If the INTT losses are localised in eta-phi (dead or inefficient ladders in data, not in sim), that would explain a
  data-only effect.

The jet5 sample is not available (request queue, disk). The second part of v18 instead uses all of the existing Detroit MB DSTs.

## v18 additions

### A. Cut tracing split by both Si definitions

- Jet class c18 = c17 = raw pT bin (10-15, 15-20, 20-30, >= 30) * 4 + d1 + 2 d2, so the Si-partner jets (c18 % 4 = 2) and
  no-charged jets (c18 % 4 = 0) are separate.
  The existing cut-tracing histograms split by d1 only and mix the two.
- Per selected jet, tracks pT > 0.5 in the cone and in the perp cone:
  - the number at each cumulative cut level (all, crossing 0, lead vertex, DCA, n_INTT, n_MVTX, n_TPC, quality), by class;
  - **N-1 counts**: the tracks passing every cut except one, for each cut. This shows directly what relaxing one cut
    (e.g. n_INTT >= 1) does to data/sim per class;
  - for tracks passing crossing 0 but not all cuts: the first failed cut, vs track pT (0.5-1, 1-2, 2-4, > 4), by class.
- Plotted as data/sim per class at the crossing-0 and all-cuts levels, plus the cut-tracing pages (the exception to the
  "crossing-0 and all-cuts only" rule).

### B. Si seed of the in-cone tracks

For in-cone crossing-0 tracks (pT > 0.5), by class, data vs sim, split into passing / failing all cuts:

- the Si seed's n_INTT (0, 1, 2+) and n_MVTX (0-2, 3, 4+);
- its own crossing (0, non-zero, unset);
- how the pairing crossing was decided (the v12 categories: Si = TPC, Si only, TPC only, unset);
- Si-only pT / track pT.

### C. Event-level INTT and crossing rates of crossing-0 tracks (all tracks, not only in jets)

For crossing-0 tracks at the lead vertex (pT > 0.5), data vs sim:

- the fraction with n_INTT = 0, and with Si own crossing non-zero / unset:
  - vs track pT;
  - vs eta-phi (INTT map): a data-only hole would show where;
  - vs run (data; the v14 run binning).
- Data/sim of P(n_INTT >= 1 | crossing 0, lead vertex, DCA) vs pT and eta. This is the candidate efficiency correction for
  the track count, if A shows that n_INTT is the cut that matters.

### D. Per-jet tree additions (jet18 = jet17 + the following)

- Track counts at each cumulative level and the N-1 counts (cone and perp).
- n in-cone crossing-0 tracks with n_INTT = 0.
- n in-cone crossing-0 tracks whose Si seed has own crossing != 0.
- All of B6 can be redone offline with any track-level correction from C.

### E. More low-truth sim: all Detroit MB DSTs, with a jet pre-filter

- Available: 10,000 complete MB segments (truth, tracker hits, calo, MBD, jets); v17 used segments 0-1999 (2M events, 7
  selected jets). v18 runs all 0-9999 (1000 jobs x 10 segments, ~10M events, ~35 selected jets expected).
  - That cuts the low-truth uncertainty from ~±40% to ~±17%, i.e. ~±9% on sim at raw 10-15.
  - It is not a substitute for jet5, but needs no new production.
- **Cost control:** in MB jobs only, calo jet reco runs before tracking, and a new JetPtFilter aborts events with no raw
  AntiKt_Tower_r04 jet >= 9.5 GeV in |eta| < 1.1 (the selection is raw >= 10, so it is lossless for selected jets).
  - Tracking (0.64 s/event) then runs on the few passing events.
  - Normalisation uses the existing addPrefilteredEvents() path (as CaloPatchFilter in v15).
  - The v15 patch filter is not used: noise put every MB event above it.
  - Side effect: the v16 "raw jets >= 4 GeV" histograms are not valid for the filtered MB sample.
- The jet reco order change applies to MB jobs only. The jet samples keep the v17 order, so their outputs stay comparable.
- Test first: the pass rate and the jets per segment on ~20 segments, with and without the filter, checking that the selected
  jets are identical.

### G. Parton-level origin (added 2026-11-23, user: x and Q^2 of the initiating parton, fragmentation z)

Tree branches per selected jet:

- **Sim hard process:** x1, x2, the PDF scale Q (qPdf), the event scale (qEvt), the process id (proc).
- **The outgoing hard parton nearest the jet:** PDG id (pFl; 21 = gluon), pT (pPt), dR (pDR).
  - Pythia8 status 23, with HepMC2 status 3 as a fallback.
  - The first 3 events of each job print the parton status codes, as a check.
- **Leading visible truth particle in the cone:** pT (tLeadPt) and PDG id (tLeadPid). With the matched truth jet pT it gives
  the leading-hadron z and species (n, K0L, pi0 photons, charged).
- **Dijet partner, data and sim:** raw pT (partPt) and eta (partEta).
  - In data this gives x1,2 ~ (pT / sqrt(s)) (e^{±eta1} + e^{±eta2}) and Q ~ pT.
  - Only ~17% of no-d1 jets at raw 10-15 have a partner (65% at 15-30).

Questions:
- Do sim no-d1 / no-charged jets come from a particular x, Q^2, quark/gluon or high-z leading-neutral corner?
- Is that corner's rate in data (via the partner-based proxies and the leading-tower fraction) 4x what PYTHIA gives?

### F. Offline only (v17 tree, no new code)

- The trigger patch scale with calibrated sim: own patch E_T vs calibrated pT, data / sim. The v7 value 0.73 was derived with
  uncalibrated sim, and in v17 data patches at raw 10-15 are 12.1 GeV against 9.1 in scaled sim.

## Samples and cost

- Data: the same 3632 jobs (ana581 + JETCALO, one instance). Expect v17 CPU and memory (data 3.1 GB).
- Sim jet samples: 6 x 1000 jobs, as v17 (needed for A-C in sim). RSS ~4.1 GB.
- Sim MB: 1000 jobs over segments 0-9999 with the jet pre-filter. Expect much less CPU per job than v17 MB.
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/` (new, nothing overwritten). Merge the data in 8
  parallel chunks, as in v17.
- Plots: `macros/plotV18.C` (A-C) and an updated `v18_calo.C` (B6 with the larger MB and any track correction).
- No `make install` while jobs run.

## Decision points

- Pre-filter threshold 9.5 GeV raw (lossless) vs lower (keeps the v16 low-jet pages, costs more CPU). Proposed: 9.5.
- Whether to rerun all 6000 jet jobs, or 3 x 1000 (jet10, jet12, jet20), which cover the raw 10-30 region where the effect
  is. Proposed: all 6000, so the sim sum stays complete.

## What each outcome would mean

- **n_INTT >= 1 removes the Si-partner jets' tracks, and the INTT loss is data-only (localised or uniform):**
  - Use "d1 or d2" for jets.
  - Either correct the track count with the data/sim n_INTT efficiency from C, or relax the cut (n_INTT >= 0 with
    n_MVTX >= 3) after checking DCA and fake rates in sim.
- **Another cut (DCA, lead vertex) removes them:** the Si-only fit (Si pT ~0 in data) spoils the track. Check the track fit
  quality for those seeds. The correction is then that cut's data/sim efficiency.
- **The tracks are never formed** (no all-cut track despite a paired seed): the loss is at track fitting. Count tracks per
  paired seed; v19 would need the fitter's status.
- **MB:**
  - The larger sample gives the low-truth component of sim at raw 10-15 and its no-charged fraction.
  - If it brings sim no-charged up towards data (0.12), the no-charged jets are upward-fluctuated low-truth jets and need no
    special cut, only complete sim.
  - If not, they are a data-only calo population, and the likelihood-ratio cut (19% at 95%) is the best available handle.

## Implementation (2026-11-23)

- **Source:** `src/trackCaloQA.{h,cc}`; the source before v18 is in `src_backup_20261123_preV18` (also the sim macro and merge macro).
  - `bookV18()` books the h18_* histograms (axes in the header) and adds branches to the per-jet tree.
  - The tree keeps the name `jet17`, so `mergeTrackCaloQA.C` and `v17_calo.C` read it unchanged.
  - New branches: nLvl[8], nLvlP[8], nNm1[6], nNm1P[6], nI0, nSiX.
- **Per crossing-0 track:** a bit mask with each cut on its own (lead vertex, DCA to the lead vertex, n_INTT, n_MVTX,
  n_TPC, quality), plus the Si seed's own crossing and INTT / MVTX clusters and the TPC seed crossing.
  - A built-in check counts tracks where "all bits set" disagrees with the cumulative level; it is printed at End.
- **Mean counts per jet:** h18_lvlSum / h18_nm1Sum are weighted by n (and n^2 in the *Sum2 versions). Divide by the jets per
  class from h17_fch.
- **Sim macro:**
  - New last argument jetPrefilterPt; class JetPtFilter.
  - With the filter on (MB only, 9.5 GeV), the calo jet block runs before the tracking.
  - Otherwise the module order is unchanged from v17.
- **Jobs:** `full_v18/` (scripts chmod +x), sim runlist `runlist_trackCaloQA_sim_v18.list` = 6000 jet jobs + 1000 MB jobs
  (segments 0-9999).

## Tests (2026-11-23, scratchpad v18test)

| test | events | wall time | RSS | notes |
|---|---|---|---|---|
| data 79510 seg 20400 | 500 | 2:26 | 3.10 GB | all h18_* filled; bit/level mismatches 0 |
| jet10 seg 0 | 300 | 5:14 | 4.07 GB | all h18_* filled; mismatches 0 |
| MB segs 0-9, 10-19 | 10k each | 19:20 | 4.09 GB | filter rejects 10000 / 9999 of 10000; norm bin 1 = 10000 as v17 |
| MB segs 250-259, 350-359 | 10k each | ~20 min | | filter passes 2 / 1 events; the one selected jet of each is identical to v17 |

- The MB pre-filter is lossless: same event, raw and calibrated pT, Si pattern, track count and truth pT as v17.
- Most of the MB job time is now input reading, not tracking.
- First hint (data test, 31 in-cone crossing-0 tracks): the first failed cut is n_INTT for 6, the lead vertex for 7.
  One d1 jet has 3 tracks at the DCA level, all with n_INTT = 0. Too few to conclude.

## Submitted 2026-11-23

- First submission (data 648883, sim 648884) was stopped at the user's request, to add section G. Its partial outputs were
  deleted.
- Section G added and tested (scratchpad v18test2):
  - data 2:57, 3.1 GB; jet10 5:50, 4.1 GB; MB segments 250-259 19:33, 4.1 GB.
  - All exit 0, with 0 bit/level mismatches.
  - Hard partons have Pythia8 status 23 (2 per event).
  - The MB segment-250 jet is identical to v17.
- **Resubmitted:** data cluster 648885 (3632 jobs), sim cluster 648886 (7000 jobs).
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/`.
- Merge:
  - sim: `./hadd_trackCaloQA.sh /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18`;
  - data: 8 parallel chunks as in v17 (`dataChunks/`), not the serial merge.
- Still to write: `plotV18.C` (A-C, G), `v18_calo.C` (B6 with the full MB and any track correction).

## Other sim samples found (2026-11-23, file catalog + lustre)

- **Single particles (catalog type 14):** no tracking DSTs exist for any single-particle sample.
  - **Run 17:** pi+ and pi- p 0.1-10 GeV (10000 x 1000 events) and p 5-25 GeV.
    - The G4Hits are full detector: MVTX, INTT, TPC, Micromegas, calos, truth.
    - DST_CALO_CLUSTER exists for pi+ 0.1-10.
  - **Run 18:** pi+, pi-, n, p, K0? (p 1-10 GeV, 30000 files).
    - The G4Hits are calo only (CEMC, HCALIN, HCALOUT, EPD); DST_CALO_CLUSTER exists.
- **PYTHIA8 Jet3 / Jet5 / Jet8, run 28 (10000 segments each):**
  - DST_CALO_CLUSTER, DST_MBD_EPD, DST_GLOBAL, DST_TRUTH_JET.
  - G4Hits are full detector, including PHHepMCGenEventMap.
  - No DST_TRKR_HIT and no DST_TRUTH.
- Using either with tracking needs a G4Hits -> TRKR_HIT digitization step (as the MDC2 pass-3 tracking production does),
  run with the geometry of the run (17 or 28), before our poly-seeding chain. The run-17/28 geometry and calibrations differ
  from the run-29 jet samples, which has to be checked before mixing them.

## v18 results (2026-11-23)

**Outputs.**
- All jobs complete (3632 data, 7000 sim). Merged in `trackCaloQA_v18/merged/`: data in 8 parallel chunks (`dataChunks/`, script `merge_v18.sh`), about 15 min. Provenance OK for all files.
- Plots:
  - `v18_plots.pdf` / `v18_png/` (`plotV18.C`, 17 pages: A1 levels cone and perp, A2 N-1, A3 first fail, B Si seed, C rates, G parton origin). Log in `v18_plots.log`.
  - `v18_calo.pdf` / `v18_calo_png/` (`v18_calo.C` = v17_calo.C with the full MB in sim; the likelihood ratio is still trained on the jet samples only).
- Sim = jet10-50 + MB unless noted.

**MB sample.**
- 9,995,088 events processed; 20 selected jets (expected ~35).
- Each MB jet has weight 4.2e3 (sigma / N), so MB is 39% / 42% / 26% of the sim weight at calibrated 14-16 / 16-18 / 18-20.
- The MB jets have truth pT 3-10 GeV (5 with no truth jet) at raw 10-13 and calibrated 14.5-19.
- 2 of the 20 are no-charged.

### 1. The track deficit was mostly missing low-truth sim

All-cut tracks per jet, all selected jets (MB uncertainty from a Poisson bootstrap of the 20 MB jets):

| calibrated pT | data | sim jet samples only | data / sim | sim + MB | data / sim |
|---|---|---|---|---|---|
| 14-16 | 1.085 | 1.630 | 0.67 | 1.228 | **0.88 +- 0.08** |
| 16-18 | 1.214 | 1.670 | 0.73 | 1.337 | **0.91 +- 0.08** |
| 18-20 | 1.451 | 1.728 | 0.84 | 1.405 | **1.03 +- 0.14** |
| 20-23 | 1.610 | 1.796 | 0.90 | (no MB jets) | 0.90 |
| 23-30 | 1.817 | 1.878 | 0.97 | (no MB jets) | 0.97 |

- Against raw pT (`v18_calo.log`), the all-jets ratio is 0.87 / 1.05 / 0.91 / 0.95 at raw 10-12 / 12-14 / 14-16 / 16-18. In v17 (jet samples only) it was 0.67 / 0.83 / 0.91 / 0.95.
- The d1-jets ratio is now 1.05 / 1.11 / 0.98 / 1.03.
- Raw spectrum data/sim at raw 10-12 is 0.88 +- 0.09 (dominated by MB statistics).
- The low-truth jets (truth 3-10 GeV fluctuating to raw >= 10) carry few tracks, and adding them brings sim down to data.
- What remains at calibrated 14-23 is ~0.9 +- 0.08, of which ~0.97 is the INTT efficiency (point 4).

### 2. Si-partner jets (no d1 but d2) are a Si-crossing artefact, not lost tracks
- In data, 15% of all crossing-0 lead-vertex tracks (pT > 0.5) have a Si seed whose own crossing is non-zero, flat in pT and in every run (0.14-0.18). In sim it is 0.0%. The track gets crossing 0 from the TPC ("TPC only" pairing).
- d1 requires a Si seed with own crossing 0, so a jet whose in-cone Si seeds all carry a non-zero INTT crossing becomes "no d1".
- Si-partner jets keep tracks through all cuts: 0.34 per jet in data at raw 10-15, and 86% of those tracks have a Si seed with own crossing non-zero and pairing source "TPC only". Sim's few Si-partner jets have 0.08.
- The tracks are lost to the lead-vertex cut (1.34 -> 0.67 per jet) and n_INTT (0.67 -> 0.40), the same as sim Si-partner jets (1.46 -> 0.75 -> 0.28).
- N-1: relaxing n_INTT gives x1.7 (data) and x5.7 (sim) more tracks for Si-partner jets, against x1.02 for d1 jets. So the n_INTT loss is not data-only.
- **Hypothesis to test:** per-event INTT crossing offsets, i.e. all Si seeds of an event shifted together. Not checked; it needs the event-level fraction of Si seeds with non-zero crossing.
- **Consequence:** d1 is a poor jet definition in data. A crossing-0 track or pairing definition (d3, or d1 or d2) avoids the artefact.

### 3. No-charged jets (no d1, no d2) are real jets with no charged content at the vertex
- Tracks per jet, data at raw 10-15: 1.27 (all), 0.53 (crossing 0), 0.006 (lead vertex). 99% of their crossing-0 in-cone tracks fail the lead vertex.
- Cone minus perp is only +0.18 (all) and +0.20 (crossing 0): no charged jet core at any crossing. Sim no-charged jets look the same (+0.19 at crossing 0).
- Rate:

  | raw pT | data | sim + MB | sim jet samples only |
  |---|---|---|---|
  | 10-15 | 11.9% | 5.5% (MB-dominated, ~+-2.5%) | 2.8% |
  | 15-20 | 3.7% | 1.9% | 1.9% |
  | 20-30 | 2.4% | 1.2% | 1.2% |

  The data/sim gap is now about x2, down from x4.
- Dijet partner: data no-charged is 14.8% without a partner (sim 3.1%) and 4.2% with one (sim 2.3%). The excess sits in partner-less jets.
- **Sim origin (G, jet samples):**
  - The no-charged rate rises with the leading truth particle's z: 0.1% at z 0.1-0.2, 5-9% at z > 0.6.
  - By leading-particle species: 11% when it is a neutral hadron (n, K0L), 3% for photon / pi0, 0.4% for charged.
  - Flavour: gluon 3%, light quark 3%, heavy quark 5%.
  - It falls slowly with x (6% at log x -1.6, 2% at -0.2) and with Q (4% at Q < 8, 1% at Q > 20).
  - No special x or Q^2 corner: these are jets fragmenting into a leading neutral at high z.
- The calorimeter likelihood ratio (raw 10-15) has AUC 0.74 and rejects 19% at 95% d1 efficiency (unchanged from v17).

### 4. INTT
- P(n_INTT >= 1 | crossing 0, lead vertex, DCA): data 0.963, sim 0.993, flat in pT; data/sim 0.97.
- One localised hole: phi 0.1-0.35, eta < -0.4, with efficiency data/sim ~0.65.
- Per run: 79510 = 0.825 (bad run, as the high no-d1 rate in v17); 81609 = 0.935; 79564-79572 = 0.99; the others 0.96-0.98.
- **Quality cut goes the other way:** the fraction of crossing-0 lead-vertex tracks passing all cuts is 0.86 in data and 0.73-0.80 in sim. The N-1 quality gain is x1.09 in data and x1.25 in sim (d1 jets). Sim loses more tracks to the quality cut, which partly compensates the INTT loss in the ratios. Worth understanding.

### What v18 means for the analysis
- The main reason for removing the no-Si jets (the track deficit below calibrated 20 GeV) mostly disappears once the low-truth sim exists. The precision is limited by 20 MB jets (+-8% on the sim track count at 14-18).
- If a jet charge requirement is kept, use a crossing-0 track or pairing definition (d3, or d1 or d2), not d1: d1 drops 9% of data jets (Si-partner) because of the INTT crossing artefact.
- No-charged jets remain about x2 data/sim at raw 10-15 (11.9% vs 5.5% +- 2.5%), mainly partner-less. They are not a tracking effect, and the calorimeter tags only ~20% of them.
- **Possible v19:**
  1. More low-truth sim (the MB statistics now limit raw 10-15): a jet5 request or a lower-threshold MB pass.
  2. Event-level INTT crossing check for the 15% Si own crossing non-zero.
  3. Track quality cut data vs sim.
  4. Exclude run 79510.

## No-charged jets: background check (2026-11-24, `ncBkg_v1.C`, `ncBkg_v2.C`, `ncBkg_v2_topology.C`)
No-charged (NC) = siDef & 3 == 0. v1: sim shapes from jet samples only; v2: sim incl. the 20 MB jets (spiky). Outputs
`ncBkg_v{1,2}_plots.pdf`, `_png/`, `.log`.
- **Not non-collision background:** NC jet time, lead-tower time and t_lead - <t> have the same shape as good jets (double
  ratio flat from -3 to +2 samples); NC fraction flat in MBD rate (0.11-0.13 from 230 to 530) and bunch, so it scales with
  luminosity (beam-gas/halo would fall, cosmics as 1/rate); no horizontal-plane phi spike; z_MBD, MBD asymmetry, z_vtx - z_MBD,
  perp-cone UE same as good jets.
- **What sets data NC apart (raw 10-15):** dijet partner 12% (good 33%), charged recoil 0.16 (good 0.39), EMCal fraction
  0.36, OHCal fraction 0.62, OHCal lead 57%, fewer vertex tracks 9.4 (good 12.3). Sim jet-sample NC jets do NOT look like
  this (partner 39%, recoil 0.52, emF 0.59). The MB (low-truth) jets do: 19/20 have no partner, most are OHCal-heavy with
  recoil ~0, and the 2 MB NC jets have recoil -0.02 / 0.00, ohF 0.62 / 0.84. Sim + MB NC: partner 13%, recoil 0.16,
  emF 0.37, ohF 0.62.
- **Topology split (raw 10-15):**
  | | share of jets data / sim+MB | NC fraction data / sim jet / sim+MB |
  |---|---|---|
  | partner and recoil > 0.6 (balanced dijet) | 0.146 / 0.154 | 0.033 / 0.022 / 0.022 |
  | no partner and recoil < 0.2 (MB-like) | 0.353 / 0.289 | 0.211 / 0.035 / 0.136 |
  62% of data NC jets (3800 / 6091) are MB-like.
- **Rate significance:** MB is 37% of sim weight at raw 10-15; matching data needs 28% NC among MB jets; P(<= 2 of 20) = 0.056,
  so the overall 11.9% vs 5.5% gap is ~1.6 sigma given the MB statistics. In balanced dijets the gap is x1.5 (3.3% vs 2.2%,
  245 data jets), a residual not explained by low-truth jets.
- At raw 15-30 (no MB jets) data NC 3.5% vs sim 1.8%; data NC recoil 0.31 vs sim 0.52, partner 0.59 vs 0.61.
- Channelled pi+ with its track bent outside the cone (h12_spFrac): only 8% of data no-d1 jets have a + track at the OHCal
  lead tower (Si jets 14%); not the main source.

## O+O close-pair notch vs pp jet cores (2026-11-24, `coreNotch_v1.C` + `coreNotch_v1_{pu,dr,dphi}.C`)
Trigger: C.W. Robertson's O+O slides (20 Nov 2026): same-event track pairs lost at |dphi| 0.1-0.4, |deta| < 1, because
neighbouring TPC seeds are offered the same silicon seed (matching window ~|dphi| < 0.3, |deta| < 0.9); the fit with the
neighbour's Si hits fails or gives chi2/ndf >= 10. Our data = the same ana581 production; our sim = same matching code.
- **Si candidates per TPC seed (pT > 0.5, distinct Si seeds):** data mean 3.74, 42% have >= 4; sim jet samples 1.16-1.47
  (>= 4: 3-8%); MB no pile-up 0.96; MB 200 kHz pile-up (v16) 0.90. TPC-crossing-0 pairs whose Si seed has crossing 0:
  data 13% (unset 48%, other 39%), sim 93-96%, 200 kHz pile-up sim 63%. So the data matching sees ~4x more candidates,
  mostly not from crossing 0, and the available pile-up sim does not reproduce it.
- **chi2/ndf < 10 pass fraction vs dR to the closest selected jet** (tracks passing all other cuts): data 0.95 far from
  jets -> 0.875 at the axis (-8%); sim 0.73-0.80 with no drop at the core. The absolute chi2 scale differs (sim worse
  everywhere); the core-dependent loss is data-only.
- **Sim close-pair efficiency (h12_effNN, kinematic truth matching):** in jets, efficiency 0.60 at dR_NN ~ 0.25 -> 0.45
  at 0.02-0.05, all pT. The loss exists in sim too (part may be matching ambiguity).
- **Track shape vs |dphi| to the axis, data / sim (norm 0.2-0.4, jet samples):** jets < 25 GeV: core (|dphi| < 0.15)
  0.75 at pT 1-4, 0.62-0.80 at pT > 4; jets >= 25: no deficit at pT < 4, 0.77-0.87 at pT > 4 (low stats). Confounded by
  the low-truth jet population (MB not in these shapes), so not a clean tracking measurement.
- **Needed (v19):** pair-level stage test in jet cones as in the O+O study: pairs of vertex TPC seeds (pT > 0.5) in
  selected-jet cones, C(dphi, deta) of pairs with both seeds at each stage (seed, Si candidate, fitted, n_MVTX/n_INTT,
  chi2, all cuts), and whether the two seeds share a Si candidate; data vs sim. Self-normalised, independent of the
  jet population. Also pair efficiency vs R_L (the EEC variable) with truth in sim.
