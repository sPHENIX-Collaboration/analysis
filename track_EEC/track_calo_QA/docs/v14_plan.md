# trackCaloQA v14 plan and build (2026-11-21)

## Goal
v13 found a data-only population of low raw-pT jets (raw 10-15 GeV) whose OHCal lead tower sits at the projected impact point of a
positive 0.5-3 GeV all-cut track (13.6% of data Si jets vs 4.7% sim at raw 10-12; bent/mirror + window up to 9.3 at OHCal fraction > 0.8).
Isolated-track centroids ruled out a calorimeter geometry offset. v14 characterizes these jets directly to separate a detector effect
(hot / mistimed / single-tower towers, specific sectors or runs, unusual tile-crossing angles) from a physics or tracking difference.

## Definitions
Jets with raw pT < 22 GeV whose lead tower is in the OHCal. m = 1: no all-cut track 0.5-3 GeV projected (mid-depth, bent) within
one tower of the lead tower; m = 2: negative track; m = 3: positive track (the highest-pT one is "matched"). This is the h12_spFrac
definition. si = crossing-0 Si seed within R 0.4 of the calo axis (as v12/v13).

## New histograms (h14_*)
- h14_leadMap: lead tower ieta x iphi by m and si (raw 10-15) -> hot towers / sectors.
- h14_leadTime, h14_leadChi2: lead tower time [samples] and log10 waveform chi2 vs lead tower E -> pulse-shape or timing anomalies.
- h14_leadShape: E_lead / E_OH(3x3) vs E_(EM+IH 3x3 in front) / E_lead -> single-tower spikes, punch-through with no front energy.
- h14_leadFrac: E_lead / E_raw jet vs number of OHCal towers > 0.3 GeV in the jet.
- h14_leadE: lead tower E vs matched track p, by charge and si.
- h14_mPos: matched track's projected position relative to the lead tower centre (q-signed phi, eta, in tower widths).
- h14_mCl, h14_mDca, h14_mQual, h14_mDedx, h14_mAng: matched track vs the other in-cone all-cut tracks 0.5-3 GeV of the same jets:
  TPC / MVTX / INTT clusters, DCA_xy / DCA_z, quality vs eta, dE/dx vs p, angle to the OHCal tile plane.
- h14_run: raw 10-15 jets by m and si vs run.
Plots: macros/plotV14.C (v13 pages + 6 v14 pages: map/time/chi2, shape/E/position, track properties data and sim, run dependence).

## Build and submission
- Source backup src_backup_20261121_preV14. LeadTwr carries time, chi2, OHCal tower count and raw E; bookV14(); fills in the
  single-particle (B) block of the v12 section. No new options; job configuration identical to v13 (Fun4All macros unchanged).
- macros/full_v14: v13 scripts with v14 names/output, same timing and JES payload copies; sim uses runlist_trackCaloQA_sim_v13.list.
- Tests (scratchpad): data 79510/20400 500 events RSS 3.1 GB; sim jet10 and jet30 300 events RSS 4.0 GB; every h14 histogram filled;
  plotV14.C runs on the test outputs (39 pages).
- Submitted: data cluster 648867 (3632 jobs), sim cluster 648868 (6000 jobs, jet10-50).
  Output /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v14. Merge: ./hadd_trackCaloQA.sh /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v14

## v14 results (merged 2026-11-22)

All 3632 data / 6x1000 sim files merged, provenance OK. `plotV14.C` -> `v14_plots.pdf` (39 pages; new pages 29-33:
29 map/time/chi2, 30 shape/E/position, 31 data track properties, 32 sim track properties, 33 run dependence).
Quick-check macros (scratchpad, not kept): lead E vs track p, isolated E/p tail, per-raw-pT class fractions, time by Si.

OHCal-lead jets, raw < 22 (m3 = + track at the lead tower, m1 = no track):

| | data m1 | data m3 | sim m1 | sim m3 |
|---|---|---|---|---|
| E_lead / E_OH3x3 > 0.98 (single tower) | 9.6% | 20.5% | 3.0% | 6.5% |
| <E_EM+IH front / E_lead> | 0.42 | 0.38 | 0.64 | 0.72 |
| <E_lead / E_raw jet> | 0.38 | 0.43 | 0.29 | 0.26 |
| <OHCal towers > 0.3 GeV> | 3.7 | 3.0 | 4.4 | 4.2 |
| lead time (2-8 GeV) [samples] | -0.21 | -0.22 | -0.13 | -0.14 |
| log10 chi2 | 1.94 | 1.98 | 2.56 | 2.53 |

- **Not hot towers / bad pulses.** + fraction uniform in i_eta and i_phi; time and chi2 identical between classes
  (global data/sim offsets only). No-Si jets are in time too (<t> -0.185 vs -0.215 Si).
- **The + track did not make the tower by its momentum:** lead E vs track p (data, + / -):

  | track p | 0.75-1 | 1-1.5 | 1.5-2 | 2-3 |
  |---|---|---|---|---|
  | data N+ / N- | 369/131 = 2.8 | 2072/294 = 7.0 | 1181/377 = 3.1 | 1659/758 = 2.2 |
  | sim N+ / N- | 1.3 | 1.7 | 1.5 | 1.3 |
  | data <E_lead> + | 5.1 | 5.9 | 5.2 | 4.5 |
  | sim <E_lead> + | 3.5 | 3.6 | 3.6 | 3.4 |

  Excess peaks at p 1-1.5 GeV, where a + track leaves the coil at ~ -10..-13 deg to radial = the -11.23 deg OHCal tile tilt
  (sim shows the same peak, weaker). 1.2 GeV track -> 6 GeV compact tower with little in front = track running along a tile.
- **Matched tracks are ordinary primaries:** TPC/MVTX/INTT clusters, DCA, quality, dE/dx identical to the other in-cone tracks
  (dE/dx rules out protons). Matched vs other tile angle difference is the same in data and sim (window effect).
- **Per-track tile response is modelled:** isolated tracks, OHCal E/p overflow (>= 2.95): + 0.8-1.1 data 0.40% / sim 0.34%,
  + 1.1-1.5 data 0.29% / sim 0.32%; + / - ratio of the tail the same in data and sim.
- **The excess is a threshold population:** Si jets, + at lead: data 13.6 / 7.6 / 5.4 / 3.9% at raw 10-12 / 12-15 / 15-20 / 20-30,
  sim 4.7 / 4.7 / 4.5 / 3.4%. OHCal lead: data 0.62 / 0.46 / 0.36 / 0.28, sim 0.39 / 0.40 / 0.39 / 0.35. Same range as the raw
  spectrum excess (1.66 at raw 10.5 -> 1 from 14).
- **Sim cannot contain it:** sim reco 10-12 jets come 81% from truth 10-15 and 1.5% from truth < 10 (lead truth jet >= 10 sample
  cut). Raw 10 ~ truth 14.5, so a truth ~7 GeV jet + a ~5 GeV tile-channelling tower passes raw 10 in data but does not exist in sim.
- **mPos** (q*dphi / tower width): data - -0.38, + +0.14; sim - -0.30, + -0.07. Common raw-phi offset of the matched track vs the
  lead tower is +0.26 w in data vs +0.11 w in sim (~0.015 rad); not followed up (window-biased).
- **Run dependence:** + fraction 0.108 avg, chi2/ndf 55/15, slightly lower in the 815xx runs; no-Si 0.21, chi2/ndf 152/15
  (one early group at 0.30, 815xx at ~0.22 vs ~0.19). Not the driver.

Conclusion: the positive-track / OHCal-lead / no-Si-adjacent excess at raw 10-15 is a data jet population near threshold,
lifted over raw 10 GeV by a ~1 GeV pi+ channelling along an OHCal tile. The detector response per track agrees with sim;
the sim jet samples (truth lead jet >= 10) simply lack the low-truth jets. Next: a lower-pT sim sample (jet5 or MB) to
confirm, and/or a jet-cleaning cut (E_lead/E_OH3x3 > 0.98 with + track at 1-1.5 GeV, or raise the raw threshold to ~15).
