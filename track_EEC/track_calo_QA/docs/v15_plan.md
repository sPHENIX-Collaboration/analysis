# trackCaloQA v15: OHCal single-tower cut and the MB sample

## Goal

v14 found that the data excess of positive tracks at OHCal lead towers looks like a ~1 GeV pi+ running along a
tilted OHCal tile and lifting a low-truth jet over raw 10 GeV, and that the truth-filtered sim (jet10+) cannot
contain such jets. v15 tests two things at once:

1. **The MB sample** (PYTHIA8 Detroit, run 29, no pile-up, 10000 segments x 1000 events) supplies sim events with
   a truth lead jet < 10 GeV, stitched below jet10.
2. **A jet cut**: if the highest-E constituent tower of the raw jet is in the OHCal and
   E_lead / E_OH(3x3) >= 0.95, the jet fails. 3x3 = lead tower + good OHCal neighbours (> 0). Jets passing and
   failing are analysed separately (all = pass + fail) to see whether the cut removes the data-only population.

## Implementation

- `trackCaloQA::setLeadOh3x3Cut(frac, mode)`: mode 1 keeps passing jets, 2 keeps only failing jets, 0 off. Applied in
  the jet selection after the other cuts. Every job runs two instances (same tracking): `trackCaloQA` (mode 1) and
  `trackCaloQA_fail` (mode 2). Output `trackCaloQA_v15/pass/<sample>` and `trackCaloQA_v15/fail/<sample>`.
  Differences from the v14 `h14_leadShape` ratio: the lead tower itself always counts in the 3x3 sum (v14 used the
  good-tower grid also for the centre).
- New histograms (identical in both instances):
  - `h15_selFrac`: jets passing the other cuts, x raw pT 10-60, y lead class, z dropped / kept by the cut.
  - `h15_lowJet`: every raw jet pT > 4, |eta| < 0.7 (also in events without a selected jet), x raw pT 4-40,
    y lead class, z (track at the lead: none, -, +) * 2 + bad tower in the 3x3.
  - `h15_resp` (sim): same jets, x matched truth jet pT (ΔR < 0.3; -1..0 none), y raw pT, z lead class * 3 + track.
  - `h15_prefilter`: MB pre-filter counts.
  - Lead class y axis: [-1,0) lead not OHCal, then E_lead / E_3x3 edges 0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 1,
    so any threshold 0.85-0.98 can be studied after the fact.
- MB: `xsec = 4.19734e10 pb` (PHGenIntegral, 30 DST_TRUTH files; jet10 from the same method 4.017e6, in use 4.009e6),
  truth window [-, 10). MB runs the full chain on every event (0.64 s/event, ~1.8 h per 10-segment job; MB adds
  ~10% to the jet-sample CPU), so its raw jets are complete down to 4 GeV.
- `CaloPatchFilter` (`Fun4All_trackCaloQA_simPoly.C`, prefilterEt > 0, `MB_PREFILTER` env in the job script) is
  implemented but OFF: the positive-tower 9x9 E_T sum is noise-dominated (>= 15 GeV in all 2000 test MB events), so
  it rejected nothing. If used later, sum signed tower energies instead. Its rejected events would be added to
  `h_sampleNorm` bins 1-2 of each instance in the filter's End (checked: counts reach `h15_prefilter`).
- Expected MB statistics: sim jets at raw 10-12 are ~5.8e4 pb; if the data excess (~half of that) comes from
  truth < 10 jets, the full MB sample (0.24 nb^-1) holds ~7 such jets, plus ~14 from truth >= 10 events that the
  stitching removes. MB is a counting test at raw >= 10 and a high-statistics test of the mechanism at raw 4-10.

## Files

- Source: `src/trackCaloQA.{h,cc}` (backup of the v14 state: `src_backup_20261122_preV15`).
- Macros: `Fun4All_trackCaloQA_simPoly.C` (args leadOhCut, failOutfile, prefilterEt), `Fun4All_trackCaloQA_data.C`
  (args leadOhCut, failOutdir). Pre-v15 copies in the session scratchpad only.
- Jobs: `macros/full_v15/` (data 3632 jobs, sim `runlist_trackCaloQA_sim_v15.list` = v13 jet samples + 1000 MB jobs of
  10 segments). `hadd_trackCaloQA.sh` now includes `simPoly_mb_nopileup`; merge pass and fail separately.
- Plots: `plotV15.C(passMerged, pdf, png, failMerged, setName)` = all v14 pages for that set (MB added to sim when
  merged) + two v15 summary pages (cut fractions, raw-spectrum shape all vs pass, + track and no-Si fractions in
  pass / fail, bad-neighbour check, truth response, MB contribution). Run it twice:
  `plotV15.C+("<v15>/pass/merged","v15_pass_plots.pdf","<png>","<v15>/fail/merged","jets PASSING the cut")` and
  `plotV15.C+("<v15>/fail/merged","v15_fail_plots.pdf","<png>","","jets FAILING the cut")`.

## Tests (2026-11-22, scratchpad v15test)

- Data run 79510 seg 20400, 500 events: 2:12 wall, RSS 3.22 GB (v14 3.1). 10 candidate jets: pass instance keeps 9 /
  drops 1 (E_lead/E_3x3 in [0.95,0.98)), fail instance keeps exactly that 1; h15_lowJet identical in both.
- jet10 seg 0, 300 events: 5:07, RSS 4.18 GB (v14 4.0); h15_resp filled.
- MB segs 0-1, 2000 events: 21:26, RSS 4.22 GB; h_sampleNorm 2000 events; 3 raw jets >= 4 GeV, 7 events with a truth
  lead jet 5-10 GeV, none >= 10 -> full sample ~15k raw jets >= 4 GeV.
- plotV15: pass run 41 pages (39 + 2 v15), fail run 39 pages.

## v15 results (merged 2026-11-22)

Merged pass and fail separately, provenance OK. Data: 3631 / 3632 jobs (79510 segs 16400-16409 failed to write its pass
file, "Directory not writable"; its fail file is empty, so both sets skip it). Sim: 6 x 1000 jet + 1000 MB (9.995M events).
Plots: `v15_pass_plots.pdf` (41 pages, v15 summary on pages 34-35), `v15_fail_plots.pdf` (39), PNGs in `v15_png/{pass,fail}`.
Quick checks (scratchpad v15a): `mbc.C` (raw MB counts), `frac.C` (+ / no-Si vs sim jets only), `mbcls.C` (MB classes).

**MB statistics:** 20 MB jets pass the selection (raw 10-11: 10, 11-12: 6, 12-13: 4, none >= 13), 4 of them fail the cut.
Each carries ~4.2e3 pb, i.e. MB is ~40% of the weighted sim at raw 10-13. Every "sim jets+MB" number at raw 10-13 is a
20-jet number (~25-30% stat error); per-class fractions (+, no-Si) with MB at raw 10-15 are a handful of jets.
MB raw jets >= 4 GeV: 22.9k (plenty below threshold).

1. **MB removes the raw-spectrum excess.** data / sim shape (normalized raw 15-30):

   | raw | 10.5 | 11.5 | 12.5 | 14.5 |
   |---|---|---|---|---|
   | data / sim jets | 1.70 | 1.37 | 1.19 | 1.04 |
   | data / (sim jets + MB) | 0.97 +- 0.13 | 0.82 +- 0.13 | 0.71 +- 0.14 | 1.04 |
   | passing jets, data / sim jets | 1.49 | 1.28 | 1.15 | 1.03 |

   The jets missing from the jet10+ sim are real low-truth jets (MB raw 10-12 OHCal-lead jets: matched truth < 10 in
   59% (pass) / 84% (fail)).
2. **The + track excess is the same low-truth population.** MB jets at raw 10-15: 6 / 20 have a + track at the lead
   (sim jet samples 4%). Raw jets with an OHCal lead, + track fraction: data and sim jets+MB agree in both classes over
   raw 4-12 (pass ~0.15-0.2, fail ~0.25-0.35; page 35 panel 5). Weighted + fraction at raw 10-12: data 12.3%, sim jets
   4.5%, sim jets+MB ~10%.
3. **The 0.95 cut is not the fix.** It removes ~30% of the spectrum excess (1.70 -> 1.49 at raw 10.5). Fail fraction of
   selected jets: data 12.2 / 5.5 / 3.0 / 0.8% at raw 10-12 / 12-14 / 14-16 / 20-22; sim jets ~3% at 10-12 and 1.5% at
   20-30 (data 0.6%, 4 / 722). It cuts genuine sim jets at a higher rate than data at high pT, and the failing data jets
   are ordinary low-pT jets that MB reproduces, not broken jets. Truth: truth 5-10 jets reach raw >= 10 at 0.1% (fail)
   and 0.7% (pass), so the cut does not single out the lift.
4. **The no-Si excess is NOT explained by MB or the cut.** no-Si fraction (sim jets only):

   | raw | 10-12 | 12-15 | 15-20 | 20-30 |
   |---|---|---|---|---|
   | data pass | 0.226 | 0.143 | 0.097 | 0.074 |
   | data fail | 0.321 | 0.216 | 0.118 | (4 jets) |
   | sim jets pass | 0.033 | 0.029 | 0.021 | 0.014 |

   The cut removes only ~16% of the data no-Si jets at raw 10-12. MB jets: 2 / 20 no-Si; to match data, MB jets would
   need ~50% no-Si, which is excluded. The excess persists at raw 20-30 (5x sim) and in dijets (tag-probe: both sides Si
   85.6% data vs 97.9% sim), where MB contributes nothing. This is a separate data-only effect (Si seeding / association /
   timing), not the threshold population.
5. **Bad-tower flag never set.** `h15_lowJet` dead bit = 0 in all 334k data and all sim jets: `get_isGood()` on the
   OHCal container used by `prepV15` is never false, so the check is uninformative (frac uses towers as the container
   gives them). Not followed up.

Conclusion: the raw 10-15 excess, the OHCal-lead single-tower jets and the + track excess are real low-truth jets that the
truth-filtered jet samples cannot contain; adding MB accounts for them within the (20-jet) statistics, and the
95% single-tower cut is neither needed nor effective. Use sim with MB (or a jet5 sample for statistics), or raise the
raw threshold to ~15 GeV. The remaining data/sim difference is the no-Si jet fraction at all pT (factor ~5).
