# trackCaloQA v16: what are the jets with no crossing-0 Si seed? (built and submitted 2026-11-22)

## The problem after v15

Selected jets with no crossing-0 Si seed (pT > 0.5) within R 0.4 of the calo axis:

| raw pT | 10-12 | 12-15 | 15-20 | 20-30 |
|---|---|---|---|---|
| data | 0.23 | 0.14 | 0.10 | 0.07 |
| sim (jet samples) | 0.03 | 0.03 | 0.02 | 0.01 |

MB does not explain it (2 of 20 MB jets are no-Si; matching data would need ~50%), the OHCal single-tower cut removes only
16% of them, and the excess is a factor ~5 at every pT and in back-to-back dijets (both sides Si: 86% data vs 98% sim; neither
side: 1.5%, 3x the independent expectation). Their all-cut charged fraction is 0.055 (sim 0.021): the cone has almost no
charged pT that passes the track cuts, which need Si.

## Already ruled out (do not repeat)

| check | version | result |
|---|---|---|
| dead / missing Si region | v9 | no-Si fraction flat in phi, mild eta peak at 0; dead Si explains <= ~20% |
| out-of-time (other crossing) | v8, v10 | jet time = Si jets; non-zero-crossing Si seeds in cone match the perpendicular-cone background |
| wrong INTT crossing on the jet's own seeds | v10 | same: no excess of non-zero-crossing seeds in the cone |
| hot / bad towers, noise | v10 | top tower 0.3%, chi2 normal, run-flat 0.18-0.24 (79510: 0.30) |
| beam halo | v11 | no strip / time-gradient signature, <= ~1% |
| whole-event Si loss | v13 | only 0.6% of no-Si jets are in events with no crossing-0 Si seed |
| calo axis offset | v13 | iso-track centroids: no offset; R 0.6 still 13.6% vs 1.9% |
| near-threshold low-truth jets, tile channelling | v15 | MB explains the + excess, not no-Si |
| MBD-Si vertex mismatch | v15 output | z_vtx - z_MBD tails identical for no-Si and Si jets (|dz| > 2: 0.280 vs 0.278) |
| "fewer tracks in the vertex" | v15 output | no-Si 10.1 vs Si 12.7 in data, but 13.0 vs 16.0 in sim: same 20% drop, not a signature |

## Hypotheses and what separates them

The missing information is the TPC: Si-less charged particles never reach the all-cut track list, and no histogram so far
splits TPC seeds by jet Si class.

| | hypothesis | TPC seeds in the cone | their z0 vs event vertex | scales with | in sim |
|---|---|---|---|---|---|
| H1 | Si-side loss: real charged particles from the vertex, no Si seed (MVTX/INTT inefficiency in jet cores, seeding or TPC-Si matching failure) | yes, normal number | at the vertex | detector state | no (or less) |
| H2a | jet from a second collision in the same crossing at large \|z\| (outside MVTX +-13 / INTT +-23 cm) | yes | far from the vertex, clustered at a common z | luminosity per bunch | no (no pile-up) |
| H2b | beam-gas in the same crossing | yes | far, spread over z | single-beam intensity; also in non-colliding bunches | no |
| H3 | neutral-dominated jet (n, K0L in OHCal; photons) with a data/sim response difference | no excess over the perp cone | - | - | check truth |
| H4 | in-time non-collision calo energy not caught by v10/v11 | no | - | not luminosity | no |

## v16 additions (h16_*, one trackCaloQA instance, OHCal cut off)

Selected jets (raw >= 10), split by Si class (no-Si / Si) x raw pT (10-15, 15-20, 20-30, >= 30) x role (all / probe):

1. **TPC seeds in the cone and in the perpendicular cone** (the key test). Per jet: number of TPC seeds pT > 0.5 by match
   status (no Si candidate / Si candidate at non-zero crossing / xing-0 Si); seed pT; charge; z0 at the PCA to the beam line
   minus the event vertex z (TPC z assumes crossing 0, correct for in-time collisions); per-jet median z0 of the in-cone
   seeds and its spread (a common displaced z = H2a). 2D: median z0 vs event vertex z.
2. **Jet-in-a-displaced-collision consistency**: for no-Si jets with >= 2 TPC seeds, the jet eta recomputed from the TPC
   z0 vs the calo eta, and the TPC seed eta-phi centroid vs the calo axis (is the TPC activity the jet?).
3. **MBD per-PMT timing** (MbdRawContainer / MbdPmtContainer in the calo DST): per arm the hit-time RMS, number of hits,
   earliest vs mean time, and a two-cluster indicator (two collisions per crossing give two time groups); N/S charge.
4. **Luminosity and bunch**: GL1 bunch number (GL1RAWHIT, track DST) -> no-Si fraction vs bunch (pile-up scales with each
   bunch's luminosity, beam-gas also appears in bunches without a colliding partner); instantaneous MBD rate from the GL1
   scalers (difference of the live MBD N&S count over the clock between consecutive events of the segment) -> no-Si fraction
   vs rate (H2a: rising linearly from the sim value; H1/H3: flat).
5. **sEPD N/S sums** (TOWERS_SEPD, calo DST): beam-gas and displaced collisions are one-sided.
6. **Before the vertex selection**: the Si class of jets in events that fail |z_MBD| < 10 or the MBD-vertex match (6 cm).
   A displaced second collision pulls z_MBD and fails these cuts, so the selected sample may be hiding most of it: the
   no-Si fraction should be much higher in the rejected events if H2a is right.
7. **Sim truth for no-Si jets** (jet samples): truth charged primaries pT > 0.5 in the cone, whether they left a TPC seed /
   Si seed, and their production vertex. Tells how many sim no-Si jets are truly neutral (H3 baseline) vs tracking loss.
8. **Low-pT raw jets** (h15_lowJet extended with the Si class) in data and sim: is no-Si a property of all calo jets or of
   the selected ones?

## Samples

- Data: same 3632 jobs (ana581 tracks + pro001 JETCALO), single instance.
- Sim jet samples (no pile-up): as v15, jet10-50. MB (no pile-up): keep 200 of the 1000 jobs (low-pT reference only).
- **Pile-up MB sim** (new): `js_pp200_signal/*/run0029/detroit_200khz` exists fully reconstructed (tracks, trackseeds,
  trkrcluster, global, jets, truthreco; 40000 segments), also `tracks/run0029/detroit_1000khz`. Run on raw jets >= 4 GeV to
  measure the no-Si fraction of jets from secondary collisions (truth tells which collision) and their TPC-seed z0 pattern;
  it calibrates H2a directly. A jet-filtered pile-up sample does not exist, so this is a mechanism test, not a raw >= 10 one.

## Cost

No new tracking or reconstruction: histograms plus reading GL1, MBD and sEPD nodes. Expect v15 CPU (~1.8 h per data job)
and < 0.2 GB more memory. Dropping the fail instance saves ~0.1 GB. Pile-up MB: needs its own input lists (DST types to be
checked) and a timing test.

## Decision points

- Pile-up rate: is 200 kHz (or 1 MHz) close to the Run 25 pp MBD rate for these runs? Item 4 also measures it from data.
- Whether to keep the MB no-pile-up subset (low-pT reference) or drop it.

## What each outcome would mean

- TPC seeds present at the vertex (H1): a Si seeding / matching problem in jets -> next step is the Si seeding / TPC-Si
  matching in the dense core (compare with CA seeding ana573 and with sim at matched occupancy).
- TPC seeds displaced and rate-dependent (H2): pile-up jets; the fix is a pile-up sim and/or requiring an in-cone xing-0 Si
  seed (the v6 cut) as a pile-up rejection, not a tracking correction.
- No TPC seeds (H3/H4): not a tracking problem at all; compare the neutral-hadron response (sim truth) and calo-level
  properties of jets with zero charged particles.

## Implementation (2026-11-22)

- Source: `src/trackCaloQA.{h,cc}` (backup of the v15 state: `src_backup_20261122_preV16`), `bookV16`, `readGl1`, `fillV16Low`
  and a v16 block in the v12 per-jet section; `-lffarawobjects` added to `Makefile.am`. Histograms as listed in the header
  (`h16_*`). Differences from the plan:
  - **sEPD dropped**: the data DST has only uncalibrated TOWERS_SEPD.
  - TPC seeds enter the cone by their eta seen from the event vertex at the jet's energy-weighted calo radius, using their
    own z0 (crossing 0 assumed), so a displaced collision's seeds land on its calo energy.
  - Rate: GL1 raw scaler of bit 10 (MBD N&S >= 1; ~270 kHz in run 79510) over the last <= 32 triggered events (BCO clock
    9.3831 MHz). Bits 8/9 ~365 kHz, 12 ~119, 13 ~151, 14 ~270. `h16_rateBits` keeps all 64 bits.
  - Raw-jet origin (sim) uses the truth collision with most visible primary pT in the cone (eta seen from the event vertex);
    in-time = |t - t_signal| < 50 ns.
- Jobs: `macros/full_v16/` (data 3632 jobs, one instance, OHCal cut off; sim `runlist_trackCaloQA_sim_v16.list` = 6 x 1000
  jet + 200 MB no pile-up + 1000 x 4 segments `mb200` = PYTHIA8 Detroit 200 kHz pile-up, output
  `simPoly_mb200_pileup200khz`, not summed with the other sim). `hadd_trackCaloQA.sh` includes the pile-up directory.
- Pile-up truth (checked): every event has the signal collision (vertex 1, t ~ 0) plus 10-17 others spread over +-60 us,
  each with its own vertex z and t. At 200 kHz an in-time extra collision occurs in ~2% of crossings, so the sample gives only
  tens of in-time pile-up jets; it mainly calibrates how out-of-time collisions show up as displaced TPC seeds. Data at
  ~270 kHz MBD N&S has in-time pile-up of ~5% per crossing.

## Tests (2026-11-22, scratchpad v16test)

- Data 79510 seg 20400, 500 events: 1:59, RSS 3.07 GB (v15 3.22: one instance). GL1 rates and bunch filled; per-jet median
  TPC z0 at the vertex (RMS 1 cm), single seeds have a wide tail (out-of-time collisions, perp cone measures it).
  The stack trace in the log is the old harmless TpcConditionsReco RUNSEGMENT warning.
- jet10 seg 0, 300 events: 5:10, RSS 4.07 GB; truth, TPC, MBD, raw-jet histograms filled; GL1 empty (sim).
- mb200 seg 0, 500 events: 12:19 (1.4 s/event -> 4 segments ~1.6 h), RSS 4.25 GB; 1 raw jet >= 4 GeV (as MB).

## Submitted 2026-11-22

Data cluster 648875 (3632 jobs), sim cluster 648876 (7200 jobs). Output `/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v16/`.
Merge with `./hadd_trackCaloQA.sh /sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v16`.

## v16 results (2026-11-23)

All 3632 data and 7200 sim jobs merged (provenance OK). `plotV16.C` -> `v16_plots.pdf` (15 pages, summary on p15), PNGs in
`v16_png/`. Selected events: 53641 data.

| | raw 10-15 | 15-20 | 20-30 |
|---|---|---|---|
| no-Si, data | 0.21 | 0.10 | 0.08 |
| no-Si, sim jet samples | 0.03 | 0.02 | 0.01 |
| TPC seeds cone - perp per no-Si jet, data, \|z0-zvtx\| < 10 / > 10 cm | 0.87 / 0.05 | 1.72 / 0.14 | 2.66 / 0.08 |
| same, sim jet samples | 0.73 / 0 | 0.84 / 0 | 0.98 / 0 |
| of which paired with a xing-0 Si candidate (status 2), data / sim | 0.50 / 0.02 | 1.05 / 0.04 | 1.53 / 0.09 |
| no-Si jets with >= 1 status-2 seed in cone (perp), data | 0.45 (0.13) | 0.63 (0.14) | 0.72 (0.09) |

- **H2a / H2b excluded**: the TPC excess of data no-Si jets is all at the vertex. Medians far from the vertex come from the
  data TPC background (2.3 seeds per perp cone, 89% displaced; sim no pile-up 0.08). Tight displaced clusters
  (|median| > 25, half-IQR < 5 cm) are 0.7% of no-Si jets. No-Si is 0.20-0.24 from 220 to 540 kHz MBD N&S, which is not
  linear in the rate (pile-up would double), and flat in bunch (rms 0.018 = statistical; bunches 111-119 empty, the abort gap).
  MBD hit-time RMS and gap are the same for no-Si and Si jets.
- **H3 holds for sim only**: 70% of sim no-Si jets have no truth charged primary pT > 0.5 in the cone (MB no-Si jets 100%).
  Data no-Si jets carry ~0.9 (10-15) to 2.7 (20-30) vertex TPC seeds.
- **H1, the Si-side, is the answer**: about half of the data excess is TPC seeds paired with a crossing-0 Si candidate. The jet
  still has no Si seed with its own crossing 0 and Si pT > 0.5 in the cone. So the Si partner exists but fails the jet test:
  its own (INTT) crossing is non-zero or unassigned, its Si-only pT is <= 0.5, or it is outside the cone. The other ~30% are
  seeds with no Si candidate at all (as in Si jets: 0.27 vs 0.24).
- **Before the vertex selection**: no-Si is geometric and the same in data and sim for |z_MBD| > cut (0.76 vs 0.79). The data
  excess sits in central events (z_MBD 0-10: 0.33 vs 0.12) and has gone by 10-20 cm (0.59 vs 0.57).
- **Pile-up sim, 200 kHz**: signal-collision raw jets are no-Si 0.33 at 5 GeV and 0.13 at 11 GeV, the same as without
  pile-up; out-of-time-collision jets are 0.73. Pile-up at this rate does not create the data excess.
- **Caveat**: the sim "with MB" no-Si fraction (0.09 at 10-15) is dominated by a few heavily weighted neutral MB jets.

**Next (v17)**: for the in-cone status-2 TPC seeds of no-Si jets, histogram the Si partner's own crossing (0 / non-zero /
unassigned), its n INTT and n MVTX clusters, its Si pT and its dR to the jet axis, in data and sim. Then test a jet Si
definition based on the matched track's crossing.
