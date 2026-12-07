# singlePion v1: OHCal charge asymmetry test with single pi+ / pi-

**Purpose.** Data calo jets have an excess of positive ~1 GeV tracks at phi_trk - phi_jet ~ +0.47/pT. That is where a
positive particle reaches the OHCal. The working hypothesis is tile channelling along the -11.23 deg tilted OHCal tiles,
giving a large compact tower (memory `data-calojet-positive-dphi`, `macros/v14_plan.md`, `macros/v15_plan.md`). This study
checks the G4 response to single pi+ vs pi- directly.

**Sample.** MDC2 run 17 single pi+ / pi-, p 0.1-10 GeV, flat in p and |eta| < ~1.2, vertex at 0.
- G4Hits are full detector; only G4TruthInfo is read.
- DST_CALO_CLUSTER: TOWERINFO_CALIB_*, with TOWERGEOM_* in the run node.
- There are no tracker DSTs, so the truth pion stands in for the track.

**Macro:** `Fun4All_singlePionCalo.C`, standalone; it neither uses nor needs the trackCaloQA library.
- Tower thresholds 70 / 15 / 25 MeV (EM / IH / OH) sit above the run-17 sim pedestal-like populations. Without them the
  EMCal sum is ~26 GeV per event from ~700 towers at 30-70 MeV.
- Tree `pi`, one entry per event:
  - truth p, pT, eta, phi, charge;
  - EM / IH / OH sums;
  - the lead OHCal tower: E, E_3x3, phi and eta offset from the pion's vertex direction, local position;
  - the modelled bend at R = 2.25 m (ohImpactDphi = -q * shift; ~0.43/pT, as trackCaloQA);
  - the lead anti-kt R = 0.4 tower jet: pT, axis, EM / IH / OH fractions, jDphi = phi_pi - phi_jet (the data observable).
- Histograms h_twEM / IH / OH: native tower energies before the thresholds.

**Tests (2026-11-23).**
- 1000 events per charge: E/p ~ 0.6 at all p, for both charges.
- The lead OHCal tower sits on the bend side predicted by the charge-signed model.
- 6:49 per 1000-event segment, 1.3 GB RSS.
- The job script on a single pi- segment: OK.

**Jobs:** `condor_singlePion.job` with `runlist_singlePion_v1.list`.
- 200 jobs per charge x 5 segments = segments 0-999, 1M events per charge, ~35 min each.
- Output: `/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v1/{pi+,pi-}/`. Merge with hadd (tree only).
- Submitted 2026-11-23: cluster 658127 (400 jobs), truth track + calo only; a full-tracking pass can follow if needed.

**What to look at.** For p 0.5-3 GeV, pi+ vs pi-:
- E_OHlead / p, especially the tail E_OHlead > p, which normal sampling cannot give;
- E_lead / E_3x3 > 0.95;
- ohDphi vs ohImpactDphi;
- the lead-jet rate above 2 / 4 / 6 GeV;
- jDphi * pT.

**Expectation.** If channelling is real in G4, pi+ at 1-1.5 GeV show an OHCal-lead tail with E_lead >> p at the impact point
and pi- do not. Data shows N+/N- 7.0 vs PYTHIA sim 1.7 at track p 1-1.5 GeV (v14).

## Results (2026-11-23)
Done: 1M events per charge, merged to `singlePion_v1/pip.root`, `pim.root`.
Analysis: `ana_singlePion.C`, which writes `singlePion_v1_plots.pdf` and `singlePion_v1_png/` (9 pages). All numbers are for |eta| < 0.9.

| p [GeV] | E_OHlead > 2 GeV, pi+ / pi- | ratio | lead jet > 4 GeV, pi+ / pi- | ratio | single-tower share (E_lead > 1) | median dphi_lead*pT (E_lead > 2) |
|---|---|---|---|---|---|---|
| 0.5-1.0 | 0.40% / 0.12% | 3.4 | 0.045% / 0.008% | 5.7 | 0.77 / 0.72 | -0.41 / +0.28 |
| 1.0-1.5 | 1.87% / 0.51% | 3.7 | 0.33% / 0.08% | 4.2 | 0.65 / 0.54 | -0.44 / +0.33 |
| 1.5-2.0 | 2.52% / 1.00% | 2.5 | 0.46% / 0.19% | 2.4 | 0.48 / 0.40 | -0.46 / +0.32 |
| 2.0-3.0 | 4.10% / 2.77% | 1.5 | 0.94% / 0.59% | 1.6 | 0.31 / 0.25 | -0.46 / +0.34 |
| 3.0-4.0 | 8.2% / 7.0% | 1.2 | 2.9% / 2.4% | 1.2 | 0.18 / 0.16 | -0.46 / +0.34 |

- **G4 has the charge asymmetry.**
  - pi+ make a large lead OHCal tower 3.5-5 times as often as pi- at p 0.5-1.5 GeV (ratio 4-5 for E_lead > 3 GeV). The ratio falls to about 1 by p ~ 4 GeV.
  - At p 1-1.5 GeV the pi+ lead-tower spectrum reaches 6-8 GeV, so a ~1.2 GeV pion can make a 5+ GeV tower jet. This is the data population (lead tower ~5.9 GeV independent of p).
- **Geometry.**
  - The pi+ lead tower sits at the modelled bend (-0.44/pT vs model -0.43). The pi- lead tower sits short of it (+0.33/pT vs +0.43).
  - Big pi+ towers are more frequent when the modelled impact is in the upper (+phi) half of the tower bin.
  - Both fit tile-tilt geometry, where one charge crosses tiles at a shallower angle.
- **Jet observable.**
  - For pions with a jet above 1 GeV, pi+ peak at (phi_pi - phi_jet)*pT ~ +0.40-0.45, the data excess position (+0.47).
  - pi+ also have a second peak at ~ +0.15, from jets that include EMCal/IHCal energy; pi- peak at ~ -0.35.
  - Total E/p is 0.67 (pi+) vs 0.60 (pi-) at 1-1.5 GeV.
- **Conclusion.**
  - The detector response behind the data + excess is in G4: the "tile channelling" over-response of ~1 GeV pi+.
  - The data/sim difference is therefore population (low-truth jets lifted over the raw threshold), as v15 found with the MB sample, not mis-modelled response.
  - Caveats: run-17 geometry and calibration; truth pion instead of a reconstructed track; vertex at 0.

## v2 tile: OHCal G4-hit test (2026-11-23)
**Setup.**
- `Fun4All_singlePionTile.C` reads G4HIT_HCALOUT. Each hit is one track crossing one tile, where a tile is (row 0-319 = layer in the hit key, ieta = scint_id). Tower iphi = row / 5.
- Hit light in the lead tower agrees with the calibrated tower energy (correlation 0.999).
- Jobs: `run_singlePionTile.sh` with `condor_singlePionTile.job` and `runlist_singlePion_v2_tile.list`. Cluster 658128, 160 jobs, segments 0-399 = 400k per charge.
- Output in `singlePion_v2_tile/`, merged to `pip.root` / `pim.root`.
- Analysis: `ana_singlePionTile.C`, writing `singlePion_v2_tile_plots.pdf` and `_png/` (7 pages).

**Results** (|eta| < 0.9; "big" = E_OHlead > 2 GeV; "channelled" = the dominant track in the brightest lead-tower tile has a path > 10 cm in it).
- **Tile direction.** Long single-tile paths only occur at psi = -11.7 deg from radial, for both charges: tracks running along a tile.
- **Bend matches the tiles.** At p 1-1.5 GeV, the primary pi+ enters the OHCal at median psi -11.7 deg, exactly along the tiles. The pi- enters at +13.5 deg, about 25 deg across them. At p 0.5-1 the angles are -23.6 / +22.7; at p 2-3 they are -5.7 / +6.4.
- **Big pi+ towers at p 1-1.5 GeV:**
  - dominant-track path median 28 cm, against 2.2 cm for normal towers;
  - 74% channelled;
  - 97% of the light in one tile;
  - the dominant track is the primary pi+ 42% of the time.
  - E_lead rises with path length, about 0.05 GeV/cm.
- **Rate decomposition at p 1-1.5 GeV, per 1e4 pions, pi+ / pi-:**

  | category | pi+ | pi- |
  |---|---|---|
  | channelled primary | 75.7 | 0.7 |
  | channelled secondary pi | 15.8 | 6.5 |
  | channelled proton | 21.1 | 15.1 |
  | channelled other | 20.4 | 2.0 |
  | short-path proton | 43.5 | 30.1 |
  | total | 180 | 57 |

  The primary pi+ running along a tile is 61% of the +123 excess, and channelled tracks of any kind are 88% of it.
  At p 1.5-2 the channelled primary is 60 of +172; by p 2-3 it is gone (12 of +138) and the remaining excess is proton-dominated.
- **Channelled vs not.** The pi+/pi- ratio for channelled big towers is 7-9 at p 0.75-1.25 and about 4 at p 1.5-2. For non-channelled towers it is about 1-2.

**Conclusion.** In G4 the pi+ over-response at p ~1-2 GeV is, at hit level, mostly the primary pi+ bending onto the -11.7 deg tile direction and travelling 20-100 cm inside one scintillator tile. The remaining excess is proton- and secondary-dominated towers. These plausibly come from the same along-tile pi+ trajectory keeping its interaction products in one tower, but that is not shown directly.

Not tested: whether the real tiles (light collection, edges, fibre routing) respond as G4 does. The data excess position and pT range match the G4 prediction.
