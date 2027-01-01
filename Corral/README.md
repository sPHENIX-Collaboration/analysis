# Corral

**CORRelation AnaLysis.** Corral is a general-purpose code that produces correlation functions from
sPHENIX data, three whole-acceptance ones and a femtoscopic one:

| variables | correlation function | what it is for |
|---|---|---|
| (y1, y2) | rapidity CF | correlations projected onto the rapidity of each particle |
| (dy, dphi) | angular CF | correlations projected onto difference variables, in rapidity and azimuth |
| (Q_inv, pT_pair) | resonance CF | correlations allowing the measurement of the pT distribution of resonances identified via C(Q) |
| Q_inv (and kT) | femtoscopic C(Q) | correlations projected onto the invariant relative momentum of the pair |

Any pair of reconstructed particles can be studied: the pair types are a simple table
in `src/PairTypes.h`, easy to edit. The code expects trees written by
[Collect](https://github.com/sPHENIX-Collaboration/analysis/tree/master/Collect), which provides the track,
V0, and calorimeter energy information used here. Charged tracks are identified as pi, K or p from their
stabilized dE/dx (`dedxStab`, from the
[dedxStabilizer](https://github.com/sPHENIX-Collaboration/analysis/tree/master/dedxStabilizer), with its KFParticle gates
`dedxStabilizer/tables/v002/dedxGates_stabilized_ana591_{pp,oo}.root`, read in place; Collect trees without `dedxStab` are refused). The code includes sensitive removal of the different
kinds of split and duplicate tracks in the Run-3 p+p (polyseeder) data -- like-sign and opposite-charge
split tracks, copies across bunch crossings and trigger frames, and loopers -- as well as a correction for
track crossing. `ana573/SplitTrackTypes_ana573.pdf` shows what each kind looks like, and
`ana573/SplitTrackLogic_ana573.pdf` every decision in processing order (3 pages each).

Correlations are measured by comparing **sibling** pairs (both particles from the same event) with
**mixed** pairs (particles from different events with a similar vertex position zvtx, NMIX=10 events per
zvtx bin, 16 bins over -16 < zvtx < 16 cm), which see the same acceptance but carry no physical
correlation.

The default `src/PairTypes.h` has 67 pair types (the lighter species first, a charged hadron before a V0):

| pairs | index: pair type |
|---|---|
| pi pi | 0 pi+pi-, 1 pi-pi+, 2 pi+pi+, 3 pi-pi- |
| K K | 4 K+K- (phi), 5 K+K+, 6 K-K- |
| p p | 7 p pbar, 8 p p, 9 pbar pbar |
| pi K | 10 pi+K-, 11 pi-K+, 12 pi+K+, 13 pi-K- |
| pi p | 14 pi+pbar, 15 pi-p (Lambda, Delta0), 16 pi+p (Delta++), 17 pi-pbar |
| K p | 18 K+pbar, 19 K-p, 20 K+p, 21 K-pbar |
| K Lambda | 22 K+Lambda, 23 K+Lbar, 24 K-Lambda, 25 K-Lbar |
| p Lambda | 26 p Lambda, 27 p Lbar, 28 pbar Lambda, 29 pbar Lbar |
| pi V0 | 30 pi+K0S (K*+), 31 pi-K0S (K*-), 32 pi+Lambda (Sigma*+), 33 pi-Lambda (Sigma*-, Xi-), 34 pi+Lbar, 35 pi-Lbar |
| K, p with K0S | 36 K+K0S, 37 K-K0S, 38 p K0S, 39 pbar K0S |
| V0 V0 | 40 K0S K0S, 41 Lambda Lambda, 42 Lbar Lbar, 43 K0S Lambda, 44 K0S Lbar, 45 Lambda Lbar |
| h h | 46 h+h-, 47 h+h+, 48 h-h- (PID info ignored, pion binning) |
| pi d | 49 pi+dbar, 50 pi-d, 51 pi+d, 52 pi-dbar (Delta seen through d) |
| K d | 53 K+dbar, 54 K-d (Lambda(1520) seen through d), 55 K+d, 56 K-dbar |
| p d | 57 p dbar, 58 pbar d, 59 p d, 60 pbar dbar |
| d d | 61 d dbar, 62 d d, 63 dbar dbar |
| whole band | 64 K+K-, 65 K+pbar, 66 K-p, labelled "[band]" |

The 5th field of `PairTypes_Info` is the dE/dx gate of the pi, K, p legs: 0 = exclusive (every row but the last three), 1 = the
whole band of that species, as KFParticle uses it: 0.1 < p < 5 GeV/c, whatever other gate the track is also in. It changes only
that row. Rows 64-66 are tests, to compare with the exclusive rows 4, 18, 19.

d and dbar are never merged: deuterons knocked out of the beam pipe contaminate d, not dbar.

Deuterons and tritons are identified and have a QA page in the PDFs. They use the light-nucleus gates of the
dedxStabilizer (its README, section 2.8). They are asked only of tracks that are not pi, K or p, with the momentum of the
**TPC seed**, outside every other gate, up to the seed momentum where the lower gate edge was measured (d 1.6, t 1.95
GeV/c), and only for pT/A > 0.5 GeV/c (seed and full track): below that most nuclei are knocked out of the detector
material. Pairs use the full-track momentum, as for every other species.

h+ and h- are every accepted charged track, with the dE/dx PID ignored (the charged-hadron CFs of many
papers). They are filled in pseudorapidity, not y, over the whole track acceptance abs(eta) < 1.1, with the
pion pT cut and bin width (0.04), and their pages and maps are labelled in eta. CalcRm knows from the particle ID that such a leg
carries eta and builds its 4-momentum from eta with the pion mass (Q_inv, M_inv, kT). Like every other
track, they stay out when they are a daughter of a V0 in its mass peak.

The pair densities are filled in rapidity y (from the identified mass), inside abs(eta) < 1.1 and each species'
y window abs(y) < `Species_yu` (fluct_common.h): pi 1.0, K and p 0.5 (since 2027-01-01, were 0.7, 0.6: too few particles at the edges), d 0.4, t 0.4, K0s / Lambda / Lbar 0.7. Each pair type has
one y bin width (4th field of `PairTypes_Info`, PairTypes.h, units of 0.01) used for y1, y2 and dy; it must divide
both species' windows (each row lists its allowed values), and dy always has an odd number of bins with dy = 0 at a
bin centre. Each pair type gets as many bins as its data support (canary: empty mixed-event bins). Protons and antiprotons enter pairs only above pT = 0.4 GeV/c (beam-pipe
spallation protons). Tracks used by a V0 in its mass peak (+-3 sigma) stay out of every pair type.

## The physics plots

For every pair type, Corral makes:

- **Single-particle and pair multiplicities.** The number of particles per event and its moments. The
  sibling-to-mixed level of the correlation functions is set by these (a factorial-cumulant baseline),
  so they are shown next to the correlation functions.
- **R2 and C2 versus (y1, y2) and (dy, dphi).** R2 = rho2 / (rho1 rho1) - 1 is the normalized pair
  correlation, where rho2 is the sibling pair density per event and rho1 rho1 is the mixed pair density;
  C2 = rho2 - rho1 rho1 is the same excess in absolute units (pairs per event). The (dy, dphi) maps --
  rapidity difference versus azimuthal-angle difference -- show the near-side peak from jets and
  resonances around (0,0), and the away-side structure around dphi = 180 deg. Projections onto dy and
  onto dphi are shown too, and R2(dy) is also obtained independently from the (y1, y2) map (as sum rho2 /
  sum rho1 rho1 along each dy diagonal), as a check.
- **The crossing-corrected (dy, dphi) map** (charged-charged pairs), with the uncorrected map, the
  difference between the two, and the projections, so the size of the correction is visible (see
  "Crossing correction", below).
- **The resonance CF, C(Q_inv, pT_pair)** (one page per pair type): C(Q) over all pT_pair with the
  decay signposts, the (Q, pT_pair) map, C(Q) in pT_pair slices, and the mean pT_pair per Q bin for
  sibling and mixed pairs. Q has variable-width bins (`src/CQResonances.h`): 2 MeV below 0.1 GeV, 5 MeV
  to 0.2 GeV, fine bins around every listed peak of that pair type, 20 MeV elsewhere; the page says so.
- **Femtoscopic C(Q).** The ratio of sibling to mixed pairs versus the invariant relative momentum Q, in
  fine (5 MeV) bins over 0-3 GeV and in bins of the pair transverse momentum kT. At small Q it shows
  the HBT enhancement (identical pions) and final-state interactions. Resonances that decay into the
  pair show up as peaks at a known Q; the plots carry signposts at those Q values (for example K0S and
  rho0 in pi+pi-, K*(892) in K0S pi, Sigma*(1385) and Xi in Lambda pi).
- **Quality-assurance pages.** Vertex, track (pt, eta, phi, TPC/MVTX/INTT hits, dE/dx, calorimeter
  energy) and V0 (mass, momentum, eta, phi, daughter dE/dx) distributions, and the tracks flagged as
  split-track candidates, drawn against the kept tracks. A **"Track cuts in force"** page lists every
  track cut with the vertex-phi mask drawn on the distributions it cuts, followed by the DCA of each
  species vs pT, (eta, phi) and phi; a **notch monitor** page follows the one known pair loss (below).

A single `corral` job writes all of these for its own events. For a large production, the data are
cut into chunks, one job runs per chunk, and **Finalize** combines them (see "Running"): it adds up the
chunks zvtx bin by zvtx bin, forms the final crossing-corrected, zvtx-averaged correlation functions,
takes the uncertainties from the chunk-to-chunk scatter, and writes the physics pages (five per pair
type: overview, C(Q), resonance CF, crossing correction, and the size of the correction versus time and
detector occupancy), followed by diagnostic pages.

## What Corral does to correct and check the correlations

Correlation functions are ratios of pair densities, so even a small population of tracks that come in
correlated copies, or a small pair inefficiency, makes order-one features in the narrow region where
the pairs land. Most of the work in Corral is about finding and removing these, with the same rules in
the sibling and mixed pairs. The defaults (no run-string needed) are the validated best effort; for
ana573 they were re-derived on 2026-09-27/29 (README_SplitTracks573.md, whose "Final state" section gives
what each step removes). Two charts in the repository draw them, and each item below points to its page:
`ana573/SplitTrackTypes_ana573.pdf`, pictures (page 1: like-sign split tracks and whole-event copies, panels
1-3; page 2: opposite-sign pairs, panels 4-6; page 3: the central-membrane hole, panels 7-9), and
`ana573/SplitTrackLogic_ana573.pdf`, the decisions in processing order (page 1, stages 0-2: events and
tracks; page 2, stage 3: pairs and the maps, and what is watched; page 3: the V0s and their daughters):

- **Vertex-phi mask (SiPhiMask).** The vertex-phi window [70,83) deg, where the tracks are few and their
  DCA is large (a feature fixed at the silicon radius), is left out: 2.3% of the ana578 tracks. ana573 also
  had [94,115) (4.4% for both); that hole is gone in ana578 (README_SplitTracks578 A1, 2026-10-21).
  `nosiphimask` turns it off; `siphimaskall` uses all eight windows.
  Charts: SplitTrackLogic page 1, stage 1.

- **Central-membrane mask (CM mask), ana573.** Tracks that cross z = 0 inside the TPC (eta ~ asinh(-zvtx/R),
  R = 0.30-0.78 m) are often lost, and how often changes from event to event; same-event pairs in that hole
  are then enhanced over mixed ones, which made a peak at y1 = y2 ~ 0 in R2(y1,y2). Tracks with
  w = (eta + 0.018 z_c) sign(-z_c) in [-0.07,0.10) are left out, z_c = the centre of the event's 2 cm zvtx
  slice (a mask that follows each event's own zvtx does not cancel in S/M): 2.8% of the tracks.
  `nocmmask` turns it off; `cmmaskAABB` sets the window [-0.AA,0.BB) (README_SplitTracks573.md sec 38).
  Charts: SplitTrackTypes page 3, panels 7-9; SplitTrackLogic page 1, stage 1.

- **Like-sign split-track removal.** A single real particle is sometimes reconstructed as two tracks
  that share the same silicon (MVTX/INTT) seed. Before any pairs are formed, every like-sign pair of
  tracks in an event is tested. Candidates are pre-selected by a small ellipse in (deta, dphi) that is
  centred on where split fragments land: two fragments that share the silicon hits but were fitted with
  different curvatures are separated in dphi by the azimuth difference they build up by the outer
  silicon (R = 6 cm), which grows with abs(1/pT1 - 1/pT2); its dphi half-width follows the measured
  spread of the fragments (max(2 deg, 3 sigma)). Inside it, `SiSplitScore` (the fraction of
  shared silicon cluster keys, MVTX-led) together with a STAR-style **Splitting Level** SL (from the TPC
  pad-row hit patterns) catches "duplicate" splits, a **RadialGap** test catches "complementary" splits
  where the TPC clusters are divided between an inner and an outer piece, and a pair whose two tracks
  carry the same cluster on at least two MVTX layers is flagged whatever its SL (two particles from one
  vertex cannot share two MVTX clusters unless their momenta are nearly equal). The extra copy is
  removed from the event.
  Charts: SplitTrackTypes page 1, panels 1-2; SplitTrackLogic page 1, stage 2, same charge (paths 1-3).
- **Opposite-charge split-track veto.** The same silicon seed can also be attached to two TPC tracks of
  opposite charge. These are removed by a track-level veto on the shared silicon clusters.
  Charts: SplitTrackTypes page 2, panel 4; SplitTrackLogic page 1, stage 2, opposite charge.
- **V0 daughters.** A V0 inside its mass peak (+-3 sigma) claims its two daughters: they leave every track
  pair type and are never the loser of a split-track test. An accepted track that is a split
  copy of a daughter is removed: like-sign within dR < 0.05 (except a pion-tagged partner of a p/pbar);
  for Lambda and anti-Lambda only (not K0S), also opposite-sign by shared silicon, where a proton-tagged partner of the
  (anti)proton daughter is its wrong-sign copy. `nodau` turns this off.
  Charts: SplitTrackLogic page 3.
- **Looper veto.** A track with pT below ~0.17 GeV/c curls back inside the TPC, and its returning half,
  read outward, is a second track of the opposite charge, exactly back to back with the same momentum.
  Opposite-charge pairs with both |p| < 0.20 GeV/c, dphi >= 170 deg and a relative momentum sum
  |p1 + p2| / (|p1| + |p2|) < 0.08 are one particle: the worse half is removed (0.01% of the tracks, 0.08%
  of those at pT 0.1-0.2 GeV/c). Without it the pi+pi- away side has a spike at dy ~ 0.
  Charts: SplitTrackTypes page 2, panel 5; SplitTrackLogic page 1, stage 2, opposite charge.
- **Cross-crossing duplicate cleaner.** sPHENIX reads out continuously; one trigger frame (TF) holds
  several bunch crossings, and each crossing with a vertex is one event. One silicon seed can be
  attached to TPC tracks in different crossings of the same TF, so the "same" particle appears in two
  events -- and then a mixed pair made of the two copies is correlated. The cleaner finds tracks in
  different events of one TF that share silicon clusters (cluster keys are unique within one TF) and
  keeps the copy whose own INTT time bucket matches its event's crossing; if neither matches, both are
  dropped (strict mode, the default); remaining ties go to the better fit.
  Charts: SplitTrackTypes page 2, panel 4; SplitTrackLogic page 1, stage 0 (b).
- **No mixing with adjacent trigger frames.** A smaller residual of the same effect comes from events in
  neighbouring TFs, where cluster keys cannot be compared. Whole mixed event pairs from adjacent TFs of
  the same run are therefore skipped (2-10% of the mixed event pairs, depending on the zvtx bin). The mixed
  normalization is kept per zvtx bin, so the exclusion does not bias it.
  Charts: SplitTrackTypes page 2, panel 4; SplitTrackLogic page 2, stage 3.
- **Collisions copied into overlapping trigger frames.** When two triggers are closer in time than a
  TF's readout window, both TFs reconstruct the collisions in the overlap: the same vertex appears in two
  events of different TFs, with the crossing shifted by exactly the difference of the two TFs' GL1 BCO.
  The cluster keys cannot be compared across TFs, so the cleaner above cannot see these. With the
  Collect `bco` branch, `bco + crossing` is the absolute crossing, and (run, `bco + crossing`) identifies
  the bunch crossing: the first event with a given value is kept, and later copies are skipped entirely
  (sibling and mixed). In ana573 about 13% of events are such copies, most in the next TF but some two
  TFs later (which the adjacent-TF mixing exclusion does not reach). Trees without `bco` (ana532 and
  older) are processed exactly as before; the log says the removal was not possible.
  Charts: SplitTrackTypes page 1, panel 3; SplitTrackLogic page 1, stage 0 (a).
- **Two-track resolution cut.** Two like-sign tracks that stay close through the TPC are lost to
  merging. Like-sign pairs with abs(dy) < 0.06 whose minimum azimuthal separation anywhere in the TPC
  (dphi* over R = 0.30-0.78 m) is below 2 deg are removed from sibling and mixed pairs alike, so the
  loss cancels in the ratio. It is visible mostly in C(Q) at Q < ~20 MeV.
  Charts: SplitTrackLogic page 2, stage 3.
- **Near-vertex two-track cut.** Sibling tracks at nearly the same phi near the vertex are lost; charged
  pairs with abs(dphi*(R = 3 cm)) < 2 deg at abs(dy) < 1 are removed from sibling and mixed pairs alike
  (0.9% of the pion pairs). The log prints the fraction of pairs each pair cut removes.
  Charts: SplitTrackLogic page 2, stage 3.
- **Watched, not removed: the +-15 deg notch.** Opposite-charge tracks bend toward each other; a pair
  whose two tracks meet in phi between the INTT and the TPC (R ~ 0.10-0.30 m) is lost in the silicon-TPC
  matching, which leaves a ~4% deficit of pi+pi- pairs at 10-20 deg in dphi (README_SplitTracks573.md secs
  32-34). It is upstream of Corral; the notch monitor page shows it in every production.
  Charts: SplitTrackTypes page 2, panel 6; SplitTrackLogic page 2, WATCH.
- **Crossing correction.** When two real tracks cross in the TPC, one can lose hits to the other and
  fail the hit requirement: a pair inefficiency that a single-track efficiency cannot see. Pairs are
  pt-ordered when filled, so that every instance of this loss falls on the same ("dirty") side of dphi
  for a given magnetic-field sign. After the correlation functions are formed, each dirty near-side bin
  is replaced by its mirror bin from the clean side, and the away side is symmetrized in dphi. Only dphi
  is ever symmetrized; dy stays y1 - y2. Pairs with a neutral V0 leg are not pt-ordered and are left
  untouched.
  Charts: SplitTrackLogic page 2, stage 3 (the maps).
- **V0 zero-value repair.** Some V0 getters return exactly 0 for eta, phi, mass or decay length when the
  value was not filled; Corral recomputes these from the V0 momentum and decay geometry instead of
  using the zero.
- **Mixed-event reference: no Zajc-style correction needed.** If the singles of a mixed-event reference come
  only from events that already hold a correlated pair (pair-triggered samples, pools filled only from events
  with >= 2 candidates), the reference carries a smeared copy of the correlation, and dividing by it cancels
  part of the signal (lambda low, C(Q) distorted at small Q). Zajc et al., Phys. Rev. C 29, 2173 (1984), correct
  for this by reweighting the mixed pairs and iterating. Corral avoids it by construction: `CalcRm::Increment`
  puts every event, with all its accepted particles of the pair type, into the mixing pool -- there is no
  ">= 2 particles" condition, and V0s are pooled from all events. The mixed
  singles are the inclusive single-particle distributions, so the reference is the true rho1 rho1.
  Remaining caveat: the pool is per zvtx class (NMIX = 10 events), not per multiplicity class. Sibling pairs
  weight each event by n(n-1), mixed pairs by n n', so if the single-particle spectra change with multiplicity
  the sibling and mixed singles differ slightly in kinematics. Check: panel 4 of the C(Q, pT_pair) page
  (`src/QPTPage.h`) draws <pT_pair> per Q bin for sibling and mixed pairs; a gap at large Q common to all pair
  types is this multiplicity effect, one seen only in like-sign or V0-V0 pairs would need a closer look.
- **Empty-denominator protection and zvtx averaging.** A bin is empty only if its mixed density is zero
  (a zero sibling count is a valid measurement). Correlation functions are formed per zvtx bin and then
  averaged over the zvtx bins that are valid for that bin -- the mixed density is non-zero and enough
  pairs are expected there (a minimum per pair type, in `src/PairTypes.h`).
- **Uncertainties from subgroups.** Finalize runs every chunk through the same chain, with the
  full-statistics zvtx weights and masks, and takes the error from the chunk-to-chunk scatter. It also
  fits the per-chunk values versus time and versus occupancy, to catch any drift.
- **Built-in cross-checks.** pi- pi+ is the pi+ pi- system with the species order swapped (dy -> -dy),
  a check of the sign and crossing conventions; R2(dy) is computed both
  from the (dy, dphi) map and from the (y1, y2) map; and the logs count every removed track,
  vetoed pair and skipped mixed pair.

## Building

Needs ROOT 6 (tested with 6.34) with its CMake configuration available (e.g. after
`source thisroot.sh`), CMake >= 3.16, a C++17 compiler, and `ps2pdf` (Ghostscript) for the PDF output.

```sh
cmake -S Corral -B Corral/build
make -C Corral/build
```

This builds the executable `corral` in the Corral directory (not in `build/`). The pair types are set in
`src/PairTypes.h` (number and order change now and then; a pions-only study edits that table, it gets no
separate binary). Until 2026-09-27 the executable and its
output files were called `corral_m`; files made before then keep that name. Finalize knows which datasets
use it (`CorralFilePrefix` in `src/finalize_hists.h`: ana532 uses `corral_m`, later datasets use `corral`).

## Running

`corral` writes `root/<name>.root` and `pdf/<name>.pdf` below the directory it is run in, so run it in a
work directory that has `root/` and `pdf/` subdirectories. The default name is `corral`.

```sh
mkdir -p work/root work/pdf && cd work
/path/to/Corral/corral -n 200000 -l /path/to/list.txt   # 200k events from the files in list.txt
```

### Options

| option | meaning |
|---|---|
| `-h` | help: all options and run-string tokens, with the current defaults |
| `-n N` | process N events (tree entries; one entry = one crossing with a vertex); 0 = all |
| `-l file` | read the Collect files listed in `file`, one path per line |
| `-d dataset` | dataset for Finalize (default: `FINALIZE_SET` in `src/finalize_hists.h`) |
| `-o name` | output base name: `root/name.root`, `pdf/name.pdf` (not scanned for run-string tokens) |
| `-s string` | run string: appended to the output name (`corral_<string>`) and scanned for the tokens below |

Without `-l`, all files matching the environment variable `CORRAL_TREES` are read in one job
(for example `export CORRAL_TREES='/path/to/production/Collect_*.root'`, quoted). This is
useful for tests; if it is not set, a site default (the WSU copy of the production) is used, and the log
says which glob was used and how many files matched.

### Run-string tokens

Most runs need no run string, or one of the main tokens below. Tokens are matched as substrings,
case-insensitively; join several with `_`.

| token | effect |
|---|---|
| *(none)* | the defaults: every split-track cleaner, the masks and the crossing correction ON; zero-bias crossing selection (below) |
| `Raw` | the raw data: every cleaner and correction OFF and the SiPhi mask OFF, all segments, all crossings, multi-vertex crossings kept. Shorthand for `noLS_noulstest_noXTF_noTFdup_nolooper_notsep_noisep_nocross_nocmmask_nosiphimask_noqual_nonotrk_AllSeg_multivtx` and `AllX` (unless `Xing0` or `NearX0` is given too). The first pass of a new production |
| `ZB` | the same OFF switches as `Raw` (cleaners, corrections, SiPhi mask), but the default event selection: segment veto ON, ZB crossings, multi-vertex crossings skipped (since 2026-10-19). `Raw` and `ZB` together stop the job. After `Raw` or `ZB`, an OFF switch written without its `no` turns that mechanism back ON: `ZB_TFdup_XTF` = ZB with TFdup and XTF on (since 2026-10-21). A value token does the same and sets the value: `ZB_cmmask0508` = ZB with the CM mask on at [-0.05,0.08), `ZB_looper10` = looper veto on at 0.10 (since 2026-10-22; before, a value token left the mechanism OFF). Outputs are named after the run string as given (`corral_ZB_TFdup_XTF.*`), never after the expansion |
| `TightDCA` | tight track DCA cuts: shorthand for `dcz03_dxy50` (abs(dcaz) < 0.3 cm, abs(dcaxy) < 0.5 cm), applied to every track and so to every pair type. No token = 1.5 cm x 1.5 cm, applied by corral (Collect writes every quality track whatever its DCA, `README_CollectTree_20261013.md`). Used together with the default track quality cut (`noqual` row): with quality < 5, tighter DCA cuts gain nothing (ana591pp scan at three rates, 2026-12-29). An explicit `dczNN` / `dxyNN` in the same run string wins |
| `nocross` | turn off only the crossing correction (pt-ordering at fill + (dy, dphi) bin correction) |
| `Xing0` | keep only crossing 0: the triggered collision (not zero bias) |
| `centXX_YY` | O+O: centrality above XX and up to YY %, any whole numbers 0 ≤ XX < YY ≤ 100 (`cent00_05` = the most central 5%), crossing 0 only. One run per centrality bin. Needs the skimmed trees that carry the centrality (`README_Centrality.md`); use with `multivtx`. `centtubeXX_YY` = centrality from the MBD charge with tube cuts (default: sum of all 128 channels) |
| `NearX0` | keep only −4 ≤ crossing ≤ 2 without 0: the neighbours of the trigger (monitoring) |
| `AllX` | keep all crossings |

**Default crossing selection = zero bias** (no token needed; the token `ZB` also turns the cleaners off, see above): 25 ≤ crossing ≤ 375 from ana591 on (pp and O+O);
earlier productions 14 ≤ crossing ≤ 390 (O+O 375) (since 2026-10-28; before: −20 ≤ crossing ≤ 390 outside the NearX0 window, 6.6% more events). It is protected against four things:
1. **crossing 0** is the triggered collision, not zero bias (in jet/photon-trigger TFs ⟨N_trk⟩ 6.2 vs 4.3,
   ⟨pT⟩ 0.59 vs 0.48 GeV);
2. **the crossings next to 0** (NearX0, −4..+2): ⟨N_trk⟩ ~6% low in every trigger class, and their
   correlations differ from ZB; kept out so they can be monitored separately with `NearX0`;
3. **negative and early crossings** (< 14): ⟨N_trk⟩ and ⟨pT⟩ not yet on the plateau after the trigger (XingView page 3);
4. **extreme crossings** (> 390; > 375 from ana591 on), at the readout-window edges, where ⟨N_trk⟩ per event sags from its
   plateau value in the bulk of the zero-bias region (3.90 at 401-410).

Xing0, NearX0 and ZB exclude each other (~20% of events, crossings < 14 other than −4..2 and > 390, are in none of them); giving
more than one of Xing0 / NearX0 / ZB / AllX stops the job. The limits are constants in `src/corral_class.h`
(`XNEAR_LO/HI`, `ZB_LO/HI`, `ZB_LO_591/HI_591`, `ZB_HI_OO`); the QA pages show ⟨N_trk⟩ and ⟨pT⟩ vs crossing per trigger class, before and
after the selection.

`-s Finalize` is special: see the end of this section.

#### Expert switches: split-track cleaners

These are expert-level switches that turn individual split-track cleaners (and the related two-track pair
cuts) off or on, or move their important cuts. `Raw` turns all of them off at once. `NN` is two digits, read as
0.NN. A value outside its sane range (given in the table) stops the job with a message; it is never clamped
silently. Cuts that are not listed are fixed constants (see README_SplitTracks573.md sec 18 for the like-sign
split-track ones).

| token | effect |
|---|---|
| **like-sign split tracks** | |
| `noLS` | turn off the whole like-sign split-track removal |
| `noRG` | turn off only the RadialGap path (the SL/SiSplitScore path stays on) |
| `removecutNN` | SL threshold 0.NN (default 0.18; sane range 0.05-0.60) |
| `skfNN` | SiSplitScore gate 0.NN (default 0.10; 0.05-0.95) |
| `radialgapNN` | RadialGap threshold 0.NN (default 0.45; 0.20-0.90) |
| `noMVTX` | turn off the third LS path (pairs with >= 2 matched MVTX layers, whatever the SL) |
| `nolooper` | turn off the looper veto |
| `looperNN` | looper veto relative momentum sum below 0.NN (default 0.08; 0.02-0.10) |
| `dpsNN` | pregate half-width: the pregate is centred on the split peak, (deta/0.040)^2 + ((abs(dphi) - dphi0)/w)^2 < 1, dphi0 = the azimuth difference the two fragments build up by R = 6 cm, w = NN/10 deg (default `dps20`; 1.0-4.0 deg). The third LS path (>= 2 matched MVTX layers) has a fixed threshold; `noMVTX` turns it off. |
| `tsepmYYPP` | two-track-resolution LS pair cut, sibling and mixed alike: reject abs(dy) < 0.YY and min over R = 0.30-0.78 m of abs(dphi*) < P.P deg (default `tsepm0620`; dy 0.02-0.10, dphi* 1.0-4.0) |
| `notsep` | turn off the two-track pair cut (`noLS` does not: it is a pair cut, not a split-track path) |
| **near-vertex two-track loss (LS and ULS)** | |
| `isepPPP` | near-vertex two-track pair cut, sibling and mixed alike, LS and ULS: reject abs(dy) < 1.0 and abs(dphi*(R = 3 cm)) < P.P deg (default `isep020` = 2.0 deg; 0.3-4.0). Sibling tracks at nearly the same phi near the vertex are lost out to abs(dy) ~ 0.8 (README_SplitTracks573.md sec 28-29); the PDF page "Near-vertex two-track loss" draws the cut on the loss. |
| `noisep` | turn off the near-vertex two-track cut |
| **opposite-charge split tracks** | |
| `noulstest` | turn off the opposite-charge veto |
| `ulstestNN` | opposite-charge veto at SiSplitScore 0.NN (default 0.05; 0.02-0.95) |
| **V0-daughter split partners** | |
| `nodau` | turn off the split-partner check of Lambda/Lbar daughters (see "V0 daughters" above) |
| **cross-crossing duplicates and mixing** | |
| `noXTF` | turn off the duplicate cleaner and the adjacent-TF mixing exclusion |
| `XTFclean` | cleaner non-strict (if neither copy matches the INTT timing, keep the better one; strict is the default) |
| `mixAdjTF` | allow mixing with adjacent TFs |
| `noTFdup` | keep collisions copied into overlapping TFs (default: skip the later copies; needs the Collect `bco` branch, no effect without it) |

#### Expert switches: other

| token | effect |
|---|---|
| **PID, masks and multiplicity class (README_PID.md)** | |
| `oldpid` | legacy PID: pi = dedx70s < 400 at any momentum, no p or K, split-track candidates = those pions (default: dedxStabilizer gates on dedxStab, pi then p (outside the K band) then K (outside the p band), all accepted tracks are split-track candidates) |
| `isovtxNNZZ` | isolated vertices only: skip every row (vertex) that has another vertex of the same run within +-NN crossings (absolute crossing bco+crossing, across TF boundaries) and abs(dz) < ZZ cm; copies of the same crossing are not neighbours (`noTFdup` territory). Test of track-to-vertex misassignment at high rate (README_ana573.md). NN 01-50, ZZ 01-30 cm. Default OFF |
| `AllSeg` | segment veto OFF: read every DST segment. The veto is ON by default (since 2026-10-13): the events of the (run, DST segment)s listed in `bad_segments.txt` are skipped before any processing (segCells keeps the segment with `veto` = 1 and only `nraw` filled); the file is `$CORRAL_SEGVETO`, else the one file of the production, `lists/<production>/bad_segments.txt` (`<production>` = the leading `anaNNN` of the `-l` list's folder name: `lists/ana578_79515/`, `lists/ana578A_ZB/` -> `lists/ana578/`; since 2026-10-26, before that one copy per list folder), and corral stops if it is missing. Made by `lists/make_bad_segments.C` from the segCells of a `Raw` (or `AllSeg`) run: segments below their run's live-fraction band (README_ana573.md). A new dataset therefore goes `Raw`, then `make_bad_segments.C`, then `ZB` (or the default) (README_ana578.md, "New-data procedure"). The old token `segveto` (the ON switch until 2026-10-13) is still accepted and changes nothing |
| `multivtx` | keep the events whose crossing has 2+ vertices. By default (since 2026-10-14) they are skipped: Collect branch `nvtxXing` > 1, either a second collision in the crossing or one collision split in two (`README_CollectTree_20261013.md`); about 11-12% of the events in run 81585. Skipped after the segment veto (info/count_events_skipped_multivtx); segCells `nmulti` counts them per segment either way; `hnvtxXing` and `hvtxntr2` (runner-up vertex tracks) are filled in the pre-pass. Trees made before 2026-10-13 have no `nvtxXing`: nothing is skipped and info/settings says so |
| `nosiphimask` | turn off the vertex-phi mask (default since 2026-10-21: the window [70,83) deg; ana573 also had [94,115), gone in ana578, README_SplitTracks578 A1) |
| `siphimaskall` | use all eight vertex-phi mask windows ([70,83), [94,115) and six small ones; a study option) |
| `nocmmask` | turn off the ana573 central-membrane mask (default: w in [-0.07,0.10), see above) |
| `cmmaskAABB` | the central-membrane mask window w in [-0.AA,0.BB) (each 0.00-0.20) |
| `nchLLHH` | multiplicity class: only events with LL <= N_ch <= HH (accepted tracks, `hntrk`) reach CalcRm, so siblings, mixing pools and hmult (r2) stay inside the class (default all events; LL 0-40, HH LL-99; e.g. `nch0607`). The loop's QA pages still see every event. |
| **event selections (diagnostics; they cost statistics)** | |
| `onlyfirsttf` | keep only the first event of each TF |
| `XingPos` | keep only the first event with crossing > 0 of each TF |
| **other** | |
| `ntpcNN` | track cut: at least NN TPC clusters (default 18; 10-40) |
| `nmixNN` | number of events per mixing group, all pair types (default 10; 2-50). Every event pair of a group is used once, so NN gives (NN-1)/2 mixed event pairs per event. |
| `noqual` | turn off the track fit-quality cut. Default since 2026-12-29: quality (chi2/ndf of the full track) < 5, for every track used in pairs; not applied to V0 daughters. Tracks above it are mostly TPC tracks joined to the wrong silicon hits: they make the charge-signed shoulder in dcaxy at 0.1-0.4 cm. Part of `Raw` and `ZB`; off for TPC-only sources |
| `nonotrk` | keep events without any accepted particle. Default since 2026-12-30: an event needs at least one accepted track or V0 in the pair lists. Vertices whose tracks all fail the cuts are mostly false ones (another vertex at the same z in the same TF, or far from the beam) and more frequent at high rate; they raised 1+R2 by a common factor. Part of `Raw` and `ZB` |
| `qualNN` | track quality < NN instead of 5 (2-50) |
| `dczNN` | track abs(dcaz) < NN/10 cm instead of 1.5 cm (sane 0.1-9.9). Under the dcaz peak lies a flat pedestal of tracks from other collisions, 3.5% of the tracks in abs(dcaz) < 1.5 at the 795xx rate and 7.6% at the 8158x rate (`ana573/CutFlow_ana573.C`) |
| `dxyNN` | track abs(dcaxy) < NN/100 cm instead of 1.5 cm; `dxyNNN` = NNN/100 cm, e.g. `dxy300` = 3 cm (sane 0.05-5.0). Tracks attached from other collisions point back 5-7x worse in xy than the vertex's own (rms 0.2-0.25 cm vs 0.037 cm; `ana573/CutFlow_ana573.C`); 0.10 cm keeps 98.5% of own tracks and removes about a quarter of the attached background |
| `qcut` | reject pairs with Q < 0.150 GeV |
| `548` | fine (dy, dphi) binning, 5 x 48 (default 32 x 36) |
| **acceptance box (studies)** | |
| `vzNN` | event abs(zvtx) < NN cm (default 16; 6-16). For physics the Zvtx range is chosen in Finalize (`fzNN`), not here. |

Watch for substring collisions when choosing a run string: `mixNoAdjTF` contains `NoAdjTF`,
`XTFcleanStrict` contains `XTFclean`, `noulstest` contains `ulstest`, `nolooper` contains `looper`, `nocmmask`
contains `cmmask`, `siphimaskallX...` (no `_`) contains `AllX`, any word containing `raw` means `Raw`, and any
word containing `nocross` turns off the crossing correction.

`-s Finalize` is special: instead of processing events, it runs Finalize (below). `-s Finalize_<tokens>`
also runs Finalize; its token `fzNN` sets the Zvtx range for physics: Finalize averages only the 2 cm Zvtx
slices inside abs(zvtx) < NN cm (default **8**; 2-16). The chunks keep every slice (abs(zvtx) < 16), so the
choice can be changed without rerunning. R2 per Zvtx slice is flat only at abs(zvtx) < ~6-8 cm
(README_SplitTracks573.md sec 30); the output names record the tokens (`corral_Finalize_fz16.*`).
A bin-zvtx enters the Zvtx average only if N_exp = nevt rho2(M) >= N_min (PairTypes.h; env `FINALIZE_NEXPMIN`)
and rho2(M) >= 0.3 x the bin's largest rho2(M) over the slices (partial-acceptance edges such as the
central-membrane mask; env `FINALIZE_MFRAC`, 0 = off; README_SplitTracks573.md sec 38). The log counts both.
The R2 uncertainties come from subgroups of chunks (2026-12-30): one chunk each for the frequent pairs, several neighboring
chunks joined for the rare ones, chosen per pair type from the mixed pairs per bin (at least 25 subgroups; the log line
"step 3 pairtype" gives the number). The chunk files stay as they are. Env `FINALIZE_SUBGROUPS`=N fixes the number for all
pair types, 0 = one chunk per subgroup.

**Correction to rate 0 and a fully live TPC** (2026-12-31): 1+R2 depends weakly on the collision rate and on the dead part of the TPC, by the
same factor for all pair types. If the table `lists/<src>/correction.txt` exists, the sibling pairs of every chunk are multiplied by
exp(-(b rate/100kHz + cS dead_S + cN dead_N)) before the chunks are added; R2, C2, C(Q) and their errors follow (C(Q)/(1+r2) hardly changes).
Without the table nothing is corrected. The table is made per production from a fit of ln(1+r2) of h+h- and is not in the repository; its lines are
`coef b cS cN` and, for every chunk, `chunk <run set> <chunk> <rate in kHz> <dead_S> <dead_N>` (e.g. `chunk ana591pp_79433 0 97.9 0.0148 0.0206`).
The factors used are kept in `work/hRateLiveCorr`. Env `FINALIZE_CORR`=0 turns it off; Raw and ZB sets are never corrected. The log says ON or OFF.

**Systematic errors** (2026-12-31): with the correction on and a table `lists/<src>/systematics.txt` (not in the repository), every result hX at the
top level of the root file has a copy hX_sys (e.g. `hR2Cdphi_1_0_sys`): same values, systematic errors. Draw hX_sys first with "E2" (boxes), then hX.
One line per pair type, `syst <particle 1> <particle 2> <% of 1+R2> <% of C(Q)/(1+r2)>`; the first number = what is left between the run epochs after the
correction. It is one factor per pair type, common to all bins: R2: s(1+R2), C(Q): s C(Q), C2: s x sibling pairs; it does not average down in
projections. The sizes are kept in `work/sysR2_<k>`, `work/sysCQn_<k>`, the correction used in `work/rateLiveCorrection`.

### A full production

Everything belonging to one dataset (for example `ana532`) uses the dataset name as its folder, see
"Data layout" below.

1. **Make job lists** from a Collect production directory, about N events per list:
   ```sh
   Corral/lists/make_lists.bash /path/to/collect_dir 1000000 <dataset>
   ```
   This writes `lists/<dataset>/` with `list_NN.txt`, `manifest.txt`,
   `lists_summary.txt` and `segment_entries.txt`. Each list holds contiguous segments of one run, so the
   chunks follow the data-taking time order. `<dataset>` defaults to the name of the Collect directory.
   The Collect files may sit in the directory itself or in run-number subfolders (`<collect_dir>/<run>/`).
   An optional 4th argument keeps only some runs, so one production can be split into run groups.
   ana573 is split this way: `ana573_795xx` (runs 79514-79516), `ana573_8156x` (81566) and `ana573_8158x`
   (81584-81586), with plain `ana573` for all runs together:
   ```sh
   Corral/lists/make_lists.bash /rs/rs_grp_rhi/sPHENIX/ana573 10000000 ana573_8158x 81584,81585,81586
   ```
   If `lists/<dataset>/segment_entries.txt` already exists, it is used and nothing is recounted. For
   all-runs `ana573`, join the run groups' `segment_entries.txt` into it first.

   **Good-file lists.** These lists hold every file, which is what the first (`Raw`) pass needs to make
   `bad_segments.txt`. Once that file exists, and before any vetoed pass (default, `TightDCA`, `ZB`, ...), run
   ```sh
   Corral/lists/make_good_lists.bash <dataset> [<dataset> ...]
   ```
   It keeps the full lists in `lists/<dataset>_Raw/` (a real folder, not a link) and remakes `lists/<dataset>/`
   without the files whose segments are all bad. Partly bad files stay in; corral skips their bad segments. The
   chunks are balanced on good events. `run_m_array.bash` then uses the full lists for `Raw`/`AllSeg` and the
   good-file lists for everything else.
   Run it again after `bad_segments.txt` changes: the good-file lists are remade from the full lists in `lists/<dataset>_Raw`. It
   refuses a dataset that already has chunks made with its good-file lists.
   Runs in which a part of the TPC switches off and stays off: put `run segment` (first segment after the loss) in
   `lists/<production>/tpc_steps.txt` before running `make_bad_segments.C`. Each part of the run is then judged against its own
   level, and `make_good_lists.bash` makes two datasets, `<dataset>` (before) and `<dataset>b` (after). The input file that contains
   the step is in neither, so no chunk mixes the two.
2. **Run one job per list** as a SLURM array (the partition and time limit in the scripts are set for the
   WSU grid; adjust them for your site):
   ```sh
   Corral/run_m_array.bash <dataset> [array-range]
   ```
   The binary is snapshotted first, so every task runs the same code. The run scripts keep jobs off the
   hax* and rpr* nodes by default (`EXCLUDE="..."` replaces the list, `EXCLUDE=` allows every node). Outputs go to
   `root/<dataset>/chunks/corral_NN.root`, and the same under `pdf/` and `log/`.
   A **variant** of the dataset (the same lists with a run string) is
   `CORRAL_VARIANT=<name> CORRAL_RS=<runstring> Corral/run_m_array.bash <dataset>`: outputs go under `<dataset>_<name>/`, and `lists/<dataset>_<name>` is made as a link to the
   dataset's lists, so Finalize runs with `-d <dataset>_<name>`. For example, everything off:
   `CORRAL_VARIANT=raw CORRAL_RS=noLS_noulstest_noXTF_noTFdup_nolooper_notsep_noisep_nocross`.
   **Why two scripts.** With 140-170 chunks at once reading the same run from the shared network
   disk (/rs on the WSU Grid System), each chunk used under a minute of CPU per hour and took 2-11 h instead of ~1 h: the nodes
   sat waiting for the disk. The disk is slow per read request, not per MB, and corral reads every file
   several times (pre-passes plus the main loop) in many small requests. The same pass from local disk is
   30-40x faster. So:
   - `run_m_array.bash` submits the chunks. Each task copies its list's files to the node's local `$TMPDIR`
     (4 at a time, one big sequential read per file), runs corral there, and deletes the copy when the task
     ends, however it ends. A chunk now takes ~35 min, ~5 min of it copying. A task needs its input size
     (~12 GB per 10M events) plus 5 GB free; if that is not there it fails with `LOCALCOPY FAIL`: resubmit
     that array range. `CORRAL_LOCAL=0` reads the files in place, as before.
   - `run_throttle.bash <maxrun> <array jobid> ...` limits how many chunks copy from /rs at once. Submit
     the arrays with limit 1 each (e.g. `0-27%1`), then start it (e.g. `100`). It submits itself as a
     small SLURM job. Every 10 min it shares `<maxrun>` running tasks among the arrays that still have pending
     ones (`scontrol ... ArrayTaskThrottle`), so about `<maxrun>` chunks run until the work runs out. A slow
     chunk holds only its own slot. It ends by itself when all the arrays are done (log:
     `log/throttle/throttle_<first jobid>.log`). Use 100: a copy takes ~20 s unless many chunks start at the same moment, so the cap ramps up by `RAMP` (30) every 10 min. Each array gets at least 2 slots, or at least 1 when there are too many arrays for 2 each under the current cap.

   There is no single whole-dataset job: a dataset is always run as chunks.
3. **Finalize**, as a SLURM job (about 5 min, under 1 GB):
   ```sh
   Corral/run_finalize.bash <dataset>                  # abs(zvtx) < 8 cm for the physics (fz08)
   Corral/run_finalize.bash <dataset> Finalize_fz16    # the whole zvtx range
   Corral/run_finalize.bash ana573_795xx ana573_8156x ana573_8158x ana573    # one job per dataset
   ```
   It reads `lists/<dataset>/` and `root/<dataset>/chunks/`, runs in a
   scratch directory on the worker node and writes `root/<dataset>/corral_Finalize_<dataset>.root`,
   `pdf/<dataset>/corral_Finalize_<dataset>.pdf` and `log/<dataset>/corral_Finalize_<dataset>.log`
   (`corral_Finalize_fz16_<dataset>.*` for `Finalize_fz16`; the dataset in the name since 2026-10-19, so
   downloaded files can be told apart; older sets have `corral_Finalize.*`). The binary is snapshotted first; `FINALIZE_NEXPMIN` / `FINALIZE_MFRAC` are passed on.
   By hand, in a work directory with `root/` and `pdf/`: `corral -d <dataset> -s Finalize` writes to
   `./root` and `./pdf`.
   Finalize also writes the tree `work/chunkStats`, one entry per chunk (run, chunk, events, occupancy =
   mean raw vertices per TF of the events used), with the multiplicity moments from each chunk's hmult,
   for |zvtx| < 8 cm ([0]) and all zvtx ([1]): per pair type 1+r2 and its error, f2 (pairs per event),
   <n1>, <n2>, P0; per particle <n>, P0 and P(n); and the totals over pi/K/p, over pions and over h+-
   (<N>, f2, R2 = f2/<N>^2); per pair type the integrals of the chunk's C2(dy,dphi), C2C and dC2C = C2C - C2
   (`C2int`, `C2Cint`, `dC2Cint`, pairs per event; dC2C = pairs added by the crossing correction). Pair-type names are in the tree's UserInfo. The whole-sample totals, with
   subgroup errors, are in the log and in `work/R2tot_*`.
   Each chunk file also holds the tree `segCells` (TPC acceptance vs time): one entry per (run, DST segment,
   ~8.5k events) with nevt, ntrk (accepted charged tracks, the hphieta list) and `fee[624]`, the TPC hits of
   those tracks per FEE: cell = tpcsector*26 + feeMap (tpcsector = 2*sectorId+side, side 0 = South z<0; feeMap
   0-25 = TPC_FEE_CHANNEL_MAP index, R1 0-5, R2 6-13, R3 14-25). A hit's FEE = that of the nearest pad in
   (tpcsector, layer, tpcarclen*2mm / pad radius) from `tpcFeeMap/tpc_pad_fee_map_all.txt` (read at run time;
   made at SDCC from the CDB, 2026-10-12). tpcarclen is the distortion-corrected phi, so hits at FEE edges can
   land in the neighbour. Chunk files made before 2026-10-12 hold `hits[1152]` (a generic grid, 24 tpcsector x
   3 modules x 2 layer halves x 8 angle slices) instead; `ana573/SegCellsView_ana573.C` reads both.
   Since 2026-10-12 segCells has one entry for every segment read (also those `segveto` skips: `veto` = 1)
   and per-segment QA sums: `nraw` (rows read), `nvtx` (raw vertices per TF, summed over nevt), `sumpt`,
   `sumntpc`, `sumadcaxy`, `sumadcaz` (summed over ntrk), `nid[6]` (identified pi+ pi- K+ K- p pbar) and
   `nv0[3]` (K0S, Lambda, Lbar in the pair mass window). Since 2026-10-20 also `r2sums[6]`: h+h- multiplicity
   sums of the events given to CalcRm with |zvtx| < 8 cm (as chunkStats): N, sum n+, sum n-, sum n+n-,
   sum n+(n+-1), sum n-(n--1), so per segment (or pooled segments) 1+r2 = <n+n->/(<n+><n->) and the like-sign
   <n(n-1)>/<n>^2.
   **Run record `info/`** (chunk files since 2026-10-12): text objects `runstring`, `settings` (every switch
   and cut value, one per line), `list`, `segveto` (mask file and number of segments) and `code` (git commit
   of the source, `-dirty` if it had uncommitted changes, and build time; stamped at build time by
   `corral_version.cmake`), counters `count_*` (rows read, rows skipped as TF copies / by segveto / by isovtx,
   events outside the crossing selection, events reaching the track loop) and cut values `cut_*`. Read
   one with `f->Get("info/settings")->GetTitle()`.
   **Finalize front pages:** a title page (left: the chunks' `info/`, event counts, a red line for every chunk
   that disagrees; right: contents and the pair-type list), then the QA histograms summed over the chunks
   with every cut drawn (events and vertices with the event flow, tracks, dE/dx PID with the KFP gates, V0
   mass peaks with the pair window), then two pages versus DST segment in time order (events/rows,
   vertices per TF, tracks per event, <pT>, <ntpc>, <|dca_xy|>, <|dca_z|>, TPC live fraction all/South/North
   with the segveto rule from `src/SegLive.h`, identified particles and V0s per event; segveto segments
   shaded, run boundaries dashed). Then the pair-type pages as before. The root file gets `info/` (the
   chunks' texts, the counters summed, plus `chunks` and `finalize`), `work/qa/` (the summed QA histograms)
   and `work/segQA` (the per-segment table of the vs-segment pages, live fractions included).
   The crossing correction follows the chunks: a `nocross` production stays uncorrected in Finalize too.

### Where things are looked for

The project directory (holding `lists/` and `root/` for Finalize, with `../dedxStabilizer/` next to it for the dE/dx gates)
defaults to the source directory `corral` was built from. Set `CORRAL_DIR` to use another one. The run scripts find their own
directory, or use `CORRAL_DIR` if it is set, and pass it on to the SLURM jobs.

## Data layout

Outputs are kept per dataset, so that productions never mix:

```
lists/<dataset>/                    job lists (made by lists/make_lists.bash)
root/<dataset>/corral_Finalize_<dataset>.root
root/<dataset>/chunks/              one file per job list
root/<dataset>_<variant>/           the same for a variant (run_m_array.bash CORRAL_VARIANT=; lists/<dataset>_<variant> -> <dataset>)
DATASET_<dataset>.md                what the dataset is: trees, events, runs, job IDs (in the Corral
                                    directory itself, so it survives when a superseded dataset is deleted)
pdf/<dataset>/, log/<dataset>/      the same structure
root/Development/, pdf/Development/, log/Development/   study and test outputs
```

The input trees at WSU are in `/rs/rs_grp_rhi/sPHENIX/<dataset>/`. None of these output folders are in
the repository.

## Code layout

| file | contents |
|---|---|
| `src/corral_main.cxx` | command line, help text |
| `src/corral_utils.cxx` | input chain, run-string parsing, defaults |
| `src/corral_loop.cxx` | the event loop: track and V0 selection, split-track and duplicate removal, QA histograms, PDF pages |
| `src/CalcRm.cxx`, `.h` | pair filling (sibling and mixed), correlation functions per zvtx bin, C(Q) |
| `src/corral_finalize.cxx`, `finalize_hists.h` | Finalize and its configuration |
| `src/FinalizeQA.h` | Finalize's title page, QA pages, vs-segment pages, reading `info/` of the chunks |
| `src/SegLive.h` | TPC live fraction per segment from segCells (used by Finalize and `lists/make_bad_segments.C`) |
| `src/CrossingCorrect.h`, `ZvtxAverage.h` | crossing correction and zvtx averaging, shared by CalcRm and Finalize |
| `src/PairTypes.h` | the pair-type table and the per-type minimum expected pairs |
| `src/fluct_common.h`, `corral_class.h` | shared definitions (species and particle tables, PID caps and pT minima, the SiPhiMask windows, the V0 mass peaks); `NOCORRELATIONS` in `corral_class.h` skips all pair work (fast QA runs) |
| `ana573/SplitTrackTypes_ana573.pdf` | pictures of each split / duplicate case the ana573 default removes, the notch, and the central-membrane hole with its mask (3 pages) |
| `ana573/SplitTrackLogic_ana573.pdf` | flowchart of every removal decision in processing order, with the fractions removed (3 pages) |

## The name

- A corral is the pen where cattle or horses are rounded up and held before you work with them. That is
  what the code does: it rounds up the particles of each event into species (pions, K0S, Lambda, ...) and
  pairs them.
- The event-mixing buffer is literally a holding pen: NMIX events are kept corralled together until the
  mixed pairs are formed.
- **CORR**elation an**AL**ysis -> C-O-R-R-A-L.
