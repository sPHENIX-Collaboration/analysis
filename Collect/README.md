# Collect

`Collect` is a Fun4All `SubsysReco` module for sPHENIX analyses. In a
single pass over each event it writes out:

- a **track tree**, with per-track kinematics, quality flags, dE/dx
  (multiple estimators), and optional calorimeter-tower-energy-around-track
  grids, and
- a **V0/decay tree**, built from `KFParticle` K-short / Lambda / anti-Lambda
  candidates, with full daughter-track linkage back to the track tree.

The default mode of operation uses the fully reconstructed Si+TPC tracks
and vertices of the official track production. Daughters of these V0s
need MVTX hits, so the V0 transverse decay length reach is ~3-4 cm. Instead,
the user may do **TPC-only tracking** by changing one boolean switch in the
call to the example macro (`TpcOnlyTracks`, its 5th argument, default
`false`). This extends the V0 decay length acceptance beyond
30 cm. More details on TPC-only tracking are in the section
[TPC-only tracking](#tpc-only-tracking) at the
bottom of this README.

The tree written by Collect is intended to support both spectra and correlations
analyses. Both whole-acceptance correlation functions, e.g. R2(dy,dphi), and
femtoscopic correlation functions, e.g. C(Q), can be built for arbitrary pair
species and charges from these trees. This is possible because the trees carry
per-track tracking-hit bitmasks and cluster keys, which support sensitive
identification and removal of split tracks — a single real particle mistakenly
reconstructed as two separate tracks, which does real damage to C(Q) and R2
near (dy,dphi)~(0,0).

Each tree row is one beam crossing that has a reconstructed vertex. Every track
in that crossing that passes the track-quality floor (ntpc, nmvtx, nintt, pT) is
written, whether or not the vertex finder attached it to the vertex; tracks that
are daughters of a found V0 are always saved, even if they fail the floor.
Collect applies NO DCA selection: each track carries its 3D DCA to the row's
vertex (`dcaxy`, `dcaz`), and `primary==1` means only that the vertex finder
attached it to that vertex. Choose any DCA cut downstream (e.g. Corral's
AcceptTrack). Note the finder's attachment is loose, especially in z: in run
81585, ~22% of attached tracks have |dca_z| > 1.5 cm.

V0s are reconstructed by KFParticle already quite cleanly, since KFP's own V0
cuts are applied in the F4A macro itself. The mass windows intentionally leave
enough room on either side of the peak to perform sideband subtraction and
remove the backgrounds visible in the V0 invariant-mass plots.

A few extra things Collect does to keep the trees clean:

- **Duplicate-V0 cleanup**: if two reconstructed V0s in the same crossing
  share a daughter track, only the better-fit one (lower chi2/ndf) is kept.
- **One-vertex-per-crossing**: when several reconstructed vertices land in
  the same beam crossing (real pileup, or a split-vertex artifact), Collect
  keeps only the "hottest" one — the vertex with the most attached tracks —
  so tracks and V0s are never double-counted across near-duplicate vertices.
  The row records `nvtxXing` (vertices found in that crossing) and `vtxntr2`
  (the runner-up vertex's attached-track count), so analyses that are
  confused by >1 collision per crossing (e.g. correlation functions) can skip
  rows with `nvtxXing>1`. (Not to be confused with `nvtx`, the vertex count of
  the whole trigger frame.)
- **Split-track bookkeeping**: persisted per-track hit masks and cluster
  keys let downstream analysis recompute a STAR-style Splitting Level for
  any pair, sibling or mixed-event, to identify a split track — a single
  real particle mistakenly reconstructed twice — and remove the extra stub
  from the event.

## How to Build

`Collect` is a standard sPHENIX autotools package (`configure.ac` /
`Makefile.am`), meant to be built against an sPHENIX offline software
environment.

**Requires dedxStabilizer.** `libcollect` links the dedxStabilizer node library (`libdedxstab_io`), so build and
install [`../dedxStabilizer`](../dedxStabilizer) (section 3.3 of its README) into the same `$MYINSTALL` first.
Collect writes the stabilized dE/dx of each track to the `dedxStab` branch when `DedxStabilizer` runs before it in
the macro; without it `dedxStab` is -999 and everything else is unchanged.

```sh
# Inside an sPHENIX environment (OFFLINE_MAIN and MYINSTALL set, e.g. via
# `source setup.sh <build>` from sPHENIX's cvmfs area or your own build):

git clone https://github.com/sPHENIX-Collaboration/analysis.git
cd analysis/Collect

sh autogen.sh
mkdir build && cd build
../configure --prefix="$MYINSTALL"
make
make install
```

This installs `libcollect.so` (and `Collect.h`) into `$MYINSTALL`. A
`do_build.sh` convenience script wraps the same steps:

```sh
sh do_build.sh
```

## How to Run

Load the library and register `Collect` as a `SubsysReco` in your Fun4All
macro, after the tracking/KFParticle reconstruction chain. If you want
calorimeter information, register it after the calorimeter tower geometry
has been loaded (`Collect::InitRun()` looks for the tower geometry on the
node tree; without it Collect prints a notice and runs without calo info):

```cpp
#include <collect/Collect.h>
R__LOAD_LIBRARY(libcollect.so)

...

Collect *myCollect = new Collect("myCollect");
myCollect->setVerbosity(0);
myCollect->setSegment(segment);
myCollect->setRequireXingZero(ReqXing0);
myCollect->setAddTowersToTrackTree(collectAddTowersToTrackTree);
myCollect->outfileName(collFile.c_str());
se->registerSubsystem(myCollect);
```

A complete example macro is in
[`macros/Fun4All_Collect.C`](macros/Fun4All_Collect.C):
the one we use for our V0 production on the ana591 DSTs (run3pp and run3oo).
It shows reading the DST_TRKR_TRACKS + DST_TRKR_SEED pair, the KFParticle
setup and cuts for KS, Lambda and anti-Lambda, the Collect setup, and the job
provenance tree (CDB tag and payloads, input files) written into the Collect
output file. See the note at its top about the KFParticle version.

```sh
# Si+TPC tracks (default), first 1000 events, KFP trees saved too
root -b -q 'Fun4All_Collect.C("<DST_TRKR_TRACKS .root or list>", 1000, "out/", true)'
# the same with TPC-only tracks (see the last section)
root -b -q 'Fun4All_Collect.C("<DST_TRKR_TRACKS .root or list>", 1000, "out/", true, true)'
```

The macro chooses its KFParticle cut set from the track mode and the input
path (`run3pp` or `run3oo`) and prints it as `CUT MODE: ...`:

| | Si+TPC (default) | TPC-only (`TpcOnlyTracks = true`) |
|---|---|---|
| pp (run3pp) | `pp_SiTPC` | `pp_TPConly` |
| O+O (run3oo) | `OO_SiTPC` | `OO_TPConly` |

Each set is the S/sqrt(N) optimum on a full ana591 run (pp 81585, O+O
82703) with the stabilized dE/dx PID; the values are in `applyCutSet()` in
the macro. With `ApplyCutSets = false` in the macro only the baseline DIRA
cut is applied (the floor of the derivation samples: 0.98 pp Si+TPC, 0.97
O+O Si+TPC, 0.95 TPC-only), for cut-derivation samples.

Stabilized dE/dx ([`../dedxStabilizer`](../dedxStabilizer)): give the
production's calibration table, its segment status file, and the gates file
as the last three macro arguments. Segments without a calibration are then
dropped before the job starts (`DedxSegmentStatus.h` from
`dedxStabilizer/scripts`, next to the macro or on `ROOT_INCLUDE_PATH`),
`DedxStabilizer` runs before KFP, and KFP's PID cut uses the stabilized
dE/dx with those gates. All three empty: KFP cuts on the raw dE/dx with its
built-in bands.

```sh
root -b -q 'Fun4All_Collect.C("<DST list>", -1, "out/", false, false, "<table>.root", "<status>.txt", "<gates>.root")'
```

Provenance: besides the library's `provenance` tree, the Collect file holds
`TNamed` records of what made it: `Tracks`, `KFPcutSet`, `Dataset`
(collision, run, segments, tracks), `ProductionTag` (tag, output name, CDB
tag, release, macro), `KFPcuts_KS` / `_LA` / `_AL` (every KFP selection
setting, as `key=value; ...`, written by `KFPCutRecord.h` from the setter
calls themselves), `DedxCalibration` (dE/dx, gates, table, status files),
and `CollectTrackFloors` (Collect's own track-row selection). The CDB global
tag is taken from the input DST name; the macro stops if it cannot find one.

- `setSegment()` records the input segment number in the output tree, for
  bookkeeping across batch jobs.
- `setRequireXingZero()` restricts output to bunch-crossing-zero vertices.
- `setAddTowersToTrackTree()` enables the calorimeter-tower-around-track
  energy grid on the track tree; when `false` (the default), extra dE/dx
  branches are booked instead and track-quality cuts are looser.
- `setAddCaloSums()` (default `true`) books the event-level calorimeter
  energy sums (`etotem`, `etotih`, `etotoh`, `etotioh`, `etotepd`). Set it
  `false` when the job reads no calorimeter DSTs.
- `setTrackMapName()` / `setVertexMapName()` (defaults `SvtxTrackMap` /
  `SvtxVertexMap`) choose the track and vertex maps Collect reads. They must
  be the same maps KFParticle reads (`setTrackMapNodeName()` /
  `setVertexMapNodeName()`), so that V0 daughter ids index into the same
  tracks.
- `setSiliconFloors(nmvtx, nintt)` overrides the silicon part of the
  track-row floor (defaults Nmvtx >= 2, Nintt >= 1; a negative value keeps
  the default).
- `setTpcOnlyTracks()` (default `false`): for tracks fitted TPC-only
  (`PHActsTrkFitter::forceTpcOnlyFit`) from Si-TPC matched seeds. The
  silicon seed a track was matched to is ignored - the fit used none of its
  clusters - so `nmvtx` = `nintt` = 0, no MVTX/INTT bits in `layermask`, no
  `siclukey`; the silicon floors are 0 (overrides `setSiliconFloors`).
  Used by TPC-only tracking (last section).

Input track versions: Collect works with `SvtxTrack_v4` and earlier (seed
pointers on the track) and with the slimmed `SvtxTrack_v5` tracks of the
ana578 production, which carry only seed ids. For v5 the silicon and TPC
seeds are looked up by id in `SiliconTrackSeedContainer` /
`TpcTrackSeedContainer`, so hit counts, dE/dx, `layermask`, `siclukey` and
the `tpc*` per-layer branches are filled the same way for both.

## Vertex ids of tracks not used in a vertex fit

`PHSimpleVertexFinder` (coresoftware up to at least 34dd4a734) gives every
track of a crossing that no vertex lists (not used in a vertex fit) the id
of a vertex of that crossing, without adding it to the vertex's track list:
at any distance in z, and not always the nearest vertex (the loop stores the
signed dz, so a first vertex with dz < 0 blocks the others).
`PHActsVertexPropagator` then moves the track to that vertex.
`GlobalVertexReco` (run by the macro in Si+TPC mode) gives tracks still
without a vertex id the id of a vertex of any crossing. Collect's
`primary`, `vtxntr`/`vtxntr2` and hottest-vertex choice read
`get_vertex_id()`, so they include these tracks.

`TrackVertexAssocFix` (in `libcollect`) redoes these ids: each track that
no vertex lists (with another vertex id or none) gets the vertex of its
crossing nearest in z (z at the closest transverse approach to the vertex),
if within `setMaxDz` (1.5 cm), otherwise no vertex.
Tracks a vertex lists are not changed. The macro runs it before KFP and
Collect in both modes (`FixLeftoverVertexIds = true`); `PropagateFixedTracks`
(default false) also re-runs `PHActsVertexPropagator` after it.

O+O run 82674 segment 0, 100 time frames, tracks with ntpc >= 20,
nmvtx >= 2, nintt >= 1, pT > 0.1 GeV:

| | as produced | with the fix |
|---|---|---|
| in their vertex's track list | 55.8% | 55.8% |
| vertex id but not listed | 38.3% (70% of them > 1.5 cm in z) | 15.6% (0.3%) |
| no vertex id | 5.9% | 28.6% |
| `primary==1` with \|dcaz\| > 1.5 cm | 33.7% | 0.0% |

KFP does not read the track vertex id. Re-propagating moves the changed
tracks by less than 1 cm in z and leaves the listed ones unchanged. This is
a workaround until the vertex finder is replaced.

## Skipping frames with corrupted INTT data

In a few trigger frames one INTT ladder has ~700 to 3000 clusters (normally
less than ~250, pp and O+O; clusters on seeds, as kept in the DSTs). Such a
frame can have up to 40k tracks (normally a few hundred), often in a crossing
without a vertex. KFParticle needs days for it, so the job hangs. The bad
frames come in short bursts; some have a normal number of tracks.

`CrossingTrackLimit` (in `libcollect`), run before KFP and Collect, skips the
whole frame if

- an INTT ladder has more than 500 clusters (`maxInttLadderClusters`, pp and
  O+O). This is not a multiplicity cut: busy O+O frames spread over all ladders;
- or, pp only, any crossing has more than 2000 tracks (`maxTracksPerCrossing`).

0 = no limit. Temporary, until the cause is fixed upstream.

Written to the Collect file:

- `hnclusInttLadder` (2D): clusters per INTT ladder and frame, for all 56
  ladders (x: layer 3 = 0-11, layer 4 = 12-23, layer 5 = 24-39, layer 6 =
  40-55). `hnclusInttMax`: the hottest ladder of each frame.
- `hntrkXingVtx`, `hntrkXingAll`: tracks per crossing with a vertex, and per
  crossing with at least one track.
- `skippedFrames` (tree, one row per skipped frame): `segment`, `evt`, `bco`,
  `reason` (bit 0 INTT ladder, bit 1 tracks in a crossing), `ntrk`, `nvtx`,
  `xing`/`ntrkXing` (crossing with the most tracks), `ntrkXingVtx`, `nmvtx`,
  `nintt`, `ntpc`, `inttLayer`/`inttPhi`/`ninttLadder` (hottest ladder).
- `frameCounts` (tree, one row per input segment): frames `seen`, `skipped`.
- `CrossingTrackLimit` (TNamed): the limits, total frames seen and skipped.

The histograms are filled before the cut, with logarithmic count bins from
0.5 to 1e6.

## TPC-only tracking

### Why

In the default mode, KFParticle and Collect use the Si+TPC tracks of the
official production. V0 daughters need MVTX hits (Nmvtx >= 2), so V0s that
decay beyond ~3-4 cm in the transverse plane are lost. In TPC-only mode,
every TPC seed is fitted with its TPC clusters only, and the vertices are
found again from these tracks. This extends the V0 decay length reach
beyond 30 cm. The TPC-only cut sets allow transverse decay lengths up to
80 cm (`maxDecayLengthXY_TPConly`, the outer edge of the TPC; in practice the
daughters' TPC hit floor limits the reach first). Up to the ana585 passes
this limit was 30 cm (`setDecayLengthRange_XY(..., 30)`), which cut the
TPC-only K0S off sharply at 30 cm; output made before ana591 has this cut.
The Si+TPC sets now stop at 5 cm (`maxDecayLengthXY_SiTPC`, was 30 cm):
their daughters need MVTX and INTT hits, so real V0s end at ~3-4 cm and
candidates further out are fakes. On the same events (O+O run 82674, ~198k events, cut sets `OO_SiTPC` and
`OO_TPConly`), TPC-only tracking finds 4x more KS and 7-10x more Lambda and
anti-Lambda than Si+TPC:

| transverse decay length [cm] | 0-1 | 1-2 | 2-3 | 3-4 | 4-7 | 7-11 | 11-15 | 15-20 | 20-30 |
|---|---|---|---|---|---|---|---|---|---|
| pp Lambda, Si+TPC | 3299 | 2119 | 911 | 75 | 4 | 0 | 6 | | |
| pp Lambda, TPC-only | | | 1654 | 2120 | 5691 | 6216 | 3980 | 2559 | 2016 |

(pp run 79513, 100 chunks; fitted signal per bin.) The two samples hardly
overlap: Si+TPC V0s end at ~3 cm, TPC-only V0s start at the decay-length
floor of their cut set (1.2-4 cm). So TPC-only tracking adds acceptance; it
does not replace the default mode. The price: TPC-only pointing and momentum
are worse, so the mass peaks are 1.5-2.5x wider, skewed, and shifted at low
pT (KS ~15 MeV low), and the backgrounds are higher.

### How to run

Pass `true` as the 5th argument (`TpcOnlyTracks`) of the example macro:

```sh
root -b -q 'Fun4All_Collect.C("<DST_TRKR_TRACKS .root or list>", <nEvents>, "<outDir>/", true, true)'
```

Requirements:

- **coresoftware PR 4505**
  ([sPHENIX-Collaboration/coresoftware#4505](https://github.com/sPHENIX-Collaboration/coresoftware/pull/4505)),
  until it is in a release: with it, `PHActsTrkFitter` takes the beam
  crossing of a track with no silicon seed from its TPC seed (otherwise 0),
  and `PHActsVertexPropagator` gets `setVertexMapName()`. Build `trackreco`
  from the PR into its own install area and put it first in
  `LD_LIBRARY_PATH` and `ROOT_INCLUDE_PATH`. The macro stops with an error if
  `setVertexMapName()` is missing.
- Collect from this repository (`setTpcOnlyTracks`, and the
  `TpcOnlySeedDedup` module in `libcollect`). It builds against the release;
  it does not need the PR.
- It is slower than Si+TPC: ~2 s/event in pp and ~15 s/event in O+O, most
  of it in the fit.

### What the macro does with `TpcOnlyTracks = true`

As in M. Mitrankova's StrangeBaryonRatios TPC-only macro
(`StrangeBaryonRatios/macro/TPC_only`), all from DST_TRKR_SEED; the
DST_TRKR_TRACKS files are only used to find their SEED partners, and the
production Si+TPC tracks and vertices are not read:

1. `PHTpcDeltaZCorrection` on the clusters (not stored in the SEED DST).
2. `TpcOnlySeedDedup` (Collect) on `SvtxTrackSeedContainer`: a TPC seed
   matched to several silicon seeds appears once per match (in O+O ~36
   entries per TPC seed). The TPC-only fit below uses only the TPC seed and
   the crossing, so the copies with the same TPC seed, crossing (and
   crossing estimate, when the crossing is not set) and silicon/no-silicon
   status give the same track, and step 4's PHTrackCleaner keeps at most
   one of them. They are erased before the fit; the first is kept. Tracks,
   vertices and V0s are the same with and without it (checked event by
   event, pp and O+O); the fit runs ~3.5x (pp) to ~17x (O+O) faster.
3. `PHActsTrkFitter` with `forceTpcOnlyFit(true)` and no micromegas on the
   production Si-TPC matching output, `SvtxTrackSeedContainer`: the matched
   seeds and the unmatched TPC seeds. Only TPC clusters enter the fit; a
   matched seed keeps the beam crossing of its silicon (INTT) seed, an
   unmatched one takes it from the TPC seed (PR 4505). Tracks go to the
   default `SvtxTrackMap`.
   The TPC distortion corrections (module edge, static, average) are
   switched OFF for the fit (they stay on in Si+TPC mode); see below.
4. `PHTrackCleaner` (pp mode): one track per TPC seed - of the copies of a
   TPC seed matched to several silicon seeds, the one with the best
   chi2/ndf - and tracks with chi2/ndf > 300 dropped. It only works on
   `SvtxTrackMap`, which is why TPC-only mode uses the default node names.
5. `PHSimpleVertexFinder` on these tracks (no MVTX requirement), into
   `SvtxVertexMap`. No `Global_Reco()` in this mode (KFParticle runs with
   `dontUseGlobalVertex`, Collect does not read `GlobalVertexMap`).
6. `PHActsVertexPropagator` on these tracks and vertices.
7. KFParticle (KS, Lambda, anti-Lambda) with `useTPConlyTracks(true)` (no
   MVTX/INTT states on a daughter), MVTX/INTT floors 0, and the TPC-only
   cut sets (`pp_TPConly` for pp, `OO_TPConly` for O+O; see the table in
   "How to Run"). `OO_TPConly` also requires >= 26 TPC states per daughter.
8. Collect with `setTpcOnlyTracks(true)`.

### TPC distortion corrections

Following M. Mitrankova (StrangeBaryonRatios TPC-only macro), the TPC-only
fit runs with `G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS`,
`ENABLE_STATIC_CORRECTIONS` and `ENABLE_AVERAGE_CORRECTIONS` set to false:
the distortions are already accounted for upstream, so enabling them again
corrects twice. On the same pp events (run 79513, 100 chunks, cut set
`pp_TPConly`; Lambda yields by sideband subtraction), switching them off:

| anti-Lambda/Lambda vs pT [GeV/c] | 0.4-0.7 | 0.7-1.0 | 1.0-1.3 | 1.3-1.6 | 1.6-2.0 | 2.0-2.5 | 2.5-3.5 |
|---|---|---|---|---|---|---|---|
| corrections on | 0.43 | 0.62 | 0.79 | 1.07 | 0.97 | 1.02 | 0.49 |
| corrections off | 0.57 | 0.69 | 0.76 | 0.83 | 0.77 | 0.77 | 0.80 |
| corrections off, current macro | 0.59 | 0.72 | 0.75 | 0.82 | 0.77 | 0.66 | 0.61 |

The first two rows were made with an earlier version of the TPC-only
chain that made a track from every TPC seed (no Si-TPC matching, no
PHTrackCleaner); the last row is the current macro (steps above). Up to
1.6 GeV/c it agrees with M. Mitrankova's TPC-only anti-Lambda/Lambda within
~0.05; above 1.6 GeV/c it falls (0.66 +- 0.08, 0.61 +- 0.13) where hers stays
at ~0.88.

- makes anti-Lambda/Lambda flat above 1 GeV/c (~0.78) instead of rising,
- gives ~2x the Lambda signal above 1.3 GeV/c,
- narrows the KS peak (sigma 9.8 vs 11.9 MeV) and moves it closer to
  the PDG mass (-6.2 vs -7.7 MeV), with 10% more KS.

The decay-length table above was made with the corrections on and the
earlier every-TPC-seed chain.

### What changes in the output

- All output files get `_tpconly` in their names:
  `Collect_<tag>_tpconly_<run>_<segment>.root` (tag e.g. `ana591oo`) and
  `outputKFParticle{KS,LA,AL}_tpconly_<run>_<segment>.root`.
- The Collect trees have the same layout. The differences: the row vertex is
  the TPC-only vertex; `dcaxy`/`dcaz` are relative to it; `nmvtx`, `nintt`
  and the silicon cluster keys are 0/empty on every track; one row per
  crossing with a TPC-only vertex.
- The `Tracks` and `KFPcutSet` objects in the Collect file say "TPC-only"
  and give the TPC-only cut set.
