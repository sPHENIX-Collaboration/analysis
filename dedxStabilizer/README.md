# dedxStabilizer: run-by-run, segment-by-segment stabilization of the TPC dE/dx

## 1. Introduction

The TPC dE/dx of a given particle species is not constant in time. Across Run 3 p+p it drifts from run to run, and
within runs, by up to about 10%, and the pion and proton bands do not even drift together: at high collision rate the
pion band rises while the proton band stays put. Any particle-identification cut with fixed dE/dx gates therefore
works well for some runs and badly for others.

dedxStabilizer measures the dE/dx of pions and protons in a sample of segments of every run (the *observer* pass),
describes each segment by two numbers, a gain *g* and an offset *δ*, and maps the dE/dx of every track back onto a set
of reference runs: dE/dx<sub>stabilized</sub> = (dE/dx − δ) / *g*. Segments it cannot describe this way (very high
collision rate, or a poor fit) are not corrected but flagged, and left out of the analysis on purpose.

The plot shows the result for the ana591 production, all sampled runs: the pion (black) and proton (red) dE/dx peak of
every sampled segment relative to the reference runs (p+p: golden runs 79509-79516, O+O: run 82630), before
stabilization (top), with a single gain factor per segment (middle) and with gain and offset (bottom). The blue band is
O+O. Grey bands are runs above the rate limit (MBD10 ≥ 650 kHz in p+p, ≥ 220 kHz in O+O) that are rejected (as
uncorrectable with the above approach) from further analysis. Run numbers are small: zoom in, or open the vector
[PDF](plots/dedx_stability_timeline.pdf).

![dE/dx of pions and protons along the run, before and after stabilization](plots/dedx_stability_timeline.png)

> **Coming next:** a future update that corrects each TPC cluster's dE/dx value for its position along the drift
> direction (z) is expected to improve the dE/dx resolution significantly (pion band about 15-17% narrower in a first
> estimate). See [section 4, Future work](#4-future-work-cluster-z-correction).

## 2. Details

### What drifts, and why gain + offset

For every sampled segment the observer finds the dE/dx peak of pions (0.25-0.6 GeV/c) and protons (0.4-0.8 GeV/c) in
narrow momentum bins and compares each with the same bin in the reference runs (79509-79516 for p+p ana591).

* At low collision rate the segments differ from the reference by a common factor: a pure gain change.
* With rising MBD rate the pion band moves up relative to the protons (left and middle panels below). A single factor
  can no longer describe both; a gain plus an offset can, up to about 650 kHz (right panel: fit quality of a single gain
  factor vs gain + offset).
* The pion line shape does not change: the peak moves and its width scales with it, it does not develop a tail.
  The rms of the pion band increases as the mean does with luminosity, suggesting this is a multiplicative effect,
  not an additive one. The offset in the model describes how this factor differs between the pion and proton
  dE/dx levels.

![rate dependence: effect, r_p/r_pi per run, and fit quality vs MBD rate](plots/dedx_rate_dependence.png)

([PDF](plots/dedx_rate_dependence.pdf))

Closure test: fitting g and δ to the pions and the protons below 0.55 GeV/c predicts the protons at 0.55-0.80 GeV/c to
within ±0.5% up to about 600 kHz (a single gain factor misses by up to 4%). After stabilization the segment-to-segment
spread of the peak positions in p+p below 550 kHz drops from 3.7% to 0.6% (pions) and from 4.0% to 1.3% (protons
0.45-0.50 GeV/c).

### What is left out

* **Rate:** runs with an MBD10 rate of 650 kHz or more in p+p, 220 kHz or more in O+O (flag 1).
* **Fit quality:** segments where the rolling median (5 sampled segments) of the gain + offset fit χ²/ndf exceeds 3
  (flag 2). A run with more than 30% of its sampled segments failing is left out as a whole (in ana591 p+p only 1 run of 58, run 80858, failed this test).
* **No calibration:** a run or segment not in the table is never corrected with a fallback; it is skipped.

### O+O

O+O has its own reference and its own table (`tables/dedxStabilizer_ana591_2026p007_v001_oo.root`): mapped onto the
p+p reference with gain and offset, most O+O segments fail the fit-quality test, so O+O dE/dx is stabilized onto one
low-rate, well-behaved O+O run, 82630 (171 kHz). The rate effect in O+O is stronger than in p+p per kHz: gain and
offset describe the drift up to about 220 kHz, which is the O+O rate limit. In ana591, 22 of the 56 sampled O+O runs
have calibrated segments.

Because the two systems sit on different reference levels, they also have their own dE/dx gates
(`KFP_Changes/dedxGates_stabilized_ana591_oo.root`, same construction as for p+p). The O+O peaks are 12-15% below
p+p, by a different factor per species (a gain plus an offset, not one scale), and the O+O bands are 3-10% wider, so
one set of gates scaled by a single factor would not do.

### The calibration table

This is a two-pass calibration. The observer pass is meant to be lean and fast; its output is summarized into the
calibration table in `dedxStabilizer/tables`, which the Stabilizer subsequently reads to fix the dE/dx drift. The form
of this table is described here.

One ROOT file per production and collision system, `tables/dedxStabilizer_<tag>_<system>.root`:

* `TNamed` `tag`, `system`, `reference`, `created`, `settings`;
* `TTree segs`: one entry per sampled segment: `run seg g delta g_s delta_s chi2ndf chi2med flag`. `g_s`, `delta_s` are
  the values the Stabilizer uses: the mean over neighbouring sampled segments of the same run (a single segment's fit
  is good to about 1%; the true drift within a normal run is smaller than that);
* `TGraphErrors zcurve_<run>_<north|south>_tl<0-4>`: per-cluster dE/dx vs |z| per run (not used yet, section 4).

Between two sampled segments g and δ are interpolated linearly in segment number when both are good; before the first
and after the last sampled segment the nearest one is used.

A plain-text companion, `tables/dedxStatus_<tag>_<system>.txt`, lists `run segLo segHi status` ranges covering every
segment (status 0 = ok). It is what the job scripts and the macro pre-check read.

## 3. How to use

### 3.1 Stabilized dE/dx in your own analysis (no KFParticle change needed)

Build the module (section 3.4), then in your Fun4All macro, after every module that changes the track map:

```cpp
#include <dedxstab/DedxStabilizer.h>
R__LOAD_LIBRARY(libdedxstab.so)

auto *stab = new DedxStabilizer();
stab->setTableFile("tables/dedxStabilizer_ana591_2026p007_v001_pp.root");  // O+O: ..._oo.root
stab->setSegmentInputManager("SeedInputManager");  // the input manager whose file name gives run and segment
se->registerSubsystem(stab);
```

For every track in `SvtxTrackMap` the module writes the raw and the stabilized dE/dx into a `TrackDedxMap` node
(`TrackDedxStabilized`, keyed by track id):

```cpp
auto *m = findNode::getClass<TrackDedxMap>(topNode, "TrackDedxStabilized");
float dedx = m->stabilized(track_id);  // NaN if the track is not in the map
```

Events of a segment without calibration are dropped (or kept with NaN, `setKeepUncalibrated(true)`). To avoid running
over them at all, filter the input list first (section 3.3).

### 3.2 KFParticle users: dE/dx PID cuts on the stabilized dE/dx

KFParticle computes dE/dx itself. The patch in [`KFP_Changes/`](KFP_Changes) adds one option, so that its PID cut reads
the stabilized value from the node instead:

```
cd coresoftware/offline/packages/KFParticle_sPHENIX
git apply /path/to/dedxStabilizer/KFP_Changes/kfp_stabilized_dedx.patch
# build and install dedxStabilizer first (the patch links its node class), then KFParticle_sPHENIX
```

```cpp
kfparticle->usePID(true);
kfparticle->useStabilizedDedx();  // read dE/dx from "TrackDedxStabilized"
kfparticle->useLocalPIDFile(true);
kfparticle->setLocalPIDFilename("/path/to/dedxStabilizer/KFP_Changes/dedxGates_stabilized_ana591_pp.root");  // O+O: ..._oo.root
```

The patch is made against coresoftware 16dc8dc93 (KFParticle_sPHENIX of ana.591). Besides reading the stabilized
dE/dx it lets a local PID file carry explicit lower and upper gates per species, which are then the cut as they stand.
There is one gates file per collision system, derived on the stabilized dE/dx (μ ± 3σ per species): p+p from the
ana591 p+p runs, O+O from the O+O reference run 82630. Use each with the table of the same system; see
[`KFP_Changes/README.md`](KFP_Changes/README.md) and the gates drawn over the data in
`KFP_Changes/dedxGates_stabilized_ana591_{pp,oo}.pdf`.

### 3.3 New runs or a new production: the observer pass

1. **Observer:** run `observer/Fun4All_DedxObserver.C` over a sample of DST_TRKR_SEED segments of every run (a few
   hundred segments per run, 1000 events each; the macro takes a list of files of one run and writes one ROOT file).
2. **Summaries** per job / run: `observer/summarizeObs2.C` (dE/dx peaks per species and momentum bin) and
   `observer/summarizeObs.C` (z-curves).
3. **Table:**
   ```
   root -b -q -l 'makeDedxTable.C+("<tag>","pp","<sum2 dirs>","<sum dirs>","<rate file>","tables","79509-79516",79000,81999)'
   root -b -q -l 'makeDedxTable.C+("<tag>","oo","<sum2 dirs>","<sum dirs>","<O+O rate file>","tables","82630",82000,82999,220)'
   ```
   The rate file has one `run MBD10_kHz` line per run; the last argument is the rate limit (default 650 kHz).
   Gates: `observer/gateHists.C` on observer seeds (stabilized with the new table), then `observer/deriveGates.C`
   with the reference-run peak positions as start values (defaults p+p; O+O values in its header).
4. **Job lists:** `scripts/dedx_filter_chunks.sh <status file> <listdir> <run>...` rebuilds the job chunks from the
   calibrated segments only, and lists the rest with their reason.
5. **Macro pre-check:** `scripts/DedxSegmentStatus.h` drops uncalibrated segments from a job's input list at the top of
   the macro (one `DEDXSKIP` line per dropped segment; a job left with nothing exits cleanly).

### 3.4 Building

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591
mkdir build && cd build
../module/autogen.sh --prefix=$MYINSTALL && make install
```

## 4. Future work: cluster z correction

**Overview.** The charge a TPC cluster delivers depends on how far it drifted: clusters near the central membrane read
low, clusters near the readout read high. A track's truncated mean therefore depends on where its clusters sit, which
for tracks from the vertex region means on η. In ana591 p+p the pion peak (0.4-0.5 GeV/c) is 0.68, 0.73 and 0.84 (in
units of the expected value) for |η| < 0.3, 0.3-0.6 and 0.6-1.0. A first, track-level estimate that corrects each
track by the mean |z| of its clusters lines these up (0.75, 0.76, 0.77) and narrows the pion band from 20.1% to 16.9%
(σ/peak, golden p+p), from 20.9% to 18.4% at high rate and from 21.9% to 18.1% in O+O.

The estimate cannot yet tell a drift effect from an η-dependent effect in the dE/dx definition (e.g. path-length
normalization), because for vertex tracks z and η are strongly correlated; a 2D (z, η) study comes first.

**What the observer needs to save.** Per run (and side, and |tan λ| bin) the cluster dE/dx vs |z| curve, normalized
at the readout end. The observer already fills the per-cluster histograms and the table already stores the curves
(`zcurve_*`).

**How the Stabilizer would use it.** Correct each cluster by the run's curve before the truncated mean, then apply
gain and offset. Because the correction changes every track's dE/dx, the gain and offset must be refitted on the
z-corrected values: the observer applies the same per-cluster correction (one shared function) before it measures
the peaks.

## Contents

| directory | |
|---|---|
| `module/` | `DedxStabilizer` (SubsysReco), `TrackDedxMap` (node object), build files |
| `observer/` | `DedxObserver` (SubsysReco) and its Fun4All macro, `summarizeObs*.C`, `makeDedxTable.C`, `gateHists.C` and `deriveGates.C` (gates on stabilized dE/dx), `dedxReferenceCurves.root` (expected dE/dx curves used as starting points) |
| `scripts/` | `dedx_filter_chunks.sh`, `DedxSegmentStatus.h` |
| `tables/` | calibration tables and status files per production and system |
| `KFP_Changes/` | KFParticle patch, dE/dx gates file (+ check PDF), its README |
| `plots/` | the figures in this README (PNG, 300 dpi, and vector PDF) |
