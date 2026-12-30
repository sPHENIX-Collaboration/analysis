# dedxStabilizer: (t,Z)-stabilized TPC dE/dx for particle identification

The energy loss (dE/dx) that the TPC measures for a given particle species is not constant. Changes in the TPC gas and
operating conditions (the "weather") move the whole dE/dx scale up and down from run to run and within runs, by up to
about 10%. At high collision rate the pion band additionally moves relative to the proton band, so the spacing of the
bands changes too. And before either of these, the dE/dx of a track depends on where its TPC clusters sit along the
drift direction (cluster z) and on the track's dip angle: in ana591 the pion peak is about 30% higher at |η| ≈ 0.9
than at |η| ≈ 0.1. Fixed dE/dx gates for particle identification therefore work well for some tracks and runs and
badly for others.

dedxStabilizer removes the cluster-z and the time (luminosity) dependence of the apparent dE/dx. Every track's dE/dx is
corrected cluster by cluster for its position and angle, then segment by segment (one DST file, a few minutes of data)
for the drift in time, so that the same particle at the same momentum reads the same dE/dx in every run and every part
of the TPC. In ana591 this works for p+p runs below 650 kHz MBD rate (116 of 123 runs) and O+O runs below 255 kHz (35 of
the 53 O+O runs); the calibration files for both are in [`tables/v002`](tables/v002). A patch lets KFParticle
apply its dE/dx cuts to the stabilized value, and dE/dx gates for pions, kaons and protons, derived on the time- and Z-stabilized
dE/dx of each collision system, come with the tables.

The figure shows the result for every sampled segment of the first 58 ana591 p+p runs and of the O+O runs. The calibration files here
cover more p+p runs than this version of the figure: 123, with the 65 added later (79271-80365) not drawn. Shown is the dE/dx peak of pions (black)
and protons (red) relative to the reference runs (p+p: 79509-79516, O+O: 82630), before the time correction (top),
with one gain factor per segment (middle) and with a gain and an offset per segment, as the stabilizer applies them
(bottom). Each step is one sampled segment, drawn as the mean of it and its 3 neighbours on either side in the same
run (the stabilizer's g and δ are such means too). Grey runs are left out (rate limit or fit quality, section 2.4); the
light blue background marks O+O. The segment-to-segment spread of the single-segment peak positions of all calibrated
segments drops from 4.1% to 0.5% for pions and from 4.1% to 1.5% for protons. Run numbers are small: zoom in, or open the vector [PDF](plots/dedx_stability_timeline.pdf).

![dE/dx of pions and protons in every sampled segment, before and after the time correction](plots/dedx_stability_timeline.png)

**Contents**

1. [How a track's dE/dx is measured](#1-how-a-tracks-dedx-is-measured)
2. [Method and performance](#2-method-and-performance)
3. [How to use](#3-how-to-use)
4. [Making a calibration for a new production](#4-making-a-calibration-for-a-new-production)
5. [File formats](#5-file-formats)
6. [Future development](#6-future-development)
7. [Repository contents](#7-repository-contents)

## 1. How a track's dE/dx is measured

A track crossing the TPC leaves up to 48 clusters, one per pad row. Each cluster's charge (ADC sum) is divided by the
thickness of its pad row and corrected for the track's path length through it, using the crossing angle in the
transverse plane and the dip angle λ (tan λ = p<sub>z</sub>/p<sub>T</sub>). The track's dE/dx is the mean of the lowest
70% of these cluster values (a *truncated mean*: the energy-loss distribution of a single cluster has a long upper
tail, and dropping the highest 30% makes the mean much more stable). This is `TrackAnalysisUtils::calc_dedx()`, the
value KFParticle's PID cut and the [Collect](https://github.com/sPHENIX-Collaboration/analysis/tree/master/Collect)
trees use.

The stabilizer computes exactly this value (bit for bit, checked on every seed of a test sample), but multiplies each
cluster by a correction factor before the truncated mean, then corrects the result for time. All code paths, in the
stabilizer and in the calibration pass, go through one shared function (`module/DedxClusterCorr.h`), so the
calibration and its application cannot drift apart.

## 2. Method and performance

The correction has three steps, each measured from the data of the same production, listed below. The built-in calibration
data was produced in ana591.

| step | what it corrects | measured per | applied to |
|---|---|---|---|
| 1. cluster map | cluster z and dip angle | run, TPC side and module (R1-R3), \|z\|, \|tan λ\| cell | every cluster, before the truncated mean |
| 2. track factor R(\|η\|) | what the map leaves at track level | run, \|η\| bin | the track's dE/dx |
| 3. gain and offset (g, δ) | drift in time and with collision rate | segment | the track's dE/dx |

stabilized dE/dx = (dE/dx<sub>map</sub> × R(|η|) − δ) / g

All three are measured on separate, disjoint samples of segments of every run, so no step is tuned on the data it is
tested with. Sample sizes were chosen for statistical precision: every number that goes into the tables is known well
below the effect it corrects (section 2.5).

### 2.1 Cluster z and dip angle: the cluster map

The TPC is read out at its two end caps (north and south) by three rings of GEM modules at increasing radius:
R1 (inner, layers 7-22), R2 (middle, layers 23-38) and R3 (outer, layers 39-54). Here a "module" always means one of
these three radial rings; the map is measured separately for each module on each side.

The charge a cluster delivers depends first on its distance |z| from the central membrane (z = 0; the readout is at
|z| ≈ 105 cm). For clean pions in ana591 p+p (run 79509), clusters near the readout read higher than clusters of tracks
with the same dip angle near the central membrane: by 15-20% in R1, by 15-20% in R3, and in R2 by 10% on the north side
but 45% on the south side. O+O shows the same pattern. The modules also differ in overall level: near the membrane, R1
clusters read about 30% more than R2 and R3 clusters.

The charge also depends on the track's dip angle λ, the angle between the track and the plane perpendicular to the
beam (tan λ = p<sub>z</sub>/p<sub>T</sub>). This matters mostly in R3: at the same |z|, clusters of steep tracks
(|tan λ| ≈ 0.75) read 7-15% more than those of tracks nearly perpendicular to the beam (|tan λ| ≈ 0). In R1 the
difference is only 2-3%, and in R2 it is 2% (south) to 10% (north).

The two dependences are entangled in real tracks: a track from the collision vertex reaches |z| ≈ r |tan λ| at radius
r, so tracks at larger |η| have both steeper dip angles and their clusters at larger |z|. Together, this is why the
uncorrected pion peak rises by about 30% from |η| ≈ 0.1 to |η| ≈ 0.9, and why the map has both a |z| and a |tan λ| axis.

The map is a table of correction factors per run, per TPC side (north, south), per module (R1, R2, R3), in
5 cm bins of the cluster's |z| (corrected for the bunch crossing of the track) and 0.1 bins of |tan λ|. In each cell the
factor is the ratio of the overall median cluster value of clean pions to the median in that cell, so that after the
correction every cell has the same median. Cells that tracks from the collision region never reach, or that have
fewer than 2000 clusters, take their value from a smooth model fitted to the measured cells (|z| times |tan λ|
dependence per side and module); in ana591 the measured cells hold over 99% of all clusters. The statistical
precision of the measured factors is 0.32-0.49% per cell (cluster-weighted mean, per run).

The map is a set of calibration constants; what it does to the dE/dx is shown by the closure tests in the next
section. Each table carries the map of every run (`corr_<run>_south`, `corr_<run>_north`, section 5).

A track whose bunch crossing is not known cannot be corrected for z (its clusters' z positions are not known). In
ana591 every track in the production track map has a crossing; such a track would get a stabilized dE/dx of NaN, never
a silently uncorrected value.

### 2.2 The track-level factor R(|η|)

Equalizing the cluster medians cell by cell removes most, but not all, of the |η| dependence: the truncated mean
responds to the shape of the cluster distribution, not only to its median, and that shape changes with the dip angle.
A second, track-level factor R(|η|), measured from pions (0.30-0.50 GeV/c) after the map, removes the rest. It is a
single factor per 0.1 bin of |η| (south and north agree), falling from about 1.03 at small |η| to about 0.95 at
|η| ≈ 1, and is known to 0.09% per bin or better in every run. Tracks with |η| > 1 take the value of the last bin.

The closure test applies the production map and track factor of one p+p run (81585, left) and one O+O run (82630,
right) to segments that were used for neither, and measures the pion dE/dx peak in bins of |η|, relative to the peak
of all pions: before the correction (black), after the cluster map (red) and after the map and R(|η|) (blue). Without
the correction the same pions read 29% (p+p) and 35% (O+O) higher at |η| ≈ 0.9 than at |η| ≈ 0.1; after it, the peak
is flat to within about 1%.

![closure of the z/angle correction: pion peak vs eta, p+p and O+O](plots/zcorr_closure_eta.png)

| | p+p 81585 | O+O 82630 |
|---|---|---|
| spread of pion cluster medians across the map cells | 13.1% → 1.7% (statistics alone: 1.2%) | 13.9% → 1.8% (1.3%) |
| pion peak, \|η\| 0-0.2 / 0.8-1.0, relative to all \|η\| | 0.92 / 1.19 → 1.002 / 1.000 | 0.88 / 1.18 → 0.988 / 1.006 |

The pions are used to build the correction, so the protons are the independent check. The second closure figure
shows the dE/dx distribution of each species in one momentum slice, before (black) and after (red), each scaled to its
peak; the widths are those of two-sided Gaussian fits (σ<sub>lo</sub>/μ, σ<sub>hi</sub>/μ: the dE/dx distribution is
skewed, wider on the high side).

![dE/dx of pions, kaons and protons before and after the z/angle correction, p+p and O+O](plots/zcorr_closure_species.png)

Each histogram counts the tracks of the closure sample (three segments of the run) per bin of dE/dx / peak; the bin
width is given on the y axis.

| σ<sub>lo</sub>/μ, σ<sub>hi</sub>/μ | p+p 81585 | O+O 82630 |
|---|---|---|
| pions, 0.30-0.45 GeV/c | 0.169, 0.252 → 0.144, 0.203 | 0.172, 0.296 → 0.155, 0.226 |
| protons, 0.40-0.80 GeV/c | 0.163, 0.187 → 0.125, 0.165 | 0.280, 0.203 → 0.142, 0.167 |

The kaon sample of a single run is small (about 1900 candidates) and its selection includes a pion tail, so its fitted
widths are only indicative. Full closure PDFs: [p+p](plots/zcorr_closure_pp_81585.pdf),
[O+O](plots/zcorr_closure_oo_82630.pdf) (page 1: corrected cluster medians per map cell, flat at 1 within statistics;
page 2: pion widths against momentum).

### 2.3 Drift in time: gain and offset per segment

After the z/angle correction, the dE/dx scale still drifts in time. For every sampled segment the calibration pass
finds the dE/dx peak of pions (0.25-0.6 GeV/c) and protons (0.4-0.8 GeV/c) in narrow momentum bins and compares each
with the same bin in the reference runs.

* At low collision rate the segments differ from the reference by a common factor: a pure gain change.
* With rising MBD rate the pion band moves up relative to the protons. A single factor can no longer describe both; a
  gain plus an offset can: M<sub>segment</sub> = g · M<sub>reference</sub> + δ, fitted per segment over all bins.
* The pion line shape does not change with rate: the peak moves and its width scales with it, it does not develop a
  tail. The offset describes how the drift differs between the pion and proton dE/dx levels.

The study of the rate dependence, made on the dE/dx before the z/angle correction (left: the effect against MBD rate,
middle: proton-to-pion peak ratio per run, right: fit quality of one gain factor against gain plus offset):

![rate dependence: effect, r_p/r_pi per run, and fit quality vs MBD rate](plots/dedx_rate_dependence.png)

([PDF](plots/dedx_rate_dependence.pdf))

A single segment's fit is good to about 1%, more than the true drift within a normal run, so the stabilizer uses g and
δ averaged over ±3 neighbouring sampled segments of the same run, interpolated linearly in segment number in between.
Closure test (on dE/dx without the z/angle correction): fitting g and δ to the pions and to the
protons below 0.55 GeV/c predicts the protons at 0.55-0.80 GeV/c to within ±0.5% up to about 600 kHz, where a single
gain factor misses by up to 4%.

Each system is stabilized onto its own reference: low-rate p+p runs 79509-79516 for p+p, the well-behaved O+O run
82630 (171 kHz) for O+O. Mapped onto the p+p reference with a gain and an offset, most O+O segments fail the fit-quality
test; the rate effect in O+O is stronger per kHz than in p+p.

### 2.4 What is left out

The status file lists every segment of every run with a status; only status 0 is calibrated. Nothing is ever
corrected with a fallback.

| status | meaning | ana591 |
|---|---|---|
| 1 | MBD10 rate at or above the limit: 650 kHz p+p, 255 kHz O+O | p+p 6 runs; O+O 17 runs |
| 2 | gain + offset fit poor: rolling median (5 sampled segments) of χ²/ndf above 3; a run with more than 30% of its sampled segments failing is left out as a whole | short stretches in 75 p+p and 7 O+O runs; no whole run |
| 3 | no fit possible | p+p 79343, from segment 1667 to its end |
| 4 | excluded by hand | p+p 79271: low statistics, unstable gain and offset; O+O 82526: at 16.7 kHz it has too few tracks per segment for a stable gain and offset |
| (not listed) | run not in the table, no calibration | O+O 82624, 82625 (above the rate limit), 82701 (too few segments) |

Single-segment peak estimates that fail (in ana591 about 0.5% of all points, mostly protons) are removed before the
fits: a point more than 5 robust standard deviations from the rolling median of its own run, species and momentum bin
is dropped.

The z/angle correction makes the high-rate p+p runs much better behaved (the median fit χ²/ndf of 80878 at 660 kHz
drops from 5.5 to 1.7), but run 80891 (698 kHz) stays poor, so the 650 kHz limit is kept. In O+O the correction moves
the limit up: runs up to 252 kHz fit as well as those below 220 kHz (median χ²/ndf 1.1-1.4, at most 1% of segments
flagged), runs at 269-303 kHz reach 1.5-2.5 with 4-30% flagged, and from 310 kHz on whole runs fail. The O+O limit is
255 kHz.

### 2.5 Calibration samples and precision

Per run, three disjoint sets of segments, 1000 events each, were used:

| pass | segments per run | measures | precision |
|---|---|---|---|
| map | 20 (45 or more for 85 p+p runs; more for two O+O runs) | cluster map | 0.28-0.49% per cell |
| residual | 25 (more for one O+O run) | track factor R(\|η\|) | ≤ 0.14% per \|η\| bin |
| calibration | up to 500 (p+p: 61,435 segments, O+O: 25,548) | g, δ per segment | single segment about 1%, used as a ±3-segment mean |

The gain and offset are measured only on tracks that carry the z/angle correction: in the calibration pass, which
runs on TPC seeds, not all of which have a measured bunch crossing, that is about 44% of the pions and 23% of the
protons. Hence the large number of segments per run.

### 2.6 Band positions after the correction

The calibration only makes the dE/dx of each species stable; it does not force the bands to a model. How well the
corrected dE/dx behaves can be checked by fitting the peak positions of all three species with one curve. In each
momentum bin where a species is well separated from the others, its peak is measured; all peaks are then fitted with
one ALEPH-type curve in βγ = p/m (five parameters P<sub>1-5</sub>), times one common low-momentum factor
1 − d·e<sup>−p/p<sub>0</sub></sup>, and per-species scale factors c<sub>π</sub>, c<sub>K</sub>, c<sub>p</sub>.

![peak positions of pions, kaons and protons vs beta*gamma with one ALEPH-type curve, p+p and O+O](plots/dedx_bands_betagamma.png)

This shows two things. First, after the corrections the π, K and p peaks fall onto one curve in βγ, with no
per-species scale (all c<sub>s</sub> = 1.000): the bands against momentum are spaced as expected, with no
non-linearity. Second, there is an additional momentum-dependent sag of the peak position at very low momentum
(most likely from tracks that curl strongly at low momentum: they leave fewer clusters, and they cross the pad rows
at large angles, where the per-cluster path-length correction is least accurate; the cause has not been studied
further), described by the common factor
1 − d·e<sup>−p/p<sub>0</sub></sup>. The inset shows that this factor is above 0.99 from 0.21 GeV/c (p+p) and
0.26 GeV/c (O+O) on; above that the band centres are the plain five-parameter ALEPH curve. The lower frames show the
peaks relative to the fitted curve f: within about ±1% for pions and protons (p+p χ²/ndf 0.8, O+O 1.4); the O+O kaons sit 1-3%
high at βγ 0.35-0.65. The two curves (p+p and O+O) differ because each system has its own reference level.

### 2.7 dE/dx gates for pions, kaons and protons

Particle identification by dE/dx selects a species with a *gate*: a lower and an upper boundary, drawn as two
curves on the plane of dE/dx versus momentum, that surround that species' band. Because the time and cluster-z
corrections make the bands narrower and keep them in place, the gates are derived anew on the stabilized dE/dx, so
that the particle identification gains the same improvement.

The gates are built from the same fit: the band centre μ<sub>s</sub>(p) of each species is the curve above, and the
widths σ<sub>lo</sub>/μ and σ<sub>hi</sub>/μ are smooth functions of the peak level, fitted to the pion and proton
peaks (the kaon widths, not used in the fit, agree with them). The gates are μ(1 − n<sub>lo</sub>σ<sub>lo</sub>/μ) to
μ(1 + n<sub>hi</sub>σ<sub>hi</sub>/μ). Because everything is one smooth curve, the gates are smooth in momentum,
including where a species is not measured directly.

![dE/dx gates on the stabilized dE/dx, p+p and O+O](plots/dedx_gates.png)

Solid lines: gates (pions black, kaons blue, protons red); dashed: band centres. Momentum on a logarithmic axis; the
same on a linear axis: [PNG](plots/dedx_gates_linx.png). ana591 uses n<sub>σ</sub> = 4/4 for
pions, 2/3 for kaons (low/high side) and 3/3 for protons. The kaon lower edge was chosen by a scan. The pion and kaon
bands merge above about 0.5 GeV/c; a tighter kaon lower edge gives up little kaon efficiency but much kaon purity, and
returns pion efficiency when the gates are used exclusively (a track counts as a species only if it is in that gate
and in no other). Integrated over 0.21-0.90 GeV/c (pions) and 0.21-0.60 GeV/c (kaons), from a fit of the π, K, p and
electron composition in each momentum slice:

| K lower edge | p+p: exclusive π efficiency | p+p: exclusive K purity / efficiency | p+p: K purity / efficiency in its own gate | O+O: exclusive π efficiency | O+O: K purity / efficiency in its own gate |
|---|---|---|---|---|---|
| 3σ | 0.65 | 0.82 / 0.64 | 0.17 / 1.00 | 0.56 | 0.15 / 1.00 |
| 2.5σ | 0.72 | 0.83 / 0.64 | 0.24 / 0.99 | 0.66 | 0.21 / 0.99 |
| **2σ (used)** | **0.79** | **0.85 / 0.64** | **0.37 / 0.98** | **0.74** | **0.32 / 0.98** |
| 1.5σ | 0.85 | 0.86 / 0.62 | 0.54 / 0.94 | 0.82 | 0.46 / 0.95 |

The gate check PDFs, [p+p](tables/v002/dedxGates_stabilized_ana591_pp.pdf) and
[O+O](tables/v002/dedxGates_stabilized_ana591_oo.pdf), have 17 pages. Page 1 repeats the figure above; page 2 shows
D = dE/dx − μ<sub>X</sub> for each species X, where the band of X is flat at zero (pages 3 and 4: both again on a
linear momentum axis). Pages 5-11 show the fit against βγ, the widths, momentum slices, the gate composition and the
n<sub>σ</sub> scan, and pages 12-17 the light nuclei (section 2.8). The composition fit is only reliable between about 0.21 and 0.9 GeV/c; the
proton "purity" above 1 at low momentum is a known artifact of that fit, not of the gates.

### 2.8 dE/dx gates for light nuclei

**Light nuclei do not follow the dE/dx model that pions, kaons and protons all obey.** For the light hadrons one curve
in βγ describes all three species: the ALEPH function of section 2.6 times an exponential factor that matters only below
about 0.2 GeV/c. Deuterons and tritons also have charge 1, so if dE/dx depended only on βγ and charge, their peaks
would lie on the same curve. They do not: protons lie on the curve within about ±1% up to βγ ≈ 0.6, but deuterons and
tritons at the same βγ lie clearly below it, and the more so the slower they are:

![measured dE/dx peaks of protons, deuterons and tritons divided by the pi-K-p curve, p+p and O+O](plots/dedx_nuclei_sag.png)

The deuteron peak is about 10% low at βγ = 0.2, 6–7% low at 0.3 and 3–4% low at 0.55; the triton peak is about 17% low
at 0.2 and 23% or more at 0.13. The peaks come from 26,740 p+p files (23 runs) and 11,351 O+O files (5 runs), with about
50 million deuterons in each system, so the errors are not statistical: each peak was fitted with two descriptions of the
background below it, an exponential and the scaled spectrum of the negative tracks, and the error bar is half the
difference, with 0.5% added. Points are shown where the two agree well enough to be useful, up to βγ ≈ 0.6 (d) and 0.3 (t).

**The position and width of the deuteron peak depend on the luminosity.** Between low-rate p+p runs (79569, 79571, 79572)
and the higher-rate runs that dominate the p+p sample, the deuteron peak moves down by 1–2% and its relative width grows
from about 12% to 14% (at 0.75 GeV/c). The proton peak also widens, from 13.7% to 14.7% at 0.6 GeV/c (15.9% in O+O), but
its position does not move. The stabilization fixes the position of the light-hadron peaks, not their widths, and it does
not fully correct the much larger dE/dx of slow nuclei. The reason is not known. The gates below are averages over the
runs used; for a precise deuteron analysis at one luminosity, check the peak in those runs.

The cause of the sag is not known. Tritons sag more than deuterons, as would be expected if the curve, which is fixed by
protons at low βγ, had absorbed an effect of the proton's energy loss, but this has not been tested. The gates are
therefore set to the data: the curve is multiplied by

S = 1 − a · (βγ)<sup>−B</sup>

with a and B fitted separately to the deuteron and the triton peaks (lines in the figure). Protons have S = 1. Deuteron
ratios that stay flat above βγ = 0.3 do not describe the points; whether the ratio returns to 1 at high βγ, as this
form does, or levels off slightly below 1 cannot be decided with these data.

| | a | B | χ²/ndf |
|---|---|---|---|
| d, p+p | 0.0223 | 0.940 | 2.7/12 |
| d, O+O | 0.0275 | 0.735 | 7.2/12 |
| t, p+p | 0.0186 | 1.384 | 0.2/7 |
| t, O+O | 0.0274 | 1.093 | 0.8/8 |

The χ² are small because the errors are mostly the difference between the two background descriptions, which changes
smoothly from point to point.

![stabilized dE/dx of positive tracks with the pi, K, p, d and t gates, p+p and O+O](plots/dedx_nuclei_gates.png)

Momentum on a logarithmic axis; the same on a linear axis: [PNG](plots/dedx_nuclei_gates_linx.png). This is a wider
view of the stabilized dE/dx against momentum for positive tracks, with the gates of pions (black), kaons (blue),
protons (red), deuterons (green) and tritons (magenta), in p+p (left) and O+O (right). The deuteron band is clear from
about 0.35 to 1.3 GeV/c; the triton band is seen above it from about 0.35 to 0.8 GeV/c. No nucleus band is visible
above that, up to 3 GeV/c; the d and t gates are drawn dashed where they are extrapolated, above the last measured
point of their lower edges (1.6 and 1.95 GeV/c).

![dE/dx in four momentum slices for positive and negative tracks, with the d and t gates, p+p and O+O](plots/dedx_nuclei_slices.png)

The same data in four momentum slices, for positive (black) and negative (blue) tracks, p+p (top) and O+O (bottom). The
vertical lines are the edges of the deuteron (green) and triton (magenta) gates. Pions and kaons are about equally
abundant in both charges, while the deuteron and triton peaks nearly vanish for negative tracks: most of these nuclei
are probably knocked out of the detector material. The small bump at the deuteron position for negative tracks in p+p
is probably from antideuterons.

The gates files of section 2.7 now also contain these gates, for deuterons (`d`) and tritons (`t`). They do not affect
KFParticle (if patched, see section 3.2), which reads the light-hadron gates by name; the light-hadron gates
themselves are unchanged. The same files can be used in [Corral](../Corral).

The upper edges are at +3σ, with the widths of section 2.7. A fixed number of σ does not work for the lower edges: the
distance to the next lighter species changes quickly with momentum. The lower edge is instead placed where the nucleus
and the background below it are equally abundant, measured in each momentum slice and described by a smooth function
(levelling off at the centre + 1σ for d and at the centre for t). For deuterons the background is the tail of the
protons, taken from the negative tracks, which contain very few antideuterons, scaled to the proton peak; for tritons
it is what remains after subtracting the triton peak.

| lower edge (σ below the centre) at p = | 0.4 | 0.5 | 0.8 | 1.05 | 1.4 | 1.6 GeV/c |
|---|---|---|---|---|---|---|
| d, p+p | 2.3 | 2.3 | 2.1 | 1.7 | 0.8 | −0.1 |
| d, O+O | 2.1 | 2.1 | 1.8 | 1.4 | 0.3 | −0.6 |
| t, p+p | 0.5 | 1.1 | 1.3 | 1.1 | 0.8 | 0.7 |
| t, O+O | 0.8 | 1.2 | 1.2 | 1.0 | 0.8 | 0.6 |

What to keep in mind when using these gates:

- **Use the momentum of the TPC seed**, not of the full track, for deuterons and tritons. In the deuteron gate the two
  differ by more than 10% for 35% of the tracks at 0.45 GeV/c and 57% at 1.25 GeV/c (p+p), probably because nuclei
  knocked out of material are matched to unrelated silicon hits. The gates were made with the seed momentum. The
  [Collect](../Collect) trees contain it: `p = seedpt * cosh(seedeta)`, with the azimuth in `seedphi`.
- **Most of these deuterons and tritons are probably not from the collision.** They are seen almost only with positive
  charge, as expected for nuclei knocked out of the detector material. The gates select the species, not the origin. A
  tight DCA cut to the primary vertex is needed, but even then, most deuterons with p<sub>T</sub>/A below about 0.5
  GeV/c come from spallation in the pipe and detectors, and the contamination remains significant above that.
- **Above about 1.2 GeV/c** the deuteron band merges into the protons. Use the gate exclusively there (reject tracks
  that are also in the proton gate).
- **No gates for charge 2.** No ³He or α peak is seen in the limited samples studied so far, so there is
  nothing to set their gates with.
- **Range:** each gate is valid above `<species>_pmin` (βγ = 0.13, where the measured points end): 0.24 (d) and
  0.37 GeV/c (t). `TF1::Eval` does not enforce this. The lower edges were measured up to 1.6 (d) and 1.95 GeV/c (t);
  above that they are an extrapolation.

A future production may change the sag; a, B and the lower edges are then derived again with `deriveNucleiGates.C`
(section 4, step 5).

## 3. How to use

### 3.1 Stabilized dE/dx in your own analysis

Build the module (section 3.3), then in your Fun4All macro, after every module that changes the track map:

```cpp
#include <dedxstab/DedxStabilizer.h>
R__LOAD_LIBRARY(libdedxstab.so)

auto *stab = new DedxStabilizer();
stab->setTableFile("/path/to/dedxStabilizer/tables/v002/dedxStabilizer_ana591_2026p007_v001_pp.root");  // O+O: ..._oo.root
stab->setSegmentInputManager("SeedInputManager");  // the input manager whose file name gives run and segment
se->registerSubsystem(stab);
```

The table carries its own cluster maps and track factors: nothing else is needed, and a separate map file is refused
(table and map cannot be mismatched). For every track in `SvtxTrackMap` the module writes the raw and the stabilized
dE/dx into a `TrackDedxMap` node (`TrackDedxStabilized`, keyed by track id):

```cpp
auto *m = findNode::getClass<TrackDedxMap>(topNode, "TrackDedxStabilized");
float dedx = m->stabilized(track_id);  // NaN if the track is not in the map or cannot be corrected
```

Events of a segment without calibration are dropped (or kept with NaN, `setKeepUncalibrated(true)`). To avoid running
over them at all, filter the input list first (section 3.4).

### 3.2 KFParticle users: dE/dx PID cuts on the stabilized dE/dx

KFParticle computes dE/dx itself. The patch in [`KFP_Changes/`](KFP_Changes) adds an option so that its PID cut reads
the stabilized value from the node instead, and lets a local PID file carry explicit lower and upper gates per species:

```
cd coresoftware/offline/packages/KFParticle_sPHENIX
git apply /path/to/dedxStabilizer/KFP_Changes/kfp_stabilized_dedx.patch
# build and install dedxStabilizer first (the patch links its node class), then KFParticle_sPHENIX
```

```cpp
kfparticle->usePID(true);
kfparticle->useStabilizedDedx();  // read dE/dx from "TrackDedxStabilized"
kfparticle->useLocalPIDFile(true);
kfparticle->setLocalPIDFilename("/path/to/dedxStabilizer/tables/v002/dedxGates_stabilized_ana591_pp.root");  // O+O: ..._oo.root
```

Use the gates file and the table of the same version and collision system. Details in
[`KFP_Changes/README.md`](KFP_Changes/README.md).

### 3.3 Building

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591
mkdir build && cd build
../module/autogen.sh --prefix=$MYINSTALL && make install
```

The observer (`observer/`, needed only to make a calibration, section 4) is built the same way after the module: it
uses the module's `DedxClusterCorr.h`.

### 3.4 Running over calibrated segments only

* **Job lists:** `scripts/dedx_filter_chunks.sh <status file> <listdir> <run>...` rebuilds the job chunks from the
  calibrated segments only, and lists the rest with their status.
* **Macro pre-check:** `scripts/DedxSegmentStatus.h` drops uncalibrated segments from a job's input list at the top of
  the macro (one `DEDXSKIP` line per dropped segment; a job left with nothing exits cleanly).

## 4. Making a calibration for a new production

The calibration is made from the production's own DST_TRKR_SEED files by the *observer* (`observer/DedxObserver`, run
with `observer/Fun4All_DedxObserver.C`), a light module that computes every TPC seed's dE/dx and fills the histograms
and trees the steps below need. A job is one run and a list of segments; `maxEventsPerSegment` 1000. Choose three
disjoint sets of segments per run.

1. **Map pass:** observer without a map, about 20 segments per run. Per run:
   `buildCorrMap.C+("<map pass>/<run>/obs_*.root","corrmap_<run>.root",2000,"corr_<run>")`. Check the printed factor
   precision (target 0.5% or better per cell, cluster-weighted); add segments where it is worse. `hadd` the runs into
   one map file.
2. **Residual pass:** observer with `corrMap` = that file (without `corrWithTrack`), about 25 other segments per run.
   Per run: `trackResid.C+("<residual pass>/<run>/obs_*.root","trk_<run>.root","corr_<run>","<gates file>")` (any gates
   file with a pion band; only the pion selection uses it). `hadd` the map file and all track factors into one file.
3. **Calibration pass:** observer with `corrMap` = the combined file and `corrWithTrack = true`, a few hundred other
   segments per run; per job `summarizeObs2.C+("obs.root","<tag>","<out dir>",true)` (peaks of the corrected dE/dx per
   segment, species and momentum bin).
4. **Table:** `makeDedxTable.C`, for example for ana591:
   ```
   root -b -q -l 'makeDedxTable.C+("ana591_2026p007_v001","pp","<sum2 dir>","<sum dir>","<rate file>","out",
                  "79509-79516",79000,81999,650,3.0,0.3,3,"<combined map file>","v002",false,5.0)'
   root -b -q -l 'makeDedxTable.C+("ana591_2026p007_v001","oo","<sum2 dir>","<sum dir>","<O+O rate file>","out",
                  "82630",82000,83999,255,3.0,0.3,3,"<combined map file>","v002",false,5.0,"82526")'
   ```
   The rate file has one `run MBD10_kHz` line per run. The table copies the maps and track factors in, so it is the
   only file the stabilizer needs.
5. **Gates:** `gateHists.C+("<residual pass seeds>","<table>","gh_<run>.root")` per file (fills the stabilized dE/dx
   exactly as the stabilizer computes it), `hadd`, then
   `deriveGates.C+("gh_sum.root","dedxGates.root","p+p","4,4,2,3,3,3")` (O+O: start values in its header). Light nuclei:
   `deriveNucleiGates.C+("gh_sum.root","dedxGates.root","<out>","p+p","dedxGates.pdf")` writes `<out>.root`, the same
   gates file with the nuclei added, and `<out>.pdf`, the check PDF with six more pages.
   The v002 nuclei gates were made with the same histograms filled from analysis trees of the full data set (same track
   cuts and binning, momentum of the TPC seed).
6. **Checks:** `corrClosure.C` on segments used in none of the passes (section 2.2), `plotTimeline.C` (the figure at
   the top), and the gates PDF of `deriveGates.C`.

## 5. File formats

**Table** `tables/<version>/dedxStabilizer_<tag>_<system>.root` (the file name carries the production tag, the
directory the calibration version):

* `TNamed` `tag`, `system`, `reference`, `created`, `version`, `settings`, `corrmap` (the map file it was made with,
  its md5 and what is applied), `inputs`;
* `TTree segs`: one entry per sampled segment: `run seg g delta g_s delta_s chi2ndf chi2med flag`; `g_s`, `delta_s` are
  the values the stabilizer uses (±3-segment means);
* per run: `TH3F corr_<run>_south`, `corr_<run>_north` (cluster factor; x: |z| in cm, y: |tan λ|, z: TPC module 0-2 = R1-R3),
  `TH1F corr_<run>_trk` (R against |η|), and for checks `corr_<run>_n_<side>` (clusters per cell),
  `_filled_<side>` (1 = model-filled), `_relerr_<side>`, `_corrP_<side>` (proton-based factors), `corr_<run>_settings`;
* `TGraphErrors zcurve_*`: per-cluster dE/dx against |z| per run before any correction (for reference only).

Between two sampled segments g and δ are interpolated linearly in segment number when both are good; before the first
and after the last sampled segment the nearest one is used.

**Status file** `tables/<version>/dedxStatus_<tag>_<system>.txt`: `run segLo segHi status` ranges covering every
segment (`segHi` −1 = open end; status as in section 2.4). It is what the job scripts and the macro pre-check read.

**Gates file** `tables/<version>/dedxGates_stabilized_<prod>_<system>.root`: `TF1` `pi_lo`, `pi_hi`, `K_lo`, `K_hi`,
`p_lo`, `p_hi` (gates, dE/dx against |p|), `pi_band`, `K_band`, `p_band` (centres), the measured points and a `TNamed
settings` with all fit results. Light nuclei (section 2.8): the same three functions for `d` and `t`, the lowest
valid momentum `d_pmin` and `t_pmin`, the measured points and `settings_nuclei`.

**Versions:** `tables/v002` (current): z/angle and time correction, gates from the common curve. On 2026-12-25 the p+p
table and status file grew from 58 to 114 runs (79271-80015 added), and on 2026-12-29 to 123 runs (9 runs in 80181-80365
added); the constants, maps and status of the earlier runs did not change, and the gates are still those derived from
the first 58 runs. `tables/v001`:
time correction only, per-species gates; kept for reference and for results already made with it. A v001 table
used with a map, or a v002 table with a separate map file, is refused.

## 6. Future development

What is known, for anyone who picks one of these up.

**The highest-rate runs.** Runs at or above 650 kHz (p+p, 6 of 123) and 255 kHz (O+O, 17 of 53) are left out
(status 1). What changes at high rate is not only the overall dE/dx scale but the spacing of the bands: protons and
pions drift apart by different amounts, which is why the calibration needs an offset δ besides the gain g. At the
highest rates even g and δ no longer describe the pion and proton peaks well within a segment. The z/angle correction
helps a lot: the median fit χ²/ndf of the p+p runs at 650-720 kHz drops from 1.6-10 to 1.4-3.2 (below 650 kHz:
1.0-1.3); five of the six are at 1.4-1.7, while 80891 (698 kHz) stays at 3.2. Since the band shift grows
with rate and the space charge in the TPC grows with rate, the natural next steps are (a) a correction that depends
on the segment's rate as well as the run, e.g. a cluster map per group of segments instead of per run, since the z
dependence itself may change during a fill; (b) a third calibration term, e.g. a gain that depends on the dE/dx level,
checked with kaons, which are not used in the fit; (c) a per-run decision admitting runs whose fits are good, rather
than one rate threshold. In O+O two high-rate runs (82624, 82625) have no measurable pion peak in one |η| bin of the
track factor, so the track factor would need wider bins or a fit there.

**Tracks with bunch crossing 0.** About 21% of the production tracks carry crossing 0. If some of them are tracks whose
crossing was not determined rather than tracks from the triggered crossing, their cluster z (and so their map cell)
is wrong. Comparing the dE/dx and the cluster-|z| distributions of crossing-0 tracks with those of other crossings
would settle whether they need special treatment (e.g. the angle part of the correction only).

**Very low-rate runs.** In the lowest-rate O+O run (82526, 16.7 kHz) there are too few protons per segment to separate
gain from offset, and the run is excluded. A run at such a low rate barely drifts, so one gain and offset for the
whole run would likely be good enough; this would need a run-level option in `makeDedxTable.C`.

**Low-momentum sag.** The common factor 1 − d·e<sup>−p/p<sub>0</sub></sup> (section 2.6) describes a sag of the
peaks below about 0.2 GeV/c that is a property of the dE/dx measurement, not of the particle species. Understanding it
(cluster counts and path-length corrections for strongly curling tracks) could remove the factor.

**Light nuclei.** The sag of the deuteron and triton peaks below the π-K-p curve (section 2.8) is described, not
explained. A simulation of the energy loss before and inside the TPC would test whether it is the
energy loss. Most of the measured nuclei probably come from detector
material; a sample of primary nuclei would show whether they behave the same.

**Finer cluster map.** The map is per run, TPC side and module (R1, R2, R3). Pad-row or sector granularity,
or a map that follows dead or hot regions, would need more events per run but uses the same machinery.

**Tracks above |η| = 1** take the track factor of the last bin (0.9 < |η| < 1.0). Measuring R there needs pions at
larger |η| in the calibration sample.

**Gate purity estimate.** The composition fit behind the purity tables gives proton "purity" above 1 at low momentum.
A constrained fit (fractions limited to [0, 1], electron shape from data) would fix the tables; the gates do not depend
on it.

**KFParticle.** The patch (section 3.2) should move onto the current KFParticle upstream, which already contains speed
updates in the same files. An option for exclusive gates (a track counts as species X only if it is in no other
species' gate) is implemented locally and could be offered upstream with it.

**New productions.** Section 4 is a chain of scripts and macros run by hand. Wrapping it into one driver with the QA
checks between steps (map precision, track factor precision, table fit quality) would make the next production's
calibration a single job.

## 7. Repository contents

| directory | |
|---|---|
| `module/` | `DedxStabilizer` (SubsysReco), `TrackDedxMap` (node object), `DedxClusterCorr.h` (the shared per-track dE/dx with cluster correction), build files |
| `observer/` | `DedxObserver` (SubsysReco) and its Fun4All macro; `buildCorrMap.C`, `trackResid.C` (z/angle correction); `summarizeObs2.C`, `makeDedxTable.C` (table); `gateHists.C`, `deriveGates.C`, `deriveNucleiGates.C` (gates); `corrClosure.C`, `plotTimeline.C` (checks and figures); `summarizeObs.C` (per-run z-curves); `dedxReferenceCurves.root` (start values) |
| `scripts/` | `dedx_filter_chunks.sh`, `DedxSegmentStatus.h` |
| `tables/` | per calibration version: tables, status files and gates (with check PDFs) per production and system |
| `KFP_Changes/` | KFParticle patch and its README |
| `plots/` | the figures in this README (PNG and PDF) |
