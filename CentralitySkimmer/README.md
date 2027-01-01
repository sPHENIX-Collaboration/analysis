# CentralitySkimmer

Makes a small tree with centrality information from the calorimeter DSTs, one row per trigger, to be joined to
any other tree of the same run that stores the GL1 BCO (for example the [`Collect`](https://github.com/sPHENIX-Collaboration/analysis/tree/master/Collect) trees).

## Why

The MBD, sEPD and ZDC DSTs have one value per channel per trigger, with no data for the other bunch crossings of a
streaming readout frame. So centrality from detectors outside the Si+TPC acceptance exists only for the
**triggered crossing (crossing = 0)**.

## Method

`macros/Fun4All_CentralitySkimmer.C` reads a `DST_CALOFITTING` file and the `DST_ZDC_RAW` file of the same run and
segment, and runs the standard modules: `CaloTowerBuilder` (ZDC), `MbdReco`, `EpdReco`, `ZdcReco`,
`GlobalVertexReco`, `MinimumBiasClassifier` and `CentralityReco`. The calibrations are the CDB payloads of the run.
`CentralitySkimmer` then writes their results and the inputs they used, so the minimum bias selection and the
centrality can be redone from the tree if the calibrations change.

For O+O, `CentralityReco` sums the MBD charge over all 128 channels (`set_sum_all_channels(true)`, since 2027-01-01); for pp and Au+Au, only
over tubes that pass its charge and time cuts. O+O files made before have `centBin` and `centCharge` with the cuts: do not mix them with new ones.
`isMB` is the same in both.

    root -b -q 'Fun4All_CentralitySkimmer.C(0,"DST_CALOFITTING_...root","DST_ZDC_RAW_...root","cent.root","2026p007","OO")'

The first argument is the number of events (0 = all). The species ("pp", "OO" or "AA", where AA is Au+Au) sets the cuts of the
`MinimumBiasClassifier`. Build with `sh do_build.sh` (needs `$MYINSTALL`).

## Tree `centTree`

Side index: 0 = south, 1 = north.

| branch | content |
|---|---|
| `run`, `segment`, `evt` | run, segment of the input DST, event number |
| `bco` | GL1 BCO of the trigger: **join on `run` and `bco`, for crossing = 0** |
| `trigLive`, `trigScaled` | GL1 live and scaled trigger bits |
| `isMB` | passes the `MinimumBiasClassifier` (it does not look at the trigger bits) |
| `centBin`, `centCharge` | centrality bin (1 = most central 1%; -1 = none) and the scaled MBD charge it comes from |
| `mbdZ`, `mbdZerr`, `mbdT0` | MBD vertex z (cm), its error, and t0 (ns) |
| `mbdN[2]`, `mbdQ[2]`, `mbdT[2]` | MBD tubes hit, charge and mean time per side |
| `mbdPmtQ[128]`, `mbdPmtT[128]` | charge and time per tube (0-63 south, 64-127 north) |
| `epdE[2][16]` | sEPD sum per ring in nMIP, ring 0 = innermost, tiles above 0.5 nMIP, each tile capped at 50 nMIP |
| `epdEtrunc[2][16]` | the same with a cap of 3 nMIP, to limit Landau tails |
| `epdN[2][16]` | sEPD tiles above 0.5 nMIP per ring |
| `epdQx[4][2][16]`, `epdQy[4][2][16]` | sEPD Q vectors per harmonic (first index 0-3 = n 1-4), side and ring |
| `zdcE[2]` | ZDC energy per side from `ZdcReco` |
| `zdcAdc[2][3]` | uncalibrated signal of the three ZDC modules per side |

Hot, uncalibrated and uninstrumented sEPD tiles are left out. The sEPD threshold and caps are stored in the file
(`CentralitySkimmerSettings`).

## sEPD Q vectors

`epdQx` and `epdQy` are sums over the tiles of a ring of w cos(n phi) and w sin(n phi), where w is the tile signal
that also goes into `epdE`. They are **not** normalized, recentered or flattened. The threshold, the cap and the
weights are the defaults of `EventPlaneReco`, so its raw Q vector of one side is

    Q_n = sum over rings of epdQ[n-1][side][ring] / sum over rings of epdE[side][ring]

with rings 1-15: `EventPlaneReco` leaves out ring 0 by default. Because the rings are kept apart, the innermost ones
(possible spectator or beam background contributions) can be left out of the centrality and of the event plane.

## Use

For centrality-dependent results require `isMB` **and** a scaled MBD minimum bias trigger bit. The other triggers
(jet, photon) also fire on minimum bias collisions and pass `isMB`, but they bias the centrality.
