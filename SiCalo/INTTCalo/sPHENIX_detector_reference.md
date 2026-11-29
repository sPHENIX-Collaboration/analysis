# sPHENIX Detector Parameter Reference

Source: [sPHENIX_detector.pdf](sPHENIX_detector.pdf), an excerpt from a NIM manuscript in preparation. The figures below are design parameters and performance goals. Check run-specific calibrations and analysis selection criteria separately. Radii and lengths are in mm unless otherwise stated. Divide values in mm by 10 to compare them with nDST coordinates in cm.

## Detector subsystems (PDF p. 2, Table 2)

| Subsystem | Radius (mm) | Length (mm) | Channels | Main features |
|---|---:|---:|---:|---|
| Magnet | 1420–1770 | 3850 | — | 1.4 T at 4596 A |
| Beam pipe | 20.76 | 1200.0 | — | Beryllium section with a wall thickness of 0.76 mm, −1017 < z < 183 mm |
| MVTX | 24–43 | 271 | 226,492,416 | 3 layers of pixel sensors, 29 × 27 µm pixels, rφ hit resolution of 5 µm, and timing resolution of 5–10 µs |
| INTT | 70–120 | 460 | 372,736 | 2 barrels of silicon strips, 78 µm pitch, and 13 ns timing resolution |
| TPC | 200–780 | 2110 | 159,774 | 72 GEM modules, position resolution of O(150 µm), and an Au+Au collision rate of 50 kHz |
| TPOT | 830–850 | 542 per module | 4096 | 16 Micromegas detectors, Ar:iC₄H₁₀ (95:5), position resolution of O(300 µm), and coverage of 8% of the TPC acceptance |
| EMCal | 900–1161 | 2990 | 24,576 | 256 × 96 towers made of scintillating fibers, tungsten powder, and epoxy |
| iHCal | 1156–1370 | 4340 | 1536 | 64 × 24 towers, 6144 scintillator tiles, and aluminum absorber plates |
| oHCal | 1823–2700 | 6316 | 1536 | 64 × 24 towers, 7680 scintillator tiles, and steel absorber plates |
| MBD | 50–150 | — | 128 | Cherenkov detector with 50 ps timing resolution at z = ±250 cm |
| sEPD | 46–900 | — | 744 | Scintillation detector at z = ±312.5 cm |
| ZDC | — | — | 6 | Hadronic calorimeters, 100 × 100 mm, at z ≈ ±18 m |

Figure 2 (PDF p. 3) shows a cross-section through the beam axis. The origin is the nominal interaction point (IP), and the dashed lines mark |η| = 1.1.

## Silicon layer geometry (PDF p. 3, Tables 3–4)

MVTX radii are measured from the MVTX centerline. The MVTX covers the full azimuth and |η| < 2. Each layer has a sensitive length of 271 mm and a material budget of 0.35% of X₀.

| MVTX layer | Radius range (mm) | Staves | Pixels |
|---|---:|---:|---:|
| 0 | 23.7–28 | 12 | 56,623,104 |
| 1 | 31.4–35.9 | 16 | 75,497,472 |
| 2 | 39.1–43.4 | 20 | 94,371,840 |

| INTT layer (Table 4 label) | Design radius (mm) | Design radius (cm) | \|η\| | Ladders | Δφ (%) | Power (W) | Mean X/X₀ (%) | Channels |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1a (inner) | 71.90 | 7.190 | 1.37 | 12 | 53 | 31.15 | 1.12 | 79,872 |
| 1b (outer) | 78.00 | 7.800 | 1.30 | 12 | 49 | 31.15 | 1.03 | 79,872 |
| 2a (inner) | 96.80 | 9.680 | 1.12 | 16 | 53 | 41.53 | 1.12 | 106,496 |
| 2b (outer) | 103.30 | 10.330 | 1.07 | 16 | 49 | 41.53 | 1.05 | 106,496 |

Table 4 uses its own layer labels. See the [nDST reference](nDST_reference.md) for the numeric `Siclus_layer` codes.

## TPC design parameters (PDF p. 4, Table 5)

The gas mixture is Ar:CF₄:iC₄H₁₀ (75:20:5). The drift field is 400 V/cm, the central membrane potential is approximately −43 kV, and the transverse diffusion is 60 µm/√cm. The TPC has 72 stacks of 4 GEMs, a 1.53 cm field cage thickness (0.015 X₀), and a field-shaping electrode pitch of 2.8 mm. See the TPC row in the subsystem table for the radii, length, position resolution, and channel count.

## Design goals by physics measurement (PDF p. 1, Table 1)

| Measurement | Design goals |
|---|---|
| Electrons | Tracking efficiency and purity both > 90% for pT > 3 GeV/c. Momentum resolution < 2% at 5 GeV/c. In central Au+Au collisions at pT = 4 GeV/c, electron identification efficiency > 70% and charged-pion rejection of 90:1 or better. |
| Photons | EMCal segmentation Δη × Δφ = 0.025 × 0.025. EMCal cluster triggering with substantial background rejection in p+p and Au+Au for Eγ > 10 GeV. EMCal energy resolution < 16%/√E ⊕ 5%. |
| Jets | HCal segmentation Δη × Δφ = 0.1 × 0.1. Energy resolution < 120%/√E in p+p for R = 0.2–0.4 and < 150%/√E in central Au+Au for R = 0.2. Inclusive jet energy scale uncertainty < 3%. Unbiased jet triggering in p+p and p+A using HCal and EMCal, and rejection of > 95% of high-pT charged-track backgrounds. |
| Heavy quarks | Distance of closest approach (DCA) resolution < 50 µm for prompt charged pions with pT > 1 GeV/c. |
| High statistics | Data acquisition rate of 15 kHz. |
