# KFP_Changes: KFParticle_sPHENIX with stabilized dE/dx and explicit dE/dx gates

`kfp_stabilized_dedx.patch` changes `offline/packages/KFParticle_sPHENIX` of coresoftware. It is made against
coresoftware **16dc8dc93** (the KFParticle_sPHENIX of release ana.591) and touches six files (+67 lines).

## What it adds

1. **`useStabilizedDedx(node = "TrackDedxStabilized")`**: KFParticle reads each track's dE/dx from the
   `TrackDedxMap` node written by `DedxStabilizer` instead of computing it. A track that is not in the node gets
   dE/dx −1 (fails any PID cut).
2. **Explicit dE/dx gates in a local PID file.** With `useLocalPIDFile(true)` and `setLocalPIDFilename(...)`, if the
   file holds `TF1` lower and upper gates for every species of the decay (`pi_lo`, `pi_hi`, `K_lo`, `K_hi`, `p_lo`,
   `p_hi`, dE/dx vs |p|), a track passes when `<sp>_lo(|p|) <= dE/dx <= <sp>_hi(|p|)`. Nothing else enters: the
   `setPIDacceptFraction` band and the centre curves are not used for the cut. Electrons use the pion gates. A file
   without the gate functions behaves as before (centre curve × (1 ± accept fraction)).
3. `Makefile.am`: links `libdedxstab_io` (the `TrackDedxMap` class).

## Applying it

```
# 1. build and install dedxStabilizer (module/) into $MYINSTALL first
# 2. then:
cd coresoftware/offline/packages/KFParticle_sPHENIX
git apply /path/to/dedxStabilizer/KFP_Changes/kfp_stabilized_dedx.patch
mkdir build && cd build
../autogen.sh --prefix=$MYINSTALL && make install
```

Source `$MYINSTALL` after the release (`setup_local.sh $MYINSTALL`) so this KFParticle_sPHENIX is the one loaded.

## Using it

```cpp
kfparticle->usePID(true);
kfparticle->useStabilizedDedx();
kfparticle->useLocalPIDFile(true);
kfparticle->setLocalPIDFilename("/path/to/dedxStabilizer/KFP_Changes/dedxGates_stabilized_ana591_pp.root");
```

`DedxStabilizer` must run before KFParticle in the same macro (see ../README.md, section 3.1).

## The gates file

`dedxGates_stabilized_ana591_pp.root` (p+p) and `dedxGates_stabilized_ana591_oo.root` (O+O), made by
`observer/deriveGates.C` from the stabilized dE/dx of observer seeds (≥ 30 TPC clusters, |η| < 1) in calibrated
segments: all ana591 p+p runs for p+p, the O+O reference run 82630 (over 500 segments) for O+O:

* per momentum bin and species, an iterative Gaussian fit to the stabilized dE/dx peak gives the centre μ(p) and
  width σ(p); a species is measured only where its band is well separated from the others;
* μ/(reference curve) and σ/μ are smoothed over neighbouring bins; outside the measured momentum range μ follows the
  shape of the reference curve and σ/μ keeps its edge value;
* gates: μ ± 3 σ (`<sp>_lo`, `<sp>_hi`); the centres are stored as `pi_band`, `K_band`, `p_band`;
* the measured points (`meas_mu_<sp>`, `meas_sigma_over_mu_<sp>`) and the settings (`TNamed settings`) are in the
  file; `dedxGates_stabilized_ana591_{pp,oo}.pdf` show the gates over the stabilized and the raw dE/dx.

The gates belong to the stabilized dE/dx of the table they were derived with: use them together with
`useStabilizedDedx()` and the table of the same production and system in `../tables/`.
