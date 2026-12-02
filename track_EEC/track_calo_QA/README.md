# track_calo_QA

Track and calorimeter-jet QA for the Run-3 (2025) p+p data, and the in-jet track
energy-energy correlator (EEC) built on top of it. The package compares tracks inside
calibrated anti-kT R = 0.4 tower jets between data (Jet10 + MBD triggered, poly-seeded
tracking, ana581 and ana585) and the PYTHIA8 + GEANT4 poly-seeded simulation. It was
developed to establish whether the track deficit seen in data jets is a physics effect
or a reconstruction artefact, and to define the track selection and cleanup used by the EEC.

## Contents

| Path | What it holds |
|---|---|
| `src/` | `libTrackCaloQA`: the `trackCaloQA` module (data/sim jet-track QA, all version studies as `hNN_*` histograms), `trackJetEEC` (in-jet track EEC, v22), `trackCaloEventDisplay` (single-event displays), and `TrackVertexIdCache` |
| `macros/` | Fun4All macros for data, sim and the in-job poly-seeded sim (`Fun4All_trackCaloQA_{data,sim,simPoly}.C`), merging (`mergeTrackCaloQA.C`, `hadd_trackCaloQA.sh`), the current data and sim run lists, and the plotting macros of each study (`plotV12.C` ... `plotV21.C` and others) |
| `macros/full_v22/` | the current production: EEC Fun4All macros, condor jobs for ana581 and ana585, closure/stitching/summary macros, the golden calo-tracking run overlap, the T1-order test and the truth-charge study |
| `macros/singlePion/` | single-pion OHCal tile-channelling study |
| `docs/` | one plan per version (`v12_plan.md` ... `v22_eec_plan.md`): motivation, what was built, and the results of that version |
| `note/` | LaTeX sources and figure macros of the internal note (the Overleaf project is the master copy) |
| `caloZeroScan/` | scan of the calorimeter DSTs for empty or corrupt files |

## Building

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
mkdir -p src/build && cd src/build
../autogen.sh --prefix=$MYINSTALL
make -j8 install
```

## Running

The data macro takes a track DST list and a calorimeter DST list for one run segment, e.g.

```
root -b -q 'macros/Fun4All_trackCaloQA_data.C(1000, 79510, 0, "trk.list", "calo.list", "trackCaloQA", "outdir")'
```

The trailing arguments switch on the version options (Si-seed jet requirement, TimingCut-style
calorimeter fractions, the OHCal jet-timing payload, the OHCal single-tower cut); the job
scripts in `macros/full_v22/` show the current settings. Outputs are merged with
`macros/mergeTrackCaloQA.C`, which also merges the provenance trees.

### Track to vertex association

`GlobalVertexReco` with `setVertexType(GlobalVertex::MBD)`, which the macros use so that the
jets get the MBD vertex, re-associates every track whose `SvtxTrack::get_vertex_id()` is not a
key of the `GlobalVertexMap`. With only the MBD vertex in that map, every track afterwards reads
vertex id 0. The analysis therefore takes track membership from the `SvtxVertex` track lists;
the DST vertex ids, which `trackCaloQA` still uses for the `h_trkAssoc_id_dca` comparison and
the `kAssocId` option, are saved by `TrackVertexIdCache`, which has to be registered before
`GlobalVertexReco`.

## History

The package was developed between 11 November and 2 December 2026 outside git, with each
production version ("vN") kept as a copy of the source (`src_backup_<date>_preVN`, taken
just before version N was started) and of its job scripts (`macros/full_vN`). The git history
was reconstructed from those copies on 2 December 2026, one commit per version, dated by the
time of the snapshot. The reconstruction is faithful for what was saved, but the following
parts are missing or incomplete:

- **v1 to v5.** Only `trackCaloQA.cc/.h` and some of the Fun4All macros were saved for the
  early versions; v1 and v4 have no snapshot of their own (v4 is folded into the v5 commit).
  The autotools files and `trackCaloEventDisplay` first appear in the v6 commit, although they
  existed earlier.
- **Partial snapshots.** For v7, v17 and v21 only the changed files were saved; the other
  files in those commits are carried over from the previous version.
- **Fun4All macros.** The macros were not copied with every version. A commit updates them
  only where a copy exists (v2, v3, v5, v7, v12, v17 to v19, and `mergeTrackCaloQA.C` at v17 to v21);
  otherwise the macro in the tree is that of an earlier version, and the version's own
  configuration is given by the macro call recorded in its commit message.
- **Job scripts.** The per-version condor and shell scripts are not in the history. They
  differed between versions mostly in bookkeeping (version tags, output and log paths, file
  list names); the one line that carries configuration, the Fun4All macro call, is quoted in
  each commit message together with the input production, output directory and condor
  cluster IDs.
- **Plans.** Each `docs/vN_plan.md` is added in the commit of its version, but in its final
  form, which includes the results recorded after that version ran.
- **Macros, note and the remaining files** (plot macros, the note sources, the run lists,
  `macros/full_v22`) enter in a single commit at the end, in their current form.

The original snapshot directories are kept on disk under `/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA`
but are not part of the repository.
