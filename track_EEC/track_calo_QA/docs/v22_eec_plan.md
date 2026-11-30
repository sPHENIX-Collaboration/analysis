# v22 plan: the in-jet track EEC with the trackCaloQA selection and T1 cleanup (drafted 2026-11-30, built 2026-11-30)

## Where the QA studies leave the EEC

The trackCaloQA studies (v5-v21) were started in order to understand whether the track content of the calorimeter
jets used for the EEC could be trusted, and they have reached a point at which the measurement itself can be redone
with what was learned. The data/sim deficit of tracks per jet at low jet pT was found to be mostly a jet-population
effect rather than a tracking inefficiency: the raw 10-15 GeV excess and the positive-track excess at the OHCal lead
tower are reproduced once the PYTHIA8 Detroit MB sample is added to the jet samples (v15, v18), and with MB the
all-jets track/jet data/sim ratio rises to 0.88-0.91 at calibrated 14-23 GeV. A data-only class of jets with no
charged particles from the vertex remains (11.9% in data against 5.5% in sim+MB at raw 10-15, v18), as do the
Si-partner jets, which were shown to be an INTT crossing artefact rather than a missing-track population. On the
tracking side, the data close-pair excess (x5 at R_L < 0.02) was traced to tracks sharing a silicon tracklet (v20),
and the track-level cleanup T1 (union-find groups of all-cut tracks sharing >= 2 Si clusters, keeping the lowest
chi2/ndf) flattens the data/sim close-pair shape from 4.8 to 0.97 at R_L 0.01-0.02 (v21). As such, the EEC can now
be measured with a jet selection that removes the no-charged jets and a track list from which the shared-silicon
artefact has been removed.

The old trackEEC module (`track_EEC/src/trackEEC.cc`) is not used for this. It associates tracks to the vertex with
`SvtxTrack::get_vertex_id()` (line 441, on by default), which is always 0 on ana581 slim tracks, and it has neither a
truth path nor the Si-sharing grouping. The EEC is instead built into the trackCaloQA library, so that the event,
vertex, track and jet selections are the ones validated in v12-v21.

## A. Implementation

As built (2026-11-30), the EEC is a new module, `trackJetEEC` (`src/trackJetEEC.{h,cc}`), in the trackCaloQA library,
rather than an EEC-only mode inside trackCaloQA, because the selection in `trackCaloQA::process_event` is interleaved with
the QA blocks over some 3300 lines and could not be switched off cleanly. The new module copies the v12-v21 selection
(sample stitching, MBD and crossing-0 vertex choice without merging, track-list membership, the C0 cuts, the T1 union-find,
the calo jets with tower fractions and the TimingCut decision, the detector-eta cone of v20/v21) and reads neither the TPC
clusters nor any of the QA inputs. Because the code is copied, it is checked against trackCaloQA by a closure run in the
same job (section G). The jet requirement is computed in three forms on every jet: r = 0 (none), r = 1 (the nominal
requirement, >= 1 T1-kept C0 track in the cone) and r = 2 (the v21 good jet, d1 or d2, used only for the closure). The source
was backed up to `src_backup_20261130_preV22`, and the library is installed in its own prefix
(`/sphenix/user/bkimelman/sPHENIX/install_v22`), which the job scripts put ahead of the usual install. The jobs are in
`macros/full_v22` (`Fun4All_trackJetEEC_{data,simPoly}.C`, `trackJetEEC_{data,sim}_poly_v22.sh`, condor files, and
`v22_closure.C`); WITHQA=1 also runs trackCaloQA in the v21 configuration.

## B. Event selection

The data events are required to fire the Jet 10 GeV + MBD NS >= 1 trigger, to have an MBD vertex with |z| < 10 cm,
and to pass the calibrated timing cut (the pol4 `fit_final` payload frozen in full_v12, leading-tower and MBD Δt
mode). The sim events have the same MBD and vertex requirements with no trigger or timing cut, as in v8-v21. The
primary vertex is the crossing-0 track vertex chosen by `kVtxBusiestNearMbd`, i.e. the vertex with the most tracks
among those within the MBD match window. This differs from the v12-v21 default (`kVtxMbdMatch`) in the 4.3% of data
events where the MBD-closest crossing-0 vertex is not the busiest, and in those events the jet's tracks were seen to
come from the busiest vertex (v18). The v21 default is kept as a cross-check: since the module is cheap, a second instance
with `kVtxMbdMatch` runs in every data and sim job and writes `*_trackJetEEC_mbdVtx.root` next to the nominal output.

## C. Track selection

The tracks are the v21 C0 set: crossing 0, membership in the primary vertex's track list (via
`SvtxVertex::begin_tracks()`), |DCA_xy| < 0.5 cm, |DCA_z| < 0.2 cm, pT > 0.5 GeV, and the silicon, TPC, total-cluster
and chi2/ndf quality cuts of v12-v21. The T1 cleanup is then applied to the whole event before any jet is
considered: tracks whose Si seeds share >= 2 Si clusters (the same Si seed counting as sharing all of them) are
linked, the connected components are formed, and in each group of two or more only the track with the lowest
chi2/ndf is kept. The T0 list (no cleanup) is carried alongside as a bit on each track, so that every EEC histogram
exists for both, since the cost of T1 differs between data (2.6% of in-cone tracks removed) and sim (0.27%), and the
size of that difference on the final EEC has to be shown.

## D. Jet selection

Jets are anti-kT R = 0.4 tower jets with |η| < 0.7 that pass the v8 calorimeter-fraction cuts
(0.1 < E_OH/E < 0.9, E_IH/E < 0.5, 0.1 < E_EM/E < 0.9, computed from the constituent towers as in TimingCut). A jet
on the reco side (data and sim) additionally has to contain at least one T1-kept track within ΔR < 0.4 of its axis.
Because the requirement is applied after T1, the track it relies on is guaranteed to be in the EEC track list. The
same jets are also filled without this requirement (the Si-class bit is stored on the jet), so that the number and
the EEC of the jets it removes can be shown, in data and sim.

The jets are binned in three ways. In calibrated pT, the data use the EMfrac JES (`JES_Calibration_EMfrac_v2`) and the
sim uses the `AntiKt_Tower_r04_calibData` node, which applies the data JES to the sim jets (the MDC2 tag gives the sim
a factor of 1), with bin edges 5, 10, 15, 20, 30, 40, 60 and 200 GeV. In raw pT, the edges are 5, 10, 15, 20, 25, 30, 40,
60 and 200 GeV. A jet is selected when its raw pT >= 10 GeV or its calibrated pT >= 10 GeV, so that the calibrated
10-15 GeV bin is not cut by the raw threshold; however, that bin remains incomplete in sim, because the MB pre-filter keeps
only events with a raw jet >= 9.5 GeV, and in data it sits on the Jet10 trigger turn-on, so it should be treated as a
monitor rather than a result. The raw 5-10 bin only holds jets selected by their calibrated pT. In truth pT (sim only),
the truth jets use the calibrated edges.

## E. The EEC and what is stored

For each selected jet, every pair i < j of kept tracks within ΔR < 0.4 of the jet axis is filled at
R_L = sqrt(Δη² + Δφ²) in the 30 logarithmic bins of h21_eecRL (0.01-0.8), weighted by pT,i pT,j, the product of
the two track pTs with no jet-pT denominator (user's choice, 2026-11-30), so that the weight does not depend on the
calorimeter scale or on which jet-pT axis is used for the binning. The same weight is used at truth level. The
unweighted pair count and the number of jets per bin are filled as well, so that other normalisations can be formed
afterwards. The histograms are TH3s with axes R_L, variant and jet bin:

- `h22_eecCal`, `h22_eecRaw`: reco EEC, variant = (T0, T1) x (with, without the track requirement) x (weighted,
  unweighted).
- `h22_nJetCal`, `h22_nJetRaw`: selected jets per bin and variant.
- `h22_eecTruth`, `h22_nJetTruth` (sim): truth jets (`AntiKt_Truth_r04`, clustered from all final-state particles,
  charged and neutral, which also give the truth jet pT), with the EEC formed only from the charged final-state
  primaries with pT > 0.5 GeV within ΔR < 0.4 of the truth jet axis, weighted with pT,i pT,j as on the reco side;
  filled for all truth jets and for the truth jets matched
  (ΔR < 0.3) to a selected reco jet, so that the effect of the reco jet selection on the truth EEC is visible.
- `h22_jetResp` (sim): matched reco calibrated pT, reco raw pT and truth pT, for the jet-pT unfolding.
- `h22_eecMatched` (sim): the reco EEC of matched jets binned in truth jet pT, alongside the truth EEC of the same
  jets, as the first ingredient of a pair-level correction.
- Cut flows for events, jets (fractions, timing, track requirement) and tracks (C0 cuts, T1 removal).

A per-jet tree `jet22` is also written, holding the jet kinematics (raw, calibrated, and matched truth pT, η, φ,
fractions, the track-requirement bit, the event weight) and the in-cone tracks (pT, η, φ, charge, T1 bit), together
with the truth constituents in sim. With this, the binning, the weight and the track requirement can be changed
without another pass over the DSTs. In the data it is expected to amount to a few GB, which is acceptable; if it is
much larger it will be limited to jets with calibrated pT > 15 GeV.

## F. Samples and jobs

The data are the 3632 jobs of `runlist_trackCaloQA_data_ana581_golden.list` (ana581_2026p005_v001, run3pp, poly
seeding, the good tracking and calorimeter runs used in v12-v21). The sim is the run-29 no-pile-up PYTHIA8 sample,
re-tracked with the run3pp poly-seeding chain (`Fun4All_trackCaloQA_simPoly.C`): jet10, jet12, jet20, jet30, jet40 and
jet50 (1000 jobs each) with the truth-window stitching of v15-v21, plus all 10000 Detroit MB segments with the calo-jet
pre-filter at raw 9.5 GeV and the MB truth window (lead truth jet < 10). The output goes to
`/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v22_eec`, merged with the chunked data merge and the
provenance check.

It should be noted that the sim below about calibrated 18 GeV (raw 10-15) depends heavily on the MB sample, of which
only about 20 jets pass the selection, each carrying about 40% of the sim weight in those bins (v18). The lowest bins
in sim will therefore be statistically weak; they are kept and flagged rather than dropped. A larger low-pT sample
(the run-28 Jet5, which would need the G4Hits-to-TRKR_HIT step) is outside the scope of v22.

## G. Tests before submission

The build is checked with local runs of the data and sim scripts (WITHQA=1), looking at the memory, the cut flows and
the T1 removal fraction (data ~2.6%, sim ~0.3% of in-cone tracks). As a closure, `v22_closure.C` compares the unweighted
T0 and T1 pair counts of the `kVtxMbdMatch` instance with r = 2 against h21_eecRL of trackCaloQA from the same events, per
R_L bin in the raw bins 10-15, 15-20, 20-30 and >= 30 GeV, and the good-jet counts against h19_nJet; they should be
identical.

## H. Choices (decided with the user, 2026-11-30)

1. Vertex choice: `kVtxBusiestNearMbd`, with `kVtxMbdMatch` as a cross-check instance (run in every job, since it is cheap).
2. EEC weight: pT,i pT,j only, with no jet pT² in the denominator, at reco and truth level.
3. Truth: jets and jet pT from all final-state particles (charged and neutral); the EEC from charged final-state
   primaries with pT > 0.5 GeV within ΔR < 0.4 of the truth jet axis, as in data.
4. Per-jet tree in the data: yes, limited to calibrated pT > 15 GeV if it is too large.
5. T1 link threshold: >= 2 shared Si clusters, as in v21.
