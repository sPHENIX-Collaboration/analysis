# INTT Calo System Reference

The SYSTEM reads the Si–Calo nanoDST, prepares per-event collections, and builds tracklets from silicon hits and their calorimeter associations. It calls the user analysis after this reconstruction. Use the sources below for the current C++ declarations and the [nDST reference](nDST_reference.md) for ROOT branch types, units, and detector-level meanings.

## Where to look in the code

| Question | Source |
|---|---|
| What is the C++ name and type of a variable that receives nDST data? | [INTT_Calo_Ana.h](../INTT_Calo_Ana.h) |
| Which tree and branch populate that variable? When is the entry read? | [LoadData.cpp](../LoadData.cpp), especially `LoadData()` and `GetEvent()` |
| What collections, structures, and fields does reconstruction expose? | [INTT_Calo_trkReco.h](../INTT_Calo_trkReco.h) |
| How are values filled, filtered, or associated? What do indices refer to? | [INTT_Calo_trkReco.cpp](../INTT_Calo_trkReco.cpp), starting with `LoadTrackerData()` and `Connect_Topo_and_Emc()` |
| What are the macro arguments and defaults? When are user functions called? | [INTT_Calo_Ana.cpp](../INTT_Calo_Ana.cpp) and [AnalyzeEvent.cpp](../AnalyzeEvent.cpp) |

## Event data and indices

- `GetEvent(i)` reads the same entry number in each event-level tree. Entry alignment is a contract of the nDST producer. Event counter branch values can differ between trees. Check that `truthTree` is available before using MC truth.
- The `vEmc_*` vectors share an index within the current event. `LoadTrackerData()` copies the values from the input EMCal vectors in order, subject to `Is_Hot_Emc()`. The current predicate always returns `false`, but if the filter is enabled, an index in `vEmc_*` can differ from the input cluster index. The outer index of the input `emc_tower_*` vectors is the input cluster index.
- TopoCluster values such as `vTop_r` and `vTop_e` are copied in input order without a Hot Tower filter. The association vectors, such as `vTop_emc` and `vTop_emc_emc_e`, are indexed by TopoCluster. `vTop_emc[itop]` is an index into `vEmc_*`, or `-99` when there is no match. `CaloInttMvtx::iEmc` uses the same index convention. Check validity before indexing. `vTop_emc_e` is the EMCal energy contribution to the TopoCluster, while `vTop_emc_emc_e` is the energy of the matched EMCal cluster.
- For silicon hits, `LoadTrackerData()` computes radius and azimuth from `x - xBC` and `y - yBC`, and takes `z` directly from the input. MVTX layers 0–2 are kept separate. For the nDST layer range 0–6, INTT layers 3–4 form the inner group and layers 5–6 form the outer group.

The current implementation appends to `vINTT0t`, `vINTT1t`, and `vMvtx0t` through `vMvtx2t` without clearing them at the start of each event. Confirm this with the SYSTEM maintainer before using these timing vectors as per-event arrays.

## Running the macro

| `INTT_Calo_Ana()` argument | Meaning | Default |
|---|---|---|
| `idatafile_` | Input nDST ROOT file | Required |
| `imode_` | `1` processes consecutive entries. `2` opens the interactive event display. | `2` |
| `rootfile_` | Output ROOT file in mode `1`. An existing file at this path is replaced. | `INTT_Calo_Ana.root` |
| `xBC_`, `yBC_` | Beam-center coordinates in cm, subtracted from silicon hit X and Y | `-0.018`, `0.126` |
| `istart_` | First input entry in mode `1`, counted from zero | `0` |
| `nevent_` | Number of entries requested in mode `1` | `100000` |

With a valid starting entry, mode `1` stops at the end of the input if fewer entries remain than requested. Set the beam-center coordinates for the input data. Mode `2` selects entries interactively and does not call the normal histogram writeout at exit.

## User analysis hooks

1. `INTT_Calo_trkUser_Init()` runs during initialization. In mode `1`, the output file is already open. Create analysis histograms here.
2. `INTT_Calo_trkUser()` runs after `GetEvent()` and `INTT_Calo_trkReco()` for each processed entry. Apply selections, calculate quantities, and fill histograms here. Treat the SYSTEM collections as read-only event data.
3. `INTT_Calo_trkUser_End()` runs at the end of mode `1`, before the SYSTEM closes the output file. Write user results here.

For student analyses, implement changes in `INTT_Calo_trkUser.h` and `INTT_Calo_trkUser.cpp`. The student runs the analysis and checks the results.
