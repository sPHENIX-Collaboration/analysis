# INTT Si–Calo nanoDST reference

Source: [nDST_contents.docx](nDST_contents.docx)

| ROOT TTree | Contents |
| --- | --- |
| `evtTree` | Event counters, GL1 triggers, vertices, and detector multiplicities for event selection |
| `SiClusAllTree` | All MVTX and INTT clusters for cluster distributions |
| `SiClusTree` | Silicon clusters used in tracks for track–hit association |
| `truthTree` | MC truth particles, available only in simulation nDSTs |
| `caloTree` | EMCal clusters and their constituent towers for energy and shower analysis |
| `TopoClusTree` | Topological clusters and their EMCal, IHCal, and OHCal energy contributions |
| `trackTree` | Reconstructed tracks, EMCal projections, and silicon–EMCal matching for tracking and electron identification |

## `evtTree`

| Branches | Type | Meaning |
| --- | --- | --- |
| `evt`, `caloevt`, `evtseq` | `int` | Analysis event number, calorimeter processing counter, and EventHeader sequence number, respectively |
| `bco`, `scaledtrig` | `uint64` | GL1 Bunch Crossing Orbit value and scaled trigger bit mask, respectively |
| `crossing` | `int` | GL1 bunch crossing number |
| `nintt`, `nintt50`, `nmaps` | `int` | INTT clusters, INTT clusters passing an additional selection, and MVTX (formerly MAPS) clusters, respectively |
| `nemc`, `nemc02` | `int` | Clusters in the EMCal RawCluster container and stored EMCal clusters with energy above 0.2 GeV, respectively |
| `nsiseed`, `nsiseed0` | `int` | Silicon tracks/seeds before and after additional selection, respectively |
| `xvtx`, `yvtx`, `zvtx` | `float` | Svtx vertex coordinates |
| `xgvtx`, `ygvtx`, `zgvtx` | `float` | Representative global vertex coordinates |
| `gvtx_type` | `vector<int>` | Global vertex types |
| `gvtx_x`, `gvtx_y`, `gvtx_z` | `vector<float>` | Global vertex coordinates |

The source does not specify the additional selections for `nintt50` or `nsiseed0`.

### GL1 scaled trigger bits

Channel `n` is set when `(scaledtrig & (1ULL << n)) != 0`. For example, use `n = 10` to test bit 10. The table lists the channels named in the source.

| Channel | Trigger | Channel | Trigger |
| ---: | --- | ---: | --- |
| 0 | `Clock` | 21 | `Jet8GeV` |
| 1 | `ZDC_NS` | 22 | `Jet10GeV` |
| 12 | `MBD_NS_vtx_10cm` | 23 | `Jet12GeV` |
| 13 | `MBD_NS_vtx_13cm` | 24 | `Photo2GeV_MBD_NS` |
| 14 | `MBD_NS_vtx_150cm` | 25 | `Photo3GeV_MBD_NS` |
| 16 | `Jet6GeV_MBD_NS` | 26 | `Photo4GeV_MBD_NS` |
| 17 | `Jet8GeV_MBD_NS` | 27 | `Photo5GeV_MBD_NS` |
| 18 | `Jet10GeV_MBD_NS` | 28 | `Photo2GeV` |
| 19 | `Jet12GeV_MBD_NS` | 29 | `Photo3GeV` |
| 20 | `Jet6GeV` | 30 | `Photo4GeV` |
| | | 31 | `Photo5GeV` |

## `SiClusAllTree` and `SiClusTree`

| Branches | Type | Meaning |
| --- | --- | --- |
| `evt` | `int` | Event number |
| `Siclus_trackid` | `vector<int>` | Track ID |
| `Siclus_layer` | `vector<int>` | Detector layer, 0–2 for MVTX and 3–6 for INTT |
| `Siclus_x`, `Siclus_y`, `Siclus_z` | `vector<float>` | Global cluster coordinates (cm) |
| `Siclus_t` | `vector<int>` | MVTX strobe ID or INTT time bucket ID |

## `truthTree`

| Branches | Type | Meaning |
| --- | --- | --- |
| `truth_pid`, `truth_id` | `vector<int>` | Particle PDG ID and Geant4 track ID, respectively |
| `truth_px`, `truth_py`, `truth_pz`, `truth_pt` | `vector<float>` | Momentum components and transverse momentum (GeV/c) |
| `truth_x`, `truth_y`, `truth_z` | `vector<float>` | Particle production position (cm) |
| `truth_e` | `vector<float>` | Total particle energy (GeV) |
| `truth_eta`, `truth_phi` | `vector<float>` | Pseudorapidity and azimuth (rad), respectively |
| `truth_primary_id`, `truth_parent_id` | `vector<int>` | Corresponding primary particle track ID and parent Geant4 track ID, respectively |
| `truth_vtxid` | `vector<int>` | Particle production vertex ID |
| `truth_vtx_x`, `truth_vtx_y`, `truth_vtx_z` | `vector<float>` | Primary vertex coordinates (cm) |

## `caloTree`

| Branches | Type | Meaning |
| --- | --- | --- |
| `calo_evt` | `int` | Calorimeter-side event number |
| `x`, `y`, `z`, `r` | `vector<float>` | EMCal cluster coordinates and radius (cm) |
| `phi`, `eta` | `vector<float>` | Cluster azimuth (rad) and pseudorapidity, respectively |
| `energy` | `vector<float>` | Cluster energy (GeV) |
| `chi2`, `prob` | `vector<float>` | Cluster shower-shape χ² and probability, respectively |
| `Calo_tower_ieta`, `Calo_tower_iphi` | `vector<vector<int>>` | Constituent tower η and φ bin indices |
| `Calo_tower_e` | `vector<vector<float>>` | Tower energy assigned to the cluster (GeV) |
| `Calo_tower_x`, `Calo_tower_y`, `Calo_tower_z`, `Calo_tower_r` | `vector<vector<float>>` | Tower center coordinates and radius (cm) |
| `Calo_tower_eta`, `Calo_tower_phi` | `vector<vector<float>>` | Tower center pseudorapidity and azimuth (rad), respectively |
| `Calo_tower_time` | `vector<vector<float>>` | Tower timing |

## `TopoClusTree`

| Branches | Type | Meaning |
| --- | --- | --- |
| `evt` | `int` | Event number |
| `clus_e` | `vector<float>` | Total topological cluster energy (GeV) |
| `clus_x`, `clus_y`, `clus_z`, `clus_r` | `vector<float>` | Cluster coordinates and radius (cm) |
| `clus_eta`, `clus_phi` | `vector<float>` | Cluster pseudorapidity and azimuth (rad), respectively |
| `clus_chi2`, `clus_prob` | `vector<float>` | Cluster shower-shape χ² and probability, respectively |
| `clus_emcal_e`, `clus_ihcal_e`, `clus_ohcal_e` | `vector<float>` | Energy contributions from EMCal, inner HCal, and outer HCal, respectively (GeV) |

## `trackTree`

### Basic track information

| Branches | Type | Meaning |
| --- | --- | --- |
| `evt` | `int` | Event number |
| `track_id` | `vector<uint>` | Reconstructed track ID |
| `x0`, `y0`, `z0` | `vector<float>` | Track reference position (cm) |
| `px0`, `py0`, `pz0`, `pt0` | `vector<float>` | Momentum components and transverse momentum (GeV/c) |
| `eta0`, `phi0` | `vector<float>` | Track pseudorapidity and azimuth (rad), respectively |
| `chi2ndf` | `vector<float>` | Track fit χ²/ndf |
| `dxy`, `dz` | `vector<float>` | Transverse distance and Z coordinate difference between the global vertex and track reference point, respectively (cm) |
| `charge` | `vector<int>` | Track charge |
| `nmaps`, `nintt` | `vector<int>` | MVTX and INTT cluster counts used in the track, respectively |
| `innerintt`, `outerintt` | `vector<int>` | INTT cluster counts in inner layers 3–4 and outer layers 5–6, respectively |
| `crossing` | `vector<short>` | Track bunch crossing information |
| `track_id_truth` | `vector<int>` | Matched Geant4 track ID, valid only in simulation nDSTs |

### EMCal projections

| Branches | Type | Meaning |
| --- | --- | --- |
| `x_proj_emc`, `y_proj_emc`, `z_proj_emc` | `vector<float>` | Projected position at the inner EMCal surface (cm) |
| `px_proj_emc`, `py_proj_emc`, `pz_proj_emc`, `pt_proj_emc` | `vector<float>` | Momentum components and transverse momentum at the EMCal surface (GeV/c) |
| `eta_proj_emc`, `phi_proj_emc` | `vector<float>` | Pseudorapidity and azimuth (rad) of the momentum direction at the EMCal surface, respectively |
| `x_proj_oemc`, `y_proj_oemc`, `z_proj_oemc` | `vector<float>` | Projected position at the outer EMCal surface (cm) |
| `x_rv_proj_emc`, `y_rv_proj_emc`, `z_rv_proj_emc` | `vector<float>` | Projected position at the EMCal surface with the track charge reversed (cm) |

### Silicon–EMCal matching

| Branches | Type | Meaning |
| --- | --- | --- |
| `sicalo_pt`, `sicalo_phi`, `sicalo_eta` | `vector<float>` | SiliconCaloTrack transverse momentum (GeV/c), azimuth (rad), and pseudorapidity, respectively |
| `sicalo_dphi`, `sicalo_dz` | `vector<float>` | Azimuthal (rad) and Z (cm) differences between the silicon track and the EMCal cluster, respectively |
| `sicalo_emc_x`, `sicalo_emc_y`, `sicalo_emc_z`, `sicalo_emc_r` | `vector<float>` | Matched EMCal cluster coordinates and radius (cm) |
| `sicalo_emc_phi`, `sicalo_emc_energy` | `vector<float>` | Matched cluster azimuth (rad) and energy (GeV), respectively |
| `sicalo_emc_chi2`, `sicalo_emc_prob` | `vector<float>` | Matched cluster shower-shape χ² and probability, respectively |
