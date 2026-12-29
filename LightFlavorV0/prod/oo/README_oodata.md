# prod/oo -- O+O data stage (set `oo_ana591_2026p007`)

K0S -> pi pi and Lambda -> p pi candidates of the O+O runs (`config/runs_oo9.txt`) with the KFParticle macros of the p+p data
stage, together with the seed table and the event information of the same events. The seed-class stage (`README.md`) is the
same job without KFParticle; it fixed the event classes (`config/oo_seedcls_edges.txt`).

| Step | Command | Result |
|---|---|---|
| job list of a run | `bash prod/oo/mklist_oodata.sh RUN [sel\|use] [NTARGET] [NSEG] [TAG] >> list.txt` | segment lists in `$SETDIR/condor/oodata/lists[_TAG]/`, one line `run list jobname` per job |
| submission | `bash prod/oo/submit_oodata.sh list.txt [NEV=..] [MEM=..] [DISK=..]` (`LFV0_DRYRUN=1` prints only) | Condor cluster; record in `logs/submit.txt`, `logs/provenance.txt` |
| check | `bash prod/oo/oopilot_run.sh list.txt TAG` | `logs/oopilot_TAG.txt`, `data/check/oopilot_TAG.{root,png,list}` |

One job (`job_oodata.sh`, job file `oodata.job`) runs, for every track segment of its list, two passes over the same inputs:
1. `Fun4All_OoSeeds.C` (unchanged): `nss/nss_table_<run8>_<seg5>.root` (tree `vtx`, one entry per track vertex) and
   `ev/ooevt_<run8>_<seg5>.root` (tree `ev`: GL1 words, MBD vertex, minimum-bias flag, centrality centile, crossing-0 vertex).
2. `prod/data/Fun4All_HF_Polyseed.C` + `HF_selections_Oct26.C` (unchanged, as in p+p): `pipi_reco/` and `ppi_reco/`
   `outputKFParticle_*_<run8>_<seg5>_00000.root` (tree `DecayTree`).
Outputs: `$SETDIR/data/run_<run8>/{nss,ev,pipi_reco,ppi_reco,logs}`. Inputs are read in place; outputs and the job log are
written in the job's scratch directory and copied at the end. Job log: one `SEG` line per segment (return codes, wall time of
each pass, output sizes, event counts) and `OODATAJOB END ... bad 0 rc 0` when all segments are complete.

Join: candidate `eventNumber` = `evt` of the `ev` and `vtx` trees within one (run, segment); candidate `primary_vertex_ID` =
`vid` of the `vtx` tree.

`macros/oopilot.C` (through `oopilot_run.sh`), raw counts, no efficiency correction:
- events: GL1 scaled bit 12 or 14, |z_MBD| < 10 cm, centile available; class vertex = crossing-0 vertex with the most tracks;
  seed count = its `na_dd` (0 without a vertex); classes from `config/oo_seedcls_edges.txt`;
- candidates: selection of the p+p work (`macros/cutvars.h`, all cuts; daughter |eta| and pT cuts from the set, else the
  values of the p+p set `ana591_2026p007`), both tracks in crossing 0; variant A = all of these in accepted events, variant
  B = primary vertex is the class vertex; Lambda and Lambda-bar without and with the dE/dx cut (3 sigma, p+p bands);
- output: per class and classification the K0S, Lambda, Lambda-bar yield (signal window minus sidebands), its error, S/B and
  yield per accepted event; inclusive and pT-binned peak position and width; dE/dx of the daughters in units of the p+p band
  width; crossings of the selected candidates; comparison of the event and seed tables with the seed-class stage; cost per
  segment. Lines starting with `OOPILOT FLAG` name what is outside the expected range.

Not done here: the O+O set config has no selection keys (`ETADAU`, `PTDAU`, `PTKMIN`, `PTLMIN`) yet; merging of the
per-segment files; efficiencies.
