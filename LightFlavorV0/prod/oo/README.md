# prod/oo -- O+O seed-class stage (set `oo_ana591_2026p007`)

Purpose: the event classes of the O+O analysis. Two classifications with the same number of classes:
centrality (MBD, `CentralityInfo` centile) and seed multiplicity (`na_dd` of the crossing-0 vertex with the most tracks,
0 if the event has none), the seed classes population-matched to the centrality classes.

| step | command | output |
|---|---|---|
| job list | `bash prod/oo/mklist_ooseed.sh RUN [NTARGET=200] [NSEG=20] >> list` | `$SETDIR/condor/ooseed/lists/` |
| submit | `bash prod/oo/submit_ooseed.sh list` | `$SETDIR/seedcls/run_<run8>/{nss,ev,logs}` |
| edges | `root -l -b -q 'macros/ooedges.C+("list of run ev nss","out.txt","out.root")'` | table + edges |

One job pass per track segment (`Fun4All_OoSeeds.C`): NSiSeedTable of the p+p data stage + `OoEvt.h` (tree `ev`:
GL1 scaled word, MBD vertex, minimum-bias flag, centile, most-track crossing-0 vertex), joined by `evt`. No KFParticle.

Event selection of the classes: GL1 scaled bit 12 or 14, |z_MBD| < 10 cm, centile available.
Centrality class k = centile in (5k, 5k+5] % (`lround(100 * centile) - 1` divided by 5).

Edges in use: `config/oo_seedcls_edges.txt` (copy in `$SETDIR/inputs/seedcls_edges.txt`), 19 classes, approved 2026-12-28.
Known properties (measured on 708,209 events, 1716 segments of the nine runs, `seedcls/ooedges.txt`):
- the selected sample does not hold 5% per centrality class (5.8% at 0-5% falling to 1.7% at 95-100%);
- classes 90-95% and 95-100% are one class (seed count 0; integers cannot separate them);
- the seed classes below a seed count of about 9 have the same mean centrality (72-78%);
- edges and class shares are the same in all nine runs (median seed count 30 in each).
