# Tutorial 2: the companion programs

Three programs in the `new` release read the `provenance` tree:

| Program | Question it answers |
|---|---|
| `check_provenance` | Did all my jobs use the **same** payloads for a given timestamp? |
| `extract-cdb-info` | **Which** payloads did they use? As YAML, or as a file to rerun the job with them |
| `cdb-frozen-tag-check` | Do the payloads match a **frozen tag** (e.g. calo001)? This is the proof for the IRC |

Input files come from Tutorial 1, or use the ready-made ones:

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
../tutorial1_jettree/make_tutorial2_inputs.sh     # makes them in tutorial1_jettree/run/ (~1 min)
# or: cp /sphenix/user/dlis/Projects/metadata_tutorial/run1/jets_*.root .
```

| File | DST segment | Tag |
|---|---|---|
| `jets_calo001.root` | 47289-00000 | calo001 |
| `jets_calo001_seg1.root` | 47289-00001 | calo001 |
| `jets_newcdbtag_seg1.root` | 47289-00001 | newcdbtag |

`run_tutorial2.sh` in this folder runs every command below:

```bash
./run_tutorial2.sh                  # reads ../tutorial1_jettree/run/ (Tutorial 1's files)
./run_tutorial2.sh DIR              # any folder with the three files, e.g. .../metadata_tutorial/run1
./run_tutorial2.sh -r [DIR]         # also reruns segment 1 with the extracted payloads (section 2)
```

Work files (YAML, calibration file, merged file, rerun output) go to `tutorial2_work/` in the current folder.

All three programs take `-t TREE` (default `provenance`) and any number of files. They work on
`hadd`ed files and accept wildcards.

---

## 1. `check_provenance`: are my jobs consistent?

```
usage: check_provenance [-t TREE] [-v] FILE...
  -v  also list the entries (file:entry) with the less common values
exit code: 0 all the same, 1 something differs, 2 error
```

**Scenario.** You run 10,000 jobs on `newcdbtag`. Half of them sit idle for an hour while new
calibrations are uploaded, so some jobs of the same run pick up different payloads.

Two segments, same tag:

```
$ check_provenance jets_calo001.root jets_calo001_seg1.root
checked 2 entries, 1 timestamp, 29 payload types
  cdb_globaltag: calo001
OK: same CDB payloads in all entries
```

Same run, but one job on `newcdbtag`:

```
$ check_provenance -v jets_calo001.root jets_newcdbtag_seg1.root
timestamp 47289, payload HCALIN_calib_ADC_to_ETower: 2 different urls in 2 entries
        1 entry    .../6fb4..._cdb_ihcal_tsc_temp_cosmic_47289_47290.root
        1 entry    .../afec..._HCALIN_calib_ADC_to_ETower_47289.root
             jets_newcdbtag_seg1.root:0
timestamp 47289, payload MBD_T0CORR: 2 different urls in 2 entries
...
checked 2 entries, 1 timestamp, 33 payload types
  cdb_globaltag: calo001 (1) newcdbtag (1)
DIFFERENT: 9 payloads
```

`(missing)` means one job asked for the domain and the other did not get it, e.g. newcdbtag has a
real `HCALIN_BadTowerMap` for this run while calo001 fell back to `HCALIN_BadTowerMap_default`.

Use the exit code in scripts:

```bash
check_provenance trees/*.root > /dev/null || echo "jobs disagree: rerun check_provenance -v"
```

`hadd` keeps one provenance entry per job, so checking the merged file is the same as checking the inputs:

```
$ hadd merged_calo001.root jets_calo001.root jets_calo001_seg1.root
$ check_provenance merged_calo001.root
checked 2 entries, 1 timestamp, 29 payload types
OK: same CDB payloads in all entries
```

---

## 2. `extract-cdb-info`: which payloads, and rerun with them

```
usage: extract-cdb-info [-t TREE] [-i] [-r RUN] [-o OUT] FILE...
  -i      also the payloads only carried in from the input DSTs (not used by the jobs)
  FILE    ROOT file, or .yaml/.yml written by extract-cdb-info
  -r RUN  write '<type> <url>' lines of RUN (for CDBInterface::ReadCalibrationsFromFile)
  -o OUT  write to OUT instead of stdout
```

**Scenario.** A postdoc hands a project to a student. The student must reproduce results made on
`newcdbtag` months ago, which has moved on since.

YAML, per timestamp:

```
$ extract-cdb-info jets_calo001.root jets_calo001_seg1.root
47289:
  CEMC_BadTowerMap: /cvmfs/.../4438..._EMCalHotMap_ana509_2024p022_v001_47289cdb.root
  CEMC_ZSCrossCalib: /cvmfs/.../7da2..._CEMC_ZSCrossCalib_ana509_2024p022_v001_47289.root
  CEMC_calib_ADC_to_ETower: /cvmfs/.../80c6..._CEMC_ADC_to_Etower_47287_47312.root
  ...
$ extract-cdb-info -o calo001_47289.yaml jets_calo001.root jets_calo001_seg1.root   # keep it with the analysis note
```

One run as a calibration file:

```
$ extract-cdb-info -r 47289 -o calib_47289.txt jets_calo001.root
$ head -3 calib_47289.txt
CEMC_BadTowerMap /cvmfs/.../4438..._EMCalHotMap_ana509_2024p022_v001_47289cdb.root
CEMC_ZSCrossCalib /cvmfs/...
CEMC_calib_ADC_to_ETower /cvmfs/...
```

A YAML file works as input too: `extract-cdb-info -r 47289 calo001_47289.yaml`. It also works from C++:
`MetaDataTree::Calibrations(file, run)`.

Rerun with exactly these payloads. The Tutorial 1 macro takes the file as its 5th argument and calls
`CDBInterface::instance()->ReadCalibrationsFromFile(calibfile)`:

```bash
root -l -b -q '../tutorial1_jettree/macros/Fun4All_JetMetaTest.C("DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00001.root", 200, "jets_reproduced_seg1.root", "newcdbtag", "calib_47289_nodefault.txt")'
```

> **Known issue (December 2026): `_default` payloads.** When a domain has no payload in the tag,
> `CDBInterface` falls back to `<domain>_default` and records it under that name. `extract-cdb-info -r`
> writes e.g. `HCALIN_BadTowerMap_default ...`, but in file mode `CDBInterface` looks only for
> `HCALIN_BadTowerMap`. `CaloTowerStatus` then aborts with
> `No hot map found for HCALIN_BadTowerMap and abort mode is set`.
> Until this is fixed, drop the suffix before rerunning:
> ```bash
> sed 's/^\([A-Za-z0-9_]*\)_default /\1 /' calib_47289.txt > calib_47289_nodefault.txt
> ```
> The rerun then uses the same payload *files* as the calo001 job. Because the names differ
> (`HCALIN_BadTowerMap` vs `HCALIN_BadTowerMap_default`), `check_provenance` and
> `cdb-frozen-tag-check` still report those 2 domains.
> Domains the original job asked for but did not get (e.g. `*_GlobalBadTowerMap` in calo001) print
> `not found in local cache`. That is expected: the original job ran without them too.

---

## 3. `cdb-frozen-tag-check`: proof of the tag

```
usage: cdb-frozen-tag-check [-t TREE] [-i] [-v] TAG FILE...
  -i  also check the payloads only carried in from the input DSTs
  -v  also list the entries (file:entry) of each differing payload
```

**Scenario.** At the IRC meeting you are asked which tag you used. You say calo001, but maybe a
macro still hard-coded `newcdbtag`. This program asks the CDB what the tag holds for each recorded
timestamp and compares every URL. **This check will be required.**

Good:

```
$ cdb-frozen-tag-check calo001 jets_calo001.root
checked 27 payloads (1 entries, 1 timestamp) against calo001
OK: all payloads match calo001
```

Bad, the newcdbtag job claimed as calo001:

```
$ cdb-frozen-tag-check calo001 jets_newcdbtag_seg1.root
HCALIN_calib_ADC_to_ETower @47289 (1 entry)
    recorded: /cvmfs/.../afec..._HCALIN_calib_ADC_to_ETower_47289.root
    in tag:   /cvmfs/.../6fb4..._cdb_ihcal_tsc_temp_cosmic_47289_47290.root
HCALIN_BadTowerMap @47289 (1 entry)
    recorded: /cvmfs/.../a1b1..._HCALIN_BadTowerMap_47289.root
    in tag:   (no payload)
MBD_T0CORR @47289 (1 entry)
...
checked 29 payloads (1 entries, 1 timestamp) against calo001
DIFFERENT: 7 of 29 payloads do not match calo001
```

`-i` also checks what the input DST production used. Those payloads come from the production's own
tag (here `ana521_2025p007`), so differences there are expected and are not your choice:

```
$ cdb-frozen-tag-check -i calo001 jets_calo001.root
checked 30 payloads (1 entries, 2 timestamps) against calo001
DIFFERENT: 1 of 30 payloads do not match calo001
```

Exit codes are 0 (all match) and 1 (differences), so put it at the end of your merge script:

```bash
cdb-frozen-tag-check calo001 trees/*.root || { echo "NOT calo001"; exit 1; }
```

---

## Exercises

1. Run `check_provenance -v` on all four `jets_*.root` files at once (including `jets_reproduced_seg1.root`, the replayed job). Which files are the odd ones out, and why does the replayed one differ only in the `_default` domains?
2. Which domains does calo001 *not* provide for run 47289? (Hint: `grep _default` in the YAML.)
3. Run `cdb-frozen-tag-check 2026p005 jets_calo001.root`. Which subsystems differ from calo001?
4. Add `MetaDataTreeWriter` to your own analysis macro and run all three programs on one of your outputs.
