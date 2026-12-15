---
name: sphenix-provenance
description: Add the sPHENIX MetaDataTree "provenance" tree (CDB tag, payload URLs, input files) to a Fun4All analysis output, and check outputs with check_provenance, extract-cdb-info and cdb-frozen-tag-check. Use when the user asks to record or prove which CDB tag/calibrations an analysis used, add MetaDataTreeWriter, check that jobs used the same payloads, reproduce an old job's calibrations, or verify a frozen tag such as calo001 for an IRC.
---

# sPHENIX provenance (MetaDataTree)

Package: `coresoftware/offline/packages/metadata` (`libmetadata.so`, headers `metadata/MetaDataTree.h`,
`metadata/MetaDataTreeWriter.h`). In the `new` release since Nov 2026. Set up first:
`source /opt/sphenix/core/bin/sphenix_setup.sh -n new`.

## The tree

`MetaDataTree::Make()` writes a TTree `provenance`, one entry per Fun4All job (hadd → one entry per job).
Branches: `provenance_version` (4), `cdb_globaltag`, `cdb_timestamp`, `cdb_type`/`cdb_url`/`cdb_url_timestamp`
(vectors, one per payload), `cdb_from_input` (0 = this job fetched it via CDBInterface, 1 = only in the
input DST's RUN/CdbUrl node), `input_file`/`input_run`/`input_segment`. Plain ROOT types.
It needs recoConsts `CDB_GLOBALTAG` and `TIMESTAMP` set; returns nullptr otherwise.

## Adding it to an analysis (preferred: MetaDataTreeWriter)

1. Find where the module opens its output. It MUST use `PHTFileServer`:
   - `Init`: `PHTFileServer::open(outname, "RECREATE");` then create the TTree/histograms (open() cd's into the file).
   - `End`: `PHTFileServer::write(outname);` with no `tree->Write()` and no `Close()`. The server writes once, when the last user calls write().
   - If the module uses `new TFile(...)`, convert it. NEVER point MetaDataTreeWriter at a file another
     TFile object writes: two TFiles on one file corrupt it.
2. Macro:
   ```cpp
   #include <metadata/MetaDataTreeWriter.h>
   R__LOAD_LIBRARY(libmetadata.so)
   se->registerSubsystem(new MetaDataTreeWriter("MetaDataTreeWriter", outname)); // same name as the module's file
   ...
   se->End();
   PHTFileServer::close();   // before exit, else a double-free crash at teardown
   ```
3. The module does not need `-lmetadata`.

Alternative (Option B), inside the module's `End()`: `m_file->cd(); if (auto *t = MetaDataTree::Make()) t->Write();`
plus `-lmetadata` in `Makefile.am` `LIBADD`.

Verify: `root -l out.root` → `.ls` shows `provenance;1`; `provenance->Scan("cdb_globaltag:cdb_timestamp:Length$(cdb_type)")`.

## The programs (all take `-t TREE`, default provenance; any number of files; hadd'ed files fine)

| Command | Use | Exit code |
|---|---|---|
| `check_provenance [-v] FILE...` | same payload URLs for every entry with the same `cdb_timestamp`? `-v` names file:entry of the odd ones | 0 same, 1 differ, 2 error |
| `extract-cdb-info [-i] FILE...` | YAML `timestamp: {type: url}`; `-o OUT` to save; `.yaml` accepted as input | |
| `extract-cdb-info -r RUN [-o OUT] FILE...` | `<type> <url>` lines for `CDBInterface::instance()->ReadCalibrationsFromFile(file)` to rerun with the same payloads | |
| `cdb-frozen-tag-check [-i] [-v] TAG FILE...` | asks the CDB what TAG holds at each recorded timestamp and compares every URL; the proof for an IRC | 0 match, 1 differ |

`-i` includes payloads only carried in from the input DSTs. Those come from the production tag, so
mismatches there are expected and are not the analyzer's choice. Report them separately.

Reading the output:
- `(missing)` in check_provenance: one job requested/got the domain, the other did not (often `X` vs `X_default`).
- `in tag: (no payload)` in cdb-frozen-tag-check: the tag has nothing for that domain at that timestamp.

## Known pitfalls

- **`_default` replay (Dec 2026):** `CDBInterface` falls back to `<domain>_default` and records it under that name,
  but file mode (`ReadCalibrationsFromFile`) only looks up the bare domain, so e.g. `CaloTowerStatus` aborts with
  "No hot map found for HCALIN_BadTowerMap". Workaround: `sed 's/^\([A-Za-z0-9_]*\)_default /\1 /' calib.txt > calib_nodefault.txt`.
  The checkers then still flag those domains by name, though the files are identical.
- "calibration X not found in local cache" when replaying: harmless if the original job also lacked X.
- `GetRunSegment` needs the `-<run>-<segment>.root` naming; otherwise run 0, segment -9999.
- Don't hard-code `newcdbtag` in a macro you'll call calo001. The tree records the truth either way.

## Workflow for "prove my outputs used calo001"

```bash
check_provenance outputs/*.root            # consistent across jobs?
cdb-frozen-tag-check calo001 outputs/*.root # matches the frozen tag?
extract-cdb-info -o payloads.yaml outputs/*.root   # archive with the analysis note
```
Report the summary lines (`OK: ...` / `DIFFERENT: n of m ...`) and, for differences, the domains and the recorded vs in-tag URLs.

Tutorial with tested example code: `/sphenix/user/dlis/Projects/metadata_tutorial` (module `JetMetaTest`, macro `Fun4All_JetMetaTest.C`).
