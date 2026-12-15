# MetaDataTree tutorial

Companion to the talk *MetaDataTree Tutorial* (D. Lis, 11/20/2026).

Every analysis makes **explicit** choices (detectors, cuts, dataset, trigger) and **implicit**
ones (ana build, CDB tag, which calibrations, which bad towers). The `metadata` package in
coresoftware records the implicit ones next to your output, so you, your topical group and the
IRC can see exactly which CDB payloads produced your trees.

| | What you do | Time |
|---|---|---|
| [Tutorial 1](tutorial1_jettree/README.md) | Build a small jet-TTree module, add `MetaDataTreeWriter` in the macro, look at the `provenance` tree | ~20 min |
| [Tutorial 2](tutorial2_programs/README.md) | Use `check_provenance`, `extract-cdb-info` and `cdb-frozen-tag-check` on the outputs | ~15 min |

Tutorial 2 can be done without Tutorial 1: ready-made output files are in
`/sphenix/user/dlis/Projects/metadata_tutorial/run1/`.

## Setup (RCF, sphnxuser*)

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
which check_provenance extract-cdb-info cdb-frozen-tag-check   # all three are in the release
ls $OFFLINE_MAIN/include/metadata                               # MetaDataTree.h  MetaDataTreeWriter.h
```

Everything here was tested with `new` (new.8), December 2026.

## What is in the provenance tree

One entry per Fun4All job (so `hadd` gives one entry per input job). Plain ROOT types: no
sPHENIX libraries needed to read it.

| Branch | Type | Meaning |
|---|---|---|
| `provenance_version` | `int` | tree layout (4); keeps the programs backward compatible |
| `cdb_globaltag` | `string` | `CDB_GLOBALTAG` of the job |
| `cdb_timestamp` | `ULong64_t` | `TIMESTAMP` of the job (the run number for data) |
| `cdb_type`, `cdb_url`, `cdb_url_timestamp` | `vector` | every CDB payload: domain, file, timestamp it was fetched for |
| `cdb_from_input` | `vector<int>` | 0: this job fetched it. 1: only listed in the input DST's `RUN/CdbUrl` node (used by the production that made the DST) |
| `input_file`, `input_run`, `input_segment` | `vector` | every file the input managers opened |

Both calorimeter **and** tracking payloads are recorded: anything that went through `CDBInterface`.

## Two ways to add it

1. **`MetaDataTreeWriter` (recommended):** one line in the macro; your module only has to open
   its file with `PHTFileServer`. Tutorial 1.
2. **Inside your module:** `MetaDataTree::Make()` in `End()` and `-lmetadata` in `Makefile.am`.
   See "Option B" in Tutorial 1.

## For Claude users

`CLAUDE.md` in this folder and `claude/skills/sphenix-provenance/SKILL.md` teach a Claude Code
session how to add the provenance tree to an analysis and how to run the three programs. Copy the
skill folder to `~/.claude/skills/` (or `<your repo>/.claude/skills/`) and ask, for example,
*"add the provenance tree to my module"* or *"check that all my output files used calo001"*.

## Links

- Code: `coresoftware/offline/packages/metadata`
- Example: `analysis/userinfotest` (minimal module + macro)
- Calorimeter calibration wiki: https://wiki.sphenix.bnl.gov/index.php?title=Calorimeter_Code_%26_Software
- Tag for analyzers: **calo001**
