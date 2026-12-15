# Tutorial 1: a jet TTree with a provenance tree

You will build a small Fun4All module, `JetMetaTest`, that writes one entry per event with the
R = 0.4 tower jets above 5 GeV. Then you add **one line** to the macro, `MetaDataTreeWriter`, and
the output file gets a second tree, `provenance`, listing every CDB payload the job used.

```
src/JetMetaTest.h, .cc        the module (writes "ttree")
src/Makefile.am, configure.ac, autogen.sh
macros/Fun4All_JetMetaTest.C  calo calibration -> MBD + vertex -> jets -> JetMetaTest + MetaDataTreeWriter
```

## 0. Setup

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export MYINSTALL=$PWD/install          # or your usual install area
mkdir -p $MYINSTALL
```

## 1. The one rule for your module: open the file with PHTFileServer

`MetaDataTreeWriter` puts its tree into a file **by name** through `PHTFileServer`, which keeps one
`TFile` per name and counts its users. Your module must open its output the same way:

```cpp
int JetMetaTest::Init(PHCompositeNode *)
{
  PHTFileServer::open(m_outfile, "RECREATE");   // not: new TFile(...)
  m_tree = new TTree("ttree", "jets per event"); // open() cd'd into the file, so the tree lives there
  ...
}

int JetMetaTest::End(PHCompositeNode *)
{
  PHTFileServer::write(m_outfile);  // no m_tree->Write(), no Close()
  return Fun4AllReturnCodes::EVENT_OK;
}
```

The file is written once, when its **last** user calls `write()`, so the jet tree and the
provenance tree land in the same file, once each.

> Do **not** give `MetaDataTreeWriter` the name of a file your module opened with `new TFile`:
> two `TFile` objects writing one file corrupt it. A different name is fine. You then get a
> second file holding only `provenance`.

Read `src/JetMetaTest.cc` now. It is ~90 lines.

## 2. Build

```bash
mkdir build && cd build
../src/autogen.sh --prefix=$MYINSTALL
make -j8 install
cd ..
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL
```

The module does **not** need `-lmetadata`. The writer is loaded in the macro.

## 3. The macro: the lines that matter

```cpp
#include <metadata/MetaDataTreeWriter.h>
R__LOAD_LIBRARY(libmetadata.so)
...
rc->set_StringFlag("CDB_GLOBALTAG", cdbtag);   // e.g. "calo001"
rc->set_uint64Flag("TIMESTAMP", runnumber);
...
se->registerSubsystem(new JetMetaTest("JetMetaTest", outfile));
se->registerSubsystem(new MetaDataTreeWriter("MetaDataTreeWriter", outfile));  // same name!
...
se->End();
PHTFileServer::close();   // close before ROOT tears down its own files (else a crash at exit)
```

The rest of the macro is a normal jet chain: `Process_Calo_Calib()`, `MbdReco` + `GlobalVertexReco`
(the jets need a z vertex), `RetowerCEMC`, `JetReco` with anti-kT R = 0.4.

## 4. Run

```bash
mkdir run && cd run
root -l -b -q '../macros/Fun4All_JetMetaTest.C("DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00000.root", 200, "jets_calo001.root", "calo001")'
```

About 30 s for 200 events. You should end with

```
PHTFileServer::write - writing file jets_calo001.root.
PHTFileServer::close - closing jets_calo001.root.
JOB COMPLETE
```

## 5. Look inside

```bash
root -l jets_calo001.root
```
```
root [1] .ls
  KEY: TTree  ttree;1       jets per event
  KEY: TTree  provenance;1  job provenance
root [2] provenance->Scan("cdb_globaltag:cdb_timestamp:Length$(cdb_type)")
*    Row   * cdb_globa * cdb_times * Length$(c *
*        0 *   calo001 *     47289 *        30 *
root [3] provenance->Scan("cdb_type:cdb_from_input:cdb_url", "", "colsize=40")
```

30 payloads: 27 this job fetched (CEMC/HCALIN/HCALOUT calibrations, bad tower maps, MBD, `calo_geo`)
and 3 only carried in from the input DST (`cdb_from_input == 1`).

Note `HCALIN_BadTowerMap_default`: calo001 has no per-run IHCal bad tower map for this run, so
`CDBInterface` fell back to the default. That is an implicit choice you would not otherwise see.

## 6. Make the files for Tutorial 2

One command (from `tutorial1_jettree/`). It builds the module into `install/` if it isn't set up
yet, runs the three jobs in parallel (about 1 min), and checks each file has both trees:

```bash
./make_tutorial2_inputs.sh            # -> run/jets_calo001.root, jets_calo001_seg1.root, jets_newcdbtag_seg1.root
./make_tutorial2_inputs.sh DIR 500    # other output folder / number of events
```

Or by hand, from `run/`:

```bash
M=../macros/Fun4All_JetMetaTest.C
D1=DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00001.root
root -l -b -q "$M(\"$D1\", 200, \"jets_calo001_seg1.root\", \"calo001\")"
root -l -b -q "$M(\"$D1\", 200, \"jets_newcdbtag_seg1.root\", \"newcdbtag\")"
```

Same run, same code, different tag: Tutorial 2 shows how the programs tell them apart.

## Option B: make the tree in your own module

If you would rather not add a module to the macro:

```cpp
#include <metadata/MetaDataTree.h>
int MyModule::End(PHCompositeNode *)
{
  m_file->cd();
  TTree *prov = MetaDataTree::Make();   // made in the current directory; nullptr if tag/timestamp unset
  if (prov) prov->Write();
  m_file->Write();
  ...
}
```

and `-lmetadata` in `libmymodule_la_LIBADD`. Call it in `End()` (or anywhere after `InitRun`), when
the tag, timestamp and all payloads are known.

## Checklist for your own analysis

- [ ] output file opened with `PHTFileServer::open(name, "RECREATE")`, closed with `PHTFileServer::write(name)`
- [ ] `MetaDataTreeWriter("MetaDataTreeWriter", name)` with the **same** name
- [ ] `PHTFileServer::close()` after `se->End()`
- [ ] the tag comes from a macro argument, not hard-coded (the provenance tree will show it either way)
- [ ] after the run: `.ls` shows `provenance;1`
