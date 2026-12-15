# CLAUDE.md: MetaDataTree tutorial folder

This folder teaches sPHENIX analyzers to record and check CDB provenance with the `metadata` package.
Full reference for Claude: `claude/skills/sphenix-provenance/SKILL.md` (read it before answering
questions about MetaDataTree, MetaDataTreeWriter or the three programs).

## Layout
- `tutorial1_jettree/`: module `JetMetaTest` (src/) and macro `macros/Fun4All_JetMetaTest.C`
  (Calo calib → MbdReco + GlobalVertexReco → RetowerCEMC + anti-kT R=0.4 tower jets → `ttree`, plus
  `MetaDataTreeWriter` into the same file). Args: `(dst, nevents, outfile, cdbtag, calibfile="")`.
  `make_tutorial2_inputs.sh [outdir] [nevents]` builds the module if needed and makes the three
  Tutorial 2 inputs in `tutorial1_jettree/run/`.
- `tutorial2_programs/`: `check_provenance`, `extract-cdb-info`, `cdb-frozen-tag-check`, with real outputs;
  `run_tutorial2.sh [-r] [dir]` runs them all (default dir: Tutorial 1's `run/`; `-r` adds the replay job).

## Environment
- Runs only on RCF (sphnxuser*), after `source /opt/sphenix/core/bin/sphenix_setup.sh -n new`.
- Build: `mkdir build && cd build && ../src/autogen.sh --prefix=$MYINSTALL && make -j8 install`, then
  `source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL`.
- Test DSTs: `DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-0000{0,1}.root` (FROG resolves the bare name).
- Ready-made outputs: `/sphenix/user/dlis/Projects/metadata_tutorial/run1/jets_*.root`.

## When helping a user
- To add provenance to *their* analysis, follow the SKILL: the module must use `PHTFileServer`, and
  `MetaDataTreeWriter` must get the same file name. Show the diff and keep the rest of their code unchanged.
- When checking outputs, run the programs and quote the summary lines. Don't paraphrase a DIFFERENT as OK.
- Payload differences from `-i` (input DST production) are not the analyzer's choice. Say so.
- Known issue: `_default` payloads in `extract-cdb-info -r` files need the suffix stripped before
  `ReadCalibrationsFromFile` (see tutorial2 README).
