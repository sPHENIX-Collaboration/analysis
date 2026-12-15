#!/bin/bash
# Runs every command of Tutorial 2 on the files made in Tutorial 1.
#
# Usage: ./run_tutorial2.sh [-r] [DIR]
#   DIR  folder with jets_calo001.root, jets_calo001_seg1.root, jets_newcdbtag_seg1.root
#        default: ../tutorial1_jettree/run (what tutorial1_jettree/make_tutorial2_inputs.sh writes)
#        ready-made: /sphenix/user/dlis/Projects/metadata_tutorial/run1
#   -r   also rerun segment 1 with the payloads extracted from jets_calo001.root
#        (needs the Tutorial 1 module set up; about 30 s)
#
# Work files (YAML, calibration file, merged file) go to tutorial2_work/ in the current folder.
# Needs: source /opt/sphenix/core/bin/sphenix_setup.sh -n new

HERE=$(cd "$(dirname "$0")" && pwd)
REPLAY=0
if [ "$1" = "-r" ]; then REPLAY=1; shift; fi
D=${1:-$HERE/../tutorial1_jettree/run}

FILES="jets_calo001.root jets_calo001_seg1.root jets_newcdbtag_seg1.root"
for f in $FILES; do
  if [ ! -e "$D/$f" ]; then
    echo "missing $D/$f"
    echo "make the files with:  $HERE/../tutorial1_jettree/make_tutorial2_inputs.sh"
    echo "or use the ready-made ones:  $0 /sphenix/user/dlis/Projects/metadata_tutorial/run1"
    exit 2
  fi
done
if ! command -v check_provenance > /dev/null; then
  echo "set up the sPHENIX environment first: source /opt/sphenix/core/bin/sphenix_setup.sh -n new"
  exit 2
fi
D=$(cd "$D" && pwd)
W=$PWD/tutorial2_work
mkdir -p "$W" && cd "$W" || exit 2
echo "input files from $D, work files in $W"
C001=$D/jets_calo001.root
C001S1=$D/jets_calo001_seg1.root
NEWS1=$D/jets_newcdbtag_seg1.root

step() { echo; echo "=================== $*"; }

step "1a check_provenance: two calo001 segments"
check_provenance "$C001" "$C001S1"; echo "exit $?"

step "1b check_provenance: calo001 vs newcdbtag"
check_provenance -v "$C001" "$NEWS1"; echo "exit $?"

step "1c hadd keeps one entry per job"
hadd -f merged_calo001.root "$C001" "$C001S1" > /dev/null
check_provenance merged_calo001.root; echo "exit $?"

step "2a extract-cdb-info: YAML"
extract-cdb-info -o calo001_47289.yaml "$C001" "$C001S1"
head -8 calo001_47289.yaml
echo "  ... (full file: $W/calo001_47289.yaml)"

step "2b extract-cdb-info: calibration file for run 47289"
extract-cdb-info -r 47289 -o calib_47289.txt "$C001"
wc -l calib_47289.txt
grep _default calib_47289.txt
# known issue: CDBInterface file mode does not look up <domain>_default
sed 's/^\([A-Za-z0-9_]*\)_default /\1 /' calib_47289.txt > calib_47289_nodefault.txt

step "3a cdb-frozen-tag-check: calo001 job against calo001"
cdb-frozen-tag-check calo001 "$C001"; echo "exit $?"

step "3b cdb-frozen-tag-check: newcdbtag job against calo001"
cdb-frozen-tag-check calo001 "$NEWS1"; echo "exit $?"

step "3c cdb-frozen-tag-check -i: include the input DST's payloads"
cdb-frozen-tag-check -i calo001 "$C001"; echo "exit $?"

MACRO=$HERE/../tutorial1_jettree/macros/Fun4All_JetMetaTest.C
DST1=DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00001.root
if [ $REPLAY = 1 ]; then
  step "2c rerun segment 1 on newcdbtag, but with the calo001 payloads from calib_47289_nodefault.txt"
  # the module: use the one already set up, else the one make_tutorial2_inputs.sh built
  found=0
  for d in ${LD_LIBRARY_PATH//:/ }; do [ -e "$d/libjetmetatest.so" ] && found=1; done
  INST=$HERE/../tutorial1_jettree/install
  if [ $found = 0 ] && [ -e "$INST/lib/libjetmetatest.so" ]; then
    source /opt/sphenix/core/bin/setup_local.sh "$(cd "$INST" && pwd)" > /dev/null
  fi
  root.exe -l -b -q "$MACRO(\"$DST1\", 200, \"jets_reproduced_seg1.root\", \"newcdbtag\", \"$W/calib_47289_nodefault.txt\")" > reproduced.log 2>&1
  if grep -q "JOB COMPLETE" reproduced.log; then
    check_provenance "$C001" jets_reproduced_seg1.root; echo "exit $?"
    echo "(only the _default domains differ, by name: same payload files as the calo001 job)"
  else
    echo "replay job failed, see $W/reproduced.log (is the Tutorial 1 module set up? source setup_local.sh <install>)"
  fi
else
  echo
  echo "Rerun with the extracted payloads: $0 -r $D"
fi
