#!/bin/bash
# Runs every command of Tutorial 2. Usage: ./run_tutorial2.sh [DIR with the jets_*.root files]
# Needs: source /opt/sphenix/core/bin/sphenix_setup.sh -n new
D=${1:-/sphenix/user/dlis/Projects/metadata_tutorial/run1}
W=${PWD}/tutorial2_work
mkdir -p "$W" && cd "$W" || exit 2
cp "$D"/jets_calo001.root "$D"/jets_calo001_seg1.root "$D"/jets_newcdbtag_seg1.root .

step() { echo; echo "=================== $*"; }

step "1a check_provenance: two calo001 segments"
check_provenance jets_calo001.root jets_calo001_seg1.root; echo "exit $?"

step "1b check_provenance: calo001 vs newcdbtag"
check_provenance -v jets_calo001.root jets_newcdbtag_seg1.root; echo "exit $?"

step "1c hadd keeps one entry per job"
hadd -f merged_calo001.root jets_calo001.root jets_calo001_seg1.root > /dev/null
check_provenance merged_calo001.root; echo "exit $?"

step "2a extract-cdb-info: YAML"
extract-cdb-info -o calo001_47289.yaml jets_calo001.root jets_calo001_seg1.root
head -8 calo001_47289.yaml

step "2b extract-cdb-info: calibration file for run 47289"
extract-cdb-info -r 47289 -o calib_47289.txt jets_calo001.root
wc -l calib_47289.txt
grep _default calib_47289.txt
# known issue: CDBInterface file mode does not look up <domain>_default
sed 's/^\([A-Za-z0-9_]*\)_default /\1 /' calib_47289.txt > calib_47289_nodefault.txt

step "3a cdb-frozen-tag-check: calo001 job against calo001"
cdb-frozen-tag-check calo001 jets_calo001.root; echo "exit $?"

step "3b cdb-frozen-tag-check: newcdbtag job against calo001"
cdb-frozen-tag-check calo001 jets_newcdbtag_seg1.root; echo "exit $?"

step "3c cdb-frozen-tag-check -i: include the input DST's payloads"
cdb-frozen-tag-check -i calo001 jets_calo001.root; echo "exit $?"

echo
echo "Rerun with the extracted payloads (Tutorial 1 macro, 5th argument):"
echo "  root -l -b -q '<path>/Fun4All_JetMetaTest.C(\"DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00001.root\", 200, \"jets_reproduced_seg1.root\", \"newcdbtag\", \"$W/calib_47289_nodefault.txt\")'"
