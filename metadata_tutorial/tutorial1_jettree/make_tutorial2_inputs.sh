#!/bin/bash
# Makes the three files Tutorial 2 uses, with the Tutorial 1 module and macro:
#   jets_calo001.root          run 47289 segment 0, tag calo001
#   jets_calo001_seg1.root     run 47289 segment 1, tag calo001
#   jets_newcdbtag_seg1.root   run 47289 segment 1, tag newcdbtag
#
# Usage: ./make_tutorial2_inputs.sh [OUTDIR] [NEVENTS]
#   OUTDIR   where the files go (default: run/ next to this script)
#   NEVENTS  events per job (default: 200, about 30 s per job)
#
# If libjetmetatest.so is not set up yet, it is built into install/ next to this script.
# Needs: source /opt/sphenix/core/bin/sphenix_setup.sh -n new

HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$HERE/run}
NEV=${2:-200}
MACRO=$HERE/macros/Fun4All_JetMetaTest.C
DST0=DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00000.root
DST1=DST_JETCALO_run2pp_ana521_2025p007_v001-00047289-00001.root

if [ -z "$OFFLINE_MAIN" ]; then
  echo "set up the sPHENIX environment first: source /opt/sphenix/core/bin/sphenix_setup.sh -n new"
  exit 2
fi

# 1. the module: use the one already set up, else build it
have_lib() {
  local d
  for d in ${LD_LIBRARY_PATH//:/ }; do
    [ -e "$d/libjetmetatest.so" ] && return 0
  done
  return 1
}
if ! have_lib; then
  INST=$HERE/install
  if [ ! -e "$INST/lib/libjetmetatest.so" ]; then
    echo "building JetMetaTest into $INST ..."
    mkdir -p "$HERE/build" "$INST"
    (cd "$HERE/build" && "$HERE/src/autogen.sh" --prefix="$INST" > autogen.log 2>&1 && make -j8 install > make.log 2>&1) \
      || { echo "build failed, see $HERE/build/make.log"; exit 2; }
  fi
  source /opt/sphenix/core/bin/setup_local.sh "$INST" > /dev/null
fi

# 2. the three jobs, in parallel
mkdir -p "$OUT" && cd "$OUT" || exit 2
echo "running 3 jobs of $NEV events in $OUT ..."
run() {  # dst outfile tag
  root.exe -l -b -q "$MACRO(\"$1\", $NEV, \"$2\", \"$3\")" > "${2%.root}.log" 2>&1
}
run $DST0 jets_calo001.root calo001 &
run $DST1 jets_calo001_seg1.root calo001 &
run $DST1 jets_newcdbtag_seg1.root newcdbtag &
wait

# 3. check each file has both trees
status=0
for f in jets_calo001.root jets_calo001_seg1.root jets_newcdbtag_seg1.root; do
  n=$(root.exe -l -b -q -e "TFile f(\"$f\"); auto *t = f.Get<TTree>(\"ttree\"); auto *p = f.Get<TTree>(\"provenance\"); std::cout << \"NTREES \" << (t ? t->GetEntries() : -1) << \" \" << (p ? p->GetEntries() : -1) << std::endl;" 2>/dev/null | awk '/^NTREES/{print $2, $3}')
  if [ "${n#* }" = "1" ] && [ "${n% *}" -gt 0 ] 2>/dev/null; then
    echo "  OK  $f  (${n% *} events, 1 provenance entry)"
  else
    echo "  FAILED  $f, see ${f%.root}.log"
    status=1
  fi
done
[ $status = 0 ] && echo "now: ../tutorial2_programs/run_tutorial2.sh $OUT"
exit $status
