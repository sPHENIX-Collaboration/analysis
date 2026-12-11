#!/bin/bash
# Merge the segment files of each run into one file per run (one TTree entry per segment),
# one condor job per run.
#   ./merge.sh 47494 47495 ...    run numbers
#   ./merge.sh runs.list          file with one run number per line
# Output: $MERGEDIR/triggerlumicount_<run>.root

OUTDIR=/sphenix/tg/tg01/bulk/lumicount/output     # segment files written by condor/submit.sh
MERGEDIR=/sphenix/tg/tg01/bulk/lumicount/merged
LOGDIR=/sphenix/tg/tg01/bulk/lumicount/logs
RELEASE=pro.001

# condor job: merge one run
#   merge.sh --job <run> <segment dir> <merged dir> <release>
if [[ $1 == --job ]]; then
  M_RUN=$2
  M_OUTDIR=$3
  M_MERGEDIR=$4
  M_RELEASE=$5
  source /opt/sphenix/core/bin/sphenix_setup.sh -n "$M_RELEASE" > /dev/null 2>&1
  cd "${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}" || exit 1
  M_OUT=triggerlumicount_${M_RUN}.root
  hadd -f "$M_OUT" "$M_OUTDIR/$M_RUN"/triggerlumicount_"${M_RUN}"_*.root > /dev/null
  rc=$?
  if [[ $rc -ne 0 || ! -s $M_OUT ]]; then
    echo "run $M_RUN: FAILED rc=$rc"
    exit 1
  fi
  cp "$M_OUT" "$M_MERGEDIR/" || exit 1
  echo "run $M_RUN: $(ls "$M_OUTDIR/$M_RUN" | wc -l) segments merged"
  exit 0
fi

if [[ $# -eq 0 ]]; then
  echo "usage: $0 <run numbers> | <run list file>"
  exit 1
fi

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SUBDIR=$LOGDIR/merge_$(date +%Y%m%d_%H%M%S)
mkdir -p $MERGEDIR $SUBDIR
if [[ -f $1 ]]; then
  grep -o '[0-9]\+' "$1" | sed 's/^0*//' > $SUBDIR/runs.txt
else
  printf '%s\n' "$@" | sed 's/^0*//' > $SUBDIR/runs.txt
fi
echo "$(wc -l < $SUBDIR/runs.txt) runs, one job each, logs in $SUBDIR"

cat > $SUBDIR/merge.sub << EOF
universe       = vanilla
executable     = $HERE/merge.sh
arguments      = --job \$(run) $OUTDIR $MERGEDIR $RELEASE
request_memory = 2GB
output         = $SUBDIR/merge_\$(run).out
error          = $SUBDIR/merge_\$(run).err
log            = /tmp/${USER}_triggerlumicount_merge.log
queue run from $SUBDIR/runs.txt
EOF
condor_submit $SUBDIR/merge.sub
