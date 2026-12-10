#!/bin/bash
# Submit TriggerLumiCount: one condor job per NSEG DST segments, one output file per segment.
#   ./submit.sh 47494 47495 ...    run numbers
#   ./submit.sh runs.list          file with one run number per line
# Output: $OUTDIR/<run>/triggerlumicount_<run>_<segment>.root

OUTDIR=/sphenix/tg/tg01/bulk/lumicount/output
LOGDIR=/sphenix/tg/tg01/bulk/lumicount/logs
RELEASE=pro.001                # release that reads the DST and runs MbdReco
CDBTAG=2025p012                # CDB global tag of the MBD calibration
DSTTAG=pro001_pcdb001_v001     # FileCatalog tag of the DST_CALOFITTING files
NSEG=20                        # segments per job

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TOP=$(dirname "$(dirname "$HERE")")
INSTALL=$TOP/build/triggerlumicount/install
MACRO=$TOP/run/Fun4All_TriggerLumiCount.C

if [[ $# -eq 0 ]]; then
  echo "usage: $0 <run numbers> | <run list file>"
  exit 1
fi
if [[ ! -f $INSTALL/lib/libtriggerlumicount.so ]]; then
  echo "TriggerLumiCount is not built in $INSTALL (see run/README.md)"
  exit 1
fi

source /opt/sphenix/core/bin/sphenix_setup.sh -n $RELEASE > /dev/null 2>&1
mkdir -p $OUTDIR $LOGDIR

# job list: "run segment file" for every DST segment of the runs
TMP=$(mktemp -d)
if [[ -f $1 ]]; then
  grep -o '[0-9]\+' "$1" > $TMP/runs.list
else
  printf '%s\n' "$@" > $TMP/runs.list
fi
SUBDIR=$LOGDIR/submit_$(date +%Y%m%d_%H%M%S)
mkdir -p $SUBDIR
JOBLIST=$SUBDIR/segments.txt
(cd $TMP && CreateDstList.pl --tag $DSTTAG --list runs.list DST_CALOFITTING > /dev/null)
cat $TMP/dst_*.list 2> /dev/null \
  | awk -F- '{s = $NF; sub(/\.root$/, "", s); print $(NF-1)+0, s+0, $0}' \
  | sort -k1,1n -k2,2n > $JOBLIST
echo "$(wc -l < $JOBLIST) segments in $(cut -d' ' -f1 $JOBLIST | sort -u | wc -l) of $(wc -l < $TMP/runs.list) runs"
rm -rf "${TMP:?}"

# one segment list per job
split -l $NSEG -d -a 5 $JOBLIST $SUBDIR/job_
ls $SUBDIR/job_* > $SUBDIR/jobs.txt
echo "$(wc -l < $SUBDIR/jobs.txt) jobs, logs in $SUBDIR"

cat > $SUBDIR/triggerlumicount.sub << EOF
universe       = vanilla
executable     = $HERE/run_triggerlumicount.sh
arguments      = \$(job) $OUTDIR $RELEASE $CDBTAG $INSTALL $MACRO
request_memory = 2GB
output         = \$(job).out
error          = \$(job).err
log            = /tmp/${USER}_triggerlumicount.log
queue job from $SUBDIR/jobs.txt
EOF
condor_submit $SUBDIR/triggerlumicount.sub
