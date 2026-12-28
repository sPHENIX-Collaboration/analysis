#!/bin/bash
# Merge of the data-stage outputs, one Condor job = N jobs of the data-stage job list (lines: run segment-list job-name, prod/data/mklist.sh):
# the per-segment files of a data-stage job (nss table, K0S -> pi pi and Lambda -> p pi candidates) are added with hadd into one file each,
#   $SETDIR/data/run_<run8>/merged/{nss,pipi_reco,ppi_reco}/{nss_table,outputKFParticle_pipi_reco,outputKFParticle_ppi_reco}_<run8>_j<job>.root
# and every tree of the merged file must have the summed number of entries of the inputs (mergechk.C); a merged file that fails is not kept.
# The per-segment files are read in place and are NOT touched; merged files and the log are written in the job's scratch directory and
# copied at the end (util/localio.sh). Log: $SETDIR/data/merged_logs/merge_<FIRST>.txt
# args: JOBS FIRST N
JL=$1; FIRST=$2; N=$3
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
source $LFV0_PKG/util/localio.sh
[ -s "$JL" ] && [ -n "$FIRST" ] && [ -n "$N" ] || { echo "usage: job_merge.sh JOBS FIRST N"; exit 2; }
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/merge_$$}/w; mkdir -p $WK; cp $LFV0_PKG/prod/merge/mergechk.C $WK/; cd $WK
LOG=$(lio_outd $SETDIR/data/merged_logs/merge_$(printf %05d $FIRST).txt); t0=$(date +%s)
echo "MERGEJOB list $JL lines $FIRST-$((FIRST + N - 1)) release $REL_PROD host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)" > $LOG
sed -n "${FIRST},$((FIRST + N - 1))p" $JL > jobs.txt
while read RUN LIST JT; do R8=$(printf %08d $RUN); O=$SETDIR/data/run_$R8; J=j${JT##*_}; t1=$(date +%s); msg=""; bad=0
  for KD in nss pipi_reco ppi_reco; do
    case $KD in nss) pre=nss_table_${R8}_; suf=.root; on=nss_table_${R8}_$J.root;; *) pre=outputKFParticle_${KD}_${R8}_; suf=_00000.root; on=outputKFParticle_${KD}_${R8}_$J.root;; esac
    : > in.txt; for SEG in $(cat $LIST); do echo $O/$KD/$pre$(printf %05d $((10#$SEG)))$suf >> in.txt; done
    out=$(lio_outd $O/merged/$KD/$on); rm -f $out
    nm=0; for x in $(cat in.txt); do [ -s $x ] || nm=$((nm + 1)); done   # no -k: hadd must fail on an unreadable input, never skip it
    if [ $nm = 0 ]; then hadd -f $out $(cat in.txt) > hadd.txt 2>&1 < /dev/null; r=$?; else echo "error: $nm input files missing or empty" > hadd.txt; r=9; fi
    c=$(root -l -b -q "mergechk.C(\"in.txt\",\"$out\")" 2>&1 < /dev/null | grep "^MERGECHK" | tail -1)
    if [ $r = 0 ] && [[ "$c" == "MERGECHK ok"* ]]; then msg="$msg | $KD ${c#MERGECHK ok } bytes $(stat -c %s $out)"; else bad=1; rm -f $out; msg="$msg | $KD hadd rc $r ${c:-no check output} $(grep -m1 -i 'error' hadd.txt | cut -c1-120)"; fi
  done
  if [ $bad = 0 ]; then echo "MERGE1 ok $JT segments $(wc -l < $LIST) $(($(date +%s) - t1)) s$msg"; else echo "MERGE1 FAIL $JT segments $(wc -l < $LIST)$msg"; fi
done < jobs.txt >> $LOG
nok=$(grep -c "^MERGE1 ok" $LOG); nf=$(grep -c "^MERGE1 FAIL" $LOG); st=0; [ "$nf" = 0 ] && [ "$nok" = "$(wc -l < jobs.txt)" ] || st=4
echo "MERGEJOB END ok $nok fail $nf rc $st wall $(($(date +%s) - t0)) s" >> $LOG; lio_flush || st=1; exit $st
