#!/bin/bash
# Per-event trees ("pe", prod/x0/pyev.C) of PYTHIA-embedding chunks, one Condor job = N chunks of a chunk list: input of the vertex
# efficiency of crossings 1-359 (macros/vtxcls.C reads <dir>/V = V0-filtered and <dir>/M = inelastic PYTHIA embedding).
# The chunk files emb_/simx_/pairs_<tag>.root are read in place; the trees and the job log are written in the job's scratch
# directory and copied at the end (util/localio.sh):   <output file of the list>   and   $SETDIR/vtx/logs/pyev_<list>_<FIRST>.txt
# args: CHUNKS FIRST N        CHUNKS lines: <output pe file> <sid: 0 Detroit, 1 CR2ALICE> <chunk directory>
CH=$1; FIRST=$2; N=$3
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
source $LFV0_PKG/util/localio.sh
[ -s "$CH" ] && [ -n "$FIRST" ] && [ -n "$N" ] || { echo "usage: job_pyev.sh CHUNKS FIRST N"; exit 2; }
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/pyev_$$}/w; mkdir -p $WK; cp $LFV0_PKG/prod/x0/pyev.C $LFV0_PKG/src/nsiseedtable/SiSeedCount.h $WK/; cd $WK
LOG=$(lio_outd $SETDIR/vtx/logs/pyev_$(basename $CH .txt)_$FIRST.txt); t0=$(date +%s)
echo "PYEVJOB list $CH lines $FIRST-$((FIRST + N - 1)) release $REL_PROD V0-event pT > ${PYEV_V0PT:-0.3 (default)} host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)" > $LOG
( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
  sed -n "${FIRST},$((FIRST + N - 1))p" $CH | while read o q d; do g=$(basename $d); out=$(lio_outd $o); t1=$(date +%s)
    root -l -b -q "pyev.C(\"$d/emb_$g.root\",\"$d/simx_$g.root\",\"$d/pairs_$g.root\",\"$out\",$q)" > pyev.log 2>&1 < /dev/null; r=$?
    if [ $r = 0 ] && [ -s $out ] && ! grep -q "rror\|\*\*\* Break" pyev.log; then echo "PYEV1 ok $g $(($(date +%s) - t1)) s"
    else echo "PYEV1 FAIL $g rc $r $(grep -m1 'rror\|\*\*\* Break' pyev.log | cut -c1-150)"; rm -f $out; fi; done ) >> $LOG
nok=$(grep -c "^PYEV1 ok" $LOG); nf=$(grep -c "^PYEV1 FAIL" $LOG); st=0; [ "$nf" = 0 ] && [ "$nok" = "$(sed -n "${FIRST},$((FIRST + N - 1))p" $CH | wc -l)" ] || st=4
echo "PYEVJOB END ok $nok fail $nf rc $st wall $(($(date +%s) - t0)) s" >> $LOG; lio_flush || st=1; exit $st
