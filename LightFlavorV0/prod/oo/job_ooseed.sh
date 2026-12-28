#!/bin/bash
# O+O seed-class stage, one Condor job: for every track segment of the list ONE Fun4All pass (prod/oo/Fun4All_OoSeeds.C) over
#   DST_TRKR_TRACKS + DST_TRKR_SEED + the DST_CALOFITTING segment with the same events (calo segment = track segment / CALOPER)
# that writes
#   nss: the silicon-seed table of the p+p data stage (NSiSeedTable, same library and settings as prod/data/Fun4All_NSiSeeds.C)
#   ev:  the event information (prod/oo/OoEvt.h: GL1 words, MBD vertex and charge, minimum-bias flag, centrality centile,
#        crossing-0 track vertex), one entry per event, join key (run, seg, evt)
# No KFParticle. Purpose: population of the centrality classes and the seed-count distribution of the same events (seed-class
# edges), on a sample of segments. Inputs are read in place; outputs and the job log are written in the job's scratch directory
# and copied at the end (util/localio.sh) to $SETDIR/seedcls/run_<run8>/{nss,ev,logs}/ (OOSEED_OUT=<dir> replaces
# $SETDIR/seedcls: tests). Outside Condor the ROOT process takes a slot of util/rootslot.sh at nice 19.
# args: RUN LIST(file, one track-segment number per line) JOBNAME [NEV per segment, default 0 = all]
RUN=$1; LIST=$2; JT=$3; NEV=${4:-0}; [ "$NEV" -gt 0 ] 2> /dev/null || NEV=-1 # 0 = all events
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
[ -n "$CALOTOP" ] && [ -n "$CALOPER" ] && [ -n "$SYSTAG" ] || { echo "OOSEEDJOB STOP: set $LFV0_SET has no CALOTOP / CALOPER / SYSTAG (not an O+O set)"; exit 2; }
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
source $LFV0_PKG/util/localio.sh
export LD_LIBRARY_PATH=$NSSINST/lib:$LD_LIBRARY_PATH ROOT_INCLUDE_PATH=$NSSINST/include:$ROOT_INCLUDE_PATH
RSL=""; [ -z "${_CONDOR_SCRATCH_DIR:-}" ] && RSL="bash $LFV0_PKG/util/rootslot.sh nice -n 19"
R8=$(printf %08d $RUN); O=${OOSEED_OUT:-$SETDIR/seedcls}/run_$R8
CD=$CALOTOP/run_$(printf %08d $((RUN / 100 * 100)))_$(printf %08d $((RUN / 100 * 100 + 100)))
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/ooseed_$$}/w; mkdir -p $WK; cd $WK; cp $LFV0_PKG/prod/oo/Fun4All_OoSeeds.C $LFV0_PKG/prod/oo/OoEvt.h .
LOG=$(lio_outd $O/logs/log_$JT.txt); t00=$(date +%s); nok=0; nbad=0
echo "OOSEEDJOB $JT run $RUN release $REL_PROD tracks $PRODTAG calo $CALOTAG cdb $CDBTAG host $(hostname) nss $(md5sum $NSSINST/lib/libNSiSeedTable.so.0.0.0 2> /dev/null | cut -c1-12) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)" > $LOG
[ -s $NSSINST/lib/libNSiSeedTable.so ] || { echo "OOSEEDJOB STOP: no NSiSeedTable library in $NSSINST (scripts/build_nss.sh)" >> $LOG; lio_flush; exit 2; }
for SEG in $(cat $LIST); do S5=$(printf %05d $((10#$SEG))); C5=$(printf %05d $((10#$SEG / CALOPER)))
  TF=$DSTTOP/DST_TRKR_TRACKS/$RUN/DST_TRKR_TRACKS_${SYSTAG}_${PRODTAG}-$R8-$S5.root
  SF=$DSTTOP/DST_TRKR_SEED/$RUN/DST_TRKR_SEED_${SYSTAG}_${PRODTAG}-$R8-$S5.root
  CF=$CD/DST_CALOFITTING_${SYSTAG}_${CALOTAG}-$R8-$C5.root
  [ -s $TF ] && [ -s $SF ] && [ -s $CF ] || { echo "SEG $S5 missing input (tracks $([ -s $TF ] && echo 1 || echo 0) seeds $([ -s $SF ] && echo 1 || echo 0) calo $C5 $([ -s $CF ] && echo 1 || echo 0))" >> $LOG; nbad=$((nbad + 1)); continue; }
  t0=$(date +%s); TB=$WK/nss_$S5.root; EB=$WK/ev_$S5.root; rm -f $TB $EB
  $RSL root -l -b -q "Fun4All_OoSeeds.C(\"$TF\",\"$SF\",\"$CF\",\"$TB\",\"$EB\",$RUN,$((10#$SEG)),$NEV,\"$CDBTAG\")" > oo.txt 2>&1 < /dev/null; r1=$?; t1=$(date +%s)
  nw=$(grep -c "WARNING.*vertex_assoc mismatch" oo.txt); fin=$(grep -c "^OOEVT done" oo.txt)
  echo "SEG $S5 rc $r1 $((t1 - t0)) s warn $nw done $fin | bytes nss $(stat -c %s $TB 2> /dev/null) ev $(stat -c %s $EB 2> /dev/null) | $(grep -m1 '^OOEVT events' oo.txt | cut -c1-220)" >> $LOG
  grep -h -m3 "error:\|Error in <TFile\|\*\*\* Break\|segmentation" oo.txt | cut -c1-200 >> $LOG
  [ -s $TB ] && [ -s $EB ] && [ "$fin" -ge 1 ] || { nbad=$((nbad + 1)); continue; }
  mv $TB $(lio_outd $O/nss/nss_table_${R8}_$S5.root) && mv $EB $(lio_outd $O/ev/ooevt_${R8}_$S5.root) && nok=$((nok + 1)) || { echo "SEG $S5 output move failed" >> $LOG; nbad=$((nbad + 1)); }
done
st=0; [ $nbad -gt 0 ] && st=1
echo "OOSEEDJOB END $JT segments ok $nok bad $nbad rc $st wall $(($(date +%s) - t00)) s" >> $LOG
lio_flush || st=1; exit $st
