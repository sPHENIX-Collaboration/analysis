#!/bin/bash
# Data stage, one Condor job: for every segment of the list
#   1. NSiSeedTable (Fun4All_NSiSeeds.C): event / vertex table with the silicon-seed counts and the GL1 information
#   2. KFParticle (Fun4All_HF_Polyseed.C + HF_selections_Oct26.C, the macros of TrkEmbedding ana/kfp: no momentum-scale
#      correction, same as for the embedded chunks): K0S -> pi pi and Lambda -> p pi candidates
# Inputs are read in place: DST_TRKR_TRACKS and, with SEEDDST=1 in the set, the DST_TRKR_SEED segment (clusters and seeds:
# hit counts, dE/dx and silicon seeds are not in the tracks DST of ana585_2026p006 / ana591_2026p007).
# Outputs and the job log are written in the job's scratch directory and copied at the end (util/localio.sh) to
#   $SETDIR/data/run_<run8>/{nss,pipi_reco,ppi_reco,logs}/
# args: RUN LIST(file, one segment number per line) JOBNAME [NEV per segment, default 0 = all]
RUN=$1; LIST=$2; JT=$3; NEV=${4:-0}; [ "$NEV" -gt 0 ] 2> /dev/null || NEV=-1 # 0 = all events
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
[ -n "$NNMAP" ] && export LFV0_NNMAP=$NNMAP   # [nn 20261230] momentum-scale map of the set (config/sets/<set>.cfg NNMAP)
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
source $LFV0_PKG/util/localio.sh
export LD_LIBRARY_PATH=$NSSINST/lib:$LD_LIBRARY_PATH ROOT_INCLUDE_PATH=$NSSINST/include:$ROOT_INCLUDE_PATH
R8=$(printf %08d $RUN); O=$SETDIR/data/run_$R8
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/data_$$}/w; mkdir -p $WK; cd $WK; cp $LFV0_PKG/prod/data/*.C .
LOG=$(lio_outd $O/logs/log_$JT.txt); t00=$(date +%s); nok=0; nbad=0
echo "DATAJOB $JT run $RUN release $REL_PROD production $PRODTAG host $(hostname) nss $(md5sum $NSSINST/lib/libNSiSeedTable.so.0.0.0 2> /dev/null | cut -c1-12) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)" > $LOG
[ -s $NSSINST/lib/libNSiSeedTable.so ] || { echo "DATAJOB STOP: no NSiSeedTable library in $NSSINST (scripts/build_nss.sh)" >> $LOG; lio_flush; exit 2; }
echo "NNMAP ${LFV0_NNMAP:-none} md5 $([ -n "$LFV0_NNMAP" ] && md5sum $LFV0_NNMAP | cut -c1-12)" >> $LOG
for SEG in $(cat $LIST); do S5=$(printf %05d $((10#$SEG)))
  TF=$DSTTOP/DST_TRKR_TRACKS/$RUN/DST_TRKR_TRACKS_run3pp_${PRODTAG}-$R8-$S5.root
  SF=""; [ "$SEEDDST" = 1 ] && SF=$DSTTOP/DST_TRKR_SEED/$RUN/DST_TRKR_SEED_run3pp_${PRODTAG}-$R8-$S5.root
  [ -s $TF ] && { [ -z "$SF" ] || [ -s $SF ]; } || { echo "SEG $S5 missing input" >> $LOG; nbad=$((nbad + 1)); continue; }
  t0=$(date +%s); TB=$WK/nss_$S5.root
  root -l -b -q "Fun4All_NSiSeeds.C(\"$TF\",\"$TB\",false,$((10#$SEG)),$NEV,\"$SF\")" > nss.txt 2>&1; r1=$?; t1=$(date +%s)
  rm -rf kout; unset LFV0_SEEDDST; [ -n "$SF" ] && export LFV0_SEEDDST=$SF
  root -l -q -b "Fun4All_HF_Polyseed.C($NEV,\"$TF\",\"$WK/kout/\",0)" > kfp.txt 2>&1; r2=$?; t2=$(date +%s)
  fp=$(find kout -name "*pipi_reco*.root" | head -1); fl=$(find kout -name "*ppi_reco*.root" | grep -v pipi | head -1)
  nw=$(grep -c "WARNING.*vertex_assoc mismatch" nss.txt); fin=$(grep -c "^Finished" kfp.txt)
  echo "SEG $S5 nss rc $r1 $((t1 - t0)) s warn $nw | kfp rc $r2 $((t2 - t1)) s finished $fin | bytes nss $(stat -c %s $TB 2> /dev/null) pipi $(stat -c %s $fp 2> /dev/null) ppi $(stat -c %s $fl 2> /dev/null)" >> $LOG
  grep -h -m3 "error:\|Error in <TFile\|\*\*\* Break\|segmentation" nss.txt kfp.txt | cut -c1-200 >> $LOG
  [ -s $TB ] && [ -n "$fp" ] && [ -n "$fl" ] && [ "$fin" -ge 1 ] || { nbad=$((nbad + 1)); continue; }
  mv $TB $(lio_outd $O/nss/nss_table_${R8}_$S5.root) &&
    mv $fp $(lio_outd $O/pipi_reco/outputKFParticle_pipi_reco_${R8}_${S5}_00000.root) &&
    mv $fl $(lio_outd $O/ppi_reco/outputKFParticle_ppi_reco_${R8}_${S5}_00000.root) && nok=$((nok + 1)) || { echo "SEG $S5 output move failed" >> $LOG; nbad=$((nbad + 1)); }
done
st=0; [ $nbad -gt 0 ] && st=1
echo "DATAJOB END $JT segments ok $nok bad $nbad rc $st wall $(($(date +%s) - t00)) s" >> $LOG
lio_flush || st=1; exit $st
