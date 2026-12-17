#!/bin/bash
# Per-run inputs of the embedding that are not in the CDB, for a new run (e.g. O+O 82690). Modes:
#   occ RUN SEG [NEV=300] [CFG]: data occupancy pass (unpacking only, HITOCC/HITOCCONLY of the pass-2 poly macro) -> emb/mask/occ_<RUN>_<SEG>.txt,
#        then 2 events of the full data-mode PolySeeding -> emb/prep/logs/initrun_<RUN>_<SEG>.txt (P/T-corrected CM field, final kEff)
#   fwd RUN CM K0 K1 IFCS [CFG]: TPC static distortion map for pass 1 (fwdmapr.C, PHGarfield forward transport) -> emb/lut/fwd<RUN>_static.root
# Releases / CDB tag / system as in job_emb.sh (config REL_RECO, DBTAG, SYSTEM; default ana.591 / 2026p007 / auto).
MODE=$1; RUN=$2
T=${EMBTOP:-/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209/analysis/TrkEmbedding}; D=$T/emb; C=$D/code; L=$D/prep/logs; mkdir -p $L $D/mask $D/lut
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
source $T/condor/localio.sh
case $MODE in occ) CFG=${5:-$D/emb.cfg};; fwd) CFG=${7:-$D/emb.cfg};; *) echo "PREP STOP: mode occ|fwd"; exit 2;; esac
source $CFG || exit 2
REL_RECO=${REL_RECO:-ana.591}
case "$REL_RECO" in ana.591) DBT=${DBTAG:-2026p007}; PMF=$C/prod591/poly_emb591.C; PM=poly_emb591;; ana.581) DBT=${DBTAG:-2026p005}; PMF=$D/emb3/poly_emb3.C; PM=poly_emb3;; esac
R8=$(printf %08d $RUN); LO=$(( RUN / 100 * 100 )); RD=run_$(printf %08d $LO)_$(printf %08d $(( LO + 100 ))); CTAG=${COMBTAG:-ana581_2026p005_v001}
dstc() { echo /sphenix/lustre01/sphnxpro/production/run3$1/physics/$CTAG/DST_COMBINED/$RD/DST_COMBINED_run3$1_$CTAG-$R8-$2.root; }
SYS=${SYSTEM:-auto}; [ "$SYS" = auto ] && { SYS=pp; ls $(dirname $(dstc oo x)) 2>/dev/null | grep -q -- "-$R8-" && SYS=oo; }; export EMBSYS=$SYS
WK=${_CONDOR_SCRATCH_DIR:-/tmp/yz_prep_$$}/w; mkdir -p $WK; cd $WK; t0=$(date +%s)
if [ $MODE = occ ]; then
  S5=$(printf %05d $3); NEV=${4:-300}; IN=$(dstc $SYS $S5); OCC=$(lio_out $D/mask/occ_${RUN}_$S5.txt); LOG=$(lio_out $L/initrun_${RUN}_$S5.txt)
  cp $PMF $D/emb3/EmbMerge3.h $D/emb3/HitOcc.h .; source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_RECO > /dev/null 2>&1
  HITOCC=$OCC HITOCCONLY=1 root.exe -q -b "$PM.C($NEV,\"$IN\",\"x.root\",\"$DBT\")" > log_occ.txt 2>&1; s1=$?
  root.exe -q -b "$PM.C(2,\"$IN\",\"y.root\",\"$DBT\")" > log_init.txt 2>&1; s2=$?
  { echo "PREP occ run $RUN ($SYS) seg $S5 events $NEV release $REL_RECO tag $DBT | occ rc $s1 | initrun rc $s2 | wall $(( $(date +%s) - t0 )) s"; grep -h "HITOCC" log_occ.txt | tail -1
    grep -h "ConfigurePTCorrectedField\|final kEff\|FieldCageVoltageOffsets\|IFC" log_init.txt | sort | uniq | head -8 | cut -c1-250; grep -h -m3 "error:\|Break" log_occ.txt log_init.txt | cut -c1-200; } > $LOG
  st=0; [ -s $OCC ] || st=1
else
  CM=$3; K0=$4; K1=$5; IFCS=$6; OUT=$(lio_out $D/lut/fwd${RUN}_static.root); LOG=$(lio_out $L/fwd_$RUN.txt)
  cp $D/prep/fwdmapr.C $D/prep/FwdStatic591.h .; source /opt/sphenix/core/bin/sphenix_setup.sh -n ${REL_FWD:-ana.591} > /dev/null 2>&1   # libTpcForwardTransport: ana.591 (not in ana.581/585)
  export FWDTAG=$DBT; [ $SYS = oo ] && export FWDSURVEY=1
  [ $REL_RECO = ana.591 ] && export FWDV2=${FWDV2:-1}   # second-order space-charge maps (Tpc_PolySeeding_EField3D_v2) as the ana.591 data reconstruction
  [ $REL_RECO = ana.591 ] && export FWDLOADSTATIC=${FWDLOADSTATIC:-1}   # [emb-591] forward transport InitRun does not load the static field
  [ $REL_RECO = ana.591 ] && export FWDREPLICA=${FWDREPLICA:-2}   # [emb-591] forward drift with the static field (FwdStatic591.h); 1 = library-identical copy
  [ $REL_RECO = ana.591 ] && [ "$RUN" = 79516 ] && export FWDCMF0=${FWDCMF0:-1.0013996} FWDCMF1=${FWDCMF1:-1.0009003} FWDSKREF=${FWDSKREF:-1.40651}   # [emb-591] 79516: reco CM-field factors (377.056/376.529, 376.868/376.529) and CDB base side-0 kEff of the static kEff field
  root -l -b -q "fwdmapr.C($RUN,$CM,$K0,$K1,$IFCS,\"cdb\",\"$OUT\",1)" > log_fwd.txt 2>&1; s1=$?
  # z distortions pointing to the readout plane in the last z bins would push electrons beyond it -> PHG4TpcGeomv2 exit(1) in pass 1
  cp $D/prep/clipz.C .; [ -s $OUT ] && { mv $OUT raw_fwd.root; root -l -b -q "clipz.C(\"raw_fwd.root\",\"$OUT\")" 2>&1 | grep CLIPZ >> log_fwd.txt; }
  { echo "PREP fwd run $RUN ($SYS) CM $CM kEff $K0 $K1 IFC-S $IFCS tag $DBT survey ${FWDSURVEY:-0} v2maps ${FWDV2:-0} rc $s1 wall $(( $(date +%s) - t0 )) s"; grep "FWDSTATIC\|FWDMAPR\|FWDMAP drifts\|FWDMAP side\|CLIPZ .* ->\|init failed\|error" log_fwd.txt | head -14 | cut -c1-220; } > $LOG
  st=0; [ -s $OUT ] || st=1
fi
lio_flush || st=1; exit $st
