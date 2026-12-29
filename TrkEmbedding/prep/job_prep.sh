#!/bin/bash
# Per-run inputs of the embedding that are not in the CDB, for a new run (e.g. O+O 82690). Modes:
#   occ RUN SEG [NEV=300] [CFG]: data occupancy pass (unpacking only, HITOCC/HITOCCONLY of the pass-2 poly macro) ->
#        masks/occ_<RUN>_<SEG>.txt, then 2 events of the full data-mode PolySeeding -> prep/logs/initrun_<RUN>_<SEG>.txt
#        (P/T-corrected CM field, final kEff)
#   init RUN SEG [CFG]: only the 2-event InitRun of occ (no occupancy pass) -> prep/logs/initrun_<RUN>_<SEG>.txt fwd RUN
#   CM K0 K1 IFCS [CFG] [NAME] [CMF0 CMF1 SKREF]: TPC static distortion map for pass 1 (fwdmapr.C, PHGarfield forward
#   transport)
#        -> maps/<NAME>.root (default fwd<RUN>_static_<tag>); CMF0/1 = ana.591 reco CM-field factors, SKREF = CDB base
#          side-0 kEff (FWDCMF0/1, FWDSKREF)
# Releases / CDB tag / system as in job_emb.sh (config REL_RECO, DBTAG, SYSTEM; default ana.591 / 2026p007 / auto).
MODE=$1
RUN=$2
# package directory: EMBTOP (set by the Condor submit file), else the parent of this script's directory
T=${EMBTOP:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/..}
T=$(cd "$T" 2>/dev/null && pwd)
[ -n "$T" ] && [ -s "$T/config/emb.cfg" ] || {
  echo "PREP STOP: package directory not found (EMBTOP='$EMBTOP'); submit with the .job file of the package or set EMBTOP"
  exit 2
}
L=$T/prep/logs
mkdir -p $L $T/masks $T/maps
export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}
source $T/util/localio.sh
case $MODE in occ) CFG=${5:-config/emb.cfg} ;; init) CFG=${4:-config/emb.cfg} ;; fwd) CFG=${7:-config/emb.cfg} ;; *)
  echo "PREP STOP: mode occ|init|fwd"
  exit 2
  ;;
esac
case "$CFG" in /*) ;; *) [ -s "$CFG" ] && CFG=$(readlink -f "$CFG") || CFG=$T/$CFG ;; esac # config file: absolute, relative to the current directory, or relative to the package
source $CFG || exit 2
REL_RECO=${REL_RECO:-ana.591}
case "$REL_RECO" in ana.591)
  DBT=${DBTAG:-2026p007}
  RSET=${RECO_MACROS:-ana591_2026p007}
  ;;
ana.585)
  DBT=${DBTAG:-2026p006}
  RSET=${RECO_MACROS:-ana585_2026p006}
  ;;
ana.581)
  DBT=${DBTAG:-2026p005}
  RSET=${RECO_MACROS:-ana581_2026p005}
  ;;
*)
  echo "PREP STOP: REL_RECO '$REL_RECO' (ana.591, ana.585 or ana.581)"
  exit 2
  ;;
esac
case "$RSET" in ana591_2026p007) PM=poly_emb591 ;; ana585_2026p006) PM=poly_emb585 ;; ana581_2026p005) PM=poly_emb3 ;; *)
  echo "PREP STOP: RECO_MACROS '$RSET'"
  exit 2
  ;;
esac
PMF=$T/reco/prod_$RSET/$PM.C
R8=$(printf %08d $RUN)
LO=$((RUN / 100 * 100))
RD=run_$(printf %08d $LO)_$(printf %08d $((LO + 100)))
CTAG=${COMBTAG:-ana581_2026p005_v001}
# [emb-flat] the segment file is in the run-range directory or, for some runs, in a per-run directory
#   DST_COMBINED/<run>/
dstc() {
  local d=/sphenix/lustre01/sphnxpro/production/run3$1/physics/$CTAG/DST_COMBINED n=DST_COMBINED_run3$1_$CTAG-$R8-$2.root
  [ ! -s $d/$RD/$n ] && [ -s $d/$RUN/$n ] && {
    echo $d/$RUN/$n
    return
  }
  echo $d/$RD/$n
}
SYS=${SYSTEM:-auto}
[ "$SYS" = auto ] && {
  SYS=pp
  ls $(dirname $(dstc oo x)) $(dirname $(dirname $(dstc oo x)))/$RUN 2>/dev/null | grep -q -- "-$R8-" && SYS=oo
}
export EMBSYS=$SYS
WK=${_CONDOR_SCRATCH_DIR:-/tmp/yz_prep_$$}/w
mkdir -p $WK
cd $WK
t0=$(date +%s)
if [ $MODE = occ ] || [ $MODE = init ]; then
  S5=$(printf %05d $3)
  NEV=${4:-300}
  [ $MODE = init ] && NEV=0
  IN=$(dstc $SYS $S5)
  OCC=x
  [ $MODE = occ ] && OCC=$(lio_out $T/masks/occ_${RUN}_$S5.txt)
  LOG=$(lio_out $L/initrun_${RUN}_$S5.txt)
  cp $PMF $T/reco/EmbMerge3.h $T/reco/HitOcc.h $T/reco/EmbTruth.h $T/reco/EmbTruthNodes.h .
  source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_RECO >/dev/null 2>&1
  s1=0
  touch log_occ.txt
  if [ $MODE = occ ]; then
    HITOCC=$OCC HITOCCONLY=1 root.exe -q -b "$PM.C($NEV,\"$IN\",\"x.root\",\"$DBT\")" >log_occ.txt 2>&1
    s1=$?
  fi
  root.exe -q -b "$PM.C(2,\"$IN\",\"y.root\",\"$DBT\")" >log_init.txt 2>&1
  s2=$?
  {
    echo "PREP occ run $RUN ($SYS) seg $S5 events $NEV release $REL_RECO tag $DBT | occ rc $s1 | initrun rc $s2 | wall $(($(date +%s) - t0)) s"
    grep -h "HITOCC" log_occ.txt | tail -1
    grep -h "ConfigurePTCorrectedField\|final kEff\|base kEff\|TpcConditions:\|CM field factor\|FieldCageVoltageOffsets\|IFC" log_init.txt | sort | uniq | head -12 | cut -c1-250
    grep -h -m3 "error:\|Break" log_occ.txt log_init.txt | cut -c1-200
  } >$LOG
  st=0
  [ $MODE = occ ] && { [ -s $OCC ] || st=1; }
  [ $MODE = init ] && { grep -q "final kEff" $LOG || st=1; }
else
  CM=$3
  K0=$4
  K1=$5
  IFCS=$6
  NM=${8:-fwd${RUN}_static_$DBT}
  OUT=$(lio_out $T/maps/$NM.root)
  LOG=$(lio_out $L/fwd_${RUN}${8:+_$8}.txt)
  [ -n "${11}" ] && export FWDCMF0=$9 FWDCMF1=${10} FWDSKREF=${11}
  cp $T/prep/fwdmapr.C $T/prep/FwdStatic591.h .
  source /opt/sphenix/core/bin/sphenix_setup.sh -n ${REL_FWD:-ana.591} >/dev/null 2>&1 # libTpcForwardTransport: ana.591 (not in ana.581/585)
  export FWDTAG=$DBT
  [ $SYS = oo ] && export FWDSURVEY=1
  [ $REL_RECO = ana.591 ] && export FWDV2=${FWDV2:-1}                                                                                               # second-order space-charge maps (Tpc_PolySeeding_EField3D_v2) as the ana.591 data reconstruction
  [ $REL_RECO = ana.591 ] && export FWDLOADSTATIC=${FWDLOADSTATIC:-1}                                                                               # [emb-591] forward transport InitRun does not load the static field
  [ $REL_RECO = ana.591 ] && export FWDREPLICA=${FWDREPLICA:-2}                                                                                     # [emb-591] forward drift with the static field (FwdStatic591.h); 1 = library-identical copy
  export FWDTILT=${FWDTILT:-1}                                                                                                                      # [emb-tilt] TPC survey position in the map, as the PHGarfield of the reconstruction (pp and O+O); 0 = map without it
  [ $REL_RECO = ana.591 ] && [ "$RUN" = 79516 ] && export FWDCMF0=${FWDCMF0:-1.0013996} FWDCMF1=${FWDCMF1:-1.0009003} FWDSKREF=${FWDSKREF:-1.40651} # [emb-591] 79516: reco CM-field factors (377.056/376.529, 376.868/376.529) and CDB base side-0 kEff of the static kEff field
  . $T/util/shared.sh
  VS=$(shrun tables/vdrift_$DBT.txt $RUN)
  [ -z "$VS" ] && { [ $REL_RECO = ana.591 ] || shhas tables/vdrift_$DBT.txt; } && {
    echo "PREP STOP: no drift velocity for run $RUN in tables/vdrift_$DBT.txt"
    exit 2
  }
  VS=${VS:-0.007384} # [emb-vd] map time->z with the run's CDB drift velocity (= sim)
  root -l -b -q "fwdmapr.C($RUN,$CM,$K0,$K1,$IFCS,\"cdb\",\"$OUT\",${FWDZSTRIDE:-1},1.5625,$VS)" >log_fwd.txt 2>&1
  s1=$?
  # z distortions pointing to the readout plane in the last z bins would push electrons beyond it -> PHG4TpcGeomv2
  #   exit(1) in pass 1
  cp $T/prep/clipz.C .
  [ -s $OUT ] && {
    mv $OUT raw_fwd.root
    root -l -b -q "clipz.C(\"raw_fwd.root\",\"$OUT\")" 2>&1 | grep CLIPZ >>log_fwd.txt
  }
  {
    echo "PREP fwd run $RUN ($SYS) CM $CM kEff $K0 $K1 IFC-S $IFCS tag $DBT survey ${FWDSURVEY:-0} v2maps ${FWDV2:-0} surveypos $FWDTILT vsim $VS rc $s1 wall $(($(date +%s) - t0)) s"
    grep "FWDSTATIC\|FWDMAPR\|FWDMAP drifts\|FWDMAP side\|CLIPZ .* ->\|init failed\|error" log_fwd.txt | head -14 | cut -c1-220
  } >$LOG
  st=0
  [ -s $OUT ] || st=1
fi
lio_flush || st=1
exit $st
