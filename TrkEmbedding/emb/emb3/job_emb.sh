#!/bin/bash
# Embedding of single particles into run-3 p+p data (run 79516), with dead-channel masking of the embedded hits.
# Species, generated pT and rapidity ranges come from the config file (default emb/emb.cfg). One species per chunk, rotating with
# (SEG + CHUNK) % N over the SPECIES list. Per data event: one particle at the crossing-0 vertex (bit-12 events, crossing-0 vertex
# with most tracks) and one at a crossing-1..359 vertex (random vertex with >= 2 tracks). pT and rapidity flat.
#   V0s (Kshort, Lambda, Lambda_bar): decayed by hand into the charged channel (V0DecayGen.h), true L_xy <= LXY;
#     -> KFParticle (data macro, no momentum-scale correction) + V0 efficiency (effemb3t.C)
#   charged tracks (pi+, pi-, K+, K-, proton, antiproton): Geant4 primaries at the vertex (Geant4 decays pi/K in flight);
#     -> single-track efficiency (trkeff.C, truth-matched fitted tracks, quality MVTX>=1, INTT>=1, TPC>=20)
# PYTHIA mode (XING_X = pythia_mb | pythia_v0 in the config): no particle at crossing 0 and SPECIES is ignored; one PYTHIA8 p+p event
# (200 GeV; inelastic, or with at least one trigger particle) at the crossing-1..359 vertex. Analysis: KFParticle, V0 efficiency
# (effemb3t.C) and single-track efficiency of the charged primaries (trkeff.C), truth from the Geant4 truth of the event (g4side.C).
# Steps: vertex dump (ana.581) -> pass 1 x2 (sim1_v2l.C, ana.585, run CDB/readout, static TPC distortion map, silicon hit shift)
# -> pass 2 (poly_emb3.C + EmbMerge3.h: TPC dead pads + INTT dead half-ladders masked; jobc_emb.C; ana.581) -> analysis.
# All outputs (incl. sim and embedded DSTs) are written on the worker scratch disk and copied to $D/out/<RUN>/<tag> at the end.
# args: RUN SEG CHUNK NEV [CONFIG=$D/emb.cfg] [SHIFT=7]
RUN=$1; SEG=$2; CH=$3; N=$4
T=/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209; D=$T/emb; C=$D/code; A=$D/allv; V=$D/v2l/code
CFG=${5:-$D/emb.cfg}; SH=${6:-7}
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
source $T/condor/localio.sh
source $CFG || { echo "EMBJOB STOP: cannot read config $CFG"; exit 2; }
read -r -a SPL <<< "$SPECIES"; NSP=${#SPL[@]}; [ $NSP -gt 0 ] || { echo "EMBJOB STOP: empty SPECIES in $CFG"; exit 2; }
SPN=${SPL[$(( (SEG + CH) % NSP ))]}
case "$SPN" in
  pi+) PID=211; KEY=pip; KIND=trk;;          pi-) PID=-211; KEY=pim; KIND=trk;;
  K+) PID=321; KEY=Kp; KIND=trk;;            K-) PID=-321; KEY=Km; KIND=trk;;
  proton) PID=2212; KEY=proton; KIND=trk;;   antiproton) PID=-2212; KEY=antiproton; KIND=trk;;
  Kshort) PID=310; KEY=Kshort; KIND=v0;;     Lambda) PID=3122; KEY=Lambda; KIND=v0;;    Lambda_bar) PID=-3122; KEY=Lambda_bar; KIND=v0;;
  *) echo "EMBJOB STOP: unknown species '$SPN' in $CFG"; exit 2;;
esac
# per-species overrides (PTMIN_<KEY> etc.), else the defaults of the config
o() { local v="${1}_${KEY}"; echo "${!v:-${!1}}"; }
PT0=$(o PTMIN); PT1=$(o PTMAX); Y0=$(o YMIN); Y1=$(o YMAX); LXY=${LXY:-4.5}
XX=${XING_X:-particle}; case "$XX" in particle) PYM="";; pythia_mb) PYM=MB;; pythia_v0) PYM=V0;; *) echo "EMBJOB STOP: unknown XING_X '$XX' in $CFG"; exit 2;; esac
PYC=${PY_CARD:-Detroit_Tony}; case "$PYC" in Detroit_Tony) PYCF=$T/config/pythia8_MB_Detroit_Tony_K0decay.cfg; PYCK="";; CR2ALICE) PYCF=$T/config/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg; PYCK=CR2ALICE;;
  /*) PYCF=$PYC; PYCK=$(basename $PYC .cfg | tr -cd A-Za-z0-9);; *) PYCF=$T/config/$PYC; PYCK=$(basename $PYC .cfg | tr -cd A-Za-z0-9);; esac
[ -n "$PYM" ] && [ ! -s "$PYCF" ] && { echo "EMBJOB STOP: PYTHIA card '$PYC' not found ($PYCF)"; exit 2; }
[ -n "$PYM" ] && { KEY=PY$(echo $PYM | tr A-Z a-z)$PYCK; SPN=none; PID=0; KIND=pythia; PT0=${PY_TRK_PTMIN:-0.2}; PT1=${PY_TRK_PTMAX:-6.0}; Y0=-${PY_TRK_YMAX:-1.1}; Y1=${PY_TRK_YMAX:-1.1}; }
export SIMSHIFT=$D/shift/shift_table_79516.txt  # silicon alignment table of run 79516
R8=$(printf %08d $RUN); S5=$(printf %05d $SEG); LO=$(( RUN / 100 * 100 )); RD=run_$(printf %08d $LO)_$(printf %08d $(( LO + 100 )))
PD=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001
IN=$PD/DST_COMBINED/$RD/DST_COMBINED_run3pp_ana581_2026p005_v001-$R8-$S5.root; TF=$PD/DST_TRKR_TRACKS/$RD/DST_TRKR_TRACKS_run3pp_ana581_2026p005_v001-$R8-$S5.root
DIST=$D/lut/fwd${RUN}_static.root; MASK=$D/mask/tpcdead_$RUN.txt
TAG=w${KEY}${RUN}_s${S5}_c${CH}; OD=${EMBOUT:-$D/out/$RUN}/$TAG; mkdir -p $OD; SKIP=$(( CH * N )); SEED=$(( 300000 + (RUN % 1000) * 1000000 + SEG * 10 + CH ))
WK=${_CONDOR_SCRATCH_DIR:-/tmp/yz_emb_$$}/work; mkdir -p $WK; cd $WK; cp $A/vtxdump2.C .
LOG=$(lio_out $OD/log_$TAG.txt); V0=$(lio_out $OD/vtx0_$TAG.txt); VX=$(lio_out $OD/vtxx_$TAG.txt); PAIRS=$(lio_out $OD/pairs_$TAG.root)
SD0=$(lio_out $OD/side0_$TAG.txt); SDX=$(lio_out $OD/sidex_$TAG.txt); E0=$(lio_out $OD/eff0_$TAG.root); EX=$(lio_out $OD/effx_$TAG.root)
S0=$(lio_out $OD/sim0_$TAG.root); SX=$(lio_out $OD/simx_$TAG.root); EMB=$(lio_out $OD/emb_$TAG.root)
echo "EMBJOB $TAG run $RUN seg $SEG chunk $CH events $N skip $SKIP | species $SPN (pid $PID, $KIND) pT $PT0-$PT1 y $Y0..$Y1$( [ $KIND = v0 ] && echo " L_xy<=$LXY") | shift $SH seed $SEED host $(hostname)" > $LOG
[ -n "$PYM" ] && echo "EMBJOB PYTHIA8 $XX at crossing 1-359, nothing at crossing 0 | card $(basename $PYCF)$( [ $PYM = V0 ] && echo " | trigger pids ${PY_TRIG_PIDS:-310 3122 -3122} pT>${PY_TRIG_PTMIN:-0.5} |y|<${PY_TRIG_YMAX:-1.1}${PY_TRIG_ETAMAX:+ |eta|<$PY_TRIG_ETAMAX}") | track efficiency range pT $PT0-$PT1 |y|<$Y1" >> $LOG
echo "EMBJOB config $CFG | release sim/KFP ana.585, reco ana.581 | dist $DIST | mask $MASK" >> $LOG
t0=$(date +%s); st=0
[ -s $DIST ] || { echo "EMBJOB STOP: no distortion map $DIST" >> $LOG; st=2; }
[ -s $MASK ] || { echo "EMBJOB STOP: no TPC dead map $MASK" >> $LOG; st=2; }
[ $st = 0 ] && ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 > /dev/null 2>&1; root -l -b -q "vtxdump2.C(\"$IN\",\"$TF\",\"$V0\",\"$VX\")" 2>&1 | grep "VTXDUMP2\| error" ) >> $LOG 2>&1
tail -n +$(( SKIP + 1 )) $V0 | head -$N > v0_chunk.txt; tail -n +$(( SKIP + 1 )) $VX | head -$N > vx_chunk.txt; [ $st = 0 ] && { [ -s v0_chunk.txt ] || { echo "EMBJOB STOP: no events" >> $LOG; st=3; }; }
SIMK="0 x"; [ -n "$PYM" ] && SIMK="x"
for k in $SIMK; do [ $st = 0 ] || break
 ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 > /dev/null 2>&1; mkdir s$k; cd s$k; cp $V/sim1_v2l.C $V/V0DecayGen.h $C/SiG4Shift.h $C/G4Setup_sPHENIX.C $C/VtxSetter.h .
   export SIMRUN=$RUN SIMDIST=1 SIMVTXFILE=$WK/v${k}_chunk.txt SIMDISTFILE=$DIST SIMONLY=$PID SIMPTMIN=$PT0 SIMPTMAX=$PT1 SIMYMIN=$Y0 SIMYMAX=$Y1 SIMV0LXY=$LXY; OUT=$S0; SD=$SEED; SIMV0SIDE=$SD0; [ $k = x ] && { OUT=$SX; SD=$(( SEED + 50000 )); SIMV0SIDE=$SDX; }; export SIMV0SIDE; t1=$(date +%s)
   if [ -n "$PYM" ]; then export SIMPYTHIA=$PYM SIMPYCARD=$PYCF SIMPYTRIG_PIDS="${PY_TRIG_PIDS:-310 3122 -3122}" SIMPYTRIG_PTMIN=${PY_TRIG_PTMIN:-0.5} SIMPYTRIG_YMAX=${PY_TRIG_YMAX:-1.1}
     [ -n "$PY_TRIG_ETAMAX" ] && export SIMPYTRIG_ETAMAX=$PY_TRIG_ETAMAX; fi
   root -l -b -q "sim1_v2l.C($N,\"$OUT\",$SD)" > log_sim.txt 2>&1; echo "PASS1 $k rc $? wall $(( $(date +%s) - t1 )) s"; grep -m5 "V0DECAYGEN\|SIG4SHIFT\|SIM1 run\|SIM1 PYTHIA8" log_sim.txt | cut -c1-220; grep -m3 "error:\|Break" log_sim.txt ) >> $LOG 2>&1
done
[ $st = 0 ] && { { [ -n "$PYM" ] || [ -s $S0 ]; } && [ -s $SX ] || { echo "EMBJOB STOP: no sim output" >> $LOG; st=4; }; }
: > $WK/nox0.txt  # PYTHIA mode: empty crossing-0 target list -> nothing merged at crossing 0
if [ $st = 0 ]; then
 ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 > /dev/null 2>&1; mkdir p2; cd p2; cp $D/emb3/poly_emb3.C $C/prod581/jobc_emb.C $D/emb3/EmbMerge3.h .
   export SIMDST=$S0 SIMDST2=$SX EMBTPCSHIFT=$SH EMBPAIRS=$PAIRS EMBSKIP=$SKIP EMBXINGFILE=$VX EMBX0FILE=$V0 EMBTPCDEAD=$MASK; t1=$(date +%s)
   [ -n "$PYM" ] && export SIMDST=$SX EMBX0FILE=$WK/nox0.txt
   root.exe -q -b "poly_emb3.C($N,\"$IN\",\"SEED_$TAG-$R8-$S5.root\",\"2026p005\")" > log_poly.txt 2>&1; s1=$?; t2=$(date +%s)
   echo SEED_$TAG-$R8-$S5.root > jc.list; root.exe -q -b "jobc_emb.C($N,\"TRK_$TAG-$R8-$S5.root\",\"2026p005\",\"jc.list\")" > log_jobc.txt 2>&1; s2=$?
   mv TRK_$TAG-$R8-$S5.root $EMB 2>/dev/null
   echo "PROD $TAG poly rc $s1 $(( t2 - t1 )) s | jobc rc $s2 $(( $(date +%s) - t2 )) s"; grep -h "EMBMERGE\|EMBPROD\|EMBSKIP\|ConfigurePTCorrectedField\|final kEff" log_poly.txt | grep -v "EMBMERGE. ev " | head -12 | cut -c1-220
   grep -h "error:\|segmentation\|\*\*\* Break" log_poly.txt log_jobc.txt | sort | uniq -c | head -4 | cut -c1-200 ) >> $LOG 2>&1
 [ -s $EMB ] || { echo "EMBJOB STOP: no embedded output" >> $LOG; st=5; }
fi
if [ $st = 0 ] && [ $KIND = v0 ]; then
 KP=$(lio_out $OD/kfp_pipi_$TAG.root); KL=$(lio_out $OD/kfp_ppi_$TAG.root)
 ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 > /dev/null 2>&1
   mkdir kf; cd kf; cp $C/kfp/Fun4All_HF_Polyseed.C $C/kfp/HF_selections_Oct26.C $V/effemb3t.C .
   KIN=DST_TRKR_TRACKS_run3pp_emb_${TAG//_/x}-$R8-$S5.root; ln -s $EMB $KIN; t1=$(date +%s)
   root -l -q -b "Fun4All_HF_Polyseed.C(-1,\"$KIN\",\"$WK/kout/\",0)" > kfp.txt 2>&1; echo "KFP rc $? wall $(( $(date +%s) - t1 )) s"; grep -m5 "error\|Error in <TFile\|Break" kfp.txt | cut -c1-200
   fp=$(find $WK/kout -name "*pipi_reco*.root" | head -1); fl=$(find $WK/kout -name "*ppi_reco*.root" | grep -v pipi | head -1); [ -n "$fp" ] && cp $fp $KP; [ -n "$fl" ] && cp $fl $KL
   for k in 0 x; do EF=$E0; SDF=$SD0; VF=$V0; [ $k = x ] && { EF=$EX; SDF=$SDX; VF=$VX; }
     root -l -b -q "effemb3t.C(\"$KP\",\"$KL\",\"$SDF\",\"$PAIRS\",\"$VF\",\"$EF\")" 2>&1 | grep "EFFEMB\| error" | sed "s/^/[$k] /"; done ) >> $LOG 2>&1
 rm -rf $WK/kout
fi
if [ $st = 0 ] && [ $KIND = trk ]; then
 ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 > /dev/null 2>&1; mkdir te; cd te; cp $V/trkeff.C .
   for k in 0 x; do EF=$E0; SDF=$SD0; VF=$V0; [ $k = x ] && { EF=$EX; SDF=$SDX; VF=$VX; }
     root -l -b -q "trkeff.C(\"$EMB\",\"$SDF\",\"$PAIRS\",\"$VF\",\"$EF\",$PT0,$PT1,$Y0,$Y1)" 2>&1 | grep "TRKEFF\| error" | sed "s/^/[$k] /"; done ) >> $LOG 2>&1
fi
if [ $st = 0 ] && [ -n "$PYM" ]; then
 KP=$(lio_out $OD/kfp_pipi_$TAG.root); KL=$(lio_out $OD/kfp_ppi_$TAG.root); GV=$(lio_out $OD/sidev0x_$TAG.txt); GT=$(lio_out $OD/sidetrkx_$TAG.txt)
 EV=$(lio_out $OD/effv0x_$TAG.root); ET=$(lio_out $OD/efftrkx_$TAG.root)
 ( source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 > /dev/null 2>&1
   mkdir pa; cd pa; cp $C/kfp/Fun4All_HF_Polyseed.C $C/kfp/HF_selections_Oct26.C $V/effemb3t.C $V/trkeff.C $V/g4side.C .
   root -l -b -q "g4side.C(\"$SX\",\"$GV\",\"$GT\")" 2>&1 | grep "G4SIDE\| error"
   KIN=DST_TRKR_TRACKS_run3pp_emb_${TAG//_/x}-$R8-$S5.root; ln -s $EMB $KIN; t1=$(date +%s)
   root -l -q -b "Fun4All_HF_Polyseed.C(-1,\"$KIN\",\"$WK/kout/\",0)" > kfp.txt 2>&1; echo "KFP rc $? wall $(( $(date +%s) - t1 )) s"; grep -m5 "error\|Error in <TFile\|Break" kfp.txt | cut -c1-200
   fp=$(find $WK/kout -name "*pipi_reco*.root" | head -1); fl=$(find $WK/kout -name "*ppi_reco*.root" | grep -v pipi | head -1); [ -n "$fp" ] && cp $fp $KP; [ -n "$fl" ] && cp $fl $KL
   root -l -b -q "effemb3t.C(\"$KP\",\"$KL\",\"$GV\",\"$PAIRS\",\"$VX\",\"$EV\")" 2>&1 | grep "EFFEMB\| error" | sed "s/^/[x] /"
   root -l -b -q "trkeff.C(\"$EMB\",\"$GT\",\"$PAIRS\",\"$VX\",\"$ET\",$PT0,$PT1,$Y0,$Y1)" 2>&1 | grep "TRKEFF\| error" | sed "s/^/[x] /" ) >> $LOG 2>&1
 rm -rf $WK/kout
 [ -s $EV ] && [ -s $ET ] || { echo "EMBJOB STOP: no PYTHIA analysis output" >> $LOG; st=6; }  # KFP writes no file when there is no candidate
fi
[ $st = 0 ] && [ -z "$PYM" ] && { [ -s $E0 ] && [ -s $EX ] || { echo "EMBJOB STOP: no efficiency output" >> $LOG; st=6; }; }
echo "EMBJOB END $TAG rc $st wall $(( $(date +%s) - t0 )) s" >> $LOG
lio_flush || st=1; exit $st
