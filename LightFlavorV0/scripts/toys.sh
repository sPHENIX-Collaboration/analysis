#!/bin/bash
# MC-statistical error of the vertex/trigger efficiency: NTOY toy vertex files (python/vtxtoy.py gen, fixed seed), each run through
# the s7 correction + xsec0 (two streams). Toy 000 is the unchanged file and must reproduce logs/xs0_s7.txt, otherwise the stage stops.
# usage: toys.sh [N]   Outputs: $SETDIR/logs/vtxtoy/{vtx,xs0}_tNNN.txt, $SETDIR/logs/vtxtoy.txt (summary read by sysbud.py)
source "$(dirname "$0")/env.sh"; lfv0_root; NT=${1:-$NTOY}; TD=$G/vtxtoy; LOG=$G/vtxtoy_run.txt
lfv0_need $G/xs0_s7.txt $VTX $FL_S7 || exit 1; lfv0_prov toys "N $NT"; echo "VTXTOY start $(date) toys $NT" > $LOG
lfv0_py $LFV0_PY vtxtoy.py gen $VTX $TD $NT >> $LOG 2>&1 || { echo "VTXTOY STOP generation failed" | tee -a $LOG; exit 1; }
E="$ENV_BASE EFFCLS4_FWIN=$FWIN"
one() { local W=$1 t=$(printf %03d $2) k=$(basename $1); cd $W
  env $E $RS root -l -b -q -e ".L effcls4.C+" -e "effcls4_plot(\"${FK_S7:-$FK}\",\"$FL_S7\",\"\",\"$EFFDIR\",\"$EFFPRE\",\"$TD/vtx_t$t.txt\",\"$FD\",\"vt$k\",\"$W/out\",\"$NSS\")" > $W/cls.txt 2> $W/cls.err; r1=$?
  XSEC0_SINEL=$SINEL $RS root -l -b -q "xsec0.C+(\"$W/out/cls4m_vt${k}_yields.root\",$NB12,$SMBD,\"$W/out/xs0si\")" > $TD/xs0_t$t.txt 2> $W/xs.err; r2=$?
  echo "VTXTOY toy $t stream $k rc $r1 $r2 XS lines $(grep -c '^XS' $TD/xs0_t$t.txt) $(date +%H:%M:%S)" >> $LOG; }
W1=$(lfv0_work toys/s1) && W2=$(lfv0_work toys/s2) || exit 1; mkdir -p $W1/out $W2/out
one $W1 0
d=$(diff <(grep ^XS $G/xs0_s7.txt | sed 's#[^ ]*xs0si[^ ]*#X#g') <(grep ^XS $TD/xs0_t000.txt | sed 's#[^ ]*xs0si[^ ]*#X#g') | grep -c '^[<>]')
echo "VTXTOY toy 000 vs xs0_s7: $d differing XS lines of $(grep -c '^XS' $G/xs0_s7.txt)" | tee -a $LOG
[ "$d" = 0 ] && [ "$(grep -c '^XS' $TD/xs0_t000.txt)" = 17 ] || { echo "VTXTOY STOP reproduction failed" | tee -a $LOG; exit 1; }
( for i in $(seq 1 2 $NT); do one $W1 $i; done ) &
( for i in $(seq 2 2 $NT); do one $W2 $i; done ) &
wait
lfv0_py $LFV0_PY vtxtoy.py sum $TD $G/xs0_s7.txt $G/vtxtoy.txt >> $LOG 2>&1; rc=$?
nb=$(grep -c "rc 0 0 XS lines 17" $LOG); echo "VTXTOY END $(date) good toys $nb of $((NT + 1)) summary rc $rc" | tee -a $LOG; chmod -R go-rwx $TD $G/vtxtoy*.txt
[ $rc -eq 0 ] && [ "$nb" = $((NT + 1)) ]
