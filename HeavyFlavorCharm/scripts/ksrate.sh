#!/bin/bash
# HeavyFlavorCharm stage "ksrate": K0S -> pi+ pi- mass histograms per run, event class and cut set, as a data probe of rate-dependent losses.
# usage: scripts/ksrate.sh [tag]      output: $HFC_OUT/$HFC_SET/ksrate[_<tag>]/, log ksrate.log with the marker "KSRATE DONE" or "KSRATE STOP"
#   lists/f_<run>.txt  the KFP_Ks files of a run;   out/k_<run>.txt  output of ksrate2.C (only events in the sample segments $KS_SEGLIST_DIR/s_<run>.txt,
#                      whose vertices are counted from the DSTs; event classes E0 / E1, cut sets and transverse-decay-length split as in the macro header)
#   ksr_all.txt        the KSR lines of all runs (input of stage ksfree);   ksfit.txt  fits with mean and width fixed to the all-run fit (ksfit.C)
# Runs: $KS_RATE_RUNS. About 3 minutes on a login node (three ROOT processes at a time).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir ksrate "$1") || exit 1
cd $A; exec > ksrate.log 2>&1
echo "KSRATE start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy ksrate2.C ksfit.C || { echo "KSRATE STOP: a macro is missing"; exit 1; }
[ -s $KS_RATE_RUNS ] || { echo "KSRATE STOP: missing $KS_RATE_RUNS"; exit 1; }
hfc_compile ksrate2 || { echo "KSRATE STOP: compilation"; exit 1; }
mkdir lists out; n=0
for r in $(cat $KS_RATE_RUNS); do
  [ -s $KS_SEGLIST_DIR/s_$r.txt ] || { echo "KSRATE STOP: missing $KS_SEGLIST_DIR/s_$r.txt"; exit 1; }
  ls $DATA_DIR/KFP_Ks_run000${r}_p*.root | sort > lists/f_$r.txt
  ( nice -n 10 root -l -b -q -e "gSystem->Load(\"ksrate2_C.so\"); ksrate2(\"$KS_SEGLIST_DIR/s_$r.txt\",\"lists/f_$r.txt\")" 2> out/k_$r.err | grep "^KSR" > out/k_$r.txt ) &
  n=$(( n + 1 )); [ $(( n % 3 )) = 0 ] && wait
done
wait
echo "KSRATE runs $n | K0S files $(cat lists/f_*.txt | wc -l) parts $(cat lists/f_*.txt | grep -o '_p[0-9]*' | sort | uniq -c | tr '\n' ' ')| runs without histogram lines $(for f in out/k_*.txt; do grep -q '^KSR ' $f || echo $f; done | wc -l) $(date)"
grep -h "^KSR " out/k_*.txt > ksr_all.txt
root -l -b -q "ksfit.C(\"ksr_all.txt\",\"ksfit.txt\")" > ksfit.log 2>&1
echo "KSRATE histogram lines $(wc -l < ksr_all.txt) | fit lines $(wc -l < ksfit.txt) | error lines $(cat out/k_*.err ksfit.log | grep -ci ' error\|segmentation')"
grep " all " ksfit.txt | head -4 | cut -c1-120
[ -s ksfit.txt ] && [ "$(grep -c '^KSR ' ksr_all.txt)" -gt 0 ] && echo "KSRATE DONE $(date)" || echo "KSRATE STOP: a step failed $(date)"
