#!/bin/bash
# HeavyFlavorCharm stage "ksfree": K0S yield per run, event class and cut set from fits with free mean and width (the K0S peak widens with rate, so a
# width fixed to the all-run fit biases the high-rate / low-rate ratio low).
# usage: scripts/ksfree.sh [tag]      output: $HFC_OUT/$HFC_SET/ksfree[_<tag>]/, log ksfree.log with the marker "KSFREE DONE" or "KSFREE STOP"
#   ksfit3.C reads the mass histograms $KS_RATE_IN (KSR lines of ksrate2.C) and writes ksfree.txt (free-width fits, lines KSFREE and KSFREEALL) and
#   ksfit3_fixed.txt (fixed-width fits; must equal $KS_RATE_FIXED when that is set).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir ksfree "$1") || exit 1
cd $A; exec > ksfree.log 2>&1
echo "KSFREE start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy ksfit3.C || { echo "KSFREE STOP: macro missing"; exit 1; }
[ -s $KS_RATE_IN ] || { echo "KSFREE STOP: missing $KS_RATE_IN"; exit 1; }
echo "KSFREE input $KS_RATE_IN md5 $(md5sum $KS_RATE_IN | cut -c1-12) lines $(wc -l < $KS_RATE_IN)"
root -l -b -q "ksfit3.C+(\"$KS_RATE_IN\",\"ksfit3_fixed.txt\",\"ksfree.txt\")" > ksfit3.log 2>&1
d=0; [ -n "$KS_RATE_FIXED" ] && d=$(diff ksfit3_fixed.txt $KS_RATE_FIXED | grep -c '^[<>]')
echo "KSFREE fixed-width lines $(wc -l < ksfit3_fixed.txt), differing from the earlier fixed-width fits: $d | free lines $(grep -c '^KSFREE ' ksfree.txt) all-run lines $(grep -c '^KSFREEALL' ksfree.txt) | not ok $(grep -c ' ok 0 ' ksfree.txt)"
for k in E1_LA E1_LS E1_LG E1_DA E1_DS E1_DG E0_LA E0_DA; do   # event class _ cut set: sum over the runs of the free-width and fixed-width yields
  echo "KSFREE $k: runs $(grep -c "^KSFREE $k " ksfree.txt) not ok $(grep "^KSFREE $k " ksfree.txt | grep -c ' ok 0 ') | $(grep "^KSFREE $k " ksfree.txt | awk '{f += $5; x += $19; if ($11 < lo || lo == 0) lo = $11; if ($11 > hi) hi = $11} END {if (x > 0) printf "sum of free N %.0f, of fixed N %.0f, ratio %.4f, width %.2f-%.2f MeV", f, x, f / x, lo, hi}')"
done
echo "KSFREE error lines $(grep -c -i 'error\|segmentation' ksfit3.log)"
[ "$d" = 0 ] && [ "$(grep -c '^KSFREE ' ksfree.txt)" -gt 0 ] && echo "KSFREE DONE $(date)" || echo "KSFREE STOP: identity check or fit failed $(date)"
