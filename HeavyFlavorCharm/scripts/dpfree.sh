#!/bin/bash
# HeavyFlavorCharm stage "dpfree": D+- -> K pi pi yields of run groups (rate classes) from fits with free mean and width to the summed mass histograms,
# for the one-vertex class (E0), without the one-vertex requirement (E1) and with crossing 0 (E2). These fits give the D+- high-rate / low-rate ratio.
# usage: scripts/dpfree.sh [tag]      output: $HFC_OUT/$HFC_SET/dpfree[_<tag>]/, log dpfree.log with the marker "DPFREE DONE" or "DPFREE STOP"
#   dp9f.C reads the KFP_Dplus files $DP_FILES with the event counts $DP_COUNTS (selection, momentum-scale correction and classes inside the macro,
#   headers c6.h, c9.h) and writes dp9f.txt (lines DP9F = group fits, DP9FR = per-run fits), dp9f_fixed.txt (all-run fit and per-run fits with fixed
#   mean and width; must equal $DP_FIXED_REF when that is set), dp9f_hist.root and dp9f_mass.png.
#   groups.txt: run -> group 0..3 by the vertices per event of the run (< 10, 10-13, 13-17, >= 17), from the per-run table $DP_RUNTAB.
# The momentum-scale maps (H. Jheng) are read from the path in dp9f.C; environment HFC_NNMAP7 replaces the path stem.
# About 2 minutes on a login node.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir dpfree "$1") || exit 1
cd $A; exec > dpfree.log 2>&1
echo "DPFREE start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy c6.h c9.h dp9f.C || { echo "DPFREE STOP: a macro is missing"; exit 1; }
for f in $DP_FILES $DP_COUNTS $DP_RUNTAB; do [ -s $f ] || { echo "DPFREE STOP: missing $f"; exit 1; }; done
cp $DP_FILES files.txt
echo "DPFREE files $(wc -l < files.txt) runs $(grep -o 'run000[0-9]*' files.txt | sort -u | wc -l) parts $(grep -o '_p[0-9]*' files.txt | sort | uniq -c | tr '\n' ' ')"
# run lines of the table start with the run number (all runs of the present sets are 8xxxx); third field = vertices per event
grep '^[0-9]' $DP_RUNTAB | awk -F'|' '{split($3, a, " "); g = 3; if (a[1] < 17) g = 2; if (a[1] < 13) g = 1; if (a[1] < 10) g = 0; print $1 + 0, g}' > groups.txt
echo "DPFREE groups: runs $(wc -l < groups.txt) | per group $(awk '{n[$2]++} END {for (g = 0; g < 4; g++) printf "g%d %d ", g, n[g]}' groups.txt)"
hfc_compile dp9f || { echo "DPFREE STOP: compilation"; exit 1; }
nice -n 10 root -l -b -q -e "gSystem->Load(\"dp9f_C.so\"); dp9f(\"files.txt\",\"$DP_COUNTS\",\"groups.txt\",\".\")" > dp9f.log 2>&1
d=0; [ -n "$DP_FIXED_REF" ] && d=$(diff dp9f_fixed.txt $DP_FIXED_REF | grep -c '^[<>]')
echo "DPFREE fixed-width lines $(wc -l < dp9f_fixed.txt), differing from the earlier fixed-width fits: $d | group lines $(grep -c '^DP9F ' dp9f.txt) run lines $(grep -c '^DP9FR' dp9f.txt) | group fits not ok $(grep '^DP9F ' dp9f.txt | grep -c ' ok 0 ') | files read $(grep -c 'DP9 file' dp9f.log) | error lines $(grep -c -i ' error\|segmentation\|STOP\|cannot' dp9f.log)"
grep '^DP9F ' dp9f.txt | grep ' lo \| hi \| all ' | cut -c1-200
[ "$d" = 0 ] && [ "$(grep -c 'DP9F DONE' dp9f.log)" = 1 ] && [ -s dp9f_mass.png ] && echo "DPFREE DONE $(date)" || echo "DPFREE STOP: a check failed (fixed-width lines differing: $d) $(date)"
