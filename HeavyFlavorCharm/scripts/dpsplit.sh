#!/bin/bash
# HeavyFlavorCharm stage "dpsplit": is the D+- yield lost at high rate because one collision is reconstructed as two vertices (split vertex)?
# Per-run D+- yields for the classes "the vertices of the crossing merge into one within d" (d = 0, 0.5, 1, 2, 3 cm) and without a vertex requirement.
# usage: scripts/dpsplit.sh [tag]      output: $HFC_OUT/$HFC_SET/dpsplit[_<tag>]/, log dpsplit.log with the marker "DPSPLIT DONE" or "DPSPLIT STOP"
#   cand_e1.txt    the D+- candidates of the class without the one-vertex requirement (dp9d.C on $DP_FILES / $DP_COUNTS): run event crossing z npv mass
#   c_missing.txt  candidates with more than one vertex in the crossing that have no vertex lookup in $DVC_ALL (must be empty)
#   dvsfit.txt     the per-run fits (dvsfit.C)
# The vertex lookups (DVC lines) are made from the track DSTs by dvtxsplit.C mode 1, a Condor step.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir dpsplit "$1") || exit 1
cd $A; exec > dpsplit.log 2>&1
echo "DPSPLIT start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy c6.h c9.h dp9d.C dvsfit.C || { echo "DPSPLIT STOP: a macro is missing"; exit 1; }
for f in $DP_FILES $DP_COUNTS $DVC_ALL; do [ -s $f ] || { echo "DPSPLIT STOP: missing $f"; exit 1; }; done
hfc_compile dp9d dvsfit || { echo "DPSPLIT STOP: compilation"; exit 1; }
nice -n 10 root -l -b -q -e "gSystem->Load(\"dp9d_C.so\"); dp9d(\"$DP_FILES\",\"$DP_COUNTS\",\".\")" > dp9d.log 2>&1
grep "^DVC " $DVC_ALL | grep -v "^DVC NO" | sed 's/^DVC //; s/ |.*//' > have_keys.txt
awk '$5 >= 2' cand_e1.txt | grep -v -x -F -f have_keys.txt > c_missing.txt
echo "DPSPLIT candidates $(wc -l < cand_e1.txt) | with more than one vertex in the crossing $(awk '$5 >= 2' cand_e1.txt | wc -l) | lookups $(wc -l < have_keys.txt) | without lookup $(wc -l < c_missing.txt)"
nice -n 10 root -l -b -q -e "gSystem->Load(\"dvsfit_C.so\"); dvsfit(\"cand_e1.txt\",\"$DVC_ALL\",\"dvsfit.txt\")" > dvsfit.log 2>&1
grep DVSFIT dvsfit.log | head -1
echo "DPSPLIT fit lines $(wc -l < dvsfit.txt) | error lines $(cat dp9d.log dvsfit.log | grep -ci ' error\|does not exist\|cannot')"
[ -s dvsfit.txt ] && [ ! -s c_missing.txt ] && echo "DPSPLIT DONE $(date)" || echo "DPSPLIT STOP: no fit output or candidates without a vertex lookup (c_missing.txt) $(date)"
