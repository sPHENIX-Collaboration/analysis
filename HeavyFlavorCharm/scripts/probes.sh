#!/bin/bash
# HeavyFlavorCharm stage "probes": fits of three data probes of the rate dependence, from slim trees made on Condor ("scripts/prod.sh <kind>slim").
# usage: scripts/probes.sh [tag]      output: $HFC_OUT/$HFC_SET/probes[_<tag>]/, log probes.log with the marker "PROBES DONE" or "PROBES STOP"
#   d0/d0fit.txt    D0 -> K pi yields per vertex of the rate groups for several cut sets and event classes (d0fit.C; a prompt-charm two-prong probe)
#   dst/dstfit.txt  D* -> D0 pi yields per vertex of the rate groups (dstfit.C)
#   ksm/ksmfit.txt  K0S mass-peak position and width against pT, pseudorapidity and azimuth (ksmfit.C)
# Events per file from $DP_COUNTS, vertices per event of each run from $VCNT_RUNS. Cut sets and usability criteria are in the macros.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir probes "$1") || exit 1
cd $A; exec > probes.log 2>&1
echo "PROBES start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy c6.h c9.h d0fit.C dstfit.C ksmfit.C || { echo "PROBES STOP: a macro is missing"; exit 1; }
for f in $D0_SLIM $DST_SLIM $KSM_SLIM $DP_COUNTS $VCNT_RUNS; do [ -s $f ] || { echo "PROBES STOP: missing $f"; exit 1; }; done
hfc_compile d0fit dstfit ksmfit || { echo "PROBES STOP: compilation"; exit 1; }
mkdir d0 dst ksm
echo "PROBES slim trees: D0 $(wc -l < $D0_SLIM) D* $(wc -l < $DST_SLIM) K0S $(wc -l < $KSM_SLIM)"
( nice -n 10 root -l -b -q -e "gSystem->Load(\"d0fit_C.so\"); d0fit(\"$D0_SLIM\",\"$DP_COUNTS\",\"$VCNT_RUNS\",\"d0\")" > d0/d0fit.log 2>&1 ) &
( nice -n 10 root -l -b -q -e "gSystem->Load(\"dstfit_C.so\"); dstfit(\"$DST_SLIM\",\"$DP_COUNTS\",\"$VCNT_RUNS\",\"dst\")" > dst/dstfit.log 2>&1 ) &
( nice -n 10 root -l -b -q -e "gSystem->Load(\"ksmfit_C.so\"); ksmfit(\"$KSM_SLIM\",\"ksm\")" > ksm/ksmfit.log 2>&1 ) &
wait
for p in d0/d0fit dst/dstfit ksm/ksmfit; do echo "PROBES $p: lines $(wc -l < $p.txt 2> /dev/null) | done-lines $(grep -c 'DONE' $p.log) | error lines $(grep -ci ' error\|does not exist\|cannot' $p.log)"; done
[ -s d0/d0fit.txt ] && [ -s dst/dstfit.txt ] && [ -s ksm/ksmfit.txt ] && echo "PROBES DONE $(date)" || echo "PROBES STOP: a fit output is missing $(date)"
