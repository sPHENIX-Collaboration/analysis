#!/bin/bash
# HeavyFlavorCharm stage "probes": fits of three data probes of the rate dependence, from slim trees made on Condor ("scripts/prod.sh <kind>slim").
# usage: scripts/probes.sh [tag]      output: $HFC_OUT/$HFC_SET/probes[_<tag>]/, log probes.log with the marker "PROBES DONE" or "PROBES STOP"
#   d0/d0fit.txt    D0 -> K pi yields per vertex of the rate groups for several cut sets and event classes (d0fit.C; a prompt-charm two-prong probe)
#   dst/dstfit.txt  D* -> D0 pi yields per vertex of the rate groups (dstfit.C)
#   ksm/ksmfit.txt  K0S mass-peak position and width against pT, pseudorapidity and azimuth (ksmfit.C)
# Events per file from $DP_COUNTS, vertices per event of each run from $VCNT_RUNS. Cut sets and usability criteria are in the macros.
# Keys of the set (optional): PROBES = the probes to fit (default "d0 dst ksm"); D0_FIT_MAC = the D0 fit macro (default d0fit; d0fit2 = with the
# cut set A5, for a production whose D0 daughters are cut at pT 0.5 GeV/c); DST_FIT_MAC = the D* fit macro (default dstfit; dstfit2 = high-rate
# runs from the set). HFC_HI_RUNS is set to $HI_RUNS of the set for the macros that read it (d0fit2, dstfit2; d0fit and dstfit do not).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir probes "$1") || exit 1
cd $A; exec > probes.log 2>&1
echo "PROBES start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
P=" ${PROBES:-d0 dst ksm} "; FM=${D0_FIT_MAC:-d0fit}; FS=${DST_FIT_MAC:-dstfit}; export HFC_HI_RUNS="$HI_RUNS"; has() { [[ "$P" == *" $1 "* ]]; }
mac=""; need="$DP_COUNTS $VCNT_RUNS"
has d0 && { mac="$mac $FM"; need="$need $D0_SLIM"; }; has dst && { mac="$mac $FS"; need="$need $DST_SLIM"; }; has ksm && { mac="$mac ksmfit"; need="$need $KSM_SLIM"; }
hfc_copy c6.h c9.h $(for m in $mac; do echo $m.C; done) || { echo "PROBES STOP: a macro is missing"; exit 1; }
for f in $need; do [ -s $f ] || { echo "PROBES STOP: missing $f"; exit 1; }; done
hfc_compile $mac || { echo "PROBES STOP: compilation"; exit 1; }
mkdir $P
echo "PROBES probes:$P| slim trees:$(has d0 && echo " D0 $(wc -l < $D0_SLIM)")$(has dst && echo " D* $(wc -l < $DST_SLIM)")$(has ksm && echo " K0S $(wc -l < $KSM_SLIM)") | D0 fit macro $FM, D* fit macro $FS | high-rate runs $HI_RUNS"
has d0 && ( nice -n 10 root -l -b -q -e "gSystem->Load(\"${FM}_C.so\"); $FM(\"$D0_SLIM\",\"$DP_COUNTS\",\"$VCNT_RUNS\",\"d0\")" > d0/d0fit.log 2>&1 ) &
has dst && ( nice -n 10 root -l -b -q -e "gSystem->Load(\"${FS}_C.so\"); $FS(\"$DST_SLIM\",\"$DP_COUNTS\",\"$VCNT_RUNS\",\"dst\")" > dst/dstfit.log 2>&1 ) &
has ksm && ( nice -n 10 root -l -b -q -e "gSystem->Load(\"ksmfit_C.so\"); ksmfit(\"$KSM_SLIM\",\"ksm\")" > ksm/ksmfit.log 2>&1 ) &
wait
ok=1
for q in $P; do f=$q/${q}fit; echo "PROBES $f: lines $(wc -l < $f.txt 2> /dev/null) | done-lines $(grep -c 'DONE' $f.log) | error lines $(grep -ci ' error\|does not exist\|cannot' $f.log)"; [ -s $f.txt ] || ok=0; done
[ $ok = 1 ] && echo "PROBES DONE $(date)" || echo "PROBES STOP: a fit output is missing $(date)"
