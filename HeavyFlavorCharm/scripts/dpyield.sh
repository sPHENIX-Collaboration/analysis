#!/bin/bash
# HeavyFlavorCharm stage "dpyield": D+- -> K pi pi yields from the KFParticle candidate files of all runs.
# usage: scripts/dpyield.sh [tag]      output: $HFC_OUT/$HFC_SET/dpyield[_<tag>]/, log dpyield.log with the marker "DPYIELD DONE" or "DPYIELD STOP"
#   counts.txt        processed events and candidate entries per file (xcount.C on $DATA_DIR; lines XC)
#   files.txt         the KFP_Dplus files (all merge parts of all runs); every later D+- stage reads this list and counts.txt
#   dp9/dp9.txt       per-run yield per vertex that is alone in its crossing (dp9.C: fits with mean and width fixed to the all-run fit; vertices
#                     per event of each run from $VCNT_RUNS); dp9/dp9_rate_run.png (dp9plot.C)
#   dp8lo/, dp8hi/    yields by pT of the low-rate and the high-rate runs ($HI_RUNS), with and without the momentum-scale correction (dp8.C)
#   dp9c/dp9c.txt     per-run yields for three event classes: one vertex in the crossing (E0), without that requirement (E1), with crossing 0 (E2)
# Selection, event classes and momentum-scale correction: macros/c6.h, c9.h. About 4 minutes on a login node (three ROOT processes at a time).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir dpyield "$1") || exit 1
cd $A; exec > dpyield.log 2>&1
echo "DPYIELD start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy c6.h c9.h xcount.C dp8.C dp9.C dp9c.C dp9plot.C || { echo "DPYIELD STOP: a macro is missing"; exit 1; }
[ -d $DATA_DIR ] && [ -s $VCNT_RUNS ] || { echo "DPYIELD STOP: missing $DATA_DIR or $VCNT_RUNS"; exit 1; }
hfc_compile dp8 dp9 dp9c || { echo "DPYIELD STOP: compilation"; exit 1; }
root -l -b -q "xcount.C(\"$DATA_DIR\")" 2> xcount.err | grep "^XC" > counts.txt; grep TOTAL counts.txt
ls $DATA_DIR/KFP_Dplus_run*_p*.root | sort > files.txt
echo "DPYIELD Dplus files $(wc -l < files.txt) runs $(grep -o 'run000[0-9]*' files.txt | sort -u | wc -l) parts $(grep -o '_p[0-9]*' files.txt | sort | uniq -c | tr '\n' ' ')| count lines $(grep -c '^XC KFP' counts.txt)"
mkdir dp9 dp8lo dp8hi dp9c
for r in $(grep -o 'run000[0-9]*' files.txt | sort -u | cut -c7-); do
  d=dp8lo; echo " $HI_RUNS " | grep -q " $r " && d=dp8hi
  grep "run000$r" files.txt >> $d/files.txt; grep "^XC KFP_EventInfo_run000${r}_" counts.txt >> $d/counts.txt
done
echo "DPYIELD low-rate runs: files $(wc -l < dp8lo/files.txt) count lines $(wc -l < dp8lo/counts.txt) | high-rate runs: files $(wc -l < dp8hi/files.txt) count lines $(wc -l < dp8hi/counts.txt)"
( nice -n 10 root -l -b -q -e "gSystem->Load(\"dp9_C.so\"); dp9(\"files.txt\",\"counts.txt\",\"$VCNT_RUNS\",\"dp9\")" > dp9/dp9.log 2>&1
  nice -n 10 root -l -b -q "dp9plot.C(\"dp9/dp9.txt\",\"dp9/dp9_rate_run.png\")" > dp9/dp9plot.log 2>&1 ) &
for d in dp8lo dp8hi; do ( nice -n 10 root -l -b -q -e "gSystem->Load(\"dp8_C.so\"); dp8(\"$d/files.txt\",\"$d/counts.txt\",\"$d\")" > $d/dp8.log 2>&1 ) & done
wait
nice -n 10 root -l -b -q -e "gSystem->Load(\"dp9c_C.so\"); dp9c(\"files.txt\",\"counts.txt\",\"dp9c\")" > dp9c/dp9c.log 2>&1
ok=1
for f in dp9/dp9.log dp8lo/dp8.log dp8hi/dp8.log dp9c/dp9c.log; do
  n=$(grep -c 'DONE' $f); e=$(grep -ci ' error\|does not exist\|cannot' $f); echo "DPYIELD $f: done-lines $n errors $e"; [ "$n" = 1 ] && [ "$e" = 0 ] || ok=0
done
grep "DP9 all" dp9/dp9.txt | cut -c1-160; for d in dp8lo dp8hi; do grep "K_kappa-corrected pT 1.5-10" $d/dp8.txt | sed "s/^/$d: /" | cut -c1-180; done
[ $ok = 1 ] && [ -s dp9/dp9.txt ] && [ -s dp9c/dp9c.txt ] && [ -s dp9/dp9_rate_run.png ] && echo "DPYIELD DONE $(date)" || echo "DPYIELD STOP: a step failed $(date)"
