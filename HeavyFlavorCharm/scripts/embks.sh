#!/bin/bash
# HeavyFlavorCharm stage "embks": K0S embedding samples (ks = single K0S on data vertices, pyks = PYTHIA event with a K0S as an extra collision), per run:
# chunk bookkeeping, K0S reconstruction efficiency per event class, pT / decay-length bin and cut level, the high-rate / low-rate ratios, and the
# vertex efficiency of the embedded PYTHIA collisions.
# usage: scripts/embks.sh [tag]      output: $HFC_OUT/$HFC_SET/embks[_<tag>]/, log embks.log with the marker "EMBKS DONE" or "EMBKS STOP"
#   l_<sample>_<run>.txt  chunk directories whose job ended with rc 0 (input of the stages kscmp and ksvars)
#   kseff_<sample>_<run>.txt  output of kseff.C;  summary.txt: bookkeeping (KSJOBS, KSTRUTH, KSEFFD), KSINFO and the ratios KSRATIO / KSRATLXY
#   pyeff_<run>.txt, pyeff_<run>.root  vertex and track efficiency of the PYTHIA-K0S sample (pyeff.C; the ev tree is the input of stage vpc)
# Safe on a sample that is still being produced (only finished chunks are read).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir embks "$1") || exit 1
cd $A; exec > embks.log 2>&1
echo "EMBKS start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy kseff.C pyeff.C || { echo "EMBKS STOP: a macro is missing"; exit 1; }
S=summary.txt; : > $S
for m in ks pyks; do
  for r in $KS_RUNS; do
    P=$EMB_KS_DIR/$m/run$r; : > l_${m}_$r.txt
    for L in $P/${m}${r}_*/log_*.txt; do grep -a -q "EMB6JOB END .* rc 0 " $L 2> /dev/null && dirname $L >> l_${m}_$r.txt; done
    echo "KSJOBS $m $r chunks with rc 0: $(wc -l < l_${m}_$r.txt) | not rc 0: $(grep -a -h 'EMB6JOB END\|EMB6JOB STOP' $P/${m}${r}_*/log_*.txt 2> /dev/null | awk '$5 != 0 || /STOP/' | wc -l) | segments $(sed 's/.*_s\([0-9]*\)_c.*/\1/' l_${m}_$r.txt | sort -u | wc -l) | distinct seeds $(grep -a -h -o 'seed [0-9]*' $P/${m}${r}_*/log_*.txt 2> /dev/null | sort -u | wc -l) | maps $(grep -a -h 'static map' $P/${m}${r}_*/log_*.txt 2> /dev/null | sed 's#.*/##' | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}')| wall(h) $(grep -a -h 'EMB6JOB END' $P/${m}${r}_*/log_*.txt 2> /dev/null | awk '{s += $7; if ($7 > m) m = $7} END {if (NR) printf "mean %.1f max %.1f", s / NR / 3600, m / 3600}')" >> $S
    if [ $m = pyks ]; then
      echo "KSTRUTH $m $r: $(grep -a -h 'PYKSTRUTH events' $P/${m}${r}_*/log_*.txt 2> /dev/null | awk '{e += $3; d += $9; k += $18} END {if (e) printf "events %d with a side-file K0S %d K0S -> pi pi per event %.2f", e, d, k / e}')" >> $S
    else
      echo "KSTRUTH $m $r: $(grep -a -h 'KSDECAYGEN events' $P/${m}${r}_*/log_*.txt 2> /dev/null | awk '{e += $3; d += $8} END {print "generated K0S (both crossing classes)", e, "placed at a data vertex", d}')" >> $S
    fi
    echo "KSEFFD $m $r raw: $(grep -a -h 'P EFFD generated' $P/${m}${r}_*/log_*.txt 2> /dev/null | awk '{g += $4; c += $8; k += $12; m += $20} END {print "generated", g, "KFP candidates", c, "matched candidates", k, "generated K0S with a matched candidate", m}')" >> $S
    [ -s l_${m}_$r.txt ] && root -l -b -q "kseff.C+(\"l_${m}_$r.txt\",\"${m}$r\")" 2> kseff_${m}_$r.err | grep "^KS" > kseff_${m}_$r.txt
    grep "^KSINFO" kseff_${m}_$r.txt 2> /dev/null >> $S
  done
  # high-rate / low-rate ratio per line of kseff.C: KSE = pT bins, KSX = decay-length bins
  for t in KSE KSX; do
    [ -s kseff_${m}_$RUN_HI.txt ] && [ -s kseff_${m}_$RUN_LO.txt ] && awk -v t=$t -v m=$m 'FNR == NR {if ($1 == t) {k = $3 " " $4 " " $5 " " $6; e[k] = $9; s[k] = $10; a[k] = $7; b[k] = $8}; next}
  $1 == t {k = $3 " " $4 " " $5 " " $6; if (!(k in e)) next; r = ($9 > 0 && e[k] > 0) ? e[k] / $9 : 0; dr = r > 0 ? r * sqrt((s[k] / e[k]) ^ 2 + ($10 / $9) ^ 2) : 0;
    printf "%s %-4s %s %s %s-%s %-7s | high %5d /%6d = %.4f +- %.4f | low %5d /%6d = %.4f +- %.4f | high/low %.3f +- %.3f\n", (t == "KSE" ? "KSRATIO" : "KSRATLXY"), m, $3, (t == "KSE" ? "pT" : "Lxy"), $4, $5, $6, a[k], b[k], e[k], s[k], $7, $8, $9, $10, r, dr}' kseff_${m}_$RUN_HI.txt kseff_${m}_$RUN_LO.txt >> $S
  done
done
echo "EMBKS efficiencies done $(date): ratio lines $(grep -c '^KSRATIO' $S)"

# vertex efficiency of the embedded PYTHIA collisions
for r in $KS_RUNS; do
  : > lp$r.txt
  for d in $EMB_KS_DIR/pyks/run$r/pyks*; do [ -d $d ] && grep -a -q "EMB6JOB END .* rc 0 " $d/log_*.txt 2> /dev/null && echo $d >> lp$r.txt; done
  root -l -b -q "pyeff.C+(\"lp$r.txt\",\"k$r\",\"pyeff_$r.root\")" 2> pyeff_$r.err | grep -a "PYEFF" > pyeff_$r.txt
  echo "EMBKS vertex efficiency $r: chunks $(wc -l < lp$r.txt) lines $(wc -l < pyeff_$r.txt) $(date)"
done
echo "EMBKS error lines $(cat *.err 2> /dev/null | grep -c -i ' error')"
[ "$(grep -c '^KSRATIO' $S)" -gt 0 ] && [ -s pyeff_$RUN_HI.txt ] && [ -s pyeff_$RUN_LO.txt ] && echo "EMBKS DONE $(date)" || echo "EMBKS STOP: a step failed $(date)"
