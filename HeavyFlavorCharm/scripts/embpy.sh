#!/bin/bash
# HeavyFlavorCharm stage "embpy": PYTHIA collisions with a D+- -> K pi pi embedded as an extra collision, per run: chunk bookkeeping, D+- efficiency with
# a common denominator (effcmp.C), vertex / track efficiency and the D+- chain (pyeff.C), and the mass peak of the matched candidates against data for
# three selection levels (embmass4.C; 0 = production cuts, 1 = analysis cuts, 2 = analysis cuts + one-vertex class).
# usage: scripts/embpy.sh [tag]      output: $HFC_OUT/$HFC_SET/embpy[_<tag>]/, log embpy.log with the marker "EMBPY DONE" or "EMBPY STOP"
#   ld<run>.txt chunk directories with rc 0, lm<run>.txt their matching files; summary.txt: EMBJOBS, PYTRUTH, EFFD, EFFCMP, PYEFF lines and the
#   selected lines of the mass step; pyeff_<run>.root (the ev tree is the input of stage vpc); mass/embmass4_sel<s>.txt and .png
# About 15 minutes for 400 chunks per run. Safe on a sample that is still being produced.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir embpy "$1") || exit 1
mkdir -p $A/mass; cd $A; exec > embpy.log 2>&1
echo "EMBPY start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy effcmp.C pyeff.C || { echo "EMBPY STOP: a macro is missing"; exit 1; }
S=$A/summary.txt; : > $S
for r in $RUN_HI $RUN_LO; do
  : > ld$r.txt; : > lm$r.txt; : > logs$r.txt; nst=0; nbad=0
  for d in $EMB_PY_DIR/run$r/dplus* $EMB_PY_DIR/run${r}b/dplus*; do
    [ -d $d ] || continue; nst=$(( nst + 1 )); L=$(ls $d/log_*.txt 2> /dev/null | head -1); [ -n "$L" ] || continue
    if grep -a -q "EMB6JOB END .* rc 0 " $L; then echo $d >> ld$r.txt; ls $d/dmatchP_*.root >> lm$r.txt 2> /dev/null; cat $L >> logs$r.txt
    else nbad=$(( nbad + 1 )); echo "PYALL $r not rc 0: $(grep -a 'EMB6JOB END\|EMB6JOB STOP' $L | tail -1 | cut -c1-150)" >> $S; fi
  done
  echo "EMBJOBS $r chunks started $nst, ended rc 0 $(wc -l < ld$r.txt), ended not rc 0 $nbad, dmatch $(wc -l < lm$r.txt) | segments $(sed 's/.*_s0*\([0-9]*\)_c.*/\1/' ld$r.txt | sort -u | wc -l), chunk index $(sed 's/.*_c//' ld$r.txt | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}')| seeds distinct $(grep -a -o 'seed [0-9]*' logs$r.txt | sort -u | wc -l) | shift $(grep -a 'TPC time-bin shift' logs$r.txt | awk '{print $5}' | sort | uniq -c | tr '\n' ' ')| maps $(grep -a 'static map' logs$r.txt | sed 's#.*/##' | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}')| wall(h) $(grep -a 'EMB6JOB END' logs$r.txt | awk '{s += $7; if ($7 > m) m = $7} END {if (NR) printf "mean %.1f max %.1f", s / NR / 3600, m / 3600}')" >> $S
  echo "PYTRUTH $r: $(grep -a 'PYDTRUTH events' logs$r.txt | awk '{e += $3; d += $9; t += $37} END {print "events", e, "with a side-file D", d, "events with >= 2 D+- -> K pi pi", t}')" >> $S
  echo "EFFD $r raw: $(grep -a 'P EFFD generated' logs$r.txt | awk '{g += $4; c += $8; m += $20} END {print "generated", g, "KFP candidates", c, "generated D with a matched candidate", m}')" >> $S
  [ -s lm$r.txt ] && root -l -b -q "effcmp.C+(\"lm$r.txt\",\"p$r\")" 2> effcmp_$r.err | grep EFFCMP >> $S
  [ -s ld$r.txt ] && root -l -b -q "pyeff.C+(\"ld$r.txt\",\"p$r\",\"pyeff_$r.root\")" 2> pyeff_$r.err | grep -a "PYEFF" | grep -v "prompt p \|prompt K   pT [0-9]" >> $S
  echo "EMBPY run $r done $(date)"
done

# mass peaks of the matched candidates (momentum-bias tables of the single-D+- embedding of the same runs) against the data fits
cd $A/mass; cp $HFC_MAC/embmass4.C .; echo "HFC md5 embmass4.C $(md5sum embmass4.C | cut -c1-12)"
printf "lowNew p$RUN_LO $A/ld$RUN_LO.txt $PY_BIAS_LO t$RUN_LO\nhighNew p$RUN_HI $A/ld$RUN_HI.txt $PY_BIAS_HI t$RUN_HI\n" > embmass_ctl.txt
for s in 0 1 2; do
  root -l -b -q "embmass4.C+(\"embmass_ctl.txt\",$s,\"$DP8_LO\",\"$DP8_HI\")" > embmass4_$s.log 2>&1
  grep "^EMC" embmass4_sel$s.txt | sed "s/^/sel$s /" | cut -c1-210 >> $S
done
for s in 1 2; do grep "^EMP" embmass4_sel$s.txt | grep "reco" | sed "s/^/sel$s /" | cut -c1-150 >> $S; done
echo "EMBPY error lines $(cat $A/*.err embmass4_?.log | grep -c -i ' error')"
[ "$(grep -c 'PYEFF .* DONE' $S)" = 2 ] && [ -s embmass4_sel2.txt ] && echo "EMBPY DONE $(date)" || echo "EMBPY STOP: a step failed $(date)"
