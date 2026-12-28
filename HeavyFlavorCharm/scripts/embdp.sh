#!/bin/bash
# HeavyFlavorCharm stage "embdp": single D+- -> K pi pi embedded in data events, per run: chunk bookkeeping, D+- efficiency with common denominators
# (effcmp.C), the tree of the matched daughter tracks (trkdiag4.C) and from it the momentum bias by species (biassplit2.C), the track quality (tq.C),
# the TPC-silicon matching (tsd4.C), the azimuthal dependence of the momentum bias (bphi.C) and the bias table in charge x pT x eta (bphi2.C);
# then the mass peak of the matched candidates with the bias table applied (embmass3.C) and against the data fits in D pT bins (embmass4.C), for the
# production cuts (selection 0) and the analysis cuts (selection 1).
# usage: scripts/embdp.sh [tag]      output: $HFC_OUT/$HFC_SET/embdp[_<tag>]/, log embdp.log with the marker "EMBDP DONE" or "EMBDP STOP"
#   embana.txt   EMBJOBS, EFFCMP, BSP2, TQ, TSD4 lines of the runs $EMB_DP_RUNS;   bphi.txt  BPH lines
#   bpt_<run>.txt   bias table of a run (BPT lines; the input PY_BIAS_LO / PY_BIAS_HI of stage embpy in a new set)
#   embmass3_sel<s>.txt, embmass4_sel<s>.txt and .png   mass peaks, groups $EMB_DP_GROUPS;   t4_t<run>.root   track tree
# About 12 minutes for 20 chunks per run.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir embdp "$1") || exit 1
cd $A; exec > embdp.log 2>&1
echo "EMBDP start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy effcmp.C trkdiag4.C biassplit2.C tq.C tsd4.C bphi.C bphi2.C embmass3.C embmass4.C || { echo "EMBDP STOP: a macro is missing"; exit 1; }
O=$EMB_DP_DIR; S=embana.txt; : > $S; : > bphi.txt
for r in $EMB_DP_RUNS; do
  T=t$r; ls -d $O/run$r/dplus* > ld$r.txt; ls $O/run$r/dplus*/dmatchP_*.root > lm$r.txt 2> /dev/null
  echo "EMBJOBS $r chunks $(wc -l < ld$r.txt) rc0 $(grep -h 'EMB6JOB END' $O/run$r/*/log_*.txt | awk '$5 == 0' | wc -l) dmatch $(wc -l < lm$r.txt) shift $(grep -h 'TPC time-bin shift' $O/run$r/*/log_*.txt | awk '{print $5}' | sort | uniq -c | tr '\n' ' ') maps $(grep -h 'static map' $O/run$r/*/log_*.txt | sed 's#.*/##' | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}') seeds same as emb8v8 $(diff <(grep -h -o 'seed [0-9]*' $O/run$r/*/log_*.txt | sort) <(grep -h -o 'seed [0-9]*' $EMB_DP_SEEDREF/run$r/*/log_*.txt | sort) | grep -c '^[<>]') differing wall(h) $(grep -h 'EMB6JOB END' $O/run$r/*/log_*.txt | awk '{s += $7; if ($7 > m) m = $7} END {if (NR) printf "mean %.1f max %.1f", s / NR / 3600, m / 3600}')" >> $S
  grep -h "EMB6JOB STOP\|EMB6JOB END" $O/run$r/*/log_*.txt | awk '$5 != 0 || /STOP/' | head -5 | cut -c1-160 >> $S
  root -l -b -q "effcmp.C+(\"lm$r.txt\",\"$T\")" 2> effcmp_$r.err | grep EFFCMP >> $S
  root -l -b -q "trkdiag4.C+(\"ld$r.txt\",\"t4_$T.root\",0)" > t4_$T.log 2>&1
  root -l -b -q "biassplit2.C(\"t4_$T.root\",\"$T\")" 2> bsp_$r.err | grep BSP2 >> $S
  root -l -b -q "tq.C(\"t4_$T.root\",\"$T\")" 2> tq_$r.err | grep "^TQ" >> $S
  root -l -b -q "tsd4.C(\"t4_$T.root\",\"$T\")" 2> tsd_$r.err | grep "^TSD4" >> $S
  root -l -b -q "bphi.C(\"t4_$T.root\",\"$T\")" 2> bphi_$r.err | grep "^BPH" >> bphi.txt
  root -l -b -q "bphi2.C(\"t4_$T.root\",\"$T\")" 2> bphi2_$r.err | grep "^BPT" > bpt_$r.txt
  echo "EMBDP run $r done $(date): chunks $(wc -l < ld$r.txt), lines of the bias table $(wc -l < bpt_$r.txt)"
done

# mass peaks of the matched candidates (bias table of the same run applied), in the groups of $EMB_DP_GROUPS; embmass4.C adds the data fits
: > embmass_ctl.txt
for g in $EMB_DP_GROUPS; do r=${g#*:}; echo "${g%%:*} t$r ld$r.txt bpt_$r.txt t$r" >> embmass_ctl.txt; done
for s in 0 1; do
  root -l -b -q "embmass3.C+(\"embmass_ctl.txt\",$s)" > embmass3_$s.log 2>&1
  root -l -b -q "embmass4.C+(\"embmass_ctl.txt\",$s,\"$DP8_LO\",\"$DP8_HI\")" > embmass4_$s.log 2>&1
done
echo "EMBDP lines: embana $(wc -l < $S) BPH $(wc -l < bphi.txt) EMS sel0/1 $(grep -c '^EMS' embmass3_sel0.txt) $(grep -c '^EMS' embmass3_sel1.txt) EMP sel0/1 $(grep -c '^EMP' embmass4_sel0.txt) $(grep -c '^EMP' embmass4_sel1.txt)"
echo "EMBDP error lines $(cat *.err embmass*_?.log | grep -c -i ' error')"
[ "$(grep -c '^EMBJOBS' $S)" = "$(echo $EMB_DP_RUNS | wc -w)" ] && [ -s embmass3_sel1.txt ] && [ -s embmass4_sel1.txt ] && echo "EMBDP DONE $(date)" || echo "EMBDP STOP: a step failed $(date)"
