#!/bin/bash
# Check of an O+O data-stage sample (pilot gate): job summary + macros/oopilot.C on every segment of a job list.
#   bash prod/oo/oopilot_run.sh LIST TAG      (LIST = job list given to submit_oodata.sh; set from LFV0_SET)
# Reads $SETDIR/data/run_<run8>/{ev,nss,pipi_reco,ppi_reco,logs} (OODATA_OUT=<dir> replaces $SETDIR/data: tests) and, as
# reference, the seed-class stage tables of the same segments ($SETDIR/seedcls/run_<run8>/{ev,nss}) where they exist.
# Writes $SETDIR/logs/oopilot_<TAG>.txt (job summary + all OOPILOT lines), $SETDIR/data/check/oopilot_<TAG>.{root,png,list}
# (OOPILOT_OUT=<dir> replaces both directories: tests). Submits nothing, changes no input. One ROOT process (rootslot).
LST=$1; TAG=$2; [ -s "$LST" ] && [ -n "$TAG" ] || { echo "usage: oopilot_run.sh LIST TAG"; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/env.sh"; lfv0_root
D=${OODATA_OUT:-$SETDIR/data}; OL=${OOPILOT_OUT:-$G}; OC=${OOPILOT_OUT:-$SETDIR/data/check}; mkdir -p $OL $OC; S=$OL/oopilot_$TAG.txt; L=$OC/oopilot_$TAG.list; : > $L
MAC=${OOPILOT_MACRO:-$LFV0_PKG/macros/oopilot.C}
nj=0; nend=0; nok=0; nsl=0; nsg=0; : > $OC/oopilot_$TAG.seg
while read run lf name; do [ -n "$name" ] || continue; nj=$((nj + 1)); R8=$(printf %08d $run); lg=$D/run_$R8/logs/log_$name.txt
  [ -s $lg ] && { grep -q "^OODATAJOB END" $lg && nend=$((nend + 1)); grep -q "^OODATAJOB END .* bad 0 rc 0" $lg && nok=$((nok + 1)); grep "^SEG" $lg | sed "s/^/$run /" >> $OC/oopilot_$TAG.seg; }
  for sg in $(cat $lf); do S5=$(printf %05d $((10#$sg))); nsl=$((nsl + 1)); e=$D/run_$R8/ev/ooevt_${R8}_$S5.root; n=$D/run_$R8/nss/nss_table_${R8}_$S5.root
    k=$D/run_$R8/pipi_reco/outputKFParticle_pipi_reco_${R8}_${S5}_00000.root; l=$D/run_$R8/ppi_reco/outputKFParticle_ppi_reco_${R8}_${S5}_00000.root
    [ -s $e ] && [ -s $n ] && [ -s $k ] && [ -s $l ] || continue; nsg=$((nsg + 1)); re=$SETDIR/seedcls/run_$R8/ev/ooevt_${R8}_$S5.root; rn=$SETDIR/seedcls/run_$R8/nss/nss_table_${R8}_$S5.root
    [ -s $re ] && [ -s $rn ] && echo "$run $((10#$sg)) $e $n $k $l $re $rn" >> $L || echo "$run $((10#$sg)) $e $n $k $l" >> $L; done
done < $LST
{ echo "OOPILOTRUN $TAG $(date) set $LFV0_SET list $LST data $D package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null) macro $(md5sum $MAC | cut -c1-12) edges $(md5sum $LFV0_PKG/config/oo_seedcls_edges.txt | cut -c1-12)"
  echo "jobs in the list $nj, job logs with END $nend, END with bad 0 rc 0: $nok | segments in the list $nsl, with all four outputs $nsg"
  awk '{n++; for (i = 1; i <= NF; i++) { if ($i == "seeds" && $(i + 1) == "rc") { a = $(i + 3); if ($(i + 2) != 0) b1++ } if ($i == "kfp" && $(i + 1) == "rc") { k = $(i + 3); if ($(i + 2) != 0) b2++ } if ($i == "events") ev += $(i + 1) } ts += a; tk += k; if (k > mk) mk = k} END {if (n) printf "segment lines %d: seed pass rc != 0: %d, KFParticle rc != 0: %d | events %d | wall per segment: seed pass mean %.0f s, KFParticle mean %.0f s max %.0f s, %.2f s per event | total %.1f CPU-h | extrapolated to 180341 segments: %.0f CPU-h\n", n, b1, b2, ev, ts / n, tk / n, mk, ev ? (ts + tk) / ev : 0, (ts + tk) / 3600, (ts + tk) / n * 180341 / 3600}' $OC/oopilot_$TAG.seg
  echo "output size: $(du -sch $D/run_*/pipi_reco $D/run_*/ppi_reco 2> /dev/null | tail -1 | cut -f1) candidates, $(du -sch $D/run_*/nss $D/run_*/ev 2> /dev/null | tail -1 | cut -f1) tables"; } > $S
[ $nsg -gt 0 ] || { echo "OOPILOTRUN STOP: no complete segment" >> $S; cat $S; exit 1; }
# selection settings: those of the set (env.sh exports CV_* from ETADAU / PTDAU of the set config); the O+O set config does not
# define them yet, so the values of the p+p set ana591_2026p007 are used (daughter |eta| <= 1.0, daughter pT >= 0.20 GeV/c; user 12-29, was 0.15)
export CV_ETADAU=${CV_ETADAU:-1.0} CV_PTDAU=${CV_PTDAU:-0.20}
W=$(lfv0_work oopilot_$TAG) || exit 1; cp $MAC $W/oopilot.C; cd $W
$RS root -l -b -q "oopilot.C+(\"$L\",\"$LFV0_PKG/config/oo_seedcls_edges.txt\",\"$W/o.txt\",\"$OC/oopilot_$TAG.root\",\"$OC/oopilot_$TAG.png\")" > $W/o.log 2>&1 < /dev/null; rc=$?
cat $W/o.txt >> $S 2> /dev/null; grep -m5 "error:\|\*\*\* Break\|Error in" $W/o.log | cut -c1-250 >> $S
echo "OOPILOTRUN END $(date) macro rc $rc, OOPILOT END lines $(grep -c '^OOPILOT END' $S), flags line: $(grep '^OOPILOT flags' $S)" >> $S; chmod go-rwx $S $OC/oopilot_$TAG.* 2> /dev/null
grep -v "^OOPILOT cent\|^OOPILOT seed\|^OOPILOT pT" $S | cut -c1-400
