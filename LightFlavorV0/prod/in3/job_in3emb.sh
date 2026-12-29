#!/bin/bash
# Embedding side of the fills behind the cut-variation systematics, the PID-cut efficiency and the signal-window fractions:
# one Condor job = N chunk directories of a V0-embedding sample (TrkEmbedding run/job_emb.sh outputs), read in place.
#   cv0, cvx   macros/cutv_embs.C: N-1 cut-quantity and mass histograms of truth-matched candidates, V0 at the crossing-0 vertex (side0/vtx0)
#              or at a vertex of crossings 1-359 (sidex/vtxx); one call per chunk, summed per job (hadd)
#   dx18, dxk, dxl   macros/in3fill.C dedx18 / dedx19 (K0S) / dedx19 (Lambda) on all candidates of the chunks (no event selection; x1 histograms)
# Outputs: $SETDIR/fill/emb_<stage>/<stage>_<first>.root, log $SETDIR/fill/logs/in3emb_<first>.txt. Written on the job node, copied at the end.
# args: CHUNKS (one chunk directory per line, e.g. $SETDIR/eff/v0_prod_chunks.in) FIRST N
# env (tests): FILL_OUT (instead of $SETDIR/fill), FILL_ROOT (root command)
CL=$1; FIRST=$2; N=$3
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA > /dev/null 2>&1
source $LFV0_PKG/util/localio.sh
[ -s "$CL" ] && [ -n "$FIRST" ] && [ -n "$N" ] || { echo "usage: job_in3emb.sh CHUNKS FIRST N"; exit 2; }
RX=${FILL_ROOT:-root}; FO=${FILL_OUT:-$SETDIR/fill}; TAG=$(printf %05d $FIRST); KP=${EMBEFF_KFP:-kfp}
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/in3emb_$$}/w; mkdir -p $WK/c; cp $LFV0_PKG/macros/* $WK/; cd $WK
echo 'inline double pid7_eff(int, int, double, double) { printf("EFFCLS4 ERROR: pid7_eff called without a PID table\n"); exit(7); return 1; }' > pid7eff.h
unset CV_PID7; if [ -n "$PTWFILE" ]; then export CVWFILE=$PTWFILE; else unset CVWFILE; fi
LOG=$(lio_outd $FO/logs/in3emb_$TAG.txt); t0=$(date +%s); st=0
echo "IN3EMB chunks $FIRST-$((FIRST + N - 1)) of $CL release $REL_ANA host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null || head -1 $LFV0_PKG/FROZEN.txt 2> /dev/null) cuts: daughter |eta| ${CV_ETADAU:-off} daughter pT ${CV_PTDAU:-0.2} K0S from ${CV_PTKMIN:-0.3} Lambda from ${CV_PTLMIN:-0.6} generated |eta| ${EMBEFF_DENETA:-1.0} pT weights ${CVWFILE:-none}" > $LOG
: > k.in; : > l.in; nok=0; nbad=0; for k in 0 x; do echo "void runcv$k() { gROOT->ProcessLine(\".L cutv_embs.C+\");" > runcv$k.C; done
for d in $(sed -n "${FIRST},$((FIRST + N - 1))p" $CL | awk '{print $1}'); do t=$(basename $d); ok=1
  for f in ${KP}_pipi_$t.root ${KP}_ppi_$t.root pairs_$t.root side0_$t.txt sidex_$t.txt vtx0_$t.txt vtxx_$t.txt; do [ -s $d/$f ] || ok=0; done
  [ $ok = 1 ] || { nbad=$((nbad + 1)); echo "IN3EMB1 incomplete chunk (not used) $t" >> $LOG; continue; }
  nok=$((nok + 1)); echo $d/${KP}_pipi_$t.root >> k.in; echo $d/${KP}_ppi_$t.root >> l.in
  for k in 0 x; do printf '  gROOT->ProcessLine("cutv_embs(\\"%s\\",\\"%s\\",\\"%s\\",\\"%s\\",\\"%s\\",\\"%s\\")");\n' $d/${KP}_pipi_$t.root $d/${KP}_ppi_$t.root $d/side${k}_$t.txt $d/pairs_$t.root $d/vtx${k}_$t.txt c/cv${k}_$t.root >> runcv$k.C; done
done
for k in 0 x; do echo "}" >> runcv$k.C; done
# fin NAME OUTPUT: result lines of NAME.txt into the log, status
fin() { local nm=$1 o=$2 r=$3 t1=$4
  grep -h "^DEDX1\|^CV \|ERROR" $nm.txt | cut -c1-400 | sed "s/^/  $nm: /" >> $LOG
  if [ $r = 0 ] && [ -s $o ]; then echo "IN3EMB2 ok $nm $(($(date +%s) - t1)) s bytes $(stat -c %s $o)" >> $LOG
  else echo "IN3EMB2 FAIL $nm rc $r $(grep -m1 -i 'error' $nm.txt | cut -c1-160)" >> $LOG; rm -f $o; st=4; fi; }
if [ $nok -gt 0 ]; then
  for k in 0 x; do o=$(lio_outd $FO/emb_cv$k/cv${k}_$TAG.root); rm -f $o; t1=$(date +%s)
    $RX -l -b -q runcv$k.C > cv$k.txt 2>&1 < /dev/null; r=$?
    nc=$(grep -c "^CUTVEMB matched" cv$k.txt); [ "$nc" = "$nok" ] || r=5
    grep "^CUTVEMB matched" cv$k.txt | awk -v k=$k '{ for (i = 0; i < 3; i++) { m[i] += $(6 + 2 * i); g[i] += $(15 + i) } } END { printf "  cv%s: CUTVEMB calls %d matched in fiducial K %d L %d Lbar %d | generated (data vertex) %d %d %d\n", k, NR, m[0], m[1], m[2], g[0], g[1], g[2] }' >> $LOG
    grep -m1 "^CUTVEMB pT weights" cv$k.txt | sed "s/^/  cv$k: /" >> $LOG
    [ $r = 0 ] && { hadd -f $o c/cv${k}_*.root > hadd$k.txt 2>&1 || r=6; }
    fin cv$k $o $r $t1; done
  o=$(lio_outd $FO/emb_dx18/dx18_$TAG.root); rm -f $o; t1=$(date +%s); $RX -l -b -q -e ".L in3fill.C+" -e "dedx18(\"l.in\",\"\",\"$o\")" > dx18.txt 2>&1 < /dev/null; fin dx18 $o $? $t1
  o=$(lio_outd $FO/emb_dxk/dxk_$TAG.root); rm -f $o; t1=$(date +%s); $RX -l -b -q -e ".L in3fill.C+" -e "dedx19(\"k.in\",0,\"\",\"$o\")" > dxk.txt 2>&1 < /dev/null; fin dxk $o $? $t1
  o=$(lio_outd $FO/emb_dxl/dxl_$TAG.root); rm -f $o; t1=$(date +%s); $RX -l -b -q -e ".L in3fill.C+" -e "dedx19(\"l.in\",1,\"\",\"$o\")" > dxl.txt 2>&1 < /dev/null; fin dxl $o $? $t1
else st=4; echo "IN3EMB: no complete chunk in lines $FIRST-$((FIRST + N - 1))" >> $LOG; fi
echo "IN3EMB END chunks $FIRST-$((FIRST + N - 1)) used $nok incomplete $nbad rc $st wall $(($(date +%s) - t0)) s" >> $LOG
lio_flush || st=1; exit $st
