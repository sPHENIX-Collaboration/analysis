#!/bin/bash
# Friend trees and data fills from the MERGED data-stage files (prod/merge). One Condor job = n consecutive lines of the data-stage
# job list, all of ONE run (queue list: prod/fill/mklist_fill.sh).
#   friend  join_nss3.C: for each merged candidate file an entry-aligned friend tree "nss" (silicon-seed count of the candidate's
#           vertex without the two daughters, its class, number of vertices in the crossing), from the merged seed table of the same
#           data-stage job (join: event number, crossing, vertex z)  ->  data/run_<run8>/merged/friends/{pipi_reco,ppi_reco}/nss_<file>
#   k, l6   effcls4_fill (macros/effcls4.C; EFFCLS4_SEL=1 EFFCLS4_BINS=star; selection of macros/cutvars.h with the CV_* values of the
#           set; NO dE/dx cut): signal and sideband counts per pT bin, class and crossing set, K0S (k) and Lambda / Lambda-bar (l6)
#   nss     effcls4_nss: collisions and mean seed count per class        nb   nb12.C: crossing-0 events with GL1 scaled bit 12
#   k_ptd<v>, l6_ptd<v>  k and l6 again at each daughter-pT variation of the set (PTDAU_VAR, e.g. "0.15 0.25"; made whenever k / l6 are)
# The merged files are read in place; friends, fill histograms and the log are written in the job's scratch directory and copied at the
# end (util/localio.sh):  $SETDIR/fill/{k,l6,nss,nb}/<name>_<run>_<first>.root ,  $SETDIR/fill/logs/fill_<run>_<first>.txt
# The fills read the candidate files through a link tree in the scratch directory, so that macros/nss_friend.h finds the friends
# made by this job. Without "friend" in WHAT the friends are taken from data/run_<run8>/merged/friends/.
#   cvk, cvl, dx18, dxk, dxl, mpt   fills behind the cut-variation systematics, the PID-cut efficiency and the signal-window fractions
#           (macros/in3fill.C: effcls4_cutv K0S / Lambda, dedx18, dedx19 K0S / Lambda, mbdx)  ->  $SETDIR/fill/<stage>/<stage>_<run>_<first>.root ;
#           WHAT=in3 = friend + these six, log $SETDIR/fill/logs/fill_<run>_<first>_in3.txt
#   k7      K0S fills WITH the dE/dx cut (both pion legs) at 3 / 2.5 / 3.5 sigma, weighted 1/eps_PIDK (table PID7KEFF_H)  ->  $SETDIR/fill/k7_{3,25,35}/
#   l7      Lambda fills WITH the dE/dx cut at 3 / 2.5 / 3.5 sigma, weighted 1/eps_PID (table PID7EFF_H of the set)  ->  $SETDIR/fill/l7_{3,25,35}/
# args: JOBS FIRST N [WHAT = all (friend,k,l6,nss,nb), in3, or a comma-separated subset]
# env (tests): FILL_OUT (instead of $SETDIR/fill), FILL_FRIENDS (instead of .../merged/friends), FILL_ROOT (root command)
JL=$1; FIRST=$2; N=$3; WHAT=${4:-${FILL_WHAT:-all}}; [ "$WHAT" = all ] && WHAT=friend,k,l6,nss,nb
SFX=${FILL_SFX:-}; [ "$WHAT" = in3 ] && { WHAT=friend,cvk,cvl,dx18,dxk,dxl,mpt; SFX=_in3; }; [ "$WHAT" = l7 ] && SFX=_l7   # [lfv0-l7] own log
[ "$WHAT" = k7 ] && SFX=_k7   # [pid7k] own log
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA > /dev/null 2>&1
source $LFV0_PKG/util/localio.sh
[ -s "$JL" ] && [ -n "$FIRST" ] && [ -n "$N" ] || { echo "usage: job_fill.sh JOBS FIRST N [WHAT]"; exit 2; }
has() { case ",$WHAT," in *,$1,*) return 0;; esac; return 1; }
RX=${FILL_ROOT:-root}; FO=${FILL_OUT:-$SETDIR/fill}
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/fill_$$}/w; mkdir -p $WK; cp $LFV0_PKG/macros/* $LFV0_PKG/prod/fill/join_nss3.C $WK/; cd $WK
# effcls4.C includes pid7eff.h (efficiency table of the dE/dx cut). Only stage l7 applies that cut (real table, own directory); the others get a stub that stops if called.
echo 'inline double pid7_eff(int, int, double, double) { printf("EFFCLS4 ERROR: pid7_eff called without a PID table\n"); exit(7); return 1; }' > pid7eff.h
unset CV_PID7; export EFFCLS4_SEL=1 EFFCLS4_BINS=star
sed -n "${FIRST},$((FIRST + N - 1))p" $JL > jobs.txt; RUN=$(awk '{print $1}' jobs.txt | sort -u)
[ -s jobs.txt ] && [ "$(echo "$RUN" | wc -l)" = 1 ] || { echo "FILLJOB STOP: lines $FIRST-$((FIRST + N - 1)) of $JL are empty or of more than one run"; exit 2; }
R8=$(printf %08d $RUN); M=$SETDIR/data/run_$R8/merged; FR=${FILL_FRIENDS:-$M/friends}; GL1=$GL1DIR/gl1_$RUN.root; TAG=${RUN}_$(printf %05d $FIRST)
LOG=$(lio_outd $FO/logs/fill_$TAG$SFX.txt); t0=$(date +%s)
echo "FILLJOB run $RUN lines $FIRST-$((FIRST + N - 1)) what $WHAT release $REL_ANA host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null || head -1 $LFV0_PKG/FROZEN.txt 2> /dev/null) cuts: daughter |eta| ${CV_ETADAU:-off} daughter pT ${CV_PTDAU:-0.2} (variations: ${FILL_PTDAUS-$PTDAU_VAR}) K0S from ${CV_PTKMIN:-0.3} Lambda from ${CV_PTLMIN:-0.6}" > $LOG
[ -s "$GL1" ] && [ -s "$NSICLASSES" ] || { echo "FILLJOB STOP: no GL1 file $GL1 or no class file $NSICLASSES" >> $LOG; lio_flush; exit 2; }
D=$WK/d/run_$R8/merged; mkdir -p $D/{pipi_reco,ppi_reco,friends/pipi_reco,friends/ppi_reco}; : > k.in; : > l.in; : > t.in; nok=0; nbad=0
while read RR LIST JT; do J=j${JT##*_}; tb=$M/nss/nss_table_${R8}_$J.root; ok=1; msg=""; [ -s $tb ] || { ok=0; msg=" | no seed table"; }
  for KD in pipi_reco ppi_reco; do kf=outputKFParticle_${KD}_${R8}_$J.root; ff=$FR/$KD/nss_$kf
    [ $ok = 1 ] && [ -s $M/$KD/$kf ] || { ok=0; msg="$msg | $KD not read"; continue; }
    if has friend; then F=$(lio_outd $ff); rm -f $F
      $RX -l -b -q "join_nss3.C+(\"$tb\",\"$M/$KD/$kf\",\"$F\",false,\"$NSICLASSES\")" > join.txt 2>&1 < /dev/null
      c=$(grep "^join_nss3:" join.txt | tail -1 | sed 's/^join_nss3: [^ ]* *//')
      [ -s $F ] && [ -n "$c" ] || { ok=0; rm -f $F; msg="$msg | $KD join failed $(grep -m1 -i 'error' join.txt | cut -c1-120)"; continue; }
      msg="$msg | $KD $c"
    else F=$ff; [ -s $F ] || { ok=0; msg="$msg | $KD no friend file"; continue; }; fi
    ln -sf $M/$KD/$kf $D/$KD/$kf; ln -sf $F $D/friends/$KD/nss_$kf
    if [ $KD = pipi_reco ]; then echo $D/$KD/$kf >> k.in; else echo $D/$KD/$kf >> l.in; fi
  done
  if [ $ok = 1 ]; then nok=$((nok + 1)); echo $tb >> t.in; echo "FILL1 ok $JT$msg" >> $LOG; else nbad=$((nbad + 1)); echo "FILL1 FAIL $JT$msg" >> $LOG; fi
done < jobs.txt
st=0
# fill NAME OUTPUT CALL [LOAD]: run one macro call (@O@ = output file), keep its result lines in the log
fill() { local nm=$1 o t1 call r; o=$(lio_outd $2); rm -f $o; t1=$(date +%s); call=${3//@O@/$o}
  if [ -n "$4" ]; then $RX -l -b -q -e "$4" -e "$call" > $nm.txt 2>&1 < /dev/null; r=$?; else $RX -l -b -q "$call" > $nm.txt 2>&1 < /dev/null; r=$?; fi
  grep -h "^EFFCLS4\|^NB12\|^CV \|^nss friend\|^DEDX1\|^MBDX\|ERROR" $nm.txt | cut -c1-400 | sed "s/^/  $nm: /" >> $LOG
  if [ $r = 0 ] && [ -s $o ]; then echo "FILL2 ok $nm $(($(date +%s) - t1)) s bytes $(stat -c %s $o)" >> $LOG
  else echo "FILL2 FAIL $nm rc $r $(grep -m1 -i 'error' $nm.txt | cut -c1-160)" >> $LOG; rm -f $o; st=4; fi; }
if [ $nbad = 0 ]; then
  has k && fill k $FO/k/fk_$TAG.root "effcls4_fill(\"k.in\",0,\"$GL1\",\"@O@\")" ".L effcls4.C+"
  has l6 && fill l6 $FO/l6/fl6_$TAG.root "effcls4_fill(\"l.in\",1,\"$GL1\",\"@O@\")" ".L effcls4.C+"
  # [lfv0-ptdvar] the same K0S / Lambda fills at the daughter-pT variations of the set (PTDAU_VAR of the set config; env FILL_PTDAUS
  # overrides, "" = none; user 12-29: 0.15 and 0.25 around 0.20; Lambda low edge PTLMIN_VAR (0.4) in the variation fills so 0.15 keeps 0.4-0.6) -> $FO/k_ptd<v>/fk_<tag>.root, $FO/l6_ptd<v>/fl6_<tag>.root (0.15 -> ptd015)
  if has k || has l6; then PN=${CV_PTDAU-}; PL=${CV_PTLMIN-}
    for pv in ${FILL_PTDAUS-$PTDAU_VAR}; do [[ $pv =~ ^0\.[0-9][0-9]$ ]] || { echo "FILL2 FAIL ptdvar value $pv (format 0.xx)" >> $LOG; st=4; continue; }
      tg=ptd0${pv#0.}; export CV_PTDAU=$pv; [ -n "$PTLMIN_VAR" ] && export CV_PTLMIN=$PTLMIN_VAR; echo "FILLPTD $tg CV_PTDAU $CV_PTDAU (nominal ${PN:-unset}) CV_PTLMIN ${CV_PTLMIN:-unset}" >> $LOG
      has k && fill k_$tg $FO/k_$tg/fk_$TAG.root "effcls4_fill(\"k.in\",0,\"$GL1\",\"@O@\")" ".L effcls4.C+"
      has l6 && fill l6_$tg $FO/l6_$tg/fl6_$TAG.root "effcls4_fill(\"l.in\",1,\"$GL1\",\"@O@\")" ".L effcls4.C+"
    done; if [ -n "$PN" ]; then export CV_PTDAU=$PN; else unset CV_PTDAU; fi; if [ -n "$PL" ]; then export CV_PTLMIN=$PL; else unset CV_PTLMIN; fi; fi
  # [lfv0-l7] Lambda / Lambda-bar fills WITH the dE/dx (PID) cut, each candidate weighted 1/eps_PID (macros/effcls4.C, env CV_PID7 = n sigma),
  #   at 3 (s7 default), 2.5 and 3.5 sigma (PID-width variations), with the set's table PID7EFF_H, compiled in a separate directory so the
  #   stub pid7eff.h of the other fills stays in place  ->  $FO/l7_<n>/fl7_<n>_<tag>.root (n = 3, 25, 35)
  if has l7; then if [ -s "$PID7EFF_H" ]; then mkdir -p $WK/l7w; cp $LFV0_PKG/macros/* $WK/l7w/; cp $PID7EFF_H $WK/l7w/pid7eff.h; cp l.in $WK/l7w/; cd $WK/l7w
      for ns in 3 2.5 3.5; do nt=${ns/./}; export CV_PID7=$ns; echo "FILLPID l7_$nt CV_PID7 $CV_PID7 table $(md5sum < pid7eff.h | cut -c1-12)" >> $LOG
        fill l7_$nt $FO/l7_$nt/fl7_${nt}_$TAG.root "effcls4_fill(\"l.in\",1,\"$GL1\",\"@O@\")" ".L effcls4.C+"; done; unset CV_PID7; cd $WK
    else echo "FILL2 FAIL l7 no PID table $PID7EFF_H" >> $LOG; st=4; fi; fi
  # [pid7k] K0S fills WITH the dE/dx cut (both pion legs within n sigma of the pion band, env CV_PID7K) at 3 / 2.5 / 3.5 sigma, each
  #   candidate weighted 1/eps_PIDK (table PID7KEFF_H of the set), own directory as l7  ->  $FO/k7_<n>/fk7_<n>_<tag>.root (n = 3, 25, 35)
  if has k7; then if [ -s "$PID7KEFF_H" ]; then mkdir -p $WK/k7w; cp $LFV0_PKG/macros/* $WK/k7w/; cp pid7eff.h $WK/k7w/pid7eff.h; cp $PID7KEFF_H $WK/k7w/pid7keff.h; cp k.in $WK/k7w/; cd $WK/k7w
      for ns in 3 2.5 3.5; do nt=${ns/./}; export CV_PID7K=$ns; echo "FILLPID k7_$nt CV_PID7K $CV_PID7K table $(md5sum < pid7keff.h | cut -c1-12)" >> $LOG
        fill k7_$nt $FO/k7_$nt/fk7_${nt}_$TAG.root "effcls4_fill(\"k.in\",0,\"$GL1\",\"@O@\")" ".L effcls4.C+"; done; unset CV_PID7K; cd $WK
    else echo "FILL2 FAIL k7 no K0S PID table $PID7KEFF_H" >> $LOG; st=4; fi; fi
  has nss && fill nss $FO/nss/nss_$TAG.root "effcls4_nss(\"t.in\",\"$GL1\",\"@O@\")" ".L effcls4.C+"
  has nb && fill nb $FO/nb/nb_$TAG.root "nb12.C+(\"t.in\",\"$GL1\",\"@O@\")"
  has cvk && fill cvk $FO/cvk/cvk_$TAG.root "effcls4_cutv(\"k.in\",0,\"$GL1\",\"@O@\")" ".L in3fill.C+"
  has cvl && fill cvl $FO/cvl/cvl_$TAG.root "effcls4_cutv(\"l.in\",1,\"$GL1\",\"@O@\")" ".L in3fill.C+"
  has dx18 && fill dx18 $FO/dx18/dx18_$TAG.root "dedx18(\"l.in\",\"$GL1\",\"@O@\")" ".L in3fill.C+"
  has dxk && fill dxk $FO/dxk/dxk_$TAG.root "dedx19(\"k.in\",0,\"$GL1\",\"@O@\")" ".L in3fill.C+"
  has dxl && fill dxl $FO/dxl/dxl_$TAG.root "dedx19(\"l.in\",1,\"$GL1\",\"@O@\")" ".L in3fill.C+"
  has mpt && { paste -d' ' k.in l.in > kl.in; fill mpt $FO/mpt/mpt_$TAG.root "mbdx(\"kl.in\",\"$GL1\",\"@O@\")" ".L in3fill.C+"; }
else st=4; echo "FILLJOB: $nbad data-stage jobs without usable merged files or friends: no fill made" >> $LOG; fi
echo "FILLJOB END run $RUN lines $FIRST-$((FIRST + N - 1)) data-stage jobs ok $nok bad $nbad rc $st wall $(($(date +%s) - t0)) s" >> $LOG
lio_flush || st=1; exit $st
