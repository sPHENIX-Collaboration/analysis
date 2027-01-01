#!/bin/bash
# Correction stage: corrected spectra and ratios per nSiSeeds class (effcls4_plot) and cross sections / STAR comparison (xsec0)
# for the tags of config/tags.cfg.   usage: correct.sh [tag ...]   (default: all tags)
# Outputs: $SETDIR/figures/xs0_<tag>/ (plots, cls4m_<tag>_{yields,ratios}.root), $SETDIR/logs/{cls4m,xs0}_<tag>.{txt,err}
source "$(dirname "$0")/env.sh"; lfv0_root; LOG=$G/correct_run.txt
lfv0_need $FK $NSS $FD $FWIN $EFFDIR/${EFFPRE}0.root $EFFDIR/${EFFPRE}x.root "$PID7EFF_H" || exit 1; [ -n "$NB12" ] || { echo "LFV0: NB12 not set"; exit 1; }
W=$(lfv0_work correct) || exit 1; cd $W; lfv0_prov correct "tags ${*:-all}"
md5sum $FK $FK_S7 $FK_N25 $FK_N35 $FL_S7 $FL_N25 $FL_N35 $FL_S6 $NSS $FD $FWIN $VTX $VTX_VAR $EFFDIR/${EFFPRE}0.root $EFFDIR/${EFFPRE}x.root $PID7EFF_H 2>&1 | sort -u -k2 > $G/inputs_md5.txt
st=0
while read tag fl vtx chg; do
  [ -z "$tag" ] || [ "${tag:0:1}" = "#" ] && continue
  [ $# -gt 0 ] && { case " $* " in *" $tag "*) ;; *) continue;; esac; }
  eval "FL=\$FL_$fl; V=\$$vtx"; lfv0_need "$FL" "$V" || { st=1; continue; }
  eval "FKT=\${FK_$fl:-\$FK}"; lfv0_need "$FKT" || { st=1; continue; }   # [k7def] K0S fill of the tag: FK_<fill> of the set cfg, else FK
  E="$ENV_BASE EFFCLS4_FWIN=$FWIN"
  for c in $chg; do case $c in -) ;; -*) E=$(echo " $E " | sed "s/ ${c#-}=[^ ]* / /");; *) E="$E $c";; esac; done
  od=$SETDIR/figures/xs0_$tag; mkdir -p $od
  env $E $RS root -l -b -q -e ".L effcls4.C+" -e "effcls4_plot(\"$FKT\",\"$FL\",\"\",\"$EFFDIR\",\"$EFFPRE\",\"$V\",\"$FD\",\"$tag\",\"$od\",\"$NSS\")" < /dev/null > $G/cls4m_$tag.txt 2> $G/cls4m_$tag.err; r1=$?
  XSEC0_SINEL=$SINEL $RS root -l -b -q "xsec0.C+(\"$od/cls4m_${tag}_yields.root\",$NB12,$SMBD,\"$od/xs0si\")" < /dev/null > $G/xs0_$tag.txt 2> $G/xs0_$tag.err; r2=$?
  n=$(grep -c '^XS' $G/xs0_$tag.txt); echo "CORRECT $tag rc $r1 $r2 XS lines $n fk:$(basename $FKT) env:$(echo $E | sed 's/EFFCLS4_//g;s#FWIN=[^ ]*##')" | tee -a $LOG
  [ $r1 -eq 0 ] && [ $r2 -eq 0 ] && [ "$n" = 17 ] || st=1
done < $LFV0_PKG/config/tags.cfg
chmod -R go-rwx $SETDIR/figures $G; exit $st
