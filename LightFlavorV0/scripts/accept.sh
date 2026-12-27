#!/bin/bash
# Acceptance test of a set that has reference outputs (REF_LOGS ... in its config): the package outputs must equal the reference.
# Compared: per tag the correction log and the XS lines; the cut-variation log; the toy vertex files and the toy summary;
# sysbud.json; the tables. Prints one ACCEPT line per item (differing lines) and ACCEPT TOTAL; exit 0 only if everything is 0.
# The reference file names carry the prefix REF_TAGPRE, which the package dropped: it is removed from the reference text before comparing.
# Output also in $SETDIR/logs/accept.txt. The figures (png) are not compared.
source "$(dirname "$0")/env.sh"; [ -n "$REF_LOGS" ] || { echo "ACCEPT: set $LFV0_SET has no reference"; exit 2; }
exec > >(tee $G/accept.txt) 2>&1
tot=0; nd() { [ -e "$1" ] && [ -e "$2" ] || { echo 99999; return; }; diff "$1" "$2" | grep -c '^[<>]'; }   # a missing file counts as different
item() { echo "ACCEPT $1: $2 differing lines (reference $3 lines)"; tot=$((tot + $2)); [ "$3" -gt 0 ] || { echo "ACCEPT $1: EMPTY reference"; tot=$((tot + 1)); }; }
nc() { grep -v Processing $1 | sed "s/$REF_TAGPRE//g;s#[^ ]*/xs0_#xs0_#g"; }
nx() { grep '^XS' $1 | sed 's#[^ ]*xs0si[^ ]*#X#g'; }
for t in $(awk '$1 !~ /^#/ && NF {print $1}' $LFV0_PKG/config/tags.cfg); do
  [ -s $G/cls4m_$t.txt ] || { echo "ACCEPT $t: no package output"; tot=$((tot + 1)); continue; }
  item "cls4m_$t" $(nd <(nc $REF_LOGS/cls4m_${REF_TAGPRE}$t.txt) <(nc $G/cls4m_$t.txt)) $(nc $REF_LOGS/cls4m_${REF_TAGPRE}$t.txt | wc -l)
  item "xs0_$t" $(nd <(nx $REF_LOGS/xs0_$t.txt) <(nx $G/xs0_$t.txt)) $(nx $REF_LOGS/xs0_$t.txt | wc -l)
done
item cutsys6 $(nd <(grep '^CUTS' $REF_LOGS/cutsys6_mUx.txt) <(grep '^CUTS' $G/cutsys6.txt 2> /dev/null)) $(grep -c '^CUTS' $REF_LOGS/cutsys6_mUx.txt)
item toy_vertex_files $(nd <(cd $REF_LOGS/vtxtoy && md5sum vtx_t*.txt) <(cd $G/vtxtoy 2> /dev/null && md5sum vtx_t*.txt)) $(ls $REF_LOGS/vtxtoy/vtx_t*.txt | wc -l)
item vtxtoy_summary $(nd $REF_LOGS/vtxtoy.txt $G/vtxtoy.txt) $(wc -l < $REF_LOGS/vtxtoy.txt)
item sysbud.json $(nd $REF_SYS $SETDIR/sys/sysbud.json) $(wc -l < $REF_SYS)
for f in numbers_s7.tex tab_s7_int.tex tab_s7_bins.tex tab_s7_rat.tex tab_s7_eff.tex numbers_cls7.tex tab_cls7.tex tab_starcls7.tex tab_sys7_int.tex tab_sys7_comp.tex; do
  [ -e $SETDIR/analysis_note/tables/$f ] || { echo "ACCEPT tables/$f: no package output"; tot=$((tot + 1)); continue; }
  item "tables/$f" $(nd <(sed "s/$REF_TAGPRE//g" $REF_TABLES/$f) $SETDIR/analysis_note/tables/$f) $(wc -l < $REF_TABLES/$f); done   # file names quoted in captions: prefix removed
echo "ACCEPT TOTAL $tot ($LFV0_SET, $(date '+%F %T'))"; [ $tot -eq 0 ]
