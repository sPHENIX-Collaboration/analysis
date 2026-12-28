#!/bin/bash
# HeavyFlavorCharm acceptance test: runs analysis stages of a result set into new directories (tag acc<MMDDhhmm>) and compares the result files with the
# reference checksums config/accept_<set>.md5 (lines "<md5> <stage> <file>": the outputs the analysis note was made with; date lines removed).
# usage: scripts/accept.sh [set, default note_p7] ["stages", default all]      e.g. scripts/accept.sh note_p7 "ksfree dpfree"
# log: $HFC_OUT/<set>/accept_<tag>.txt, last line "ACCEPT PASSED ..." or "ACCEPT FAILED ...". All stages: about 60 minutes on a login node.
export HFC_SET=${1:-note_p7}
STAGES=${2:-"dpyield dpsplit ksrate probes ksfree dpfree kscmp ksvars embks embdp embpy vpc tables"}
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
REF=$HFC_TOP/config/accept_$HFC_SET.md5
[ -s $REF ] || { echo "ACCEPT STOP: no reference checksums $REF"; exit 1; }
tag=acc$(date +%m%d%H%M); mkdir -p $HFC_OUT/$HFC_SET; L=$HFC_OUT/$HFC_SET/accept_$tag.txt
{
  echo "ACCEPT start $(date) host $(hostname -s) set $HFC_SET tag $tag stages $STAGES package $HFC_TOP"
  for s in $STAGES; do
    bash $HFC_TOP/scripts/$s.sh $tag
    echo "ACCEPT stage $s: $(grep -h ' DONE \| STOP' $HFC_OUT/$HFC_SET/${s}_$tag/$s.log 2> /dev/null | tail -1)"
  done
  n=0; ok=0
  while read sum stage file; do
    case " $STAGES " in *" $stage "*) ;; *) continue;; esac
    n=$((n + 1)); f=$HFC_OUT/$HFC_SET/${stage}_$tag/$file
    if [ -s $f ] && [ "$(md5sum $f | cut -d' ' -f1)" = "$sum" ]; then ok=$((ok + 1)); echo "ACCEPT $stage/$file identical"; else echo "ACCEPT $stage/$file DIFFERS or is missing"; fi
  done < <(grep -v '^#' $REF)
  if [ $n -gt 0 ] && [ $ok = $n ]; then echo "ACCEPT PASSED: $ok of $n result files identical to the reference $(date)"; else echo "ACCEPT FAILED: $ok of $n result files identical to the reference $(date)"; fi
} > $L 2>&1
tail -1 $L
