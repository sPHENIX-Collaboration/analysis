#!/bin/bash
# HeavyFlavorCharm step "data": presents the merged candidate files of a production with one file per run and channel
# ($DATA_SRC/KFP_<channel>_run<run>.root; X. Dong's charm591_v2) under the names the stages and the Condor steps expect
# (KFP_<channel>_run000<run>_p1.root, as in $DATA_DIR of the set note_p7). Links only: nothing is copied, $DATA_SRC is only listed.
# usage: HFC_SET=<set> DATA_TAG=<tag> scripts/data.sh <tag>     output: $HFC_OUT/$HFC_SET/data_<tag>/, log data.log with "DATA DONE" or "DATA STOP"
#   links/        the links; this directory is $DATA_DIR of the set
#   links_prescaled/  the links of the channels $DATA_PRESCALED of the set (channels the production keeps for a fraction of the events only,
#                 e.g. "Ks Lambda": one event in 10). They are kept out of $DATA_DIR so that no yield stage reads them by mistake.
#   runs.txt      the runs taken: the runs of $DATA_RUNS (empty = all) that have a merge marker run<run>.done
#   waiting.txt   the runs of $DATA_RUNS without a marker (not merged yet)
#   ks_runs.txt   the runs taken that have a segment sample (the runs of $DATA_KS_RUNS_SRC); this file is $KS_RATE_RUNS of the set
#   missing.txt   the DST segments the merges report as missing (missing_run<run>.txt), with the run in front
# Per-event tree: in such a production KFP_EventInfo is a sample of the events; the file with one entry per event is KFP_EventInfoLite (tree
# EventInfoLite). The link KFP_EventInfo_run000<run>_p1.root points to KFP_EventInfoLite: the stages read only the number of processed events
# of that file (xcount.C; it prints -1 in its column "EventInfo" because the tree has another name).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
[ -n "$1" ] || { echo "usage: scripts/data.sh <tag>"; exit 1; }
[ -n "$DATA_SRC" ] || { echo "DATA STOP: the set $HFC_SET has no DATA_SRC"; exit 1; }
A=$(hfc_newdir data "$1") || exit 1
cd $A; exec > data.log 2>&1
echo "DATA start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP source $DATA_SRC"
[ "$DATA_DIR" = "$A/links" ] || echo "DATA note: DATA_DIR of the set is $DATA_DIR, not $A/links (set DATA_TAG=$1 for the stages)"
mkdir links links_prescaled; : > runs.txt; : > waiting.txt; : > missing.txt; ok=1
timeout 120 ls $DATA_SRC > src.txt || { echo "DATA STOP: cannot list $DATA_SRC"; exit 1; }
want=$DATA_RUNS; [ -n "$want" ] || want=$(grep -o '^run[0-9]*\.done$' src.txt | sed 's/run//; s/.done//' | sort)
for r in $want; do
  grep -q "^run$r.done$" src.txt || { echo $r >> waiting.txt; continue; }
  for c in D0 Dplus Ds Dstar Ks Lambda Lc EventInfo; do
    s=KFP_${c}_run$r.root; [ $c = EventInfo ] && s=KFP_EventInfoLite_run$r.root
    grep -q "^$s$" src.txt || { echo "DATA run $r: no $s"; ok=0; continue; }
    ld=links; case " $DATA_PRESCALED " in *" $c "*) ld=links_prescaled;; esac
    ln -s $DATA_SRC/$s $ld/KFP_${c}_run000${r}_p1.root
  done
  echo $r >> runs.txt
  grep -q "^missing_run$r.txt$" src.txt && sed "s/^/$r /" $DATA_SRC/missing_run$r.txt >> missing.txt
done
: > ks_runs.txt; [ -s "$DATA_KS_RUNS_SRC" ] && sort $DATA_KS_RUNS_SRC | comm -12 - <(sort runs.txt) > ks_runs.txt
echo "DATA runs asked $(echo $want | wc -w) | merged and linked $(wc -l < runs.txt) | not merged yet $(wc -l < waiting.txt): $(tr '\n' ' ' < waiting.txt)"
echo "DATA links $(ls links | wc -l) | of prescaled channels ($DATA_PRESCALED) $(ls links_prescaled | wc -l) | broken $(for l in links/* links_prescaled/*; do [ -L $l ] && [ ! -e $l ] && echo $l; done | wc -l) | runs with a segment sample $(wc -l < ks_runs.txt) | missing DST segments $(wc -l < missing.txt) in $(awk '{print $1}' missing.txt | sort -u | wc -l) runs"
[ $ok = 1 ] && [ -s runs.txt ] && echo "DATA DONE $(date)" || echo "DATA STOP: no run or a file is missing $(date)"
