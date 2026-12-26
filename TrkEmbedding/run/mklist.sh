#!/bin/bash
# Chunk list for run/emb.job: lines "run segment chunk" for the chunks 0..NCHUNK-1 of every STEP-th data segment of a
#   run. bash run/mklist.sh RUN [STEP=10] [NCHUNK=5] [SYSTEM=pp] > run/lists/my_RUN.txt
# Segments are those of the data hits DST_COMBINED (COMBTAG, default ana581_2026p005_v001), 1000 events each: NCHUNK x
# NEV (events per chunk, default 200 in emb.job) must not exceed 1000. The number of segments and chunks is printed on
# stderr.
RUN=$1
STEP=${2:-10}
NCH=${3:-5}
SYS=${4:-pp}
case "$RUN$STEP$NCH" in '' | *[!0-9]*)
  echo "usage: mklist.sh RUN [STEP=10] [NCHUNK=5] [SYSTEM=pp]" >&2
  exit 2
  ;;
esac
[ -n "$1" ] && [ "$STEP" -gt 0 ] && [ "$NCH" -gt 0 ] || {
  echo "usage: mklist.sh RUN [STEP=10] [NCHUNK=5] [SYSTEM=pp]" >&2
  exit 2
}
LO=$((RUN / 100 * 100))
R8=$(printf %08d $RUN)
C=/sphenix/lustre01/sphnxpro/production/run3$SYS/physics/${COMBTAG:-ana581_2026p005_v001}/DST_COMBINED
# the segment files are in the run-range directory or, for some runs, in a per-run directory DST_COMBINED/<run>/
for D in $C/run_$(printf %08d $LO)_$(printf %08d $((LO + 100))) $C/$RUN; do
  ls $D 2>/dev/null | sed -n "s/.*-$R8-0*\([0-9][0-9]*\)\.root\$/\1/p" | sort -n >/tmp/mklist_$$.txt
  [ -s /tmp/mklist_$$.txt ] && break
done
n=$(wc -l </tmp/mklist_$$.txt)
[ $n -gt 0 ] || {
  echo "mklist.sh: no DST_COMBINED segments of run $RUN in $C (run-range or per-run directory)" >&2
  rm -f /tmp/mklist_$$.txt
  exit 1
}
awk -v r=$RUN -v s=$STEP -v n=$NCH '$1 % s == 0 {for (c = 0; c < n; c++) print r, $1, c}' /tmp/mklist_$$.txt
echo "mklist.sh: run $RUN: $n segments on disk, $(awk -v s=$STEP '$1 % s == 0' /tmp/mklist_$$.txt | wc -l) selected (every ${STEP}th), $NCH chunks each" >&2
rm -f /tmp/mklist_$$.txt
