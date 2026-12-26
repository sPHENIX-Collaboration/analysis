#!/bin/bash
# [emb-deadcdb] make the CDB-based TPC dead-pad lists used with TPCDEAD=cdb in the embedding config:
#   prep/cdbdead.sh [CDB tag (default tpc_dead_channel_test)] [runs (default: all runs with an own mask or a
#     drift-velocity entry)]
# -> masks/cdb/tpcdead_<run>_<tag>.txt (+ index_<tag>.txt: run, pads, payload format, payload path). Rerun to refresh
#   after a CDB update.
E=${EMBTOP:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/..}
E=$(cd "$E" && pwd) || exit 2
TAG=${1:-tpc_dead_channel_test}
shift
RUNS="$*"
SHF_TOP=$E
. $E/util/shared.sh
[ -n "$RUNS" ] || RUNS=$({
  ls $E/masks $SHAREDIR/masks 2>/dev/null | grep -o "^tpcdead_[0-9]*\.txt" | grep -o "[0-9]*"
  awk '$1 !~ /#/ {print $1}' $E/tables/vdrift_*.txt $SHAREDIR/tables/vdrift_*.txt 2>/dev/null
} | sort -un | tr '\n' ' ')
O=$E/masks/cdb
mkdir -p $O
rm -f $O/index_$TAG.txt
source /opt/sphenix/core/bin/sphenix_setup.sh -n ${REL:-ana.591} >/dev/null 2>&1
cd $O && root -l -b -q "$E/prep/cdbdead.C(\"$RUNS\",\"$TAG\",\"$O\")" 2>&1 | grep "^CDBDEAD\|rror"
