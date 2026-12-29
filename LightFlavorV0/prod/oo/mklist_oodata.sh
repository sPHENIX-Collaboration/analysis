#!/bin/bash
# Job list of the O+O data stage for one run, from the segment lists of the seed-class stage (prod/oo/mklist_ooseed.sh must
# have been run for the run: $SETDIR/condor/ooseed/lists/<run>.{use,sel}).
#   bash prod/oo/mklist_oodata.sh RUN [FROM=sel] [NTARGET=0] [NSEG=5] [TAG]  >  oodata_RUN.txt
#   FROM = sel: the segments of the seed-class stage (their seed tables exist in $SETDIR/seedcls: the data stage can be
#               compared with them);  use: every usable segment of the run (tracks + seeds + calorimeter segment present)
#   NTARGET > 0: about NTARGET of those segments, spread evenly over the run (every k-th, k = ceil(n / NTARGET)); 0 = all
#   TAG: name of a separate sample (pilot): its segment lists go to lists_<TAG>/ and its job names (= job-log names) carry
#        the tag, so a later list for the same run does not replace them
# Writes the segment lists to $SETDIR/condor/oodata/lists[_TAG]/ and prints one line "run list jobname" per job.
RUN=$1; FROM=${2:-sel}; NTAR=${3:-0}; NSEG=${4:-5}; TAG=$5
[ -n "$RUN" ] && { [ "$FROM" = sel ] || [ "$FROM" = use ]; } || { echo "usage: mklist_oodata.sh RUN [FROM=sel|use] [NTARGET=0] [NSEG=5] [TAG]" >&2; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/env.sh"
SRC=$SETDIR/condor/ooseed/lists/$RUN.$FROM; [ -s $SRC ] || { echo "mklist_oodata.sh: no $SRC (run prod/oo/mklist_ooseed.sh $RUN first)" >&2; exit 2; }
LD=$SETDIR/condor/oodata/lists${TAG:+_$TAG}; mkdir -p $LD; rm -f $LD/${RUN}_j*
n=$(wc -l < $SRC); st=1; [ $NTAR -gt 0 ] && st=$(((n + NTAR - 1) / NTAR)); [ $st -lt 1 ] && st=1
awk -v s=$st '(NR - 1) % s == 0' $SRC > $LD/$RUN.sel; split -l $NSEG -d -a 5 $LD/$RUN.sel $LD/${RUN}_j
nj=0; for f in $LD/${RUN}_j[0-9]*; do [ -e "$f" ] || break; mv $f $f.txt; echo "$RUN $f.txt o${TAG:+${TAG}_}${RUN}_$(basename $f | sed 's/.*_j//')"; nj=$((nj + 1)); done
echo "mklist_oodata.sh: run $RUN: source $FROM $n segments, selected $(wc -l < $LD/$RUN.sel) (every ${st}th), jobs $nj ($NSEG segments each)" >&2
