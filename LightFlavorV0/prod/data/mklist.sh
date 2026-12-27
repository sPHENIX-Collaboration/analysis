#!/bin/bash
# Job list of the data stage for one run: segments present in DST_TRKR_TRACKS and (SEEDDST=1) DST_TRKR_SEED, NSEG per job.
#   bash prod/data/mklist.sh RUN [NSEG=10] [STEP=1: every STEP-th segment] [MAXJOBS=0: all]  >  my_data_RUN.txt
# Writes the segment lists to $SETDIR/condor/data/lists/ and prints one line "run list jobname" per job.
RUN=$1; NSEG=${2:-10}; STEP=${3:-1}; MAXJ=${4:-0}
[ -n "$RUN" ] || { echo "usage: mklist.sh RUN [NSEG=10] [STEP=1] [MAXJOBS=0]" >&2; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/env.sh"
R8=$(printf %08d $RUN); LD=$SETDIR/condor/data/lists; mkdir -p $LD; rm -f $LD/${RUN}_j*.txt
seg() { find $DSTTOP/$1/$RUN -name "*-$R8-*.root" 2> /dev/null | sed -n "s/.*-$R8-0*\([0-9][0-9]*\)\.root\$/\1/p" | sort -n; }
seg DST_TRKR_TRACKS > $LD/$RUN.tracks
if [ "$SEEDDST" = 1 ]; then seg DST_TRKR_SEED > $LD/$RUN.seeds; comm -12 <(sort $LD/$RUN.tracks) <(sort $LD/$RUN.seeds) | sort -n > $LD/$RUN.all; else cp $LD/$RUN.tracks $LD/$RUN.all; fi
awk -v s=$STEP '$1 % s == 0' $LD/$RUN.all | split -l $NSEG -d -a 5 - $LD/${RUN}_j
n=0; for f in $LD/${RUN}_j[0-9]*; do [ -e "$f" ] || break; [ $MAXJ -gt 0 ] && [ $n -ge $MAXJ ] && { rm -f $f; continue; }; mv $f $f.txt; echo "$RUN $f.txt d${RUN}_$(basename $f | sed 's/.*_j//')"; n=$((n + 1)); done
echo "mklist.sh: run $RUN: tracks $(wc -l < $LD/$RUN.tracks) segments, usable $(wc -l < $LD/$RUN.all), jobs $n ($NSEG segments each, every ${STEP}th segment)" >&2
