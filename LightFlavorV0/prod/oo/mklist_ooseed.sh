#!/bin/bash
# Job list of the O+O seed-class stage for one run: about NTARGET track segments spread evenly over the run (every k-th usable
# segment, k = ceil(usable / NTARGET)), NSEG per job. Usable = present in DST_TRKR_TRACKS and DST_TRKR_SEED, with the
# DST_CALOFITTING segment (track segment / CALOPER) present.
#   bash prod/oo/mklist_ooseed.sh RUN [NTARGET=200] [NSEG=20]  >  ooseed_RUN.txt
# Writes the segment lists to $SETDIR/condor/ooseed/lists/ and prints one line "run list jobname" per job.
RUN=$1; NTAR=${2:-200}; NSEG=${3:-20}
[ -n "$RUN" ] || { echo "usage: mklist_ooseed.sh RUN [NTARGET=200] [NSEG=20]" >&2; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/env.sh"
[ -n "$CALOTOP" ] && [ -n "$CALOPER" ] || { echo "mklist_ooseed.sh: set $LFV0_SET has no CALOTOP / CALOPER (not an O+O set)" >&2; exit 2; }
R8=$(printf %08d $RUN); LD=$SETDIR/condor/ooseed/lists; mkdir -p $LD; rm -f $LD/${RUN}_j*
CD=$CALOTOP/run_$(printf %08d $((RUN / 100 * 100)))_$(printf %08d $((RUN / 100 * 100 + 100)))
seg() { find $1 -name "*-$R8-*.root" 2> /dev/null | sed -n "s/.*-$R8-0*\([0-9][0-9]*\)\.root\$/\1/p" | sort -n; }
seg $DSTTOP/DST_TRKR_TRACKS/$RUN > $LD/$RUN.tracks; seg $DSTTOP/DST_TRKR_SEED/$RUN > $LD/$RUN.seeds; seg $CD > $LD/$RUN.calo
comm -12 <(sort $LD/$RUN.tracks) <(sort $LD/$RUN.seeds) | sort -n > $LD/$RUN.all
awk -v p=$CALOPER 'NR == FNR { c[$1] = 1; next } (int($1 / p) in c)' $LD/$RUN.calo $LD/$RUN.all > $LD/$RUN.use
nu=$(wc -l < $LD/$RUN.use); st=$(((nu + NTAR - 1) / NTAR)); [ $st -lt 1 ] && st=1
awk -v s=$st '(NR - 1) % s == 0' $LD/$RUN.use > $LD/$RUN.sel; split -l $NSEG -d -a 5 $LD/$RUN.sel $LD/${RUN}_j
n=0; for f in $LD/${RUN}_j[0-9]*; do [ -e "$f" ] || break; mv $f $f.txt; echo "$RUN $f.txt s${RUN}_$(basename $f | sed 's/.*_j//')"; n=$((n + 1)); done
echo "mklist_ooseed.sh: run $RUN: tracks $(wc -l < $LD/$RUN.tracks) segments, with seeds $(wc -l < $LD/$RUN.all), with calo $nu (calo segments $(wc -l < $LD/$RUN.calo)), selected $(wc -l < $LD/$RUN.sel) (every ${st}th), jobs $n ($NSEG segments each)" >&2
