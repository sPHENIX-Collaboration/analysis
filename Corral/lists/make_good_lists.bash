#!/bin/bash
# Good-file lists for the vetoed passes (user 2026-11-10): run once per set AFTER the Raw pass made bad_segments.txt and
# BEFORE the physics passes (default, TightDCA, ZB, ...).
#   Usage: lists/make_good_lists.bash <set> [<set> ...]          e.g. lists/make_good_lists.bash ana581_79510 ana581_79511
#   1. lists/<set>_Raw becomes a real folder holding the full lists (every file), so Raw/AllSeg passes and the Raw Finalize
#      keep working on exactly what the Raw pass ran.
#   2. lists/<set> is remade from lists/<set>/segment_entries.txt with lists/<prod>/bad_segments.txt (prod = ana581 for
#      ana581_79510): files whose segments are ALL bad are left out, partly bad files stay (corral segveto skips the bad
#      segments), chunks are balanced on good events. Every variant link lists/<set>_<variant> -> <set> then gets them.
#   3. A run in lists/<prod>/tpc_steps.txt ("run segment": a part of the TPC stays off from there on) gives two sets: lists/<set> = files before
#      the step, lists/<set>b = files after it; the file that contains the step goes to neither (2026-12-30).
#   Good-file lists made before are remade from the full lists in lists/<set>_Raw (a new bad_segments.txt).
#   Refuses a set that already has vetoed-pass chunk outputs (they were made with the full lists).
set -e
HERE=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
PROJ=$(dirname $HERE)
[ $# -ge 1 ] || { echo "usage: $0 <set> [<set> ...]"; exit 1; }
for SET in "$@"; do
	L=$HERE/$SET; R=$HERE/${SET}_Raw
	PROD=$(echo $SET | sed -E 's/^(ana[0-9]+(pp|oo|auau)?(_tpconly)?).*/\1/'); BAD=$HERE/$PROD/bad_segments.txt
	[ -f $L/manifest.txt ] || { echo "$SET: no lists/$SET/manifest.txt -- skipped"; continue; }
	[ -s $BAD ] || { echo "$SET: no $BAD -- skipped"; continue; }
	if grep -q '^badsegs' $L/manifest.txt && { [ -L $R ] || [ ! -d $R ]; }; then echo "$SET: good-file lists but no full lists in lists/${SET}_Raw -- skipped"; continue; fi
	used=$(for d in $PROJ/root/${SET} $PROJ/root/${SET}_* $PROJ/root/${SET}b $PROJ/root/${SET}b_*; do [ -d $d/chunks ] || continue
		[[ $(basename $d) =~ _Raw|_AllSeg ]] && continue; ls $d/chunks/corral_*.root >/dev/null 2>&1 && basename $d; done | tr '\n' ' ')
	[ -z "$used" ] || { echo "$SET: vetoed-pass outputs made with the full lists exist ($used) -- skipped"; continue; }
	[ -L $R ] && rm $R
	if [ ! -d $R ]; then mkdir $R; cp -p $L/list_*.txt $L/lists_summary.txt $L/manifest.txt $L/segment_entries.txt $R/; fi
	rm -f $L/list_*.txt $L/lists_summary.txt $L/manifest.txt
	CDIR=$(awk '$1=="collect_dir"{print $2}' $R/manifest.txt); NEVT=$(awk '$1=="target"{print $2}' $R/manifest.txt)
	cp -p $R/segment_entries.txt $L/segment_entries.txt
	RUN=$(echo $SET | sed -E 's/.*_([0-9]+)$/\1/'); STEP=$(awk -v r=$RUN '$1==r{print $2}' $HERE/$PROD/tpc_steps.txt 2>/dev/null || true)
	if [ -n "$STEP" ]; then
		mkdir -p $HERE/${SET}b; rm -f $HERE/${SET}b/list_*.txt
		#---- file name = Collect_<tag>_<run>_<first>-<last>.root
		awk -v s=$STEP '{n=$NF; sub(/.*_/,"",n); sub(/\.root$/,"",n); split(n,q,"-"); l=(q[2]=="")?q[1]:q[2]; if (l+0<s) print}' $R/segment_entries.txt > $L/segment_entries.txt
		awk -v s=$STEP '{n=$NF; sub(/.*_/,"",n); sub(/\.root$/,"",n); split(n,q,"-"); if (q[1]+0>=s) print}' $R/segment_entries.txt > $HERE/${SET}b/segment_entries.txt
		python3 $HERE/make_lists.py $HERE/${SET}b $NEVT $CDIR $BAD | tail -1
		echo "$SET: TPC step at segment $STEP: second part in lists/${SET}b ($(awk '$1=="nlists"{print $2}' $HERE/${SET}b/manifest.txt) lists)"
	fi
	python3 $HERE/make_lists.py $L $NEVT $CDIR $BAD | tail -2
	echo "$SET: full lists in lists/${SET}_Raw ($(awk '$1=="nlists"{print $2}' $R/manifest.txt)), good-file lists in lists/$SET ($(awk '$1=="nlists"{print $2}' $L/manifest.txt))"
done
