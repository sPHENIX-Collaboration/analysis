#!/bin/bash
# Submit corral over a chunked production as a SLURM job array (one task per job list).
#   Usage: ./run_m_array.bash <set> [array-range]
#     <set>          dataset = list folder under lists/, made by lists/make_lists.bash (e.g. ana532)
#     [array-range]  optional, e.g. 0-3 or 7 (default: all lists, 0..nlists-1)
#   CORRAL_VARIANT=<name> CORRAL_RS=<runstring> ./run_m_array.bash <set> ...   a VARIANT of the set (README_SplitTracks573, Final state):
#     the same lists, run with -s <runstring>, outputs under <set>_<name>/ (lists/<set>_<name> is made as a symlink to
#     lists/<set>, so Finalize runs unchanged with -d <set>_<name>). e.g. CORRAL_VARIANT=raw CORRAL_RS=noLS_noulstest_... ./run_m_array.bash ana573_795xx
#     (not VAR/RS: the login profile already sets RS=/rs/rs_grp_rhi). CORRAL_RS alone: <name> = the run string, so
#     CORRAL_RS=TightDCA ./run_m_array.bash ana573  ->  ana573_TightDCA (names: the short main tokens Raw, TightDCA, AllSeg)
# Snapshots the current corral to log/<out>/chunks/corral.snapshot so every task runs the same binary.
# Outputs (<out> = <set>, or <set>_<CORRAL_VARIANT>): root/<out>/chunks/corral_NN.root, pdf/<out>/chunks/corral_NN.pdf,
#   log/<out>/chunks/corral_NN.log
# project directory = $CORRAL_DIR if set, else the directory this script lives in (passed on to the tasks)
PROJDIR=${CORRAL_DIR:-$(cd "$(dirname "$(readlink -f "$0")")" && pwd)}
export CORRAL_DIR=$PROJDIR
SET=$1
if [ -z "$SET" ] || [ ! -f $PROJDIR/lists/$SET/manifest.txt ]; then
	echo "usage: $0 <set> [array-range]   (no lists/$SET/manifest.txt -- run lists/make_lists.bash first)"; exit 1
fi
OUT=$SET
VAR=$CORRAL_VARIANT
CRS=$CORRAL_RS
#---- no CORRAL_VARIANT: the run string is the name (CORRAL_RS=TightDCA -> <set>_TightDCA); use the short main tokens
#---- (Raw, TightDCA, AllSeg, ...), not their expansions, so names say what the set is (user 2026-10-14)
[ -n "$CRS" ] && [ -z "$VAR" ] && VAR=$CRS
#---- CORRAL_VARIANT=none: plain <set> name with a run string (2026-12-11: O+O default = CORRAL_RS=multivtx, named ana585oo_<run>)
[ "$VAR" = "none" ] && VAR=""
if [ -n "$VAR" ]; then
	[ -z "$CRS" ] && echo "variant $VAR: the code defaults (no run string), e.g. a new code version next to the old outputs"
	OUT=${SET}_$VAR
	[ -e $PROJDIR/lists/$OUT ] || ln -s $SET $PROJDIR/lists/$OUT
fi
#---- good-file lists (lists/make_good_lists.bash, user 2026-11-10): lists/<set> = files with at least one good segment, for
#---- every vetoed pass; lists/<set>_Raw (a real folder then, not a link) = every file, for the pass that makes bad_segments.txt.
#---- A variant with its own real list folder runs on it; a Raw/AllSeg pass must not run on good-file lists.
LSET=$SET
[ "$OUT" != "$SET" ] && [ -d $PROJDIR/lists/$OUT ] && [ ! -L $PROJDIR/lists/$OUT ] && LSET=$OUT
if [[ "$CRS" =~ Raw|AllSeg|raw|allseg ]] && grep -q '^badsegs' $PROJDIR/lists/$LSET/manifest.txt; then
	echo "run string '$CRS' needs every file, but lists/$LSET are good-file lists (no lists/${SET}_Raw folder) -- nothing submitted"; exit 1
fi
NL=$(awk '$1=="nlists"{print $2}' $PROJDIR/lists/$LSET/manifest.txt)
RANGE=${2:-0-$((NL-1))}
mkdir -p $PROJDIR/root/$OUT/chunks $PROJDIR/pdf/$OUT/chunks $PROJDIR/log/$OUT/chunks
cp -v $PROJDIR/corral $PROJDIR/log/$OUT/chunks/corral.snapshot
echo "set $SET -> $OUT: $NL lists (lists/$LSET$(grep -q '^badsegs' $PROJDIR/lists/$LSET/manifest.txt && echo ', good files')), run string '${CRS}', submitting array $RANGE"
#---- keep off the hax* and rpr* nodes (user, 2026-09-28: hax18 stalled reading /rs); EXCLUDE="..." replaces the
#---- list (sbatch --exclude syntax), EXCLUDE= (empty) allows every node
EXCLUDE=${EXCLUDE-hax[1-18],rpr[1-24]}
#---- DEPEND="afterany:<jobid>" (sbatch --dependency syntax): start only after other arrays, so passes over many runs
#---- do not all read /rs at once (user 2026-10-26)
#---- BEGIN="now+90minutes" (sbatch --begin syntax): staggered start of waves of runs, same reason (user 2026-10-29)
sbatch --partition=prip --time=2-23:59:59 ${EXCLUDE:+--exclude=$EXCLUDE} ${DEPEND:+--dependency=$DEPEND} ${BEGIN:+--begin=$BEGIN} \
	--array=$RANGE \
	--job-name=crm_$OUT \
	--output=$PROJDIR/log/$OUT/chunks/corral_%2a.log \
	--error=$PROJDIR/log/$OUT/chunks/corral_%2a.log \
	--mem=12G \
	--export=ALL \
	$PROJDIR/run_m_array.slurm $LSET $OUT $CRS
