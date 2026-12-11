#!/bin/bash
# Keep about MAXRUN corral chunks running at once, shared among several SLURM job arrays (e.g. one array per run,
# submitted with run_m_array.bash). Every 10 min it sets each array that still has pending tasks to
# a share of the free slots (MAXRUN minus the tasks still running in arrays with nothing pending), split as evenly
# as possible with the remainder handed out one by one, so the full MAXRUN is used. Each array gets at least 2, or at least 1 when 2 per array
# would exceed the current cap (many arrays: e.g. 36 x 2 = 72 > ramp 30). Submit the arrays at %1 (array range "0-N%1")
# so they don't all start before the first pass.
# It ramps up: the cap starts at RAMP (default 30) and grows by RAMP every 10 min up to MAXRUN, so chunks don't all
# start (and copy from /rs) at the same moment. It exits when all the arrays are done.
#   Usage: ./run_throttle.bash <maxrun> <array jobid> [<array jobid> ...]
#   e.g.   ./run_throttle.bash 100 40977609 40977610 40977611
# It submits itself as a small SLURM job (1 CPU, 100 MB), so it keeps working after you log out.
# Log: log/throttle/throttle_<first jobid>.log
# Why: corral reads its inputs from the shared filesystem (/rs) once per chunk (run_m_array.slurm copies them to
# the node first). Only chunks starting together load /rs: on 2026-11-09 a copy (~12 GB) took ~20 s when starts
# were spread out, ~8 min when ~59 started at the same moment. Chunks run ~50 min, so 100 at once is fine.
PROJDIR=${CORRAL_DIR:-$(cd "$(dirname "$(readlink -f "$0")")" && pwd)}
MAXRUN=$1; shift
IDS="$*"
if [ -z "$MAXRUN" ] || [ -z "$IDS" ] || ! [[ "$MAXRUN" =~ ^[0-9]+$ ]]; then
	echo "usage: $0 <maxrun> <array jobid> [<array jobid> ...]"; exit 1
fi
#---- not inside SLURM yet: submit this script as its own job and return
if [ -z "$THROTTLE_INJOB" ]; then
	mkdir -p $PROJDIR/log/throttle
	FIRST=$(echo $IDS | awk '{print $1}')
	EXCLUDE=${EXCLUDE-hax[1-18],rpr[1-24]}
	THROTTLE_INJOB=1 sbatch --partition=prip --time=6-23:59:59 --mem=100M --cpus-per-task=1 \
		${EXCLUDE:+--exclude=$EXCLUDE} --job-name=throttle_$FIRST --export=ALL \
		--output=$PROJDIR/log/throttle/throttle_$FIRST.log $(readlink -f "$0") $MAXRUN $IDS
	exit
fi
CSV=$(echo $IDS | tr ' ' ',')
RAMP=${RAMP:-30}; CAP=0
echo "$(date) throttle: at most ~$MAXRUN running (ramp +$RAMP per 10 min), arrays $IDS"
while true; do
	[ -z "$(squeue -h -j $CSV 2>/dev/null)" ] && { echo "$(date +%H:%M) all arrays done"; exit 0; }
	ACT=""; for j in $IDS; do [ -n "$(squeue -h -j $j -t PD 2>/dev/null)" ] && ACT="$ACT $j"; done
	NRUN=$(squeue -h -j $CSV -t R 2>/dev/null | wc -l)
	n=$(echo $ACT | wc -w)
	CAP=$(( CAP + RAMP )); [ $CAP -gt $MAXRUN ] && CAP=$MAXRUN
	if [ $n -gt 0 ]; then
		DONE=0; for j in $IDS; do [[ " $ACT " == *" $j "* ]] || DONE=$(( DONE + $(squeue -h -j $j -t R 2>/dev/null | wc -l) )); done
		FREE=$(( CAP - DONE )); B=$(( FREE / n )); R=$(( FREE % n )); TL=""
		MIN=2; [ $(( 2 * n )) -gt $CAP ] && MIN=1		# floor 1 with many arrays (2026-11-10)
		for j in $ACT; do
			T=$B; [ $R -gt 0 ] && { T=$(( T + 1 )); R=$(( R - 1 )); }; [ $T -lt $MIN ] && T=$MIN
			scontrol update JobId=$j ArrayTaskThrottle=$T > /dev/null 2>&1; TL="$TL $T"
		done
		echo "$(date +%H:%M) running=$NRUN cap=$CAP arrays-with-pending=$n throttles=$TL"
	else
		echo "$(date +%H:%M) running=$NRUN, nothing pending"
	fi
	sleep 600
done
