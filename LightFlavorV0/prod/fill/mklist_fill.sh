#!/bin/bash
# Queue list of the fill stage: lines "first n" over the data-stage job list (n lines per Condor job), never across a run boundary.
#   bash prod/fill/mklist_fill.sh JOBS [N=20] [MAXPERRUN=0: all; 1 = only the first Condor job of every run (pilot)]  >  fill_q.txt
JL=$1; N=${2:-20}; MP=${3:-0}
[ -s "$JL" ] || { echo "usage: mklist_fill.sh JOBS [N=20] [MAXPERRUN=0]" >&2; exit 2; }
awk -v n=$N -v mp=$MP 'function emit() { k++; if (mp == 0 || k <= mp) print first, cnt }
  { if ($1 != run) { if (cnt) emit(); run = $1; first = NR; cnt = 0; k = 0 } else if (cnt == n) { emit(); first = NR; cnt = 0 } cnt++ }
  END { if (cnt) emit() }' $JL
