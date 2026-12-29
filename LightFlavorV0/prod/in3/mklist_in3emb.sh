#!/bin/bash
# Queue list of the embedding fills (prod/in3emb.job): lines "first n" over a chunk list (n chunk directories per Condor job).
#   bash prod/in3/mklist_in3emb.sh CHUNKS [N=50] [MAXJOBS=0: all]  >  in3emb_q.txt
CL=$1; N=${2:-50}; MJ=${3:-0}
[ -s "$CL" ] || { echo "usage: mklist_in3emb.sh CHUNKS [N=50] [MAXJOBS=0]" >&2; exit 2; }
awk -v n=$N -v mj=$MJ 'END { for (f = 1; f <= NR; f += n) { k++; if (mj == 0 || k <= mj) print f, (f + n - 1 <= NR ? n : NR - f + 1) } }' $CL
