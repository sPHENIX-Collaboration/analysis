#!/bin/bash
# Topological-cut variation systematics (cutsys6.C) from the N-1 fills of data and embedding -> $SETDIR/logs/cutsys6.txt
source "$(dirname "$0")/env.sh"; lfv0_root; lfv0_need $CV_K $CV_L $CV_EMBDIR || exit 1
W=$(lfv0_work cutsys) || exit 1; cd $W; lfv0_prov cutsys
$RS root -l -b -q "cutsys6.C+(\"$CV_K\",\"$CV_L\",\"$CV_EMBDIR\",\"$CV_PER\")" > $G/cutsys6.txt 2> $G/cutsys6.err; rc=$?
echo "CUTSYS rc $rc CUTSYS lines $(grep -c '^CUTSYS' $G/cutsys6.txt) CUTSUM lines $(grep -c '^CUTSUM' $G/cutsys6.txt)"; chmod go-rwx $G/cutsys6.*; exit $rc
