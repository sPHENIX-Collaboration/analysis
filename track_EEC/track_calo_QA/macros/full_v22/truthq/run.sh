#!/bin/bash
# args: sample Sample first nseg lo hi
source /opt/sphenix/core/bin/sphenix_setup.sh -n new > /dev/null
W=/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/macros/full_v22/truthq
cd $W
root -b -q -l "truthq.C(\"$1\",\"$2\",$3,$4,$5,$6,\"$W/out/$1_$3.txt\")"
