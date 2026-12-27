#!/bin/bash
# Analysis stages in order, stopping at the first failure: correct -> cutsys -> toys -> budget -> tables -> plots (-> accept).
# usage: [LFV0_SET=<set>] run_analysis.sh        (login node, about 25 min; run detached: setsid nohup ... &)
S=$(cd "$(dirname "$0")" && pwd); source $S/env.sh; L=$G/run_analysis.txt; echo "RUN start $(date) set $LFV0_SET" > $L
for st in correct cutsys toys budget tables; do bash $S/$st.sh >> $L 2>&1; rc=$?; echo "RUN $st rc $rc $(date +%H:%M:%S)" >> $L; [ $rc -eq 0 ] || { echo "RUN STOP at $st" >> $L; exit 1; }; done
bash $S/plots.sh >> $L 2>&1; echo "RUN plots rc $? $(date +%H:%M:%S)" >> $L
[ -z "$REF_LOGS" ] || { bash $S/accept.sh >> $L 2>&1; echo "RUN accept rc $?" >> $L; }
echo "RUN END $(date)" >> $L
