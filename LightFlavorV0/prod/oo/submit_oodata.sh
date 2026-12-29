#!/bin/bash
# Submit the O+O data stage to Condor: prod/oo/submit_oodata.sh LIST [KEY=VALUE ...]
#   LIST "run seglist jobname" from prod/oo/mklist_oodata.sh; extra KEY=VALUE go to the job file (NEV=, MEM=, DISK=)
# Same records as prod/oo/submit_ooseed.sh: Condor logs in $SETDIR/condor/oodata/, the submission in logs/provenance.txt
# and logs/submit.txt. LFV0_DRYRUN=1 prints the command only.
LST=$1; shift
source "$(dirname "${BASH_SOURCE[0]}")/../../scripts/env.sh"
[ -s "$LST" ] || { echo "usage: submit_oodata.sh LIST [KEY=VALUE ...]"; exit 2; }
[ -n "$CALOTOP" ] || { echo "submit_oodata.sh: set $LFV0_SET has no CALOTOP (not an O+O set)"; exit 2; }
[ -s $NSSINST/lib/libNSiSeedTable.so ] || { echo "no NSiSeedTable library in $NSSINST: run scripts/build_nss.sh"; exit 2; }
X=$LFV0_PKG/prod/oo/job_oodata.sh; [ -x "$X" ] || { echo "submit_oodata.sh: $X is not executable"; exit 2; }
LST=$(readlink -f $LST); C=$SETDIR/condor/oodata; mkdir -p $C /tmp/log_$USER
CMD="condor_submit PKG=$LFV0_PKG SET=$LFV0_SET LOGDIR=$C LST=$LST $* $LFV0_PKG/prod/oo/oodata.job"
[ -n "$LFV0_DRYRUN" ] && { echo "DRYRUN ($(wc -l < $LST) jobs): $CMD"; exit 0; }
out=$($CMD 2>&1); rc=$?; cl=$(echo "$out" | grep -o "cluster [0-9]*" | awk '{print $2}')
echo "SUBMIT $(date '+%F %T') stage oodata $* jobs $(wc -l < $LST) list $LST cluster ${cl:-none} rc $rc" | tee -a $G/submit.txt
[ -n "$cl" ] || { echo "$out"; exit 1; }
lfv0_prov "submit-oodata" "cluster $cl jobs $(wc -l < $LST) $*"
