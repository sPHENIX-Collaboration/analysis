#!/bin/bash
# Submit one production stage to Condor: prod_submit.sh data|emb|x0|pyev|merge|fill|in3emb LIST [KEY=VALUE ...]
#   data: LIST from prod/data/mklist.sh            emb: LIST "run segment chunk" + SAMPLE=<prod/emb/<sample>.cfg>
#   x0:   LIST "segment card mask run"             extra KEY=VALUE go to the job file (NEV=, MEM=, DISK=)
#   pyev: LIST "first n" (lines of the chunk list done by one job) + CHUNKS=<list "output-file sid chunk-directory"> TAG=<name>
#   merge, fill: LIST "first n" (lines of the data-stage job list done by one job) + JOBS=<data-stage job list, e.g. condor/prod/data.txt>
#   fill: WHAT=in3 = fills behind the cut-variation systematics, PID-cut efficiency and signal-window fractions (prod/fill/job_fill.sh)
#   in3emb: LIST "first n" (lines of the chunk list done by one job) + CHUNKS=<list, one embedding chunk directory per line>
# Condor logs: $SETDIR/condor/<stage>/ ; the submission is recorded in logs/provenance.txt and logs/submit.txt.
# LFV0_DRYRUN=1 prints the condor_submit command without submitting (and without making the TrkEmbedding snapshot of the emb stage).
ST=$1; LST=$2; shift 2
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
[ -s "$LFV0_PKG/prod/$ST.job" ] && [ -s "$LST" ] || { echo "usage: prod_submit.sh data|emb|x0|pyev|merge|fill|in3emb LIST [KEY=VALUE ...]"; exit 2; }
LST=$(readlink -f $LST); C=$SETDIR/condor/$ST; mkdir -p $C /tmp/log_$USER
[ $ST = emb ] && { case " $* " in *" SAMPLE="*) ;; *) echo "prod_submit.sh emb: SAMPLE=<sample> needed"; exit 2;; esac; [ -s "$EMBTOP/run/job_emb.sh" ] || { echo "no TrkEmbedding package at EMBTOP=$EMBTOP"; exit 2; }; }
[ $ST = data ] && { [ -s $NSSINST/lib/libNSiSeedTable.so ] || { echo "no NSiSeedTable library in $NSSINST: run scripts/build_nss.sh"; exit 2; }; }
[ $ST = pyev ] && { case " $* " in *" CHUNKS="*) ;; *) echo "prod_submit.sh pyev: CHUNKS=<chunk list> TAG=<name> needed"; exit 2;; esac; case " $* " in *" TAG="*) ;; *) echo "prod_submit.sh pyev: CHUNKS=<chunk list> TAG=<name> needed"; exit 2;; esac; }
case $ST in data) X=$LFV0_PKG/prod/data/job_data.sh;; x0) X=$LFV0_PKG/prod/x0/job_x0.sh;; emb) X=$EMBTOP/run/job_emb.sh;; pyev) X=$LFV0_PKG/prod/pyev/job_pyev.sh;; merge) X=$LFV0_PKG/prod/merge/job_merge.sh;; fill) X=$LFV0_PKG/prod/fill/job_fill.sh;; in3emb) X=$LFV0_PKG/prod/in3/job_in3emb.sh;; esac
{ [ $ST = merge ] || [ $ST = fill ]; } && { case " $* " in *" JOBS="*) ;; *) echo "prod_submit.sh $ST: JOBS=<data-stage job list> needed"; exit 2;; esac; }
[ $ST = in3emb ] && { case " $* " in *" CHUNKS="*) ;; *) echo "prod_submit.sh in3emb: CHUNKS=<chunk list> needed"; exit 2;; esac; }
[ -x "$X" ] || { echo "prod_submit.sh: $X is not executable"; exit 2; }
# Embedding jobs run a frozen copy of TrkEmbedding (scripts/emb_snapshot.sh, in $SETDIR/condor/emb/snap), made here: a job reads its
# script, macros and headers step by step, so a change of the package under running or waiting jobs would mix two versions.
# LFV0_EMBLIVE=1 runs the package in place.
EMBREV=$(git -C $EMBTOP rev-parse --short HEAD 2> /dev/null)
[ $ST = emb ] && [ -z "$LFV0_EMBLIVE" ] && { SNAP=$(bash $LFV0_PKG/scripts/emb_snapshot.sh $EMBTOP $SETDIR/condor/emb/snap) || { echo "$SNAP"; exit 2; }; EMBTOP=$SNAP; }
CMD="condor_submit PKG=$LFV0_PKG SET=$LFV0_SET LOGDIR=$C LST=$LST EMBTOP=$EMBTOP $* $LFV0_PKG/prod/$ST.job"
[ -n "$LFV0_DRYRUN" ] && { echo "DRYRUN ($(wc -l < $LST) jobs): $CMD"; exit 0; }
out=$($CMD 2>&1); rc=$?; cl=$(echo "$out" | grep -o "cluster [0-9]*" | awk '{print $2}')
echo "SUBMIT $(date '+%F %T') stage $ST $* jobs $(wc -l < $LST) list $LST cluster ${cl:-none} rc $rc trkembedding $EMBREV$([ -n "$SNAP" ] && echo " snapshot $(basename $SNAP)")" | tee -a $G/submit.txt
[ -n "$cl" ] || { echo "$out"; exit 1; }
lfv0_prov "submit-$ST" "cluster $cl jobs $(wc -l < $LST) $*"
