#!/bin/bash
# HeavyFlavorCharm Condor steps: the parts of the analysis that read many files, one job per file or per file list.
# usage: scripts/prod.sh <kind> <prep|test|submit|local|collect> <tag> [line of jobs.txt for "test"]
#   kinds   d0slim, dstslim, ksmslim   slim trees of the D0 -> K pi, D* -> D0 pi and K0S-mass probes, one job per candidate file of $DATA_DIR
#           vtxcount    vertices per event of each run from a sample of track-DST segments (dvtxcnt.C; 50 segments per job)
#           vtxsample   vertices per segment and vertex-pair distances in the 200-segment sample of each run (dvtxsplit.C mode 0; one job per run)
#           vtxlookup   the vertices in the crossing of each D+- candidate with more than one vertex (dvtxsplit.C mode 1; one job per run)
#   steps   prep     new directory $HFC_OUT/$HFC_SET/prod_<kind>_<tag>/ with the compiled macro (lib/), job lists (jobs.txt, lists/), a copy of the job
#                    script and the submit file; checks the submit file with "condor_submit -dry-run". Submits nothing.
#           test     runs one job on this node into test/<time>/ and compares its text output with the earlier analysis ($PROD_REF_<kind>), if set
#           submit   condor_submit (HFC_DRYRUN=1 prints the command only); the cluster is written to cluster.txt
#           local    instead of submit: runs every job on this node, one after the other (for a production with one candidate file per run,
#                    where a slim job takes seconds); the job outputs are written where Condor would write them, so "collect" is the same
#           collect  checks that every job has its output and makes the product: slim.txt (list of slim trees), vcnt_runs.txt (VCNT lines per run),
#                    runs.txt and dvs_s.txt (runs with a sample, their DVS lines), dvc_all.txt (all lookups)
# The products are inputs of the analysis stages: name them in the result set (D0_SLIM, DST_SLIM, KSM_SLIM, VCNT_RUNS, KS_SEGLIST_DIR, DVC_ALL).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
kind=$1; step=$2; tag=$3
case $kind in
  d0slim) CH=D0; PRE=d0; LINE=D0S; MAC=${D0_SLIM_MAC:-d0slim}; MEM=3072MB;;   # D0_SLIM_MAC of the set: another slim macro (d0slim2: nHits leaves)
  dstslim) CH=Dstar; PRE=dst; LINE=DSS; MAC=${DST_SLIM_MAC:-dstslim}; MEM=3072MB;;   # DST_SLIM_MAC: as D0_SLIM_MAC (dstslim2)
  ksmslim) CH=Ks; PRE=ksm; LINE=KSM; MAC=ksmslim; MEM=3072MB;;
  vtxcount) MAC=dvtxcnt; MEM=2048MB;;
  vtxsample|vtxlookup) MAC=dvtxsplit; MEM=2048MB;;
  *) echo "usage: scripts/prod.sh <d0slim|dstslim|ksmslim|vtxcount|vtxsample|vtxlookup> <prep|test|submit|collect> <tag>"; exit 1;;
esac
[ -n "$tag" ] || { echo "PROD STOP: give a tag"; exit 1; }
A=$HFC_OUT/$HFC_SET/prod_${kind}_$tag
dstlist() { find $DST_TRK_DIR/$1 -name "DST_TRKR_TRACKS_*.root" | sort -u; }   # all track-DST segments of a run

case $step in
prep)
  A=$(hfc_newdir prod_$kind $tag) || exit 1
  cd $A; mkdir lib lists out logs condor test
  {
    echo "PROD $kind prep start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
    cd lib
    if [ -n "$CH" ]; then hfc_copy c6.h c9.h $MAC.C && hfc_compile $MAC || { echo "PROD STOP: macro"; exit 1; }
    else hfc_copy $MAC.C trk.C || { echo "PROD STOP: macro"; exit 1; }
      root -l -b -q "trk.C(\"$MAC.C+\",\"\")" > compile_$MAC.log 2>&1; [ -e ${MAC}_C.so ] || { echo "PROD STOP: $MAC.C does not compile"; grep -i error compile_$MAC.log | head -5; exit 1; }
    fi
    cd $A
    case $kind in
      d0slim|dstslim|ksmslim)
        ls $DATA_DIR/KFP_${CH}_run*_p*.root | sort > jobs.txt
        echo "PROD files $(wc -l < jobs.txt) runs $(grep -o 'run000[0-9]*' jobs.txt | sort -u | wc -l) parts $(grep -o '_p[0-9]*' jobs.txt | sort | uniq -c | tr '\n' ' ')";;
      vtxcount)
        if [ -n "$VTX_SAMPLE_FILES" ]; then i=0; for f in $VTX_SAMPLE_FILES; do i=$(( i + 1 )); [ -s $f ] || { echo "PROD STOP: missing $f"; exit 1; }; split -l 50 -d -a 4 $f lists/v${i}_; done
        else
          for r in $(ls $DATA_DIR | grep -o '^KFP_Dplus_run000[0-9]*' | sort -u | cut -c17-); do
            dstlist $r > lists/all_$r.txt; n=$(wc -l < lists/all_$r.txt); k=$(( n / 500 )); [ $k -lt 1 ] && k=1
            awk -v k=$k 'NR % k == 1 || k == 1' lists/all_$r.txt >> sample.txt; echo "PROD run $r DST segments $n, every $k-th taken"
          done
          split -l 50 -d -a 4 sample.txt lists/v1_
        fi
        for l in lists/v[0-9]*_[0-9]*; do echo "$A/$l $(basename $l)"; done > jobs.txt
        echo "PROD segments $(cat lists/v[0-9]*_[0-9]* | wc -l) runs $(cat lists/v[0-9]*_[0-9]* | grep -o '\-000[0-9]*-' | sort -u | wc -l)";;
      vtxsample)
        if [ -n "$VTX_SEGLIST_SRC" ]; then cp $VTX_SEGLIST_SRC/s_*.txt lists/ || { echo "PROD STOP: no s_<run>.txt in $VTX_SEGLIST_SRC"; exit 1; }
        else
          for r in $(ls $DATA_DIR | grep -o '^KFP_Dplus_run000[0-9]*' | sort -u | cut -c17-); do
            dstlist $r | sed 's/.*-000\([0-9]*\)-\([0-9]*\).root/\1 \2/' | sort -u -k2n > lists/all_$r.txt; n=$(wc -l < lists/all_$r.txt); k=$(( n / 200 )); [ $k -lt 1 ] && k=1
            awk -v k=$k 'NR % k == 1 || k == 1 {print $1, $2 + 0}' lists/all_$r.txt | head -200 > lists/s_$r.txt
          done
        fi
        for f in lists/s_*.txt; do basename $f .txt | cut -c3-; done > jobs.txt
        echo "PROD runs $(wc -l < jobs.txt) segments $(cat lists/s_*.txt | wc -l)";;
      vtxlookup)
        [ -s "$VTX_CAND" ] || { echo "PROD STOP: missing candidate list $VTX_CAND"; exit 1; }
        : > jobs.txt
        for r in $(awk '{print $1}' $VTX_CAND | sort -u); do awk -v r=$r '$1 == r && $5 > 1' $VTX_CAND > lists/c_$r.txt; [ -s lists/c_$r.txt ] && echo $r >> jobs.txt; done
        echo "PROD candidates $(wc -l < $VTX_CAND), with more than one vertex in the crossing $(cat lists/c_*.txt | wc -l), runs $(wc -l < jobs.txt)";;
    esac
    cp $HFC_TOP/prod/job.sh job.sh; chmod +x job.sh; cp $HFC_TOP/prod/prod.job .; echo $HFC_REL > release.txt
    if [ -n "$CH" ] && [ "$MAC" != "$kind" ]; then echo $MAC > macro.txt; echo "PROD macro of the jobs: $MAC (macro.txt)"; fi
    echo "PROD job script md5 $(md5sum job.sh | cut -c1-12) | jobs $(wc -l < jobs.txt) | memory request $MEM"
    condor_submit -dry-run condor/dryrun.txt KIND=$kind JOBDIR=$A MEM=$MEM prod.job > condor/dryrun.out 2>&1
    echo "PROD submit-file check (nothing submitted): $(tail -1 condor/dryrun.out | cut -c1-100) | job ads $(grep -c '^Args\|^Arguments' condor/dryrun.txt 2> /dev/null)"
    echo "PROD $kind prep DONE $(date): $A"
  } > prep.log 2>&1
  cat prep.log;;
test)
  [ -s $A/jobs.txt ] || { echo "PROD STOP: run prep first ($A)"; exit 1; }
  cd $A; T=$A/test/$(date +%H%M%S); mkdir -p $T
  if [ -n "$4" ]; then l=$(sed -n "${4}p" jobs.txt); elif [ -n "$CH" ]; then l=$(ls -S $(cat jobs.txt) | tail -1); else l=$(sed -n 1p jobs.txt); fi
  t0=$(date +%s); echo "PROD $kind test start $(date) host $(hostname -s): $l" > $T/test.log
  bash $A/job.sh $kind $A $T $l >> $T/test.log 2>&1
  echo "PROD test wall time $(( $(date +%s) - t0 )) s" >> $T/test.log
  eval "REF=\$PROD_REF_$kind"
  for f in $T/logs/*.txt $T/out/*.txt; do
    [ -e $f ] || continue; g=$REF/$(basename $f | sed 's/^v[0-9]*_/v_/')
    if [ -z "$REF" ] || [ ! -e $g ]; then echo "PROD test output $(basename $f): lines $(wc -l < $f), no reference"
    elif cmp -s $f $g; then echo "PROD test output $(basename $f): lines $(wc -l < $f), identical to the earlier analysis"
    else echo "PROD test output $(basename $f): lines $(wc -l < $f), DIFFERS from $g ($(diff $f $g | grep -c '^[<>]') lines)"; fi
  done >> $T/test.log
  echo "PROD $kind test DONE $(date)" >> $T/test.log; cat $T/test.log;;
local)
  [ -s $A/jobs.txt ] && [ ! -e $A/cluster.txt ] && [ ! -e $A/local.log ] || { echo "PROD STOP: no job list, or already submitted or run ($A)"; exit 1; }
  cd $A; echo "PROD $kind local start $(date) host $(hostname -s): $(wc -l < jobs.txt) jobs on this node" > local.log; i=0
  while read a b; do
    sc=$(mktemp -d); _CONDOR_SCRATCH_DIR=$sc nice -n 10 bash $A/job.sh $kind $A $A $a $b > condor/job_$i.out 2> condor/job_$i.err < /dev/null; rm -rf $sc; i=$(( i + 1 ))
  done < jobs.txt
  echo "PROD $kind local DONE $(date): jobs run $i, with a job line $(cat condor/job_*.out | grep -c '^HFCJOB')" >> local.log; cat local.log;;
submit)
  [ -s $A/jobs.txt ] && [ ! -e $A/cluster.txt ] || { echo "PROD STOP: no job list, or already submitted ($A/cluster.txt)"; exit 1; }
  cmd="condor_submit KIND=$kind JOBDIR=$A MEM=$MEM $A/prod.job"
  if [ -n "$HFC_DRYRUN" ]; then echo "PROD dry run: $cmd"; else echo "PROD submit $(date): $cmd" > $A/submit.log; $cmd 2>&1 | tee -a $A/submit.log | tee $A/cluster.txt | tail -1; fi;;
collect)
  [ -s $A/jobs.txt ] || { echo "PROD STOP: run prep first ($A)"; exit 1; }
  cd $A
  {
    echo "PROD $kind collect $(date): jobs $(wc -l < jobs.txt) | Condor outputs with a job line $(cat condor/job_*.out 2> /dev/null | grep -c '^HFCJOB') | non-empty error files $(find condor -name 'job_*.err' -size +0 | wc -l)"
    case $kind in
      d0slim|dstslim|ksmslim)
        ls $A/out/${PRE}_*.root 2> /dev/null | sort > slim.txt
        echo "PROD slim trees $(wc -l < slim.txt) of $(wc -l < jobs.txt) | logs with a count line $(cat logs/${PRE}_*.txt 2> /dev/null | grep -c "^$LINE run") | other log lines $(cat logs/${PRE}_*.txt 2> /dev/null | grep -vc "^$LINE run")"
        [ "$(wc -l < slim.txt)" = "$(wc -l < jobs.txt)" ] && echo "PROD $kind collect DONE: $A/slim.txt" || echo "PROD $kind collect STOP: slim trees missing";;
      vtxcount)
        cat out/*.txt | awk '$1 == "DVTXCNT" {r = $2; s[r]++; e[r] += $4; v[r] += $5; v1[r] += $6} END {for (r in s) if (e[r] > 0) printf "VCNT %s segs %d events %d nvx %d nvx1 %d | nvx/evt %.3f nvx1/evt %.3f frac1 %.3f\n", r, s[r], e[r], v[r], v1[r], v[r] / e[r], v1[r] / e[r], v1[r] / v[r]}' | sort -k2 -n > vcnt_runs.txt
        echo "PROD job outputs $(ls out | wc -l) of $(wc -l < jobs.txt) | segments counted $(cat out/*.txt | grep -c '^DVTXCNT') of $(cat lists/v[0-9]*_[0-9]* | wc -l) | runs $(wc -l < vcnt_runs.txt)"
        [ "$(ls out | wc -l)" = "$(wc -l < jobs.txt)" ] && echo "PROD $kind collect DONE: $A/vcnt_runs.txt" || echo "PROD $kind collect STOP: job outputs missing";;
      vtxsample)
        cp jobs.txt runs.txt; grep -h "^DVS " out/s_*.txt > dvs_s.txt
        echo "PROD job outputs $(ls out/s_*.txt 2> /dev/null | wc -l) of $(wc -l < jobs.txt) | segments with a DVS line $(cat out/s_*.txt | grep -c '^DVS ') of $(cat lists/s_*.txt | wc -l) | failed $(cat out/s_*.txt | grep -c '^DVS FAIL')"
        [ "$(ls out/s_*.txt 2> /dev/null | wc -l)" = "$(wc -l < jobs.txt)" ] && echo "PROD $kind collect DONE: segment lists $A/lists, outputs $A/out, runs.txt, dvs_s.txt" || echo "PROD $kind collect STOP: job outputs missing";;
      vtxlookup)
        cat out/c_*.txt > dvc_all.txt
        # $DVC_BASE (set v2): lookups made before for other candidates; stage dpsplit of such a set reads both lists as one file
        if [ -n "$DVC_BASE" ]; then cat $DVC_BASE dvc_all.txt > dvc_all_with_base.txt; echo "PROD with the lookups of $DVC_BASE: dvc_all_with_base.txt, $(grep -c '^DVC ' dvc_all_with_base.txt) lookups"; fi
        echo "PROD job outputs $(ls out/c_*.txt 2> /dev/null | wc -l) of $(wc -l < jobs.txt) | lookups $(grep -c '^DVC ' dvc_all.txt) of $(cat lists/c_*.txt | wc -l) candidates | not found $(grep -c '^DVC NO' dvc_all.txt)"
        [ "$(ls out/c_*.txt 2> /dev/null | wc -l)" = "$(wc -l < jobs.txt)" ] && echo "PROD $kind collect DONE: $A/dvc_all.txt" || echo "PROD $kind collect STOP: job outputs missing";;
    esac
  } > collect.log 2>&1
  cat collect.log;;
*) echo "PROD STOP: step must be prep, test, submit, local or collect"; exit 1;;
esac
