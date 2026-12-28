#!/bin/bash
# HeavyFlavorCharm embedding samples: Condor chunks of the TrkEmbedding package (its run/job_emb.sh, unchanged) with a configuration of this package.
# usage: scripts/emb.sh <sample> <prep|test|submit|collect|compare|view> <tag> [line of jobs.txt for "test"] [events for "test"]
#   samples dplus    one D+- -> K pi pi at the crossing-0 vertex and one at a vertex of crossings 1-359 of each data event
#           pydplus  a PYTHIA8 event with a D+- -> K pi pi (pT > 1.5 GeV/c, |y| < 1.1) as an additional collision
#           ks       one K0S -> pi+ pi- at each of the two vertices, decay length not truncated
#           pyks     a PYTHIA8 event with a K0S -> pi+ pi- (pT > 0.5 GeV/c, |y| < 1.1) as an additional collision
#           (configurations prod/emb/<sample>.cfg)
#   steps   prep     new directory $HFC_OUT/$HFC_SET/emb_<sample>_<tag>/ with the configuration, the chunk list jobs.txt and the submit file;
#                    checks the pass-1 seeds against the earlier chunks and the submit file with "condor_submit -dry-run". Submits nothing.
#           test     runs one chunk on this node (default: line 1 of jobs.txt, 5 events) into test/<time>/, with a copy of the TrkEmbedding
#                    package made for the test (test/<time>/pkg/), and compares its truth files, target lists and candidates with the same
#                    events of the earlier chunk, if there is one
#           submit   copies the TrkEmbedding package as committed at that moment into the job directory (pkg/; commit in pkg_commit.txt and
#                    submit.log), then condor_submit with that copy. HFC_DRYRUN=1 prints what would be done; no copy, nothing submitted.
#                    The cluster is written to cluster.txt.
#           collect  chunks.txt (directories of the chunks that ended with rc 0), missing.txt (chunks to make again) and the totals
#           compare  the candidates of every chunk against those of the same chunk of the earlier sample (EMB_SRC_<sample>): same event,
#                    mass and pT (macros/embcands.C); result compare.log
#           view     $HFC_OUT/$HFC_SET/embview_<tag>/<sample>/run<run>/<name><run>_s<segment>_c<chunk>/: the finished chunks under the directory
#                    and file names of the earlier samples (links; name = dplus, ks or pyks), which the analysis stages embks, embpy, kscmp and
#                    ksvars read. The log of a chunk is copied with the line starts of the earlier job scripts ("EMB6JOB END", "P EFFD").
# The chunks are those named in the result set: EMB_SRC_<sample> (directories of an earlier sample; the same run, segment and chunk numbers are
# made) or EMB_LIST_<sample> (a file with lines "run segment chunk"); EMB_NEV events per chunk. EMBTOP = the TrkEmbedding package (default: the one
# next to this package). The jobs read only the copy pkg/ made by the submit step, i.e. the package as it was committed when they were
# submitted: later commits do not reach them, and the TrkEmbedding checkout is free while they run. Uncommitted changes are not in the copy.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
S=$1; step=$2; tag=$3
case $S in
  dplus|pydplus) MEM=8192MB;;
  ks|pyks) MEM=5120MB;;
  *) echo "usage: scripts/emb.sh <dplus|pydplus|ks|pyks> <prep|test|submit|collect> <tag>"; exit 1;;
esac
[ -n "$tag" ] || { echo "EMB STOP: give a tag"; exit 1; }
A=$HFC_OUT/$HFC_SET/emb_${S}_$tag; NEV=${EMB_NEV:-250}
EMBTOP=${EMBTOP:-$HFC_TOP/../TrkEmbedding}
ctag() { echo "${1}_s$(printf %05d $2)_c$3"; }   # end of a chunk name
# emb_freeze <dir>: exports the last commit of the TrkEmbedding package into <dir>/pkg, writes <dir>/pkg_commit.txt and prints the package
# directory of the copy.
emb_freeze() {
  local gt gp
  gt=$(git -C $EMBTOP rev-parse --show-toplevel 2> /dev/null) || { echo "EMB STOP: $EMBTOP is not in a git checkout (the copy of the package is made from its last commit)" >&2; return 1; }
  gp=$(git -C $EMBTOP rev-parse --show-prefix); gp=${gp%/}
  [ ! -e $1/pkg ] || { echo "EMB STOP: $1/pkg exists" >&2; return 1; }
  mkdir $1/pkg && git -C $gt archive HEAD ${gp:-.} | tar -x -C $1/pkg
  [ -x $1/pkg/$gp/run/job_emb.sh ] || { echo "EMB STOP: no executable run/job_emb.sh in the copy $1/pkg" >&2; return 1; }
  echo "EMB TrkEmbedding copy made $(date '+%F %H:%M:%S'): commit $(git -C $gt rev-parse --short HEAD) of $EMBTOP (last commit of the package: $(git -C $gt log -1 --format='%h %cd' --date=format:'%F %H:%M' -- ${gp:-.})), uncommitted entries there (not in the copy) $(git -C $gt status --short ${gp:-.} | wc -l)" > $1/pkg_commit.txt
  echo $1/pkg/$gp
}

case $step in
prep)
  [ -s $EMBTOP/run/job_emb.sh ] || { echo "EMB STOP: no TrkEmbedding package at EMBTOP=$EMBTOP"; exit 1; }
  git -C $EMBTOP rev-parse --show-toplevel > /dev/null 2>&1 || { echo "EMB STOP: $EMBTOP is not in a git checkout (the copy of the package is made from its last commit)"; exit 1; }
  eval "SRC=\$EMB_SRC_$S; LST=\$EMB_LIST_$S"
  [ -n "$SRC" ] || [ -s "$LST" ] || { echo "EMB STOP: the set $HFC_SET names neither EMB_SRC_$S nor a file EMB_LIST_$S"; exit 1; }
  A=$(hfc_newdir emb_$S $tag) || exit 1
  cd $A; mkdir chunks condor test
  {
    echo "EMB $S prep start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
    ET=$EMBTOP   # for the checks of this step only; the jobs get the copy made by the submit step
    echo "EMB TrkEmbedding package $EMBTOP, now at commit $(git -C $EMBTOP rev-parse --short HEAD); the jobs will run the copy that \"submit\" makes of its last commit then"
    cp $HFC_TOP/prod/emb/$S.cfg $HFC_TOP/prod/emb.job . || { echo "EMB STOP: configuration"; exit 1; }
    echo "EMB configuration md5 $(md5sum $S.cfg | cut -c1-12): $(grep -v '^#\|^source\|^if \|^EMBOUT' $S.cfg | sed 's/ *#.*//' | tr '\n' ' ')"
    if [ -n "$SRC" ]; then
      for d in $SRC; do
        [ -d $d ] || { echo "EMB STOP: no directory $d"; exit 1; }
        ls $d | sed -n 's/^[A-Za-z_]*\([0-9]\{5\}\)_s\([0-9]*\)_c\([0-9]*\)$/\1 \2 \3/p' | awk -v d=$d '{print $1, $2 + 0, $3, d}'
      done | sort -k1n -k2n -k3n > jobs_src.txt
      awk '{print $1, $2, $3}' jobs_src.txt > jobs.txt
    else awk 'NF >= 3 {print $1, $2 + 0, $3 + 0}' $LST | sort -k1n -k2n -k3n > jobs.txt; fi
    echo "EMB chunks $(wc -l < jobs.txt) (different $(sort -u jobs.txt | wc -l)) | events per chunk $NEV | per run: $(awk '{n[$1]++; s[$1 " " $2] = 1} END {for (r in n) {k = 0; for (x in s) {split(x, a, " "); if (a[1] == r) k++}; printf "%s %d chunks in %d segments; ", r, n[r], k}}' jobs.txt)| highest chunk number $(awk '$3 > m {m = $3} END {print m + 0}' jobs.txt)"
    [ -s jobs.txt ] && [ "$(wc -l < jobs.txt)" = "$(sort -u jobs.txt | wc -l)" ] || { echo "EMB STOP: empty job list or a chunk named twice"; exit 1; }
    [ $(( ($(awk '$3 > m {m = $3} END {print m + 0}' jobs.txt) + 1) * NEV )) -le 1000 ] || { echo "EMB STOP: chunks beyond the 1000 events of a segment"; exit 1; }
    if [ -s jobs_src.txt ]; then
      ns=0; nd=0
      while read r s c d; do
        new=$(T=$ET; RUN=$r; SEG=$s; CH=$c; HFC_EMBOUT=$A/chunks; source $A/$S.cfg > /dev/null; echo $EMBSEED)
        old=$(grep -m1 -o "seed [0-9]*" $d/*$(ctag $r $s $c)/log_*.txt 2> /dev/null | head -1 | awk '{print $2}')
        if [ -n "$new" ] && [ "$new" = "$old" ]; then ns=$(( ns + 1 )); else nd=$(( nd + 1 )); [ $nd -le 3 ] && echo "EMB seed of chunk $r $s $c: $new, earlier chunk: ${old:-not found}"; fi
      done < jobs_src.txt
      echo "EMB pass-1 seeds equal to those of the earlier chunks: $ns of $(wc -l < jobs_src.txt)"
    fi
    echo $HFC_REL > release.txt
    condor_submit -dry-run condor/dryrun.txt SAMPLE=$S JOBDIR=$A EMBTOP=$ET NEV=$NEV MEM=$MEM emb.job > condor/dryrun.out 2>&1
    echo "EMB submit-file check (nothing submitted): $(tail -1 condor/dryrun.out | cut -c1-100) | job ads $(grep -c '^Args\|^Arguments' condor/dryrun.txt 2> /dev/null) | memory request $MEM"
    echo "EMB $S prep DONE $(date): $A"
  } > prep.log 2>&1
  cat prep.log;;
test)
  [ -s $A/jobs.txt ] || { echo "EMB STOP: run prep first ($A)"; exit 1; }
  cd $A; TD=$A/test/$(date +%H%M%S); mkdir -p $TD; ET=$(emb_freeze $TD) || exit 1; SC=/tmp/${USER}_hfcemb_$$; mkdir -p $SC
  set -- $(sed -n "${4:-1}p" jobs.txt) ${5:-5}; r=$1; s=$2; c=$3; ne=$4
  [ -n "$c" ] || { echo "EMB STOP: no such line in jobs.txt"; exit 1; }
  t0=$(date +%s); echo "EMB $S test start $(date) host $(hostname -s): run $r segment $s chunk $c, $ne events" > $TD/test.log; cat $TD/pkg_commit.txt >> $TD/test.log
  env -i HOME=$HOME USER=$USER PATH=/usr/bin:/bin EMBTOP=$ET HFC_EMBOUT=$TD _CONDOR_SCRATCH_DIR=$SC bash $ET/run/job_emb.sh $r $s $c $ne $A/$S.cfg > $TD/job.out 2>&1
  rc=$?; rm -rf $SC
  {
    echo "EMB test job rc $rc wall time $(( $(date +%s) - t0 )) s"
    N=$(ls -d $TD/*$(ctag $r $s $c) 2> /dev/null | head -1); t=$(basename "$N")
    if [ -z "$N" ]; then echo "EMB test STOP: no chunk directory; $(tail -2 $TD/job.out | tr '\n' ' ' | cut -c1-300)"
    else
      grep -h "^EMBJOB config\|^EMBJOB PY\|EFFD generated\|^EMBJOB END\|^EMBJOB STOP" $N/log_$t.txt | cut -c1-330
      d=$(awk -v r=$r -v s=$s -v c=$c '$1 == r && $2 == s && $3 == c {print $4}' jobs_src.txt 2> /dev/null)
      O=$(ls -d $d/*$(ctag $r $s $c) 2> /dev/null | head -1); o=$(basename "$O")
      if [ -z "$d" ] || [ -z "$O" ]; then echo "EMB test: no earlier chunk to compare with"
      elif [ $c != 0 ] && [ $ne != $NEV ]; then echo "EMB test: not compared with the earlier chunk (a chunk other than 0 with $ne instead of $NEV events holds other events)"
      else
        echo "EMB test against the earlier chunk $O"
        for k in side0 sidex; do
          [ -s $N/${k}_$t.txt ] || [ -s $O/${k}_$o.txt ] || continue
          echo "EMB test truth $k: lines $(wc -l < $N/${k}_$t.txt) | differing from the lines of the same events of the earlier chunk $(awk 'NR == FNR {e[$1] = 1; next} ($1 in e)' $N/${k}_$t.txt $O/${k}_$o.txt | diff - $N/${k}_$t.txt | grep -c '^[<>]')"
        done
        [ -s $N/truthx_$t.txt ] && echo "EMB test truth truthx: lines $(wc -l < $N/truthx_$t.txt) | differing from the lines of the same events of the earlier chunk $(awk 'NR == FNR {e[$2] = 1; next} ($2 in e)' $N/truthx_$t.txt $O/truthx_$o.txt | diff - $N/truthx_$t.txt | grep -c '^[<>]')"
        echo "EMB test target lists: lines $(wc -l < $N/vtxx_$t.txt) | differing lines, crossing 0: $(diff $O/vtx0_$o.txt $N/vtx0_$t.txt | grep -c '^[<>]'), crossings 1-359: $(diff $O/vtxx_$o.txt $N/vtxx_$t.txt | grep -c '^[<>]')"
        lo=$(( s * 1000 + c * ne ))
        root -l -b -q "$HFC_MAC/embcand.C(\"$(ls $N/kfp_*_$t.root | head -1)\",\"$(ls $O/kfp*_$o.root | head -1)\",$lo,$(( lo + ne - 1 )))" 2>&1 | grep EMBCAND | sed 's/^/EMB test /'
      fi
    fi
    echo "EMB $S test DONE $(date)"
  } >> $TD/test.log 2>&1
  cat $TD/test.log;;
submit)
  [ -s $A/jobs.txt ] && [ ! -e $A/cluster.txt ] || { echo "EMB STOP: no job list, or already submitted ($A/cluster.txt)"; exit 1; }
  if [ -n "$HFC_DRYRUN" ]; then
    echo "EMB dry run (no copy made, nothing submitted): copy of TrkEmbedding commit $(git -C $EMBTOP rev-parse --short HEAD 2> /dev/null) into $A/pkg, then condor_submit SAMPLE=$S JOBDIR=$A EMBTOP=<the copy> NEV=$NEV MEM=$MEM $A/emb.job"
  else
    ET=$(emb_freeze $A) || exit 1
    echo $ET > $A/embtop.txt; cmd="condor_submit SAMPLE=$S JOBDIR=$A EMBTOP=$ET NEV=$NEV MEM=$MEM $A/emb.job"
    { cat $A/pkg_commit.txt; echo "EMB submit $(date): $cmd"; } > $A/submit.log; cat $A/pkg_commit.txt
    $cmd 2>&1 | tee -a $A/submit.log | tee $A/cluster.txt | tail -1
    grep -q "submitted to cluster" $A/cluster.txt || echo "EMB STOP: condor_submit did not report a cluster (see $A/submit.log); prepare a new tag to submit again"
  fi;;
collect)
  [ -s $A/jobs.txt ] || { echo "EMB STOP: run prep first ($A)"; exit 1; }
  cd $A
  {
    : > chunks.txt; : > missing.txt
    while read r s c; do
      d=$(ls -d chunks/*$(ctag $r $s $c) 2> /dev/null | head -1)
      if [ -n "$d" ] && grep -q "^EMBJOB END .* rc 0 " $d/log_*.txt 2> /dev/null; then echo $A/$d >> chunks.txt; else echo "$r $s $c" >> missing.txt; fi
    done < jobs.txt
    echo "EMB $S collect $(date): chunks ended with rc 0: $(wc -l < chunks.txt) of $(wc -l < jobs.txt) | chunk directories $(ls chunks | wc -l) | with a STOP line $(cat chunks/*/log_*.txt 2> /dev/null | grep -c '^EMBJOB STOP') | Condor error files with text $(find condor -name '*.err' -size +0 | wc -l)"
    [ -s chunks.txt ] && while read d; do cat $d/log_*.txt; done < chunks.txt | awk '/^EMBJOB END/ {for (i = 1; i <= NF; i++) if ($i == "wall") {w += $(i + 1); if ($(i + 1) > m) m = $(i + 1)}} /EFFD generated/ {for (i = 1; i <= NF; i++) {if ($i == "generated" && $(i - 1) == "EFFD") g += $(i + 1); if ($i == "candidates" && $(i - 1) == "KFP") k += $(i + 1); if ($i == "candidates" && $(i - 1) == "matched") q += $(i + 1)}} END {printf "EMB totals: generated %d | KFParticle candidates %d | matched candidates %d | wall time sum %.1f h, longest chunk %.1f h\n", g, k, q, w / 3600, m / 3600}'
    [ -s missing.txt ] && echo "EMB $S collect STOP: $(wc -l < missing.txt) chunks missing (missing.txt)" || echo "EMB $S collect DONE: $A/chunks.txt"
  } > collect.log 2>&1
  cat collect.log;;
compare)
  [ -s $A/chunks.txt ] && [ -s $A/jobs_src.txt ] || { echo "EMB STOP: needs chunks.txt (collect) and an earlier sample (EMB_SRC_$S at prep)"; exit 1; }
  cd $A; : > compare_list.txt
  while read r s c d; do
    n=$(ls chunks/*$(ctag $r $s $c)/kfp_*.root 2> /dev/null | head -1); o=$(ls $d/*$(ctag $r $s $c)/kfp*_*.root 2> /dev/null | head -1)
    echo "${n:+$A/}${n:--} ${o:--}" >> compare_list.txt
  done < jobs_src.txt
  { echo "EMB $S compare $(date): chunk pairs $(wc -l < compare_list.txt), without a candidate file here $(grep -c '^- ' compare_list.txt), in the earlier sample $(grep -c ' -$' compare_list.txt)"
    root -l -b -q "$HFC_MAC/embcands.C(\"compare_list.txt\")" 2>&1 | grep "EMBCANDS"
    echo "EMB $S compare DONE $(date)"; } > compare.log 2>&1
  cat compare.log;;
view)
  [ -s $A/chunks.txt ] || { echo "EMB STOP: run collect first ($A/chunks.txt)"; exit 1; }
  case $S in ks | pyks) px=$S;; *) px=dplus;; esac
  V=$HFC_OUT/$HFC_SET/embview_$tag/$S
  [ ! -e $V ] || { echo "EMB STOP: $V exists"; exit 1; }
  mkdir -p $V; nd=0; nl=0
  while read d; do
    t=$(basename $d)
    [[ $t =~ ([0-9]{5})(_s[0-9]+_c[0-9]+)$ ]] || { echo "EMB STOP: chunk name $t"; exit 1; }
    r=${BASH_REMATCH[1]}; o=$px$r${BASH_REMATCH[2]}; D=$V/run$r/$o; mkdir -p $D; nd=$((nd + 1))
    for f in $d/*_$t.*; do
      b=$(basename $f); k=${b%%_$t.*}; e=${b##*.}
      case $k in
        log) sed 's/^EMBJOB END /EMB6JOB END /; s/^EMBJOB STOP/EMB6JOB STOP/; s/^EFFD /P EFFD /' $f > $D/log_$o.txt;;
        dmatch) ln -s $f $D/dmatchP_$o.root; nl=$((nl + 1));;
        kfp_*) ln -s $f $D/kfpP_${px}_$o.root; nl=$((nl + 1));;
        *) ln -s $f $D/${k}_$o.$e; nl=$((nl + 1));;
      esac
    done
  done < $A/chunks.txt
  echo "EMB $S view $(date): $nd chunk directories ($(cd $V && ls -d run* | tr '\n' ' ')), $nl links, logs $(ls $V/run*/*/log_*.txt | wc -l) | $V" | tee $V/view.log;;
*) echo "EMB STOP: step must be prep, test, submit, collect, compare or view"; exit 1;;
esac
