#!/bin/bash
# [emb-prep] dead-pad masks for every run of the merge-shift table that has none (first used 2026-12-23 for 21 runs):
# occupancy pass on 5 segments spread evenly over the produced track segments of each run, then prep/mkmask.py. Log
# diag/masks21.txt, markers FINMASK21 / STOPMASK21.
E=${EMBTOP:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/..}
E=$(cd "$E" && pwd) || exit 2
X=$E/diag
P=$E/prep
mkdir -p $X $P/newseg $P/logs /tmp/log_$USER
D=$X/masks21.txt
echo "start $(date)" >$D
TR=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana591_2026p007_v001/DST_TRKR_TRACKS
ls /gpfs/mnt/gpfs02/sphenix/user/phnxbld >/dev/null 2>&1 || {
  echo "STOPMASK21 GPFS02 stale" >>$D
  exit 1
}
RUNS=$(comm -23 <(
  SHF_TOP=$E
  . $E/util/shared.sh
  shruns tables/tpcshift_2026p007.txt
) <(
  SHF_TOP=$E
  . $E/util/shared.sh
  ls $E/masks $SHAREDIR/masks 2>/dev/null | grep -o "^tpcdead_[0-9]*\.txt" | grep -o "[0-9]*" | sort -u
) | tr '\n' ' ')
echo "runs without mask ($(echo $RUNS | wc -w)): $RUNS" >>$D
cd $P
>occ21.lst
for R in $RUNS; do
  ls $TR/$R | sed -n 's/.*-\([0-9]*\)\.root$/\1/p' | awk '{print $1+0}' | sort -n >newseg/$R.txt
  n=$(wc -l <newseg/$R.txt)
  [ $n -ge 50 ] || {
    echo "SEGBAD $R: $n track segments" >>$D
    continue
  }
  s=""
  for i in 0 1 2 3 4; do
    g=$(sed -n "$(((2 * i + 1) * n / 10 + 1))p" newseg/$R.txt)
    s="$s $g"
    [ -e $E/masks/occ_${R}_$(printf %05d $g).txt ] || echo "occ $R $g 300 config/prep_pp_ana591.cfg" >>occ21.lst
  done
  echo "SEG $R track segments $n occupancy segments$s" >>$D
done
[ -s occ21.lst ] || {
  echo "STOPMASK21 empty list" >>$D
  exit 1
}
[ "$1" = dry ] && {
  echo "dry run: $(wc -l <occ21.lst) jobs" >>$D
  exit 0
}
c=$(condor_submit prep.job LST=$P/occ21.lst | grep -o "cluster [0-9]*" | awk '{print $2}')
[ -n "$c" ] || {
  echo "STOPMASK21 submit failed" >>$D
  exit 1
}
echo "occ cluster $c ($(wc -l <occ21.lst) jobs) $(date)" >>$D
condor_wait -wait 40000 /tmp/log_$USER/prep.log $c >/dev/null 2>&1
echo "occ done $(date)" >>$D
for R in $RUNS; do
  n=$(ls $E/masks/occ_${R}_*.txt 2>/dev/null | wc -l)
  [ $n -ge 3 ] || {
    echo "MASKBAD $R: only $n occupancy files" >>$D
    continue
  }
  [ -e $E/masks/tpcdead_$R.txt ] || python3 mkmask.py $E/masks/tpcdead_$R.txt $E/masks/occ_${R}_*.txt >/dev/null 2>&1
  echo "MASK $R occ files $n dead pads $(grep -vc '^#' $E/masks/tpcdead_$R.txt)" >>$D
done
echo "PREP lines: $(grep -h "^PREP occ" $P/logs/condor_${c}_*.out 2>/dev/null | grep -c "occ rc 0 ") of $(wc -l <occ21.lst) with occ rc 0" >>$D
echo "FINMASK21 $(date): masks $(grep -c '^MASK ' $D) bad $(grep -c '^MASKBAD\|^SEGBAD' $D)" >>$D
