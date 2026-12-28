#!/bin/bash
# HeavyFlavorCharm prod/job.sh <kind> <job directory> <output root> <a> [b]: one job of a Condor step. scripts/prod.sh copies this file into the job
# directory at "prep" (the copy is the executable, so the package can change while jobs run) and calls it for "test".
#   d0slim, dstslim, ksmslim   a = one KFP_<channel> candidate file -> out/<p>_<run>_<part>.root (slim tree), logs/<p>_<run>_<part>.txt (count line)
#   vtxcount    a = list of track-DST files, b = job name -> out/<b>.txt (DVTXCNT lines: vertices per segment)
#   vtxsample   a = run -> out/s_<run>.txt (DVS, DZH lines of the segments lists/s_<run>.txt)
#   vtxlookup   a = run -> out/c_<run>.txt (DVC lines: vertices in the crossing of each candidate of lists/c_<run>.txt)
kind=$1; J=$2; O=$3; a=$4; b=$5
source /opt/sphenix/core/bin/sphenix_setup.sh -n $(cat $J/release.txt) > /dev/null 2>&1
S=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd $S || exit 1; cp $J/lib/* .; mkdir -p $O/out $O/logs
case $kind in
  d0slim|dstslim|ksmslim)
    case $kind in d0slim) ch=D0; p=d0; t=D0S;; dstslim) ch=Dstar; p=dst; t=DSS;; ksmslim) ch=Ks; p=ksm; t=KSM;; esac
    n=$(basename $a .root); n=${n#KFP_${ch}_run000}; m=$kind; [ -s $J/macro.txt ] && m=$(cat $J/macro.txt)   # macro.txt: another slim macro of the set
    root -l -b -q -e "gSystem->Load(\"${m}_C.so\"); $m(\"$a\",\"${p}_$n.root\")" > job.log 2>&1
    grep "^$t" job.log > $O/logs/${p}_$n.txt; grep -i -m3 "error\|break" job.log >> $O/logs/${p}_$n.txt
    cp ${p}_$n.root $O/out/; echo "HFCJOB $kind $n count lines $(grep -c "^$t run" $O/logs/${p}_$n.txt)";;
  vtxcount)
    root -l -b -q "trk.C(\"dvtxcnt_C.so\",\"dvtxcnt(\\\"$a\\\")\")" 2>&1 | grep DVTXCNT > o.txt
    cp o.txt $O/out/$b.txt; echo "HFCJOB $kind $b lines $(wc -l < o.txt)";;
  vtxsample)
    root -l -b -q "trk.C(\"dvtxsplit_C.so\",\"dvtxsplit(0,\\\"$J/lists/s_$a.txt\\\")\")" 2>&1 | grep "^DVS\|^DZH" > o.txt
    cp o.txt $O/out/s_$a.txt; echo "HFCJOB $kind $a lines $(wc -l < o.txt)";;
  vtxlookup)
    root -l -b -q "trk.C(\"dvtxsplit_C.so\",\"dvtxsplit(1,\\\"$J/lists/c_$a.txt\\\")\")" 2>&1 | grep "^DVC\|^DVS FAIL" > o.txt
    cp o.txt $O/out/c_$a.txt; echo "HFCJOB $kind $a lines $(wc -l < o.txt)";;
  *) echo "HFCJOB unknown kind $kind"; exit 2;;
esac
[ -z "$_CONDOR_SCRATCH_DIR" ] && cd / && rm -rf $S
exit 0
