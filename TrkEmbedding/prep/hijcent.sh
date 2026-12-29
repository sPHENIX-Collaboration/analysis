#!/bin/bash
# [emb-cent] MBD centile table of the official O+O HIJING simulation for one HepMC file (HIJ_CENTBY=mbd, sim/hijsel.py):
#   prep/hijcent.sh K OUTDIR [NSEG]      K = 0..99, the number of the HepMC file; NSEG = only the first NSEG files (test)
# Reads the 100 official files of events 1..100000 of HepMC file K (file s of the simulation holds events
# (s mod 100) * 1000 + 1 onward of HepMC file s / 100) and writes OUTDIR/hijing_oo_mbd_<KK>.txt.gz and .log
# (macro prep/hijcent.C). The 100 tables go to hijing/ of the shared directory (util/shared.sh).
# rc 1 = input missing, 9 = the macro did not end, 8 = the event numbers are not 1..N in sequence
K=$(printf "%02d" $((10#$1)))
OUT=$2
NS=${3:-100}
T=$(dirname $(dirname $(readlink -f $0)))
M=${HIJ_SIMDIR:-/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/OO_0_15fm/nopileup}
[ -n "$OUT" ] && mkdir -p $OUT || {
  echo "usage: hijcent.sh K OUTDIR [NSEG]"
  exit 1
}
OUT=$(readlink -f $OUT)
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591
D=${_CONDOR_SCRATCH_DIR:-/tmp/hijcent_${USER}_$$}
mkdir -p $D && cd $D && cp $T/prep/hijcent.C . || exit 1
: >a.list
: >b.list
for j in $(seq 0 $((NS - 1))); do
  s=$(printf "%06d" $((10#$K * 100 + j)))
  a=$M/mbdepd/run0035/DST_MBD_EPD_sHijing_OO_0_15fm-0000000035-$s.root
  b=$M/global/run0035/DST_GLOBAL_sHijing_OO_0_15fm-0000000035-$s.root
  [ -s $a ] && [ -s $b ] || {
    echo "HIJCENT file $K: no official file for segment $s"
    exit 1
  }
  echo $a >>a.list
  echo $b >>b.list
done
t0=$(date +%s)
root -l -b -q "hijcent.C(\"a.list\",\"b.list\",\"o.txt\")" >log.txt 2>&1
rc=$?
grep -a "^HIJCENT events\|^HIJCENTDONE" log.txt | cut -c1-400 >o.log
grep -q HIJCENTDONE o.log || rc=9
n=$(wc -l <o.txt 2>/dev/null)
ns=$(awk 'NR != $1' o.txt | wc -l)
echo "HIJCENT file $K: segments $NS | events $n | not in sequence $ns" >>o.log
[ $rc = 0 ] && [ "$ns" != 0 ] && rc=8
if [ $rc = 0 ]; then
  gzip -c o.txt >$OUT/hijing_oo_mbd_$K.txt.gz.tmp && mv $OUT/hijing_oo_mbd_$K.txt.gz.tmp $OUT/hijing_oo_mbd_$K.txt.gz
else
  tail -n 15 log.txt
fi
echo "HIJCENTJOB END file $K rc $rc wall $(($(date +%s) - t0)) s" >>o.log
cp o.log $OUT/hijing_oo_mbd_$K.log
cat o.log
exit $rc
