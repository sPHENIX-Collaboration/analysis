#!/bin/bash
# [emb-shift] Which TPC merge shift matches the data: TPC-cluster z minus the silicon-seed line, for DATA tracks and for
# embedded pions of the same chunk outputs (cldat.C + dzana.C; no new jobs, ~25 s per chunk and bias, one ROOT process
# at a time on the login node).
#   usage: [DZOUT=name] [DZBIAS="0"] dzdata.sh "<sample>:<run> ..." with diag/clres/l<sample>.list = chunk output
#   directories, one per line log diag/dzdata/${DZOUT:-dzdata}.txt (marker FINDZ): DZD lines = median per side, crossing
#   0, pT > 1 GeV/c, >= 3 MVTX clusters. matching shift = shift used + (D - E)_south / bin = shift used - (D - E)_north
#   / bin, D / E = data / embedded median at the SAME bias,
#   bin = 56.8813 ns x drift velocity of the run; "shift used" is the one in the chunk logs (RUN line), not the table.
#     DZBIAS = SAMPA time bias in ns of the geometry (0 = seeding step, -65 = track-fit step).
E=${EMBTOP:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/..}
E=$(cd "$E" && pwd) || exit 2
S=$E/diag
W=$E/diag/dzdata
L=$W
D=$L/${DZOUT:-dzdata}.txt
mkdir -p $L $W
echo "start $(date)" >$D
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 >/dev/null 2>&1
export EMBSYS=pp
SHF_TOP=$E
. $E/util/shared.sh
RUNS=${1:-"79516tilt:79516 80913tilt:80913"}
for a in $RUNS; do
  k=${a%%:*}
  R=${a#*:}
  lst=$E/diag/clres/l$k.list
  echo "RUN $k: chunks $(wc -l <$lst) shift used (chunk logs) $(for f in $(cat $lst); do grep -h -o 'TPC time-bin shift [0-9]*' $f/log_*.txt; done | awk '{print $NF}' | sort -u | tr '\n' ' ')| table now $(shrun tables/tpcshift_2026p007.txt $R) vd $(shrun tables/vdrift_2026p007.txt $R)" >>$D
  for b in ${DZBIAS:-0 -65}; do
    while [ $(pgrep -u $USER -x root.exe | wc -l) -ge 1 ]; do sleep 20; done
    t=${k}_b${b#-}
    mkdir -p $W/w$t
    cp $S/cldat.C $W/w$t/
    (
      cd $W/w$t
      root.exe -l -b -q "cldat.C(\"$lst\",\"$W/cldat_$t.root\",$R,$b)" >$W/log_$t.txt 2>&1
    )
    echo "BIAS $t: $(grep -h 'Setting sampa_tzero_bias' $W/log_$t.txt | sort | uniq -c | tr '\n' ' ') | $(grep -h 'CLDAT run' $W/log_$t.txt | tail -1)" >>$D
    grep -h "CLDAT events" $W/log_$t.txt | tail -1 | cut -c1-220 >>$D
    (
      cd $W
      root -l -b -q "$S/dzana.C(\"cldat_$t.root\",\"$t\")" 2>$W/ana_$t.err | grep "^DZ" >>$D
    )
  done
done
echo "FINDZ $(date)" >>$D
