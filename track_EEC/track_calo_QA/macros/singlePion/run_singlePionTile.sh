#!/bin/bash
# args: particle (pi+ | pi-) firstSegment nSegments [outDir]
# singlePion v2: OHCal tile-level (G4 hit) test of the pi+ over-response (Fun4All_singlePionTile.C), MDC2 run-17 single pi+/pi-:
# G4Hits (truth) + DST_CALO_CLUSTER of the same segments. Segments missing either file are skipped.
export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}/macros/detectors/sPHENIX/
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
echo "Done with setup"

part=$1
first=$((10#$2))
nSeg=$((10#$3))
outDir=${4:-/sphenix/tg/tg01/jets/bkimelman/track_EEC/singlePion_v2_tile/${part}}
mkdir -p $outDir

S=/sphenix/lustre01/sphnxpro/mdc2/single_particle
cd /sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/macros/singlePion
tag=${part}_${first}_${nSeg}
g4l=filelists/v2_g4_${tag}.list
cal=filelists/v2_calo_${tag}.list
rm -f $g4l $cal
for i in $(seq $first $((first+nSeg-1))); do
    s=$(printf "%06d" $i)
    f_g4=$S/g4hits/run0017/${part}_p_100_10000/G4Hits_single_${part}_p_100_10000MeV-0000000017-${s}.root
    f_ca=$S/nopileup/calocluster/run0017/${part}_p_100_10000/DST_CALO_CLUSTER_single_${part}_p_100_10000MeV-0000000017-${s}.root
    if [[ -f $f_g4 && -f $f_ca ]]; then
        echo $f_g4 >> $g4l
        echo $f_ca >> $cal
    else
        echo "segment $i: missing input, skipped"
    fi
done
if [[ ! -f $g4l ]]; then echo "no complete segments"; exit 0; fi
root -b -q Fun4All_singlePionTile.C\(-1,\"$PWD/$g4l\",\"$PWD/$cal\",\"$outDir/singlePionTile_${tag}.root\"\)
