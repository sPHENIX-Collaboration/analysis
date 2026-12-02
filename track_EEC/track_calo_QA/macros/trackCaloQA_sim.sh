#!/bin/bash
# args: firstSegment nSegments [nEvents] [sample] [outDir]
# Runs trackCaloQA on segments firstSegment .. firstSegment+nSegments-1 of an MDC2 run-29
# PYTHIA8 jet sample without pileup (1000 events per segment). sample = jet12 (default), jet20,
# jet30, jet40 or jet50. Segments missing any of the seven inputs are skipped.

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}/macros/detectors/sPHENIX/
export MYINSTALL=/sphenix/user/bkimelman/sPHENIX/install/

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

echo "Done with setup"

first=$((10#$1))
nSeg=$((10#$2))
nEvents=${3:--1}
sample=${4:-jet12}
Sample="J${sample:1}"   # jet12 -> Jet12, as in the file names
# v2 (Nov 2026): MBD vertex for the jets, 8-level track cuts, new crossing histograms.
# The v1 outputs stay in .../track_EEC/trackCaloQA
outDir=${5:-/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v3/sim_${sample}_nopileup}
mkdir -p $outDir

# Sample stitching, from the Jet Structure TG wiki ("MC Files"), R = 0.4:
#   leading truth jet window [lo, hi): lo from the wiki table, hi = lo of the next sample used
#   leading uncalibrated reco jet maximum (preliminary wiki numbers, Dec 2025)
#   cross section [pb]: run-28 table
# Chain: jet12 -> jet20 -> jet30 -> jet40 -> jet50. Jet10 is not used (no truth-jet minimum on
# the wiki). Jet12 and Jet40/50 have no reco maximum on the wiki. -1 switches a bound off.
case $sample in
    jet12) truthLo=14; truthHi=21; recoMax=-1; xsec=1.4903e+06 ;;
    jet20) truthLo=21; truthHi=32; recoMax=59; xsec=6.2623e+04 ;;
    jet30) truthLo=32; truthHi=42; recoMax=72; xsec=2.5298e+03 ;;
    jet40) truthLo=42; truthHi=52; recoMax=-1; xsec=1.3553e+02 ;;
    jet50) truthLo=52; truthHi=-1; recoMax=-1; xsec=7.3113 ;;
    *) echo "unknown sample $sample"; exit 1 ;;
esac
echo "sample $sample: truth jet [$truthLo, $truthHi) GeV, reco max $recoMax GeV, xsec $xsec pb"

B=/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal
N=$B/nopileup
cd /sphenix/u/bkimelman/analysis/track_EEC/track_calo_QA/macros

tag=${sample}_${first}_${nSeg}
for t in g4hits tracks seeds calo mbd truthreco truthjet; do rm -f filelists/sim_${t}_${tag}.list; done

for i in $(seq $first $((first+nSeg-1))); do
    s=$(printf "%06d" $i)
    f_g4=$B/g4hits/run0029/${sample}/G4Hits_pythia8_${Sample}-0000000029-${s}.root
    f_trk=$N/tracks/run0029/${sample}/DST_TRACKS_pythia8_${Sample}-0000000029-${s}.root
    f_seed=$N/trackseeds/run0029/${sample}/DST_TRACKSEEDS_pythia8_${Sample}-0000000029-${s}.root
    f_calo=$N/calocluster/run0029/${sample}/DST_CALO_CLUSTER_pythia8_${Sample}-0000000029-${s}.root
    f_mbd=$N/mbdepd/run0029/${sample}/DST_MBD_EPD_pythia8_${Sample}-0000000029-${s}.root
    f_tr=$N/truthreco/run0029/${sample}/DST_TRUTH_RECO_pythia8_${Sample}-0000000029-${s}.root
    f_tj=$N/jets/run0029/${sample}/DST_TRUTH_JET_pythia8_${Sample}-0000000029-${s}.root
    if [[ -f $f_g4 && -f $f_trk && -f $f_seed && -f $f_calo && -f $f_mbd && -f $f_tr && -f $f_tj ]]; then
        echo $f_g4 >> filelists/sim_g4hits_${tag}.list
        echo $f_trk >> filelists/sim_tracks_${tag}.list
        echo $f_seed >> filelists/sim_seeds_${tag}.list
        echo $f_calo >> filelists/sim_calo_${tag}.list
        echo $f_mbd >> filelists/sim_mbd_${tag}.list
        echo $f_tr >> filelists/sim_truthreco_${tag}.list
        echo $f_tj >> filelists/sim_truthjet_${tag}.list
    else
        echo "segment $i: missing input, skipped"
    fi
done

if [[ ! -f filelists/sim_tracks_${tag}.list ]]; then echo "no complete segments"; exit 0; fi

L=$PWD/filelists
root -b -q Fun4All_trackCaloQA_sim.C\(${nEvents},\"$L/sim_g4hits_${tag}.list\",\"$L/sim_tracks_${tag}.list\",\"$L/sim_seeds_${tag}.list\",\"$L/sim_calo_${tag}.list\",\"$L/sim_mbd_${tag}.list\",\"$L/sim_truthreco_${tag}.list\",\"$L/sim_truthjet_${tag}.list\",\"$outDir/trackCaloQA_sim_${tag}.root\",${truthLo},${truthHi},${recoMax},${xsec}\)
