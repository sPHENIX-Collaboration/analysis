#!/bin/bash
# args: firstSegment nSegments [nEvents] [sample] [outDir] [writeTrackDst 0/1]
# trackCaloQA on segments firstSegment .. firstSegment+nSegments-1 of an MDC2 run-29 PYTHIA8 jet
# sample without pileup (1000 events per segment), with the tracking redone using the run3pp data
# poly-seeding chain (Fun4All_trackCaloQA_simPoly.C). sample = jet12 (default), jet20, jet30, jet40
# or jet50. Segments missing any of the five inputs are skipped.

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}/macros/detectors/sPHENIX/
export MYINSTALL=/sphenix/user/bkimelman/sPHENIX/install/

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
# v22: install_v22t (trackJetEEC build of libTrackCaloQA) first, so it wins over the copy in MYINSTALL
source /opt/sphenix/core/bin/setup_local.sh /sphenix/user/bkimelman/sPHENIX/install_v22t $MYINSTALL

echo "Done with setup"

first=$((10#$1))
nSeg=$((10#$2))
nEvents=${3:--1}
sample=${4:-jet12}
Sample="J${sample:1}"   # jet12 -> Jet12, as in the file names
sdir=$sample
prefilter=-1
if [[ $sample == mb ]]; then Sample=Detroit; sdir=detroit; prefilter=${MB_PREFILTER:--1}; fi  # v15: MB calo patch pre-filter off (noise-dominated)
jetPrefilter=-1
if [[ $sample == mb ]]; then jetPrefilter=${MB_JETPREFILTER:-9.5}; fi  # v18: calo jets before the tracking, keep events with a raw jet >= 9.5 GeV (lossless for raw >= 10)
N=/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/nopileup
# v16: PYTHIA8 Detroit MB with 200 kHz pile-up (no stitching; a mechanism test, kept apart from the summed sim)
if [[ $sample == mb200 ]]; then Sample=Detroit_200kHz; sdir=detroit_200khz; N=/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal; fi
# v19: the same pile-up MB with the raw-jet pre-filter and the MB truth stitching (truth lead jet < 10): low-truth jets with pile-up
if [[ $sample == mb200f ]]; then Sample=Detroit_200kHz; sdir=detroit_200khz; N=/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal; jetPrefilter=${MB_JETPREFILTER:-9.5}; fi
outDir=${5:?outDir required}
[[ $sample == mb200 ]] && outDir=${outDir/_nopileup/_pileup200khz}  # v16: the condor file names every sample *_nopileup
[[ $sample == mb200f ]] && outDir=${outDir/_nopileup/_pileup200khz_jetfilt}  # v19
writeDst=${6:-0}
mkdir -p $outDir

# sample stitching, identical to trackCaloQA_sim.sh (Jet Structure TG wiki)
case $sample in
    mb200) truthLo=-1; truthHi=-1; recoMax=-1; xsec=4.19734e+10 ;;  # v16: pile-up MB, all events (signal-collision xsec for the per-event normalisation)
    mb200f) truthLo=-1; truthHi=10; recoMax=-1; xsec=4.19734e+10 ;;  # v19: pile-up MB with the jet pre-filter, stitched as mb
    mb)    truthLo=-1; truthHi=10; recoMax=-1; xsec=4.19734e+10 ;;  # v15: PYTHIA8 Detroit MB, PHGenIntegral of 30 DST_TRUTH files; events with a truth jet >= 10 belong to jet10+
    jet10) truthLo=10; truthHi=14; recoMax=-1; xsec=4.009e+06 ;;   # v15: PHGenIntegral of 30 DST_TRUTH files; complete from truth 10 GeV
    jet12) truthLo=14; truthHi=21; recoMax=-1; xsec=1.4903e+06 ;;
    jet20) truthLo=21; truthHi=32; recoMax=59; xsec=6.2623e+04 ;;
    jet30) truthLo=32; truthHi=42; recoMax=72; xsec=2.5298e+03 ;;
    jet40) truthLo=42; truthHi=52; recoMax=-1; xsec=1.3553e+02 ;;
    jet50) truthLo=52; truthHi=-1; recoMax=-1; xsec=7.3113 ;;
    *) echo "unknown sample $sample"; exit 1 ;;
esac
echo "sample $sample: truth jet [$truthLo, $truthHi) GeV, reco max $recoMax GeV, xsec $xsec pb"

cd /sphenix/u/bkimelman/analysis/track_EEC/track_calo_QA/macros

tag=${sample}_${first}_${nSeg}
for t in truth trkrhit calo mbd truthjet; do rm -f filelists/v22_simPoly_${t}_${tag}.list; done

for i in $(seq $first $((first+nSeg-1))); do
    s=$(printf "%06d" $i)
    f_tru=$N/trkrhit/run0029/${sdir}/DST_TRUTH_pythia8_${Sample}-0000000029-${s}.root
    f_hit=$N/trkrhit/run0029/${sdir}/DST_TRKR_HIT_pythia8_${Sample}-0000000029-${s}.root
    f_calo=$N/calocluster/run0029/${sdir}/DST_CALO_CLUSTER_pythia8_${Sample}-0000000029-${s}.root
    f_mbd=$N/mbdepd/run0029/${sdir}/DST_MBD_EPD_pythia8_${Sample}-0000000029-${s}.root
    f_tj=$N/jets/run0029/${sdir}/DST_TRUTH_JET_pythia8_${Sample}-0000000029-${s}.root
    if [[ -f $f_tru && -f $f_hit && -f $f_calo && -f $f_mbd && -f $f_tj ]]; then
        echo $f_tru >> filelists/v22_simPoly_truth_${tag}.list
        echo $f_hit >> filelists/v22_simPoly_trkrhit_${tag}.list
        echo $f_calo >> filelists/v22_simPoly_calo_${tag}.list
        echo $f_mbd >> filelists/v22_simPoly_mbd_${tag}.list
        echo $f_tj >> filelists/v22_simPoly_truthjet_${tag}.list
    else
        echo "segment $i: missing input, skipped"
    fi
done

if [[ ! -f filelists/v22_simPoly_trkrhit_${tag}.list ]]; then echo "no complete segments"; exit 0; fi

dst=""
if [[ $writeDst == 1 ]]; then dst=$outDir/tracks/DST_TRACKS_POLY_${tag}.root; mkdir -p $outDir/tracks; fi

L=$PWD/filelists
# v22 (macros/v22_eec_plan.md): trackJetEEC in-jet track EEC + MBD-vertex cross-check; WITHQA=1 also runs trackCaloQA (v21 config) for the closure test
withQA=$([[ ${WITHQA:-0} == 1 ]] && echo true || echo false)
root -b -q full_v22/t1order/Fun4All_trackJetEEC_simPoly.C\(${nEvents},\"$L/v22_simPoly_truth_${tag}.list\",\"$L/v22_simPoly_trkrhit_${tag}.list\",\"$L/v22_simPoly_calo_${tag}.list\",\"$L/v22_simPoly_mbd_${tag}.list\",\"$L/v22_simPoly_truthjet_${tag}.list\",\"$outDir/trackCaloQA_simPoly_${tag}.root\",${truthLo},${truthHi},${recoMax},${xsec},\"${dst}\",false,true,-1,\"\",${prefilter},${jetPrefilter},\"$outDir/trackJetEEC_simPoly_${tag}.root\",${withQA}\)
