#!/bin/bash
# args: runnumber segment prod type. Covers track segments segment..segment+99 and calo segment segment/100

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}/macros/detectors/sPHENIX/
export MYINSTALL=/sphenix/user/bkimelman/sPHENIX/install/

# pinned: ana.582 core libs need a newer libtrack than the one in MYINSTALL
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
# v22: install_v22 (trackJetEEC build of libTrackCaloQA) first, so it wins over the copy in MYINSTALL
source /opt/sphenix/core/bin/setup_local.sh /sphenix/user/bkimelman/sPHENIX/install_v22 $MYINSTALL

echo "Done with setup"

runnumber=$1
segment=$((10#$2))
prod=$3
type=$4

runShort=$(($1/100))

cd /sphenix/u/bkimelman/analysis/track_EEC/track_calo_QA/macros

trackList=filelists/v22_ana585_data_tracklist_${runnumber}_${segment}.list
caloList=filelists/v22_ana585_data_calolist_${runnumber}_${segment}.list
seedList=filelists/v22_ana585_data_seedlist_${runnumber}_${segment}.list
rm -f $trackList $caloList $seedList

for i in $(seq $segment $((segment+99)));
do
    trackFile=/sphenix/lustre01/sphnxpro/production/${type}/physics/${prod}/DST_TRKR_TRACKS/${runnumber}/DST_TRKR_TRACKS_${type}_${prod}-000${runnumber}-$(printf "%05d" $i).root  # ana585: one directory per run
    seedFile=${trackFile//DST_TRKR_TRACKS/DST_TRKR_SEED}
    if [ -f "$trackFile" ] && [ -f "$seedFile" ];  # ana585: tracks and seeds in separate DSTs
    then
        echo $trackFile >> $trackList
        echo $seedFile >> $seedList
    fi
done
caloFile=/sphenix/lustre01/sphnxpro/production/${type}/physics/pro001_2025p012_v001/DST_JETCALO/run_000${runShort}00_000$((runShort+1))00/DST_JETCALO_${type}_pro001_2025p012_v001-000${runnumber}-$(printf "%05d" $((segment/100))).root

if [ -f "$caloFile" ];
then
    echo $caloFile >> $caloList
fi

# v22 on ana585_2026p006 (new tracking alignment, poly seeding with sector-edge clusters out of the seed fit), same golden segments; calo unchanged. v22 (macros/v22_eec_plan.md): trackJetEEC in-jet track EEC, nominal + MBD-vertex cross-check; WITHQA=1 also runs trackCaloQA (v21 config) for the closure test
nEv=${NEVENTS:--1}
V22=${V22BASE:-/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v22_eec}
withQA=$([[ ${WITHQA:-0} == 1 ]] && echo true || echo false)
root -b -q full_v22/Fun4All_trackJetEEC_data_ana585.C\(${nEv},${runnumber},${segment},\"$PWD/$trackList\",\"$PWD/$caloList\",\"trackCaloQA\",\"$V22/data_Jet10MBD_ana585\",false,true,\"/sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/macros/full_v22/OHCAL_JET_TIME_FracCorr_Fit_Run25_pp_fitfinal_pol4.root\",-1,\"\",${withQA},\"$PWD/$seedList\"\)
