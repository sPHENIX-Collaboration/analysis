#!/bin/bash
# args: runnumber segment prod type. Covers track segments segment..segment+99 and calo segment segment/100

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}/macros/detectors/sPHENIX/
export MYINSTALL=/sphenix/user/bkimelman/sPHENIX/install/

# pinned: ana.582 core libs need a newer libtrack than the one in MYINSTALL
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

echo "Done with setup"

runnumber=$1
segment=$((10#$2))
prod=$3
type=$4

runShort=$(($1/100))

cd /sphenix/u/bkimelman/analysis/track_EEC/track_calo_QA/macros

trackList=filelists/data_tracklist_${runnumber}_${segment}.list
caloList=filelists/data_calolist_${runnumber}_${segment}.list
rm -f $trackList $caloList

for i in $(seq $segment $((segment+99)));
do
    trackFile=/sphenix/lustre01/sphnxpro/production/${type}/physics/${prod}/DST_TRKR_TRACKS/run_000${runShort}00_000$((runShort+1))00/DST_TRKR_TRACKS_${type}_${prod}-000${runnumber}-$(printf "%05d" $i).root
    if [ -f "$trackFile" ];
    then
        echo $trackFile >> $trackList
    fi
done
caloFile=/sphenix/lustre01/sphnxpro/production/${type}/physics/pro001_2025p012_v001/DST_JETCALO/run_000${runShort}00_000$((runShort+1))00/DST_JETCALO_${type}_pro001_2025p012_v001-000${runnumber}-$(printf "%05d" $((segment/100))).root

if [ -f "$caloFile" ];
then
    echo $caloFile >> $caloList
fi

root -b -q Fun4All_trackCaloQA_data.C\(-1,${runnumber},${segment},\"$PWD/$trackList\",\"$PWD/$caloList\",\"trackCaloQA\",\"/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_ohtest/data_Jet10MBD_ana581\"\)
