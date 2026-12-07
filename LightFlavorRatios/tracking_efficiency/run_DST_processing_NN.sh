#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

export SPHENIX=${HOME}
export MYINSTALL=$SPHENIX/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH

PROCESS=$1
PRODTAG=$2
RUNNUMBER=$3
RUNNUMBER_LO=$4
RUNNUMBER_HI=$5

RUNNUMBER_STR=`printf "%08d" ${RUNNUMBER}`
RUNNUMBER_LO_STR=`printf "%08d" ${RUNNUMBER_LO}`
RUNNUMBER_HI_STR=`printf "%08d" ${RUNNUMBER_HI}`

for i in {0..9}; do
        SEGMENT=`printf "%05d" $(( 10*PROCESS + i ))`

	INFILE=/sphenix/lustre01/sphnxpro/production/run3pp/physics/${PRODTAG}/DST_TRKR_TRACKS/run_${RUNNUMBER_LO_STR}_${RUNNUMBER_HI_STR}/DST_TRKR_TRACKS_run3pp_${PRODTAG}-${RUNNUMBER_STR}-${SEGMENT}.root

	root -l -q -b Fun4All_TrackingEfficiencyDSTProcessing_NN.C\(\"${INFILE}\"\)
done
