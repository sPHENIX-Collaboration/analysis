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

for i in {0..9}; do
        SEGMENT=`printf "%06d" $(( 10*PROCESS + i ))`

	INFILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBonly/DST/

	root -l -q -b Fun4All_TrackingEfficiencyDSTProcessing_MC.C\(\"${INFILE}\"\)
done
