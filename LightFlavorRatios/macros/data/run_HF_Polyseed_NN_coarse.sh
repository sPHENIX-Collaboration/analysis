#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n ana581

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

export SPHENIX=${HOME}
export MYINSTALL=$SPHENIX/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH

PROCESS=$1
RUN_NUMBER=$2

for i in {0..9}; do
	RUN_NUMBER_FMT=`printf "%08d" $RUN_NUMBER`
        SEGMENT=`printf "%05d" $(( 10*PROCESS + i ))`
        INFILE=DST_TRKR_TRACKS_run3pp_ana581_2026p005_v001-$RUN_NUMBER_FMT-$SEGMENT.root

	root -l -q -b Fun4All_HF_Polyseed_NN_coarse.C\(-1,\"$INFILE\"\)
done
