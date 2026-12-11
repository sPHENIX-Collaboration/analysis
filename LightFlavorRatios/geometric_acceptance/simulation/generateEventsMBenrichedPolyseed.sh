#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n ana581

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

export SPHENIX=${HOME}
export MYINSTALL=$SPHENIX/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH

#source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL

root -l -q -b Fun4All_HFG_MBenriched_polyseed.C\(\"$1\",\"lambdaKshort\"\)

#root.exe -q -b Fun4All_HFG.C\(\"$1\",\"cascade\"\)
#root.exe -q -b Fun4All_HFG.C\(\"$1\"\)
#root.exe -q -b Fun4All_HFG.C\(\"$1\",\"Lambda2ppi\"\)
#root.exe -q -b Fun4All_HFG.C\(\"$1\",\"Lambdabar2ppi\"\)
echo Script done
