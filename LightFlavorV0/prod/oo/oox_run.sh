#!/bin/bash
# oox_run.sh LIST TAG : macros/oopilotx.C (crossings 1-359, z-matched vertices, O+O dE/dx bands) on the pilot segment list
E=/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209/analysis/LightFlavorV0; S=/sphenix/tg/tg01/hf/yezhenyu/Hadronization/LightFlavorV0_out/oo_ana591_2026p007
L=$1; TAG=$2; W=/tmp/yz_in/oox_$TAG; mkdir -p $W $S/data/check; cp $E/macros/oopilotx.C $E/macros/cutvars.h $E/macros/cuts.h $W/ 2>/dev/null; cp $E/macros/*.h $W/; cd $W
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.591 > /dev/null 2>&1; export LFV0_LOCKDIR=/sphenix/tg/tg01/hf/yezhenyu/Hadronization/LightFlavorV0_out/.locks CV_ETADAU=1.0 CV_PTDAU=0.15
F=/sphenix/tg/tg01/hf/yezhenyu/Hadronization/LightFlavorV0_frozen/in3_20261229
echo "OOXRUN $TAG $(date) list $L ($(wc -l < $L) segments) package $(git -C $E rev-parse --short HEAD) macro $(md5sum oopilotx.C | cut -c1-12)" > $W/run.txt
bash $F/util/rootslot.sh nice -n 19 root -l -b -q "oopilotx.C+(\"$L\",\"$E/config/oo_seedcls_edges.txt\",\"$W/o.txt\",\"$S/data/check/oox_$TAG.root\")" > $W/o.log 2>&1 < /dev/null; rc=$?
cat $W/run.txt $W/o.txt > $S/logs/oox_$TAG.txt 2>/dev/null; grep -m5 "error:\|\*\*\* Break\|Error in" $W/o.log | cut -c1-250 >> $S/logs/oox_$TAG.txt
echo "OOXRUN END $(date) rc $rc" >> $S/logs/oox_$TAG.txt; chmod go-rwx $S/logs/oox_$TAG.txt $S/data/check/oox_$TAG.root 2>/dev/null; touch /tmp/yz_in/oox_$TAG.done
