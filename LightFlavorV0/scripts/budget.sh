#!/bin/bash
# Systematic budget (python/sysbud.py) from the xs0 logs of the tags, the cut variations and the toys -> $SETDIR/sys/sysbud.{json,txt}
source "$(dirname "$0")/env.sh"; lfv0_root
lfv0_need $G/xs0_{s7,s7n25,s7n35,s7va,s6,s6p3,s6p5,s5,s7k0}.txt $G/cutsys6.txt $G/cls4m_s6t.txt $G/vtxtoy.txt || exit 1; lfv0_prov budget
cd $SETDIR/sys && ln -sfn ../logs logs && ln -sf $LFV0_PKG/macros/stardata.h stardata.h
lfv0_py $LFV0_PY sysbud.py > sysbud.txt 2> sysbud.err; rc=$?; echo "BUDGET rc $rc"; grep -A5 "== INTEGRATED x0" sysbud.txt; chmod go-rwx sysbud.*; exit $rc
