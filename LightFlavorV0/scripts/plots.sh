#!/bin/bash
# Final figures (matplotlib): cross sections vs STAR with the budget (sys/), class plots (cls/), (L+Lb)/2K0S vs <N_Si> (bmnsi/).
# Needs $LFV0_PYPLOT (python with numpy, uproot, matplotlib; scripts/setup_python.sh makes one).
source "$(dirname "$0")/env.sh"
$LFV0_PYPLOT -c "import numpy, uproot, matplotlib" 2> /dev/null || { echo "PLOTS: $LFV0_PYPLOT lacks numpy/uproot/matplotlib (run scripts/setup_python.sh or set LFV0_PYPLOT)"; exit 3; }
lfv0_need $SETDIR/sys/sysbud.json $SETDIR/figures/xs0_s7/cls4m_s7_yields.root || exit 1; lfv0_prov plots; st=0
run() { lfv0_py $LFV0_PYPLOT "$@" >> $G/plots.txt 2>&1 || { echo "PLOTS $* failed"; return 1; }; }
: > $G/plots.txt
cd $SETDIR/sys && ln -sfn ../logs logs && ln -sf $LFV0_PKG/macros/stardata.h . && run sysplot5.py && run sysplot6.py || st=1
cd $SETDIR/cls && ln -sf $LFV0_PKG/macros/stardata.h . && ln -sf ../sys/sysbud.json . && for f in yields ratios; do ln -sf $SETDIR/figures/xs0_s7/cls4m_s7_$f.root .; done
for e in "" ALLONLY=1 NOSTAR=1 NOSTARSYS=1 OVL=1 "ALLONLY=1 OVL=1" "NOSTAR=1 OVL=1" "NOSTARSYS=1 OVL=1" COMBO=1; do ( [ -z "$e" ] || export $e; run clsplot.py ) || st=1; done
cd $SETDIR/bmnsi && for r in $BMNSI_RANGES; do (export PTA=${r%:*} PTB=${r#*:}; run bmnsi.py) || st=1; done
echo "PLOTS png: sys $(ls $SETDIR/sys/*.png 2> /dev/null | wc -l) cls $(ls $SETDIR/cls/*.png 2> /dev/null | wc -l) bmnsi $(ls $SETDIR/bmnsi/*.png 2> /dev/null | wc -l) status $st"
chmod -R go-rwx $SETDIR/sys $SETDIR/cls $SETDIR/bmnsi; exit $st
