#!/bin/bash
# LaTeX tables and number macros of the s7 sections -> $SETDIR/analysis_note/tables/ (mk_s7.py, mk_cls7.py, mk_sys7.py)
source "$(dirname "$0")/env.sh"; lfv0_root; lfv0_need $SETDIR/sys/sysbud.json $G/xs0_s6v.txt $PIDEFF_LOG || exit 1; lfv0_prov tables
ln -sf $PIDEFF_LOG $G/pideff7.txt; for f in yields ratios; do ln -sf $SETDIR/figures/xs0_s7/cls4m_s7_$f.root $SETDIR/cls/cls4m_s7_$f.root; done
st=0; for s in mk_s7.py mk_cls7.py mk_sys7.py; do lfv0_py $LFV0_PY $s > $G/$s.txt 2>&1; rc=$?; echo "TABLES $s rc $rc"; [ $rc -eq 0 ] || st=1; done
ls $SETDIR/analysis_note/tables | tr '\n' ' '; echo; chmod -R go-rwx $SETDIR/analysis_note; exit $st
