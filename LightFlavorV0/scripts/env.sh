# Sourced by every stage script: package location, configuration, result-set directory, helpers.
LFV0_PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source $LFV0_PKG/config/lfv0.cfg
[ -f $LFV0_PKG/config/sets/$LFV0_SET.cfg ] || { echo "LFV0: no config/sets/$LFV0_SET.cfg"; exit 2; }
SETDIR=$LFV0_OUT/$LFV0_SET; G=$SETDIR/logs
mkdir -p $LFV0_OUT $SETDIR/{logs,figures,cls,sys,bmnsi,pyrun,analysis_note/tables} && chmod go-rwx $LFV0_OUT $SETDIR
unset ETADAU PTDAU PTKMIN PTLMIN V0EVPT DENETA
source $LFV0_PKG/config/sets/$LFV0_SET.cfg
# selection and range settings of the set, read by macros/cutvars.h: daughter |eta| cut CV_ETADAU (unset = no cut), daughter pT cut CV_PTDAU
# (unset = 0.2), lowest pT edge of the K0S and Lambda / Lambda-bar spectra CV_PTKMIN, CV_PTLMIN (unset = 0.3, 0.6)
for _v in ETADAU PTDAU PTKMIN PTLMIN; do if [ -n "${!_v}" ]; then export CV_$_v=${!_v}; else unset CV_$_v; fi; done; unset _v
# "V0 event" pT threshold of the vertex efficiency (prod/x0/pyev.C reads PYEV_V0PT; unset = 0.3)
if [ -n "$V0EVPT" ]; then export PYEV_V0PT=$V0EVPT; else unset PYEV_V0PT; fi
# |eta| requirement on the generated V0 of the efficiency denominator (macros/embeff.C reads EMBEFF_DENETA; unset = 1.0, 0 = none)
if [ -n "$DENETA" ]; then export EMBEFF_DENETA=$DENETA; else unset EMBEFF_DENETA; fi
export LFV0_LABEL="$LABEL" LFV0_LOCKDIR LFV0_NROOT LFV0_PY
RS="bash $LFV0_PKG/util/rootslot.sh nice -n 19"
lfv0_root() { source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA > /dev/null 2>&1; }
# private work directory with the macros (ACLiC libraries are built there, never in the clone)
lfv0_work() { local w=$LFV0_SCRATCH/$LFV0_SET/$1; mkdir -p $w && chmod 700 $LFV0_SCRATCH && cp $LFV0_PKG/macros/* $w/ && { [ -z "$PID7EFF_H" ] || cp $PID7EFF_H $w/pid7eff.h; } && echo $w; }
# one line per stage run: what code and release made the outputs
lfv0_prov() { local c=$(git -C $LFV0_PKG rev-parse --short HEAD 2>/dev/null); git -C $LFV0_PKG status --porcelain -- $LFV0_PKG 2>/dev/null | grep -q . && c="$c+modified"
  echo "PROV $(date '+%F %T') stage $1 set $LFV0_SET host $(hostname -s) release $REL_ANA root $(root-config --version 2>/dev/null) package ${c:-not-in-git} $2" >> $G/provenance.txt; }
# python/<script> is run from $SETDIR/pyrun (the table scripts take the set directory from their own location);
# the label of the run sample ("18 runs" in the scripts) is replaced by LABEL of the set
lfv0_py() { local py=$1 s=$2; shift 2; sed "s/18 runs/$LABEL/g" $LFV0_PKG/python/$s > $SETDIR/pyrun/$s && $py $SETDIR/pyrun/$s "$@"; }
lfv0_need() { local f; for f in "$@"; do [ -e "$f" ] || { echo "LFV0: missing input $f"; return 1; }; done; }
