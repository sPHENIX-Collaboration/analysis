#!/bin/bash
# Crossing-0 simulation, one Condor job: NEV PYTHIA8 inelastic p+p events, full Geant4 simulation and reconstruction with the
# production vertex-finder cuts (Fun4All_HFG_x0.C), TPC dead pads of run MRUN (masks of the embedding) and the static INTT
# dead half-ladders removed from the simulated hits (MaskSim.h, M = m; u = no masks); then simeff.C and pyev.C: per-event
# tree with the MBD emulation (bit 12), the found vertex and its silicon-seed count -> vertex efficiency of crossing 0.
# The simulation uses the MDC2 conditions tag. Its Acts material map and geometry configuration were replaced on 2026-12-15;
# the data productions (CDB tags 2026p005 / 2026p007) still use the previous payloads, so the job pins them: a private read
# directory with links to the previous cvmfs payloads, placed first in a copy of the nopayloadclient configuration.
# The job STOPS (rc 5, nothing kept) unless the simulation log shows the pinned files.
# Outputs are written in the job's scratch directory and copied at the end (util/localio.sh):
#   $SETDIR/x0/<card><M>_<MRUN>/{DST,logs}/   and   $SETDIR/x0/pe/I<M>/pe_<card>_<M>_<MRUN>_lambdaKshort_DST_<SEG>.root
# args: SEG CARD(det|cra|detv0|crav0) M(m|u) [NEV=1000] [MRUN=79516]
# [x0v0] detv0 / crav0: the same cards with the PYTHIA-level V0 filter of Fun4All_HFG_x0.C registered (X0V0TRIG = pT threshold,
# env X0V0PT, default 0.2 GeV/c): K0S / Lambda / Lambdabar / Xi / Omega with |eta| < 1.1, |y| < 0.6 -> crossing-0 PYTHIA V0 sample.
SEG=$1; CARD=$2; M=$3; NEV=${4:-1000}; MRUN=${5:-79516}
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
LFV0_PKG=${LFV0_PKG:-$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../.." && pwd)}
source $LFV0_PKG/scripts/env.sh
source $LFV0_PKG/util/localio.sh
CD=/cvmfs/sphenix.sdcc.bnl.gov/calibrations/sphnxpro/cdb
case $CARD in det|detv0) CF=steeringCards/pythia8_MB_Detroit_Tony_K0decay.cfg; S=0;; cra|crav0) CF=steeringCards/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg; S=1;; *) echo "job_x0.sh: card det|cra|detv0|crav0"; exit 2;; esac
case $CARD in *v0) export X0V0TRIG=${X0V0PT:-0.2};; *) unset X0V0TRIG;; esac
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/x0_$$}/w; mkdir -p $WK; cp -r $LFV0_PKG/prod/x0/* $LFV0_PKG/src/nsiseedtable/SiSeedCount.h $WK/; cd $WK; O=$SETDIR/x0/$CARD${M}_$MRUN
LOG=$(lio_outd $O/logs/log_$SEG.txt); t0=$(date +%s); st=0
echo "X0JOB $CARD$M seg $SEG nev $NEV release $REL_PROD masks of run $MRUN host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)${X0V0TRIG:+ V0 filter pT > $X0V0TRIG}" > $LOG
pin() { mkdir -p $WK/cdbold/$(dirname $1); ln -sfn $CD/$2 $WK/cdbold/$1; [ -s $CD/$1 ] && [ -s $CD/$2 ]; }
pin ACTSMATERIALMAP/44/1e/441e50febf2355f954338b6e4434be27_sphenix-mm-acts-ifcboundary-allnecorr.json ACTSMATERIALMAP/66/26/66263a790e1bf7776296f6e5e815c295_sphenix-mm-acts-material-actsv45.0.0.json &&
  pin ACTSGEOMETRYCONFIG/9d/a1/9da186e77b97891e731bc2ad435486d6_tgeo-sphenix-mms-ifcboundary.json ACTSGEOMETRYCONFIG/79/0e/790e3c6de619a65cce779262022539b1_tgeo-sphenix-mms-actsv45.0.0.json ||
  { echo "X0JOB STOP payload file missing on cvmfs" >> $LOG; lio_flush; exit 5; }
if [ $M = m ]; then export SIMTPCDEAD=$SHAREDIR/masks/tpcdead_$MRUN.txt SIMINTTDEAD=$WK/inttdead_static.txt
  [ -s $SIMTPCDEAD ] || { echo "X0JOB STOP no TPC mask $SIMTPCDEAD" >> $LOG; lio_flush; exit 2; }; fi
( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
  sed "s|\"read_dir_list\": *\[|\"read_dir_list\": [\"$WK/cdbold/\", |" $NOPAYLOADCLIENT_CONF > $WK/cdb_old.json; export NOPAYLOADCLIENT_CONF=$WK/cdb_old.json
  root -l -q -b "Fun4All_HFG_x0.C(\"$SEG\",\"$CF\",$NEV,\"$WK/out/\")" > sim.log 2>&1; echo "SIM rc $? wall $(($(date +%s) - t0)) s" ) >> $LOG
grep -v "MASKSIM END" sim.log | grep -m5 "MASKSIM\|error:\|\*\*\* Break" | cut -c1-200 >> $LOG; grep -m1 "MASKSIM END" sim.log >> $LOG
[ -n "$X0V0TRIG" ] && { grep -m1 "^X0V0TRIG" sim.log >> $LOG || { echo "X0JOB STOP V0 filter requested but not registered" >> $LOG; lio_flush; exit 6; }; }
grep -m2 "Using Acts material file\|Using Acts TGeoResponse file" sim.log | sed "s|$WK|WK|; s|^|PIN |" | cut -c1-200 >> $LOG
[ "$(grep -c "^PIN Using Acts .* file : WK/cdbold/" $LOG)" = 2 ] || { echo "X0JOB STOP Acts payloads not pinned" >> $LOG; grep -m4 "Using Acts" sim.log | cut -c1-250 >> $LOG; tail -15 sim.log | cut -c1-250 >> $LOG; lio_flush; exit 5; }
D=$WK/out/DST/lambdaKshort_DST_$SEG.root; [ -s $D ] || { echo "X0JOB STOP no DST" >> $LOG; tail -20 sim.log | cut -c1-250 >> $LOG; lio_flush; exit 3; }
OUT=$(lio_outd $SETDIR/x0/pe/I$M/pe_${CARD}_${M}_${MRUN}_lambdaKshort_DST_$SEG.root)
( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
  root -l -b -q "simeff.C(\"$D\",\"$WK/simeff_$SEG.root\",\"${CARD}${M}_$SEG\")" 2>&1 | grep "SIMEFF\| error"
  root -l -b -q "pyev.C(\"$D\",\"\",\"\",\"$OUT\",$S)" 2>&1 | grep "PYEV\|rror" | head -3 ) >> $LOG
[ -s $OUT ] || st=4
echo "DST bytes $(stat -c %s $D)" >> $LOG; mv $D $(lio_outd $O/DST/lambdaKshort_DST_$SEG.root) || st=1
echo "X0JOB END $CARD$M $SEG rc $st wall $(($(date +%s) - t0)) s" >> $LOG; lio_flush || st=1; exit $st
