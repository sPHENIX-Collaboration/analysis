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
case $CARD in det|detv0) CF=steeringCards/pythia8_MB_Detroit_Tony_K0decay.cfg; S=0;; cra|crav0) CF=steeringCards/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg; S=1;;
  hij_*|hijv0_*|hijl_*) CF=none; S=2; IFS=_ read -r HK HC0 HC1 <<< "$CARD";;  # [x0hij] HIJING O+O, MBD centile HC0-HC1
  *) echo "job_x0.sh: card det|cra|detv0|crav0|hij_<lo>_<hi>|hijv0_<lo>_<hi>|hijl_<lo>_<hi>"; exit 2;; esac
# [x0z] PYTHIA cards: vertex z flat within +-X0ZFLAT (10 cm), x/y Gaussian 120 um about the p+p data beam spot X0BEAMXY
#   (-0.078,0.144 cm, 18 runs of ana591_2026p007); X0ZFLAT=0 = Gaussian beam settings of G4_Input.C (z sigma 16 cm)
case $CARD in hij*) ;; *) if [ "${X0ZFLAT:-10}" != 0 ]; then export X0ZFLAT=${X0ZFLAT:-10} X0BEAMXY=${X0BEAMXY:--0.078,0.144}; else unset X0ZFLAT X0BEAMXY; fi;; esac
case $CARD in hij*) unset X0V0TRIG;; *v0) export X0V0TRIG=${X0V0PT:-0.2};; *) unset X0V0TRIG;; esac
SHAREDIR=${SHAREDIR:-/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared}  # [x0hij] not in the O+O set cfg
WK=${_CONDOR_SCRATCH_DIR:-$LFV0_SCRATCH/x0_$$}/w; mkdir -p $WK; cp -r $LFV0_PKG/prod/x0/* $LFV0_PKG/src/nsiseedtable/SiSeedCount.h $WK/; cd $WK; O=$SETDIR/x0/$CARD${M}_$MRUN
LOG=$(lio_outd $O/logs/log_$SEG.txt); t0=$(date +%s); st=0
echo "X0JOB $CARD$M seg $SEG nev $NEV release $REL_PROD masks of run $MRUN host $(hostname) package $(git -C $LFV0_PKG rev-parse --short HEAD 2> /dev/null)${X0V0TRIG:+ V0 filter pT > $X0V0TRIG}" > $LOG
pin() { mkdir -p $WK/cdbold/$(dirname $1); ln -sfn $CD/$2 $WK/cdbold/$1; [ -s $CD/$1 ] && [ -s $CD/$2 ]; }
pin ACTSMATERIALMAP/44/1e/441e50febf2355f954338b6e4434be27_sphenix-mm-acts-ifcboundary-allnecorr.json ACTSMATERIALMAP/66/26/66263a790e1bf7776296f6e5e815c295_sphenix-mm-acts-material-actsv45.0.0.json &&
  pin ACTSGEOMETRYCONFIG/9d/a1/9da186e77b97891e731bc2ad435486d6_tgeo-sphenix-mms-ifcboundary.json ACTSGEOMETRYCONFIG/79/0e/790e3c6de619a65cce779262022539b1_tgeo-sphenix-mms-actsv45.0.0.json ||
  { echo "X0JOB STOP payload file missing on cvmfs" >> $LOG; lio_flush; exit 5; }
# [x0hij] HIJING: events of HepMC file k = SEG mod 100 (continuing in file k+50), from offset (SEG / 100) x 10000, MBD centile HC0-HC1
#   of the official simulation (tables $SHAREDIR/hijing); hijv0 also requires a trigger particle as the PYTHIA V0 embedding (prod/emb/pyv0_*.cfg): X0HIJ_PIDS (310 3122 -3122) with
#   pT > X0HIJ_PTMIN (0.0), |y| < X0HIJ_YMAX (1.1), any status (pilot 1060299: 3122 -3122, pT > 0.6, |y| < 0.5);
#   hijl (Lambda-enriched set): a Lambda / Lambda-bar with pT > X0HIJL_PTMIN (0.3), |y| < X0HIJL_YMAX (0.6), any status
unset X0HEPMC; if [ -n "$HK" ]; then HD=${HIJ_DIR:-/sphenix/lustre01/sphnxpro/mdc2/sHijing_HepMC/OO}; k=$((10#$SEG % 100)); k2=$(((k + 50) % 100))
  HF=$HD/sHijing_OO_0_15fm-0000000001-$(printf %05d $k).hepmc.gz,$HD/sHijing_OO_0_15fm-0000000001-$(printf %05d $k2).hepmc.gz; HO=$(((10#$SEG / 100) * 10000))
  HTR=""; HPT=0.0; HY=1.1; case $HK in hijv0) HTR="${X0HIJ_PIDS:-310 3122 -3122}"; HPT=${X0HIJ_PTMIN:-0.0}; HY=${X0HIJ_YMAX:-1.1};;
    hijl) HTR="3122 -3122"; HPT=${X0HIJL_PTMIN:-0.3}; HY=${X0HIJL_YMAX:-0.6};; esac; HSEL=$WK/hijsel_$SEG.txt
  python3 $WK/hijsel.py $HF $WK/hij.dat $HSEL $HO $NEV 0 100 "$HTR" $HPT $HY $SHAREDIR/hijing $HC0 $HC1 > $WK/hijsel.log 2>&1; r=$?; cat $WK/hijsel.log | cut -c1-250 >> $LOG
  if [ "${X0ZFLAT:-10}" != 0 ]; then export X0ZFLAT=${X0ZFLAT:-10} X0BEAMXY=${X0BEAMXY:--0.051,0.134}; else unset X0ZFLAT X0BEAMXY; fi  # [x0hij] z flat +-10 cm, x/y about the O+O beam spot
  [ $r = 0 ] || { echo "X0JOB STOP hijsel rc $r" >> $LOG; lio_flush; exit 7; }; export X0HEPMC=$WK/hij.dat; cp $HSEL $(lio_outd $O/logs/hijsel_$SEG.txt); fi
if [ $M = m ]; then export SIMTPCDEAD=$SHAREDIR/masks/tpcdead_$MRUN.txt SIMINTTDEAD=$WK/inttdead_static.txt
  [ -s $SIMTPCDEAD ] || { echo "X0JOB STOP no TPC mask $SIMTPCDEAD" >> $LOG; lio_flush; exit 2; }; fi
( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
  sed "s|\"read_dir_list\": *\[|\"read_dir_list\": [\"$WK/cdbold/\", |" $NOPAYLOADCLIENT_CONF > $WK/cdb_old.json; export NOPAYLOADCLIENT_CONF=$WK/cdb_old.json
  root -l -q -b "Fun4All_HFG_x0.C(\"$SEG\",\"$CF\",$NEV,\"$WK/out/\")" > sim.log 2>&1; echo "SIM rc $? wall $(($(date +%s) - t0)) s" ) >> $LOG
grep -v "MASKSIM END" sim.log | grep -m5 "MASKSIM\|error:\|\*\*\* Break" | cut -c1-200 >> $LOG; grep -m1 "MASKSIM END" sim.log >> $LOG
[ -n "$X0ZFLAT" ] && { grep -m1 "^X0ZFLAT" sim.log >> $LOG || { echo "X0JOB STOP flat z requested but not applied" >> $LOG; lio_flush; exit 6; }; }
[ -n "$X0V0TRIG" ] && { grep -m1 "^X0V0TRIG" sim.log >> $LOG || { echo "X0JOB STOP V0 filter requested but not registered" >> $LOG; lio_flush; exit 6; }; }
grep -m2 "Using Acts material file\|Using Acts TGeoResponse file" sim.log | sed "s|$WK|WK|; s|^|PIN |" | cut -c1-200 >> $LOG
[ "$(grep -c "^PIN Using Acts .* file : WK/cdbold/" $LOG)" = 2 ] || { echo "X0JOB STOP Acts payloads not pinned" >> $LOG; grep -m4 "Using Acts" sim.log | cut -c1-250 >> $LOG; tail -15 sim.log | cut -c1-250 >> $LOG; lio_flush; exit 5; }
D=$WK/out/DST/lambdaKshort_DST_$SEG.root; [ -s $D ] || { echo "X0JOB STOP no DST" >> $LOG; tail -20 sim.log | cut -c1-250 >> $LOG; lio_flush; exit 3; }
OUT=$(lio_outd $SETDIR/x0/pe/I$M/pe_${CARD}_${M}_${MRUN}_lambdaKshort_DST_$SEG.root)
( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
  root -l -b -q "simeff.C(\"$D\",\"$WK/simeff_$SEG.root\",\"${CARD}${M}_$SEG\")" 2>&1 | grep "SIMEFF\| error"
  root -l -b -q "pyev.C(\"$D\",\"\",\"\",\"$OUT\",$S)" 2>&1 | grep "PYEV\|rror" | head -3 ) >> $LOG
[ -s $OUT ] || st=4
# [x0hij] data-stage KFParticle (prod/data macro and selection) on the simulation DST, pinned payloads, CDB tag MDC2
if [ -n "$HK" ]; then KO=$SETDIR/x0/kfp/$CARD${M}_$MRUN; ( source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1; export NOPAYLOADCLIENT_CONF=$WK/cdb_old.json
  mkdir -p $WK/kf && cd $WK/kf && cp $LFV0_PKG/prod/data/Fun4All_HF_Polyseed.C $LFV0_PKG/prod/data/HF_selections_Oct26.C . && KIN=DST_TRACKS_sHijing_OO_x0hij-0000000035-$(printf %06d $((10#$SEG))).root && ln -sf $D $KIN
  unset LFV0_SEEDDST LFV0_NNMAP LFV0_REVERTEX; t1=$(date +%s); LFV0_CDBTAG=MDC2 root -l -q -b "Fun4All_HF_Polyseed.C(-1,\"$KIN\",\"$WK/kout/\",0)" > kfp.txt 2>&1; echo "KFP rc $? wall $(($(date +%s) - t1)) s $(grep -c "LFV0 SIM" kfp.txt) sim-mode line"
  fp=$(find $WK/kout -name "*pipi_reco*.root" | head -1); fl=$(find $WK/kout -name "*ppi_reco*.root" | grep -v pipi | head -1)
  [ -n "$fp" ] && cp $fp $(lio_outd $KO/kfp_pipi_$SEG.root); [ -n "$fl" ] && cp $fl $(lio_outd $KO/kfp_ppi_$SEG.root); z1=$(grep -c "pipi_reco finished. Number of candidates: 0$" kfp.txt); z2=$(grep -c "ppi_reco finished. Number of candidates: 0$" kfp.txt); echo "KFP ntuples pipi $([ -n "$fp" ] && echo ok || echo none) ppi $([ -n "$fl" ] && echo ok || echo none) (0-candidate modules: pipi $z1 ppi $z2; KFParticle writes no file then)"
  { [ -n "$fp" ] || [ $z1 = 1 ]; } && { [ -n "$fl" ] || [ $z2 = 1 ]; } ) >> $LOG || st=8
  grep -q "^KFP rc 0" $LOG || st=8; fi
echo "DST bytes $(stat -c %s $D)" >> $LOG; mv $D $(lio_outd $O/DST/lambdaKshort_DST_$SEG.root) || st=1
echo "X0JOB END $CARD$M $SEG rc $st wall $(($(date +%s) - t0)) s" >> $LOG; lio_flush || st=1; exit $st
