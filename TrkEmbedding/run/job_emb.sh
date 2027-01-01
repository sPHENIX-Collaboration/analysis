#!/bin/bash
# Embedding of single particles into run-3 p+p (run3pp, e.g. 79516) or O+O (run3oo, e.g. 82690) data, with dead-channel
# masking of the embedded hits. The collision system is taken from the config (SYSTEM = auto | pp | oo; auto = whichever
# of run3pp / run3oo has the DST_COMBINED segment). If the reconstruction release has no production DST_TRKR_TRACKS for
# the segment yet, the data vertices come from a pre-pass (track fit of the production DST_TRKR_SEED, or a data-only
# reconstruction of the chunk; same macros as pass 2).
# Species, generated pT and rapidity ranges come from the config file (default config/emb.cfg). One species per chunk,
# rotating with (SEG + CHUNK) % N over the SPECIES list. Per data event: one particle at the crossing-0 vertex (bit-12
# events, crossing-0 vertex with most tracks) and one at a crossing-1..359 vertex (random vertex with >= 2 tracks). pT
# and rapidity flat.
#   V0s (Kshort, Lambda, Lambda_bar): decayed by hand into the charged channel (V0DecayGen.h), true L_xy <= LXY;
#     -> KFParticle (data macro, no momentum-scale correction) + V0 efficiency (effemb3t.C)
#   charged tracks (pi+, pi-, K+, K-, proton, antiproton): Geant4 primaries at the vertex (Geant4 decays pi/K in
#     flight);
#     -> single-track efficiency (trkeff.C, truth-matched fitted tracks, quality MVTX>=1, INTT>=1, TPC>=20)
# PYTHIA mode (XING_X = pythia_mb | pythia_v0 in the config): no particle at crossing 0 and SPECIES is ignored; one
# PYTHIA8 p+p event (200 GeV; inelastic, or with at least one trigger particle) at the crossing-1..359 vertex. Analysis:
# KFParticle, V0 efficiency (effemb3t.C) and single-track efficiency of the charged primaries (trkeff.C), truth from the
# Geant4 truth of the event (g4side.C).
# [emb-hf] samples of the heavy-flavour analyses: species Kshort_hf (K0S -> pi+ pi-, decay length not truncated, Ks
#   channel of the charm candidate macro, effKs.C); XING_X = pythia_sig (a PYTHIA8 event with the chunk's species,
#   Dplus or Kshort_hf, decayed by PYTHIA; truth from the event record; analysis as for the species); PY_PLACE = extra
#   (the PYTHIA event of any PYTHIA mode as an additional collision instead of at a data vertex of the event).
# [emb-hij] HIJING modes for O+O runs (XING_X = hijing_mb | hijing_v0 | hijing_sig | hijing_pysig): one event of the
#   official O+O HIJING sample per data event at crossing 1-359, selected by centrality (HIJ_CENT, sim/hijsel.py):
#   alone, with a V0 trigger, with one decay of the chunk's species, or with a PYTHIA8 signal event at the same vertex.
# Steps: [vertex pre-pass if no production tracks] -> vertex dump (REL_ANA) -> pass 1 x2 (sim1_v2l.C, REL_SIM, run
# CDB/readout, static TPC distortion map, silicon hit shift) -> pass 2 (poly + EmbMerge3.h: TPC dead pads + INTT dead
# half-ladders masked; jobc; REL_RECO, macros of the matching data production, reco/prod_<release>_<tag>) -> analysis
# (REL_ANA).
# Releases default to ana.591 (config REL_RECO / REL_SIM / REL_ANA).
# All outputs (incl. sim and embedded DSTs) are written on the worker scratch disk and copied to $T/out/<RUN>/<tag> at
#   the end.
# args: RUN SEG CHUNK NEV [CONFIG=config/emb.cfg] [SHIFT]   (TPC merge shift: config TPCSHIFT > SHIFT >
#   tables/tpcshift_<tag>.txt > 7)

# ==================================================================================================
# 1. Arguments, package directory and configuration
# ==================================================================================================
RUN=$1
SEG=$2
CH=$3
N=$4
# package directory: EMBTOP (set by the Condor submit file), else the parent of this script's directory
T=${EMBTOP:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/..}
T=$(cd "$T" 2>/dev/null && pwd)
[ -n "$T" ] && [ -s "$T/config/emb.cfg" ] || {
  echo "EMBJOB STOP: package directory not found (EMBTOP='$EMBTOP'); submit with the .job file of the package or set EMBTOP"
  exit 2
}
CFG=${5:-config/emb.cfg}
SH=${6:-7}
case "$CFG" in /*) ;; *) [ -s "$CFG" ] && CFG=$(readlink -f "$CFG") || CFG=$T/$CFG ;; esac # config file: absolute, relative to the current directory, or relative to the package
export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}
source $T/util/localio.sh
source $CFG || {
  echo "EMBJOB STOP: cannot read config $CFG"
  exit 2
}
[ -n "$TPCSHIFT" ] && SH=$TPCSHIFT # config override of the sim TPC time-bin shift (diagnostics)

# ==================================================================================================
# 2. Species of this chunk and its kinematic range
# ==================================================================================================
read -r -a SPL <<<"$SPECIES"
NSP=${#SPL[@]}
[ $NSP -gt 0 ] || {
  echo "EMBJOB STOP: empty SPECIES in $CFG"
  exit 2
}
SPN=${SPL[$(((SEG + CH) % NSP))]}
case "$SPN" in
  pi+)
    PID=211
    KEY=pip
    KIND=trk
    ;;
  pi-)
    PID=-211
    KEY=pim
    KIND=trk
    ;;
  K+)
    PID=321
    KEY=Kp
    KIND=trk
    ;;
  K-)
    PID=-321
    KEY=Km
    KIND=trk
    ;;
  proton)
    PID=2212
    KEY=proton
    KIND=trk
    ;;
  antiproton)
    PID=-2212
    KEY=antiproton
    KIND=trk
    ;;
  Kshort)
    PID=310
    KEY=Kshort
    KIND=v0
    ;;
  Lambda)
    PID=3122
    KEY=Lambda
    KIND=v0
    ;;
  Lambda_bar)
    PID=-3122
    KEY=Lambda_bar
    KIND=v0
    ;;
  # [emb-charm] open charm, both charges: DMODE = generator mode (DDecayGen3.h), KCH = KFParticle channel
  #   (Fun4All_charm_KFP.C), ETRK = daughter-track prefixes for effD2.C
  Dplus)
    PID=411
    KEY=Dplus
    KIND=charm
    DMODE=dplus
    KCH=Dplus
    ETRK="track_1_,track_2_,track_3_"
    ;; # D+- -> K-+ pi+- pi+- (phase space)
  D0)
    PID=421
    KEY=D0
    KIND=charm
    DMODE=d0
    KCH=D0
    ETRK="track_1_,track_2_"
    ;; # D0 / D0bar -> K-+ pi+-
  Ds)
    PID=431
    KEY=Ds
    KIND=charm
    DMODE=ds
    KCH=Ds
    ETRK="phi_track_1_,phi_track_2_,track_3_"
    ;; # Ds+- -> phi pi+-, phi -> K+ K-
  Dplus_phipi)
    PID=411
    KEY=Dplus_phipi
    KIND=charm
    DMODE=dpphi
    KCH=Ds
    ETRK="phi_track_1_,phi_track_2_,track_3_"
    ;; # D+- -> phi pi+-, phi -> K+ K- (KFParticle channel Ds: its mass window contains the D+)
  Lc)
    PID=4122
    KEY=Lc
    KIND=charm
    DMODE=lc
    KCH=Lc
    ETRK="track_1_,track_2_,track_3_"
    ;; # Lambda_c+- -> p K- pi+ (phase space)
  Dstar)
    PID=413
    KEY=Dstar
    KIND=charm
    DMODE=dstar
    KCH=Dstar
    ETRK="D0_track_1_,D0_track_2_,track_3_"
    ;; # D*+- -> D0 pi+- (prompt), D0 -> K-+ pi+-
  # [emb-b] B mesons decaying to the D of the D0 / Dplus analyses: one B per target vertex (sim/BDecayGen.h, PYTHIA8 decay
  #   table, only chains with the D kept), the D forced to K pi (pi); candidates and truth matching of the D (channel,
  #   effD2.C), the B in 9 extra side-file columns (gen tree branches bpid, bpt, by, bt, blxy)
  B0_Dplus)
    PID=511
    KEY=B0_Dplus
    KIND=charm
    DMODE=b0dp
    KCH=Dplus
    ETRK="track_1_,track_2_,track_3_"
    ;; # B0 / B0bar -> D+- X, D+- -> K-+ pi+- pi+-
  Bplus_D0)
    PID=521
    KEY=Bplus_D0
    KIND=charm
    DMODE=bpd0
    KCH=D0
    ETRK="track_1_,track_2_"
    ;; # B+- -> D0 / D0bar X, D0 -> K-+ pi+-
  # [emb-hf] K0S of the heavy-flavour analyses: decay length not truncated (sim/KsGen.h), candidates with the Ks channel
  #   of Fun4All_charm_KFP.C (cuts of the HF data production), truth matching with effKs.C
  Kshort_hf)
    PID=310
    KEY=Kshort_hf
    KIND=charm
    DMODE=ks
    KCH=Ks
    ETRK="track_1_,track_2_"
    ;; # K0S -> pi+ pi- (isotropic)
  *)
    echo "EMBJOB STOP: unknown species '$SPN' in $CFG"
    exit 2
    ;;
esac
# per-species overrides (PTMIN_<KEY> etc.), else the defaults of the config
o() {
  local v="${1}_${KEY}"
  echo "${!v:-${!1}}"
}
PT0=$(o PTMIN)
PT1=$(o PTMAX)
Y0=$(o YMIN)
Y1=$(o YMAX)
LXY=${LXY:-4.5}
XX=${XING_X:-particle}
KEY0=$KEY
HIJ=""
case "$XX" in particle) PYM="" ;; pythia_mb) PYM=MB ;; pythia_v0) PYM=V0 ;; pythia_sig) PYM=SIG ;; hijing_mb) PYM=MB HIJ=mb ;; hijing_v0) PYM=V0 HIJ=v0 ;; hijing_sig) PYM=HSIG HIJ=sig ;; hijing_pysig) PYM=SIG HIJ=pysig ;; *)
  echo "EMBJOB STOP: unknown XING_X '$XX' in $CFG"
  exit 2
  ;;
esac
PYC=${PY_CARD:-Detroit_Tony}
case "$PYC" in Detroit_Tony)
  PYCF=$T/config/pythia8_MB_Detroit_Tony_K0decay.cfg
  PYCK=""
  ;;
CR2ALICE)
  PYCF=$T/config/pythia8_MB_CR2ALICE_Zhenyu_K0decay.cfg
  PYCK=CR2ALICE
  ;;
/*)
  PYCF=$PYC
  PYCK=$(basename $PYC .cfg | tr -cd A-Za-z0-9)
  ;;
*)
  PYCF=$T/config/$PYC
  PYCK=$(basename $PYC .cfg | tr -cd A-Za-z0-9)
  ;;
esac
# [emb-hf] XING_X=pythia_sig: a PYTHIA8 event that contains the chunk's species (Dplus, D0, Ds, Lc, Dstar, Kshort_hf;
#   [emb-b] B0_Dplus, Bplus_D0: hard b bbar event with the B),
#   decayed by PYTHIA as the card says; truth from the event record (sim/PyDTruth.h, sim/PyCharmTruth.h, sim/KsGen.h),
#   analysis as for the species. The card
#   is PY_SIG_CARD (default: the card of the species in config/), not PY_CARD.
PYSIG=""
if [ "$PYM" = SIG ]; then
  case "$SPN" in
    Dplus)
      PYSIG=DP
      PYTP="411 -411"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_Dpm_Kpipi.cfg}
      ;;
    D0)
      PYSIG=D0
      PYTP="421 -421"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_D0_Kpi.cfg}
      ;;
    Ds)
      PYSIG=DS
      PYTP="431 -431"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_Ds_phipi.cfg}
      ;;
    Lc)
      PYSIG=LC
      PYTP="4122 -4122"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_Lc_pKpi.cfg}
      ;;
    Dstar)
      PYSIG=DST
      PYTP="413 -413"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_Dstar_D0pi.cfg}
      ;;
    B0_Dplus) # [emb-b] hard b bbar event with a B0 / B0bar (trigger PY_TRIG_PTMIN, PY_TRIG_YMAX on the B), D+- forced
      PYSIG=B0D
      PYTP="511 -511"
      PYC=${PY_SIG_CARD:-pythia8_bbbar_Detroit_B0_Dpm_Kpipi.cfg}
      ;;
    Bplus_D0) # [emb-b] hard b bbar event with a B+- (trigger on the B), D0 forced
      PYSIG=BPD0
      PYTP="521 -521"
      PYC=${PY_SIG_CARD:-pythia8_bbbar_Detroit_Bp_D0_Kpi.cfg}
      ;;
    Kshort_hf)
      PYSIG=KS
      PYTP="310"
      PYC=${PY_SIG_CARD:-pythia8_MB_Detroit_K0S_pipi.cfg}
      ;;
    *)
      echo "EMBJOB STOP: XING_X=pythia_sig needs SPECIES Dplus, D0, Ds, Lc, Dstar, Kshort_hf, B0_Dplus or Bplus_D0 (got '$SPN' in $CFG)"
      exit 2
      ;;
  esac
  PYCK=""
  [ -n "$PY_SIG_CARD" ] && PYCK=$(basename $PYC .cfg | tr -cd A-Za-z0-9)
  case "$PYC" in /*) PYCF=$PYC ;; *) PYCF=$T/config/$PYC ;; esac
fi
[ -n "$PYM" ] && [ ! -s "$PYCF" ] && {
  echo "EMBJOB STOP: PYTHIA card '$PYC' not found ($PYCF)"
  exit 2
}
[ "$PYM" = SIG ] && KEY=PYsig$KEY$PYCK # [emb-hf] species, kind and analysis stay those of the chunk's species
[ -n "$PYM" ] && [ "$PYM" != SIG ] && [ "$PYM" != HSIG ] && {
  KEY=PY$(echo $PYM | tr A-Z a-z)$PYCK
  SPN=none
  PID=0
  KIND=pythia
  PT0=${PY_TRK_PTMIN:-0.2}
  PT1=${PY_TRK_PTMAX:-6.0}
  Y0=-${PY_TRK_YMAX:-1.1}
  Y1=${PY_TRK_YMAX:-1.1}
}
[ $KIND = charm ] && [ "$Y0" != "-$Y1" ] && {
  echo "EMBJOB STOP: species $SPN needs a symmetric rapidity range (YMIN = -YMAX), got $Y0..$Y1 in $CFG"
  exit 2
} # [emb-charm] DDecayGen3 generates |y| < YMAX
# [emb-hij] XING_X=hijing_*: O+O HIJING events of the official HepMC sample (HIJ_DIR), selected per chunk by sim/hijsel.py in
#   a centrality class HIJ_CENT="lo-hi" or an impact-parameter range HIJ_B="bmin-bmax" (fm). HIJ_CENTBY=mbd (default): the
#   class is the MBD centrality of the event in the official simulation of the sample (minimum-bias events only; tables
#   hijing/hijing_oo_mbd_<NN>.txt.gz of the package or of SHAREDIR, made with prep/hijcent.sh). HIJ_CENTBY=b: percent of the
#   sample's impact-parameter distribution (config/hijing_oo_centrality.txt). The events are embedded at crossings 1-359 as an
#   additional collision (PY_PLACE=extra is the default here). hijing_mb: the event alone. hijing_v0: events with a
#   PY_TRIG_PIDS particle (PY_TRIG_PTMIN, PY_TRIG_YMAX). hijing_sig: + one decay of the chunk's species from the package
#   generator at the same vertex (open charm, Kshort_hf). hijing_pysig: + a PYTHIA8 event with the species (as
#   pythia_sig; Dplus, Kshort_hf) at the same vertex.
if [ -n "$HIJ" ]; then
  [ $HIJ = sig ] && [ $KIND != charm ] && {
    echo "EMBJOB STOP: XING_X=hijing_sig needs an open-charm species or Kshort_hf (got '$SPN' in $CFG)"
    exit 2
  }
  HIJ_DIR=${HIJ_DIR:-/sphenix/lustre01/sphnxpro/mdc2/sHijing_HepMC/OO}
  HIJ_CENT=${HIJ_CENT:-0-100}
  HIJ_CENTBY=${HIJ_CENTBY:-mbd}
  HCM=b
  if [ -n "$HIJ_B" ]; then
    HB0=${HIJ_B%-*}
    HB1=${HIJ_B#*-}
    HCL=b$(echo ${HB0}t${HB1} | tr . p)
  else
    HC0=${HIJ_CENT%-*}
    HC1=${HIJ_CENT#*-}
    case $HIJ_CENTBY in
      b)
        HB0=$(awk -v p="$HC0" '$1 == p {print $2}' $T/config/hijing_oo_centrality.txt)
        HB1=$(awk -v p="$HC1" '$1 == p {print $2}' $T/config/hijing_oo_centrality.txt)
        HCL=c${HC0}t${HC1}
        ;;
      mbd)
        # [emb-cent] the class is cut on the MBD centile of the official simulation, read by sim/hijsel.py; no cut on b
        HCM=mbd
        HB0=""
        HB1=""
        echo "$HC0 $HC1" | grep -Eq '^[0-9]+ [0-9]+$' && [ $((10#$HC0)) -lt $((10#$HC1)) ] && [ $((10#$HC1)) -le 100 ] && HB0=0 && HB1=99
        HCL=m${HC0}t${HC1}
        ;;
      *)
        echo "EMBJOB STOP: HIJ_CENTBY must be mbd (MBD centrality of the official simulation) or b (impact parameter), got '$HIJ_CENTBY' in $CFG"
        exit 2
        ;;
    esac
  fi
  [ -n "$HB0" ] && [ -n "$HB1" ] && awk -v a="$HB0" -v b="$HB1" 'BEGIN {exit !(a + 0 < b + 0)}' || {
    echo "EMBJOB STOP: HIJ_CENT must be lo-hi in whole percent (0..100, lo < hi) or HIJ_B bmin-bmax in fm (got HIJ_CENT='$HIJ_CENT' HIJ_B='$HIJ_B' in $CFG)"
    exit 2
  }
  case $HIJ in mb) KEY=HJmb$HCL ;; v0) KEY=HJv0$HCL ;; sig) KEY=HJsig$KEY0$HCL ;; pysig) KEY=HJpy$KEY0$PYCK$HCL ;; esac
fi
R8=$(printf %08d $RUN)
S5=$(printf %05d $SEG)
LO=$((RUN / 100 * 100))
RD=run_$(printf %08d $LO)_$(printf %08d $((LO + 100)))

# ==================================================================================================
# 3. Collision system, releases, pass-2 macro set and data files
# ==================================================================================================
# collision system: SYSTEM = auto | pp | oo (auto = whichever of run3pp / run3oo has the DST_COMBINED segment)
# releases: REL_RECO (pass 2 + vertex pre-pass, with the embedding versions of the macros of the matching data
# production, reco/prod_<release>_<tag>), REL_SIM (pass 1), REL_ANA (vertex dump, KFParticle, efficiencies); DBTAG = CDB
# global tag of the reconstruction
REL_RECO=${REL_RECO:-ana.591}
REL_SIM=${REL_SIM:-$REL_RECO}
REL_ANA=${REL_ANA:-$REL_RECO}
case "$REL_RECO" in
  ana.591)
    DBT=${DBTAG:-2026p007}
    RSET=${RECO_MACROS:-ana591_2026p007}
    ;;
  ana.585)
    DBT=${DBTAG:-2026p006}
    RSET=${RECO_MACROS:-ana585_2026p006}
    ;;
  ana.581)
    DBT=${DBTAG:-2026p005}
    RSET=${RECO_MACROS:-ana581_2026p005}
    ;;
  *)
    echo "EMBJOB STOP: REL_RECO '$REL_RECO' has no embedding macros (ana.591, ana.585 or ana.581)"
    exit 2
    ;;
esac
# pass-2 macro set = one data production; RECO_MACROS in the config runs another set in the release (e.g. ana.585 with
#   ana581_2026p005)
case "$RSET" in
  ana591_2026p007)
    PM=poly_emb591
    JM=jobc_emb591
    ;;
  ana585_2026p006)
    PM=poly_emb585
    JM=jobc_emb585
    ;;
  ana581_2026p005)
    PM=poly_emb3
    JM=jobc_emb
    ;;
  *)
    echo "EMBJOB STOP: RECO_MACROS '$RSET' unknown (ana591_2026p007, ana585_2026p006 or ana581_2026p005)"
    exit 2
    ;;
esac
TTAG=${TRKTAG:-${RSET}_v001}
RM=$T/reco/prod_$RSET
PMF=$RM/$PM.C
CTAG=${COMBTAG:-ana581_2026p005_v001}
SYS=${SYSTEM:-auto} # DST_COMBINED (raw hits): ana581_2026p005 for run3pp and run3oo
pdir() { echo /sphenix/lustre01/sphnxpro/production/run3$1/physics/$2; }
# [emb-flat] the segment file is in the run-range directory or, for some runs, in a per-run directory
#   DST_COMBINED/<run>/
dstc() {
  local d=$(pdir $1 $CTAG)/DST_COMBINED n=DST_COMBINED_run3$1_$CTAG-$R8-$S5.root
  [ ! -s $d/$RD/$n ] && [ -s $d/$RUN/$n ] && {
    echo $d/$RUN/$n
    return
  }
  echo $d/$RD/$n
}
if [ "$SYS" = auto ]; then
  SYS=pp
  [ -s $(dstc pp) ] || { [ -s $(dstc oo) ] && SYS=oo; }
fi
case "$SYS" in pp | oo) ;; *)
  echo "EMBJOB STOP: unknown SYSTEM '$SYS' in $CFG"
  exit 2
  ;;
esac
SP=run3$SYS
IN=$(dstc $SYS)
export EMBSYS=$SYS
# production track / seed DSTs of the reconstruction release (directory layout run_XXXXXX00_XXXXXX00 (ana581) or <run>
#   (ana591))
pfind() {
  local f
  for f in $(pdir $SYS $TTAG)/$1/$RD/$1_${SP}_$TTAG-$R8-$S5.root $(pdir $SYS $TTAG)/$1/$RUN/$1_${SP}_$TTAG-$R8-$S5.root; do [ -s $f ] && {
    echo $f
    return
  }; done
}
TF=$(pfind DST_TRKR_TRACKS)
TSEED=$(pfind DST_TRKR_SEED)
[ "$SYS" != oo ] && [ -n "$HIJ" ] && {
  echo "EMBJOB STOP: XING_X=$XX embeds an O+O HIJING event; only for O+O runs (SYSTEM=oo)"
  exit 2
}
[ "$SYS" = oo ] && [ -n "$PYM" ] && [ -z "$HIJ" ] && {
  echo "EMBJOB STOP: XING_X=$XX embeds a PYTHIA8 p+p event; not available for O+O (SYSTEM=oo). Use XING_X=particle"
  exit 2
}

# ==================================================================================================
# 4. Per-run inputs: hit-shift tables, distortion map, dead-pad mask, merge shift
# ==================================================================================================
# [emb-align] the simulated geometry must match the TRACKINGALIGNMENT of the reconstruction CDB tag $DBT:
#   silicon hit-shift table shift_table_<run>_<tag>.txt (SiG4Shift), TPC hit-shift table tpc_shift_table_<run>_<tag>.txt
#   (TpcG4Shift), per run if present, else of SHIFT_RUN (default 79516). 2026p005 has no TPC alignment (no TPC table).
#   A tag without its tables stops the job (a mismatch biases pT charge-asymmetrically).
SR=${SHIFT_RUN:-79516}
SIMSHIFT=""
SIMTPCSHIFT=""
# [emb-shared] maps, segment maps, masks and hit-shift tables: maps/, masks/, tables/ of the package first (files made
# here), then the shared directory SHAREDIR (util/shared.sh; config key)
. $T/util/shared.sh
# [emb-cent] HIJ_CENTBY=mbd: the centile tables of the official simulation of the HIJING sample
HCD=""
if [ -n "$HIJ" ] && [ $HCM = mbd ]; then
  HCD=$(dirname $(shf hijing/hijing_oo_mbd_00.txt.gz))
  [ -s $HCD/hijing_oo_mbd_00.txt.gz ] || {
    echo "EMBJOB STOP: HIJ_CENTBY=mbd needs the centile tables hijing/hijing_oo_mbd_<NN>.txt.gz in the package or in $SHAREDIR (HIJ_CENTBY=b selects by impact parameter)"
    exit 2
  }
fi
for r in $RUN $SR; do
  [ -z "$SIMSHIFT" ] && [ -s $(shf tables/shift_table_${r}_$DBT.txt) ] && SIMSHIFT=$(shf tables/shift_table_${r}_$DBT.txt)
  [ -z "$SIMTPCSHIFT" ] && [ -s $(shf tables/tpc_shift_table_${r}_$DBT.txt) ] && SIMTPCSHIFT=$(shf tables/tpc_shift_table_${r}_$DBT.txt)
done
[ -n "$SIMSHIFTOVR" ] && SIMSHIFT=$SIMSHIFTOVR
[ -n "$SIMTPCSHIFTOVR" ] && SIMTPCSHIFT=$SIMTPCSHIFTOVR
[ "$SIMTPCSHIFTOVR" = none ] && SIMTPCSHIFT=""
export SIMSHIFT SIMTPCSHIFT
# static TPC distortion map for pass 1: fwd<run>_static_<tag>.root (map from the PolySeeding inputs of that tag)
DIST=$(shf maps/fwd${RUN}_static_$DBT.root)
MASK=$(shf masks/tpcdead_$RUN.txt)
case "${TPCDEAD:-own}" in own) ;; cdb) MASK=$T/masks/cdb/tpcdead_${RUN}_${TPCDEADTAG:-tpc_dead_channel_test}.txt ;; *) MASK=$T/masks/TPCDEAD_must_be_own_or_cdb ;; esac # [emb-deadcdb] dead-pad mask of the embedded hits: own = occupancy mask of the run (default), cdb = CDB TPC_DEADCHANNELMAP payload converted by prep/cdbdead.sh
SMAP=$(shf maps/fwd${RUN}_${DBT}_segmap.txt)
if [ -s $SMAP ]; then
  n=$(awk -v s=$SEG '$1 !~ /^#/ && $1 <= s && s <= $2 {print $3}' $SMAP)
  [ -n "$n" ] && [ -s $(shf maps/$n.root) ] && DIST=$(shf maps/$n.root)
fi # [emb-591] kEff-bin map of this segment (runs with a large GEM-current spread)
STAB=tables/tpcshift_$DBT.txt
SHSRC="script default"
[ -n "$6" ] && SHSRC="argument" # [emb-shift] per-run TPC merge shift: cfg TPCSHIFT > argument 6 > table tables/tpcshift_<tag>.txt > 7 (tags without a table)
if [ -n "$TPCSHIFT" ]; then SHSRC="config TPCSHIFT"; elif [ -z "$6" ] && shhas $STAB; then
  s=$(shrun $STAB $RUN)
  [ -n "$s" ] || {
    echo "EMBJOB STOP: run $RUN not in $STAB of the package or of $SHAREDIR (prepare the run, or set TPCSHIFT= in the config)"
    exit 2
  }
  SH=$s
  SHSRC="table $(basename $STAB)"
fi

# ==================================================================================================
# 5. Output directory, work directory and log header
# ==================================================================================================
TAG=w${KEY}${RUN}_s${S5}_c${CH}
OD=${EMBOUT:-$T/out/$RUN}/$TAG
mkdir -p $OD
SKIP=$((CH * N))
SEED=$((300000 + (RUN % 1000) * 1000000 + SEG * 10 + CH))
[ -n "$EMBSEED" ] && SEED=$EMBSEED # [emb-charm] EMBSEED = fixed pass-1 seed (diagnostic: reproduce a chunk made with another seed convention)
WK=${_CONDOR_SCRATCH_DIR:-/tmp/yz_emb_$$}/work
mkdir -p $WK
cd $WK
cp $T/ana/vtxdump2.C $T/ana/vtxdumppy.C .
LOG=$(lio_out $OD/log_$TAG.txt)
V0=$(lio_out $OD/vtx0_$TAG.txt)
VX=$(lio_out $OD/vtxx_$TAG.txt)
PAIRS=$(lio_out $OD/pairs_$TAG.root)
SD0=$(lio_out $OD/side0_$TAG.txt)
SDX=$(lio_out $OD/sidex_$TAG.txt)
[ "$PYM" = SIG ] && TRX=$(lio_out $OD/truthx_$TAG.txt) # [emb-hf] charged final-state particles of the PYTHIA signal events
# [emb-hij] the selected HIJING events (file, event, b, multiplicity)
[ -n "$HIJ" ] && HSEL=$(lio_out $OD/hijsel_$TAG.txt)
E0=$(lio_out $OD/eff0_$TAG.root)
EX=$(lio_out $OD/effx_$TAG.root)
S0=$(lio_out $OD/sim0_$TAG.root)
SX=$(lio_out $OD/simx_$TAG.root)
EMB=$(lio_out $OD/emb_$TAG.root)
echo "EMBJOB $TAG run $RUN seg $SEG chunk $CH events $N skip $SKIP | species $SPN (pid $PID, $KIND) pT $PT0-$PT1 y $Y0..$Y1$([ $KIND = v0 ] && echo " L_xy<=$LXY") | shift $SH seed $SEED host $(hostname)" >$LOG
[ "$PYM" = SIG ] && echo "EMBJOB PYTHIA8 $XX at crossing 1-359, nothing at crossing 0 | card $(basename $PYCF) | signal $SPN (pids $PYTP) pT>${PY_TRIG_PTMIN:-0.5} |y|<${PY_TRIG_YMAX:-1.1}, decayed by PYTHIA, truth from the event record" >>$LOG
[ -n "$PYM" ] && [ "$PYM" != SIG ] && [ -z "$HIJ" ] && echo "EMBJOB PYTHIA8 $XX at crossing 1-359, nothing at crossing 0 | card $(basename $PYCF)$([ $PYM = V0 ] && echo " | trigger pids ${PY_TRIG_PIDS:-310 3122 -3122} pT>${PY_TRIG_PTMIN:-0.5} |y|<${PY_TRIG_YMAX:-1.1}${PY_TRIG_ETAMAX:+ |eta|<$PY_TRIG_ETAMAX}") | track efficiency range pT $PT0-$PT1 |y|<$Y1" >>$LOG
[ -n "$HIJ" ] && echo "EMBJOB HIJING $XX at crossing 1-359, nothing at crossing 0 | sample $HIJ_DIR | $([ $HCM = mbd ] && echo "MBD centrality $HIJ_CENT% (centile of the official simulation, $HCD)" || echo "impact parameter $HB0-$HB1 fm ($([ -n "$HIJ_B" ] && echo HIJ_B || echo "centrality $HIJ_CENT%"))")$([ $HIJ = v0 ] && echo " | trigger pids ${PY_TRIG_PIDS:-310 3122 -3122} pT>${PY_TRIG_PTMIN:-0.5} |y|<${PY_TRIG_YMAX:-1.1}")$([ $HIJ = sig ] && echo " | + one $SPN decay of the package generator at the same vertex")$([ $HIJ = pysig ] && echo " | + the PYTHIA8 signal event at the same vertex")" >>$LOG
echo "EMBJOB config $CFG | system $SYS ($SP) | data $CTAG | releases sim $REL_SIM, reco $REL_RECO ($PM + $JM, CDB $DBT), analysis $REL_ANA | dist $DIST | mask $MASK | shift $(basename "$SIMSHIFT") tpcshift $([ -n "$SIMTPCSHIFT" ] && basename $SIMTPCSHIFT || echo none)" >>$LOG
echo "EMBJOB TPC time-bin shift $SH ($SHSRC)" >>$LOG
t0=$(date +%s)
st=0

# ==================================================================================================
# 6. Options: reference samples and target vertices
# ==================================================================================================
# [emb-ref] reference samples made by the same chain (config or environment; 0 or empty = off):
#   EMBNODATA=1   simulation only: the merge runs as usual (INTT timing, crossing, MVTX strobe, dead-pad and dead-ladder
#     masks from the data), then every data hit is removed
#   EMBDATAONLY=1 data only: no pass 1, pass 2 without embedded hits, no efficiency / KFParticle step
[ "${EMBNODATA:-0}" = 0 ] && unset EMBNODATA
[ "${EMBDATAONLY:-0}" = 0 ] && unset EMBDATAONLY
[ -n "$EMBNODATA" ] && [ -n "$EMBDATAONLY" ] && {
  echo "EMBJOB STOP: EMBNODATA and EMBDATAONLY are both set; choose one" >>$LOG
  st=2
}
# [emb-vtx] VTXSRC: where the data vertices come from at which the particles are placed (see the vertex block below)
VTXSRC=${VTXSRC:-prod}
case "$VTXSRC" in prod | simple) ;; ivf) [ "$RSET" = ana591_2026p007 ] || {
  echo "EMBJOB STOP: VTXSRC=ivf needs the ana591_2026p007 macros (REL_RECO=ana.591); Trkr_Reco.C of the older releases has no iterative vertex finder" >>$LOG
  st=2
} ;; *)
  echo "EMBJOB STOP: VTXSRC must be prod, simple or ivf (got '$VTXSRC')" >>$LOG
  st=2
  ;;
esac
# VTXPICK: rule of the random target pick at crossings 1-359 (ana/vtxdump2.C): list = position in the candidate list
#   (default), score = per-vertex score, weight = score weighted by the track count of the vertex
VTXPICK=${VTXPICK:-list}
case "$VTXPICK" in list | score | weight) export EMBVTXPICK=$VTXPICK ;; *)
  echo "EMBJOB STOP: VTXPICK must be list, score or weight (got '$VTXPICK')" >>$LOG
  st=2
  ;;
esac
# VTXMINTRK: minimum track count of a target vertex, both crossing classes (default 2 = every vertex)
VTXMINTRK=${VTXMINTRK:-2}
case "$VTXMINTRK" in [2-9] | [1-9][0-9]) export EMBVTXMINTRK=$VTXMINTRK ;; *)
  echo "EMBJOB STOP: VTXMINTRK must be an integer >= 2 (got '$VTXMINTRK')" >>$LOG
  st=2
  ;;
esac
# [emb-hf] PY_PLACE: where the generator event of XING_X=pythia_* / hijing_* is put. extra (default of these modes) = as
#   an additional collision (ana/vtxdumppy.C): a filled crossing 1-359 drawn at random, at the position of a random data
#   vertex of the segment with at least 6 tracks. vertex = at a data vertex of the event in crossings 1-359
#   (ana/vtxdump2.C), i.e. on top of a data collision.
[ -n "$PYM" ] && PY_PLACE=${PY_PLACE:-extra} # default of the PYTHIA and HIJING modes
PY_PLACE=${PY_PLACE:-vertex}
VDM=vtxdump2
case "$PY_PLACE" in
  vertex) ;;
  extra)
    [ -n "$PYM" ] && VDM=vtxdumppy || {
      echo "EMBJOB STOP: PY_PLACE=extra needs a PYTHIA mode (XING_X=pythia_mb, pythia_v0 or pythia_sig), got XING_X=$XX" >>$LOG
      st=2
    }
    ;;
  *)
    echo "EMBJOB STOP: PY_PLACE must be vertex or extra (got '$PY_PLACE')" >>$LOG
    st=2
    ;;
esac
[ $VDM = vtxdumppy ] && echo "EMBJOB PY_PLACE=extra: $([ -n "$HIJ" ] && echo HIJING || echo PYTHIA) event as an additional collision (random filled crossing 1-359, position of a random data vertex of the segment with >= 6 tracks; VTXPICK and VTXMINTRK not used)" >>$LOG
# VTXRECO: vertex finder of the track-fit pass of pass 2 (simple = PHSimpleVertexFinder, ivf = Acts iterative vertex
# finder). Default: the finder that made the target vertices; the job stops if the two differ.
VTGT=simple
[ "$VTXSRC" = ivf ] && VTGT=ivf
VTXRECO=${VTXRECO:-$VTGT}
case "$VTXRECO" in simple | ivf) [ "$VTXRECO" = "$VTGT" ] || {
  echo "EMBJOB STOP: VTXRECO=$VTXRECO (vertex finder of pass 2) differs from the finder of the target vertices (VTXSRC=$VTXSRC: $VTGT); use VTXSRC=ivf with VTXRECO=ivf, VTXSRC=prod or simple with VTXRECO=simple, or leave VTXRECO unset" >>$LOG
  st=2
} ;;
*)
  echo "EMBJOB STOP: VTXRECO must be simple or ivf (got '$VTXRECO')" >>$LOG
  st=2
  ;;
esac
[ -n "$EMBNODATA" ] && {
  export EMBNODATA
  echo "EMBJOB EMBNODATA=$EMBNODATA: simulation only (all data hits removed after the merge; data crossing, strobe and dead masks kept)" >>$LOG
}
[ -n "$EMBDATAONLY" ] && echo "EMBJOB EMBDATAONLY=$EMBDATAONLY: data only (no pass 1, no embedded hits, no efficiency step)" >>$LOG
# EMBTRUTH=1: truth association of the embedded particles by clusters (reco/EmbTruth.h, ana/trkeff.C) [emb-truth]
# EMBTRUTH=2: the same, and the truth maps of the official evaluation in the embedded DST (reco/EmbTruthNodes.h,
#   reco/EmbTruthMaps.h), read by the KFParticle truth matching of the V0 and open-charm species [emb-truthB]
# EMBTRUTH=3: as 2, with the full tracks (seed pointers, per-cluster states) kept in the embedded DST
# EMBTRUTH=2 and 3 also work in the PYTHIA and HIJING modes (XING_X=pythia_*, hijing_*) [emb-truthP]
# Default [emb-truthD]: EMBTRUTH unset or empty = 1 where EMBTRUTH=1 works, off elsewhere; EMBTRUTH=0 = off.
TRU=""
unset EMBTRUTHMAPS EMBTRUTHFULL
T1OK=0 # EMBTRUTH=1 works with every species and mode and the three macro sets [emb-truthS] [emb-truthC], not with EMBDATAONLY
[ -z "$EMBDATAONLY" ] && T1OK=1
if [ -z "$EMBTRUTH" ]; then
  if [ $T1OK = 1 ]; then
    EMBTRUTH=1
    echo "EMBJOB EMBTRUTH not set: 1 (the default where it works)" >>$LOG
  else
    EMBTRUTH=0
    echo "EMBJOB EMBTRUTH not set: off (EMBDATAONLY)" >>$LOG
  fi
fi
case "$EMBTRUTH" in
  0) unset EMBTRUTH ;;
  1)
    if [ $T1OK = 0 ]; then
      echo "EMBJOB STOP: EMBTRUTH=1 does not work with EMBDATAONLY" >>$LOG
      st=2
    else
      export EMBTRUTH
      TRU=$(lio_out $OD/truth_$TAG.root)
      echo "EMBJOB EMBTRUTH=1: truth association by clusters (truth_$TAG.root; TRKEFFC, EFFEMBC, EFFDC lines)" >>$LOG
    fi
    ;;
  2 | 3)
    # every species and mode, the three macro sets [emb-truthB] [emb-truthP] [emb-truthS]
    if [ -n "$EMBDATAONLY" ]; then
      echo "EMBJOB STOP: EMBTRUTH=$EMBTRUTH does not work with EMBDATAONLY" >>$LOG
      st=2
    else
      export EMBTRUTH EMBTRUTHMAPS=1
      [ $EMBTRUTH = 3 ] && export EMBTRUTHFULL=1
      TRU=$(lio_out $OD/truth_$TAG.root)
      echo "EMBJOB EMBTRUTH=$EMBTRUTH: truth maps of the official evaluation in the embedded DST ($([ $EMBTRUTH = 3 ] && echo "full tracks with per-cluster states" || echo "slim tracks, as without the key")), KFParticle truth matching; and the cluster table of EMBTRUTH=1 (truth_$TAG.root)" >>$LOG
    fi
    ;;
  *)
    echo "EMBJOB STOP: EMBTRUTH must be 0, 1, 2 or 3 (got '$EMBTRUTH')" >>$LOG
    st=2
    ;;
esac
[ "${EMBTIER2:-0}" = 0 ] && unset EMBTIER2
[ -n "$EMBTIER2" ] && {
  export EMBTIER2
  echo "EMBJOB EMBTIER2=$EMBTIER2: pass 2 accepts TPC tracks in crossings without a silicon vertex (diagnostic, ana.591 macros only; not the production setting)" >>$LOG
} # [emb-ref]
[ "${EMBTRUTHSLIM:-0}" = 0 ] && unset EMBTRUTHSLIM
[ -n "$EMBTRUTHSLIM" ] && { # [emb-slim]
  if [ -z "$EMBTRUTH" ]; then
    echo "EMBJOB STOP: EMBTRUTHSLIM=1 needs EMBTRUTH=1, 2 or 3" >>$LOG
    st=2
  else
    echo "EMBJOB EMBTRUTHSLIM=$EMBTRUTHSLIM: the simulation files lose the Geant4 hits and the hit association after pass 2" >>$LOG
  fi
}
[ -n "$EMBNODATA" ] && [ -z "$PYM" ] && [ -z "$EMBTIER2" ] && echo "EMBJOB WARNING: EMBNODATA with single particles and without EMBTIER2=1: an isolated particle has no silicon vertex in its crossing, and the production setting reconstructs no TPC track there (efficiency near 0; see README)" >>$LOG
[ -n "$SIMDISTOVR" ] && DIST=$SIMDISTOVR # [emb-ovr] the override map is the one that must exist
[ -s $DIST ] || {
  echo "EMBJOB STOP: no distortion map $DIST" >>$LOG
  st=2
}
[ -s $MASK ] || {
  echo "EMBJOB STOP: no TPC dead map $MASK (TPCDEAD=${TPCDEAD:-own}; for cdb make it with prep/cdbdead.sh)" >>$LOG
  st=2
}
[ -n "$SIMSHIFT" ] && [ -s $SIMSHIFT ] || {
  echo "EMBJOB STOP: no silicon shift table for CDB $DBT (tables/shift_table_<run>_$DBT.txt)" >>$LOG
  st=2
}
[ "$DBT" = 2026p005 ] || [ -n "$SIMTPCSHIFT" ] || [ "$SIMTPCSHIFTOVR" = none ] || {
  echo "EMBJOB STOP: no TPC shift table for CDB $DBT (tables/tpc_shift_table_<run>_$DBT.txt; SIMTPCSHIFTOVR=none to run without)" >>$LOG
  st=2
}
[ -s $IN ] || {
  echo "EMBJOB STOP: no data DST $IN" >>$LOG
  st=2
}

# ==================================================================================================
# 7. Data vertices: pre-pass if needed, then the vertex dump
# ==================================================================================================
# data vertices (vtxdump2.C). VTXSRC=prod (default): vertex map of the production DST_TRKR_TRACKS of the reconstruction
# release (PHSimpleVertexFinder). If that file is missing, or with VTXSRC=simple (PHSimpleVertexFinder) or VTXSRC=ivf
# (Acts iterative vertex finder with the Trkr_Reco.C settings; ana.591 macros only), the vertices come from a pre-pass.
# Pass 2 uses the same finder (VTXRECO).
#   production DST_TRKR_SEED exists -> track fit + vertexing only ($JM on the seed segment, chunk events +- 20)
#   otherwise                       -> data-only reconstruction of the chunk ($PM + $JM, no embedded hits)
# vtxdump2.C matches events by sequence number; events without tracks get ok = 0 (no target).
PWHY="no production DST_TRKR_TRACKS ($TTAG)"
[ -n "$TF" ] && PWHY="VTXSRC=$VTXSRC"
VFIND="production vertex map (PHSimpleVertexFinder)"
if [ $st = 0 ] && { [ -z "$TF" ] || [ "$VTXSRC" != prod ]; }; then
  VFIND="pre-pass with PHSimpleVertexFinder"
  [ "$VTXSRC" = ivf ] && VFIND="pre-pass with PHActsIterativeVertexFinder"
  DREF=$(lio_out $OD/dataref_$TAG.root)
  [ "${KEEP_DATAREF:-0}" = 1 ] || DREF=$WK/dataref_$TAG.root
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_RECO >/dev/null 2>&1
    mkdir p0
    cd p0
    cp $PMF $RM/$JM.C $T/reco/EmbMerge3.h $T/reco/HitOcc.h $T/reco/EmbTruth.h $T/reco/EmbTruthNodes.h $T/reco/EmbTruthMaps.h .
    unset SIMDST SIMDST2 EMBTRUTHMAPS EMBTRUTHFULL
    t1=$(date +%s)
    s1=-
    t2=$t1
    if [ "$VTXSRC" = ivf ]; then export EMBVTXIVF=1; fi
    if [ -n "$TSEED" ]; then
      JS=$((SKIP > 20 ? SKIP - 20 : 0))
      echo $TSEED >jc.list
      MODE="jobC on production seeds $(basename $TSEED)"
      EMBJCSKIP=$JS root.exe -q -b "$JM.C($((N + 40)),\"TRK_data-$R8-$S5.root\",\"$DBT\",\"jc.list\")" >log_jobc.txt 2>&1
      s2=$?
    else
      MODE="data-only reconstruction"
      EMBSKIP=$SKIP root.exe -q -b "$PM.C($N,\"$IN\",\"SEED_data-$R8-$S5.root\",\"$DBT\")" >log_poly.txt 2>&1
      s1=$?
      t2=$(date +%s)
      echo SEED_data-$R8-$S5.root >jc.list
      root.exe -q -b "$JM.C($N,\"TRK_data-$R8-$S5.root\",\"$DBT\",\"jc.list\")" >log_jobc.txt 2>&1
      s2=$?
    fi
    mv TRK_data-$R8-$S5.root $DREF 2>/dev/null
    rm -f SEED_data-$R8-$S5.root
    echo "PREPASS $PWHY: $MODE | poly rc $s1 $((t2 - t1)) s | jobc rc $s2 $(($(date +%s) - t2)) s"
    grep -h "error:\|segmentation\|\*\*\* Break" log_poly.txt log_jobc.txt 2>/dev/null | sort | uniq -c | head -4 | cut -c1-200
  ) >>$LOG 2>&1
  TF=$DREF
  [ -s $TF ] || {
    echo "EMBJOB STOP: vertex pre-pass gave no output" >>$LOG
    st=2
  }
fi
echo "EMBJOB data vertices from $TF | VTXSRC=$VTXSRC, $VFIND | pass 2 vertex finder (VTXRECO=$VTXRECO): $([ "$VTXRECO" = ivf ] && echo PHActsIterativeVertexFinder || echo PHSimpleVertexFinder)" >>$LOG
[ $st = 0 ] && (
  source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
  root -l -b -q "$VDM.C(\"$IN\",\"$TF\",\"$V0\",\"$VX\")" 2>&1 | grep "${VDM^^}\| error" # [emb-hf] vtxdump2.C, or vtxdumppy.C for PY_PLACE=extra
) >>$LOG 2>&1
tail -n +$((SKIP + 1)) $V0 | head -$N >v0_chunk.txt
tail -n +$((SKIP + 1)) $VX | head -$N >vx_chunk.txt
[ $st = 0 ] && { [ -s v0_chunk.txt ] || {
  echo "EMBJOB STOP: no events" >>$LOG
  st=3
}; }

# ==================================================================================================
# 8. Pass 1: simulation, once per crossing class (0 and 1-359)
# ==================================================================================================
SIMK="0 x"
[ -n "$PYM" ] && SIMK="x"
[ -n "$EMBDATAONLY" ] && SIMK="" # [emb-ref] data only: no pass 1
for k in $SIMK; do
  [ $st = 0 ] || break
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_SIM >/dev/null 2>&1
    mkdir s$k
    cd s$k
    cp $T/sim/sim1_v2l.C $T/sim/V0DecayGen.h $T/sim/DDecayGen3.h $T/sim/BDecayGen.h $T/sim/KsGen.h $T/sim/PyDTruth.h $T/sim/PyCharmTruth.h $T/sim/SiG4Shift.h $T/sim/TpcG4Shift.h $T/sim/G4Setup_sPHENIX.C $T/sim/VtxSetter.h .
    export SIMRUN=$RUN SIMDIST=1 SIMVTXFILE=$WK/v${k}_chunk.txt SIMDISTFILE=$DIST SIMONLY=$PID SIMPTMIN=$PT0 SIMPTMAX=$PT1 SIMYMIN=$Y0 SIMYMAX=$Y1 SIMV0LXY=$LXY
    OUT=$S0
    SD=$SEED
    SIMV0SIDE=$SD0
    [ $k = x ] && {
      OUT=$SX
      SD=$((SEED + 50000))
      SIMV0SIDE=$SDX
    }
    export SIMV0SIDE
    t1=$(date +%s)
    [ $KIND = charm ] && export SIMDPLUS=1 SIMDMODE=$DMODE SIMYMAX=$Y1 # [emb-charm] open-charm decay generator instead of the single particle / V0
    [ -n "$SIMNODIST" ] && unset SIMDIST
    [ -n "$SIMDISTOVR" ] && export SIMDISTFILE=$SIMDISTOVR # diagnostics: pass-1 distortion off / other map
    if [ -n "$PYM" ]; then
      export SIMPYTHIA=$PYM SIMPYCARD=$PYCF SIMPYTRIG_PIDS="${PY_TRIG_PIDS:-310 3122 -3122}" SIMPYTRIG_PTMIN=${PY_TRIG_PTMIN:-0.5} SIMPYTRIG_YMAX=${PY_TRIG_YMAX:-1.1}
      [ -n "$PY_TRIG_ETAMAX" ] && export SIMPYTRIG_ETAMAX=$PY_TRIG_ETAMAX
      [ -n "$PYSIG" ] && export SIMPYTHIA=$PYSIG SIMPYTRUTH=$TRX # [emb-hf] trigger on the species, truth from the PYTHIA record
    fi
    hrc=0
    if [ -n "$HIJ" ]; then # [emb-hij] the chunk's HIJING events: file and offset from run, segment and chunk
      [ $HIJ = pysig ] || unset SIMPYTHIA
      HF=$(((RUN * 131 + 10#$SEG * 31 + 10#$CH * 7) % 100))
      HO=$((((10#$SEG * 7919 + 10#$CH * 104729 + RUN) % 900) * 100))
      # the official sample was renamed .dat.gz -> .hepmc.gz (2026-12-30; same HepMC2 events): use the name that exists
      HX=hepmc.gz
      [ -e $HIJ_DIR/sHijing_OO_0_15fm-0000000001-$(printf %05d $HF).hepmc.gz ] || HX=dat.gz
      HL=$(for i in 0 1 2 3; do printf "%s/sHijing_OO_0_15fm-0000000001-%05d.$HX," $HIJ_DIR $(((HF + i) % 100)); done)
      HTR=""
      [ $HIJ = v0 ] && HTR="${PY_TRIG_PIDS:-310 3122 -3122}"
      t1=$(date +%s)
      python3 $T/sim/hijsel.py ${HL%,} $WK/hij_$k.dat $HSEL $HO $N $HB0 $HB1 "$HTR" ${PY_TRIG_PTMIN:-0.5} ${PY_TRIG_YMAX:-1.1} $([ $HCM = mbd ] && echo "$HCD $HC0 $HC1")
      hrc=$?
      echo "HIJSEL rc $hrc wall $(($(date +%s) - t1)) s | file $HF offset $HO"
      export SIMHIJING=$WK/hij_$k.dat
      t1=$(date +%s)
    fi
    : >log_sim.txt
    [ $hrc = 0 ] && root -l -b -q "sim1_v2l.C($N,\"$OUT\",$SD)" >log_sim.txt 2>&1
    rc=$?
    [ -n "$HIJ" ] && [ $rc = 0 ] && ! grep -aq "HIJING events on the node tree $N," log_sim.txt && {
      echo "PASS1 $k: the $N HIJING events did not reach the simulation"
      rc=1
    }
    echo $rc >$WK/rc_sim$k
    echo "PASS1 $k rc $rc wall $(($(date +%s) - t1)) s release $REL_SIM"
    grep -m7 "V0DECAYGEN\|DDECAYGEN3\|SIG4SHIFT\|TPCG4SHIFT\|SIM1 run\|SIM1 PYTHIA8\|SIM1 HIJING\|SIM1 static" log_sim.txt | cut -c1-220
    grep -a "PYDTRUTH events\|PYCHARMTRUTH events\|PYKSTRUTH events\|KSDECAYGEN events\|SIM1 single" log_sim.txt | tail -2 | cut -c1-420 # [emb-hf]
    [ -n "$HIJ" ] && grep -a "VTXSETTER events" log_sim.txt | tail -2 | cut -c1-300
    grep -m3 "error:\|Break" log_sim.txt
    if [ $rc != 0 ]; then # crash diagnostics: last event processed and the stack trace
      echo "PASS1 $k FAILED: last event lines:"
      grep -a -i "event [0-9]\|processing event\|run\.event\|Fun4AllServer::run" log_sim.txt | tail -2 | cut -c1-200
      echo "PASS1 $k FAILED: stack trace:"
      grep -a -A40 "\*\*\* Break\|signal\|There was a crash" log_sim.txt | grep -a "^#\|Break\|signal\|G4Exception\|-------- EEEE\|Issued by\|ERROR" | head -30 | cut -c1-230
      echo "PASS1 $k FAILED: G4 exceptions:"
      grep -a -A6 "G4Exception-START" log_sim.txt | head -14 | cut -c1-200
      cp log_sim.txt $(lio_out $OD/log_sim${k}_$TAG.txt) 2>/dev/null
    fi
  ) >>$LOG 2>&1
  [ "$(cat $WK/rc_sim$k 2>/dev/null)" = 0 ] || {
    echo "EMBJOB STOP: pass 1 ($k) failed" >>$LOG
    st=4
  }
done
[ $st = 0 ] && [ -z "$EMBDATAONLY" ] && { { [ -n "$PYM" ] || [ -s $S0 ]; } && [ -s $SX ] || {
  echo "EMBJOB STOP: no sim output" >>$LOG
  st=4
}; }
[ $st = 0 ] && [ -n "$PYSIG" ] && { [ -s $SDX ] && [ -s $TRX ] || {
  echo "EMBJOB STOP: no truth output of the PYTHIA signal events" >>$LOG
  st=4
}; } # [emb-hf]

# ==================================================================================================
# 9. Pass 2: merge with the data hits and reconstruction
# ==================================================================================================
: >$WK/nox0.txt # PYTHIA mode: empty crossing-0 target list -> nothing merged at crossing 0
if [ $st = 0 ]; then
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_RECO >/dev/null 2>&1
    mkdir p2
    cd p2
    cp $PMF $RM/$JM.C $T/reco/EmbMerge3.h $T/reco/HitOcc.h $T/reco/EmbTruth.h $T/reco/EmbTruthNodes.h $T/reco/EmbTruthMaps.h .
    export SIMDST=$S0 SIMDST2=$SX EMBTPCSHIFT=$SH EMBPAIRS=$PAIRS EMBSKIP=$SKIP EMBXINGFILE=$VX EMBX0FILE=$V0 EMBTPCDEAD=$MASK
    [ -n "$EMBTRUTH" ] && export EMBTRUTHFILE=$TRU # [emb-truth]
    t1=$(date +%s)
    [ -n "$PYM" ] && export SIMDST=$SX EMBX0FILE=$WK/nox0.txt
    [ -n "$EMBDATAONLY" ] && {
      unset SIMDST SIMDST2
      echo "EMBJOB EMBDATAONLY: pass 2 without embedded hits"
    } # [emb-ref] no SIMDST -> EmbMerge3 is not registered
    root.exe -q -b "$PM.C($N,\"$IN\",\"SEED_$TAG-$R8-$S5.root\",\"$DBT\")" >log_poly.txt 2>&1
    s1=$?
    t2=$(date +%s)
    if [ "$VTXRECO" = ivf ]; then export EMBVTXIVF=1; fi
    echo SEED_$TAG-$R8-$S5.root >jc.list
    root.exe -q -b "$JM.C($N,\"TRK_$TAG-$R8-$S5.root\",\"$DBT\",\"jc.list\")" >log_jobc.txt 2>&1
    s2=$?
    mv TRK_$TAG-$R8-$S5.root $EMB 2>/dev/null
    echo "PROD $TAG poly rc $s1 $((t2 - t1)) s | jobc rc $s2 $(($(date +%s) - t2)) s"
    grep -h "EMBMERGE\|EMBPROD\|EMBSKIP\|ConfigurePTCorrectedField\|final kEff" log_poly.txt | grep -v "EMBMERGE. ev " | head -12 | cut -c1-220
    grep -h -m1 "EMBJOBC vertex finder" log_jobc.txt
    grep -h "error:\|segmentation\|\*\*\* Break" log_poly.txt log_jobc.txt | sort | uniq -c | head -4 | cut -c1-200
    [ -n "$EMBTRUTH" ] && grep -h "^EMBTRUTH events" log_poly.txt # [emb-truth]
    [ -n "$EMBTRUTHMAPS" ] && grep -h "^EMBTRUTHNODES events\|^EMBTRUTHMAPS events" log_poly.txt log_jobc.txt | cut -c1-300
  ) >>$LOG 2>&1
  [ -s $EMB ] || {
    echo "EMBJOB STOP: no embedded output" >>$LOG
    st=5
  }
fi

# [emb-truthC] EMBTRUTH: the truth particle of every fitted track (tree tassign of the truth file), for the candidate matching
#   by clusters of effemb3t.C / effD2.C / effKs.C
if [ $st = 0 ] && [ -n "$TRU" ] && [ -s "$TRU" ] && [ -s $EMB ]; then
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir ta
    cd ta
    cp $T/ana/trkassign.C .
    root -l -b -q "trkassign.C(\"$EMB\",\"$TRU\")" 2>&1 | grep "TASSIGN\| error"
  ) >>$LOG 2>&1
fi

# ==================================================================================================
# 10. Analysis, V0 species: KFParticle and V0 efficiency
# ==================================================================================================
if [ $st = 0 ] && [ $KIND = v0 ] && [ -z "$EMBDATAONLY" ]; then
  KP=$(lio_out $OD/kfp_pipi_$TAG.root)
  KL=$(lio_out $OD/kfp_ppi_$TAG.root)
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir kf
    cd kf
    cp $T/ana/kfp/Fun4All_HF_Polyseed.C $T/ana/kfp/HF_selections_Oct26.C $T/ana/effemb3t.C $T/ana/EmbTruthMatch.h .
    KIN=DST_TRKR_TRACKS_${SP}_emb_${TAG//_/x}-$R8-$S5.root
    ln -s $EMB $KIN
    t1=$(date +%s)
    root -l -q -b "Fun4All_HF_Polyseed.C(-1,\"$KIN\",\"$WK/kout/\",0)" >kfp.txt 2>&1
    echo "KFP rc $? wall $(($(date +%s) - t1)) s"
    grep -m5 "error\|Error in <TFile\|Break" kfp.txt | cut -c1-200
    fp=$(find $WK/kout -name "*pipi_reco*.root" | head -1)
    fl=$(find $WK/kout -name "*ppi_reco*.root" | grep -v pipi | head -1)
    [ -n "$fp" ] && cp $fp $KP
    [ -n "$fl" ] && cp $fl $KL
    for k in 0 x; do
      EF=$E0
      SDF=$SD0
      VF=$V0
      [ $k = x ] && {
        EF=$EX
        SDF=$SDX
        VF=$VX
      }
      TA=""
      [ -n "$TRU" ] && TA=",0,\"$TRU\",$([ $k = x ] && echo 1 || echo 0)" # [emb-truthC]
      ROOT_INCLUDE_PATH=$T/config:$ROOT_INCLUDE_PATH root -l -b -q "effemb3t.C(\"$KP\",\"$KL\",\"$SDF\",\"$PAIRS\",\"$VF\",\"$EF\"$TA)" 2>&1 | grep "EFFEMB\| error" | sed "s/^/[$k] /"
    done
  ) >>$LOG 2>&1
  rm -rf $WK/kout
fi

# ==================================================================================================
# 11. Analysis, charged tracks: single-track efficiency
# ==================================================================================================
if [ $st = 0 ] && [ $KIND = trk ] && [ -z "$EMBDATAONLY" ]; then
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir te
    cd te
    cp $T/ana/trkeff.C .
    for k in 0 x; do
      EF=$E0
      SDF=$SD0
      VF=$V0
      [ $k = x ] && {
        EF=$EX
        SDF=$SDX
        VF=$VX
      }
      root -l -b -q "trkeff.C(\"$EMB\",\"$SDF\",\"$PAIRS\",\"$VF\",\"$EF\",$PT0,$PT1,$Y0,$Y1,\"$TRU\",$([ $k = x ] && echo 1 || echo 0))" 2>&1 | grep "TRKEFF\| error" | sed "s/^/[$k] /"
    done
  ) >>$LOG 2>&1
fi

# ==================================================================================================
# 12. Analysis, open charm: candidates and truth matching
# ==================================================================================================
# [emb-charm] open charm: candidates with the release KFParticle (ana/kfp/Fun4All_charm_KFP.C, cuts of the HF data
#   production), truth matching with effD2.C
# [emb-hf] species Kshort_hf: channel Ks of the same macro, truth matching with effKs.C (= effD2.C with the daughter
#   phi also compared at the closest approach to the production vertex). With XING_X=pythia_sig there is no crossing-0
#   truth file and every generated particle is at crossings 1-359.
EM=effD2
[ "$KCH" = Ks ] && EM=effKs
if [ $st = 0 ] && [ $KIND = charm ] && [ -z "$EMBDATAONLY" ]; then
  KC=$(lio_out $OD/kfp_${KCH}_$TAG.root)
  DM=$(lio_out $OD/dmatch_$TAG.root)
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir kc
    cd kc
    cp $T/ana/kfp/Fun4All_charm_KFP.C $T/ana/kfp/dstar_skim.C $T/ana/effD2.C $T/ana/effKs.C $T/ana/EmbTruthMatch.h .
    KIN=DST_TRKR_TRACKS_${SP}_emb_${TAG//_/x}-$R8-$S5.root
    ln -s $EMB $KIN
    t1=$(date +%s)
    root.exe -b -q "Fun4All_charm_KFP.C(-1,\"$KIN\",\"$WK/kout\",\"$KCH\")" >kfp.txt 2>&1
    echo "KFP ($KCH, release $REL_ANA library) rc $? wall $(($(date +%s) - t1)) s"
    grep -m4 "CHARMCUTS\|DSTARCUTS\|dstarSkim\|^nEventsProcessed" kfp.txt | cut -c1-250
    grep -m5 "error\|Error in <TFile\|Break" kfp.txt | cut -c1-200
    grep -q "^All done" kfp.txt || echo "KFP no All done"
    fd=$(ls $WK/kout/KFP_${KCH}_*.root 2>/dev/null | head -1)
    [ -n "$fd" ] && cp $fd $KC
    TA=""
    [ -n "$TRU" ] && TA=",\"$TRU\"" # [emb-truthC]
    EFFD_TRK="$ETRK" root -l -b -q "$EM.C+(\"$KC\",\"$SD0\",\"$SDX\",\"$PAIRS\",\"$V0\",\"$VX\",\"$DM\"$TA)" 2>&1 | grep "EFFD\| error"
  ) >>$LOG 2>&1
  rm -rf $WK/kout
  [ -s $KC ] && [ -s $DM ] || {
    echo "EMBJOB STOP: no charm candidate / matching output" >>$LOG
    st=6
  }
fi

# ==================================================================================================
# 13. Analysis, PYTHIA mode
# ==================================================================================================
if [ $st = 0 ] && [ -n "$PYM" ] && [ "$PYM" != SIG ] && [ "$PYM" != HSIG ] && [ -z "$EMBDATAONLY" ]; then # [emb-hf] pythia_sig: analysis of the species (block 12)
  KP=$(lio_out $OD/kfp_pipi_$TAG.root)
  KL=$(lio_out $OD/kfp_ppi_$TAG.root)
  GV=$(lio_out $OD/sidev0x_$TAG.txt)
  GT=$(lio_out $OD/sidetrkx_$TAG.txt)
  EV=$(lio_out $OD/effv0x_$TAG.root)
  ET=$(lio_out $OD/efftrkx_$TAG.root)
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir pa
    cd pa
    cp $T/ana/kfp/Fun4All_HF_Polyseed.C $T/ana/kfp/HF_selections_Oct26.C $T/ana/effemb3t.C $T/ana/EmbTruthMatch.h $T/ana/trkeff.C $T/ana/g4side.C .
    root -l -b -q "g4side.C(\"$SX\",\"$GV\",\"$GT\")" 2>&1 | grep "G4SIDE\| error"
    KIN=DST_TRKR_TRACKS_${SP}_emb_${TAG//_/x}-$R8-$S5.root
    ln -s $EMB $KIN
    t1=$(date +%s)
    root -l -q -b "Fun4All_HF_Polyseed.C(-1,\"$KIN\",\"$WK/kout/\",0)" >kfp.txt 2>&1
    echo "KFP rc $? wall $(($(date +%s) - t1)) s"
    grep -m5 "error\|Error in <TFile\|Break" kfp.txt | cut -c1-200
    fp=$(find $WK/kout -name "*pipi_reco*.root" | head -1)
    fl=$(find $WK/kout -name "*ppi_reco*.root" | grep -v pipi | head -1)
    [ -n "$fp" ] && cp $fp $KP
    [ -n "$fl" ] && cp $fl $KL
    TA=""
    [ -n "$TRU" ] && TA=",0,\"$TRU\",1" # [emb-truthC]
    ROOT_INCLUDE_PATH=$T/config:$ROOT_INCLUDE_PATH root -l -b -q "effemb3t.C(\"$KP\",\"$KL\",\"$GV\",\"$PAIRS\",\"$VX\",\"$EV\"$TA)" 2>&1 | grep "EFFEMB\| error" | sed "s/^/[x] /"
    TA="" # [emb-truthX] EMBTRUTH=1: the truth table; the collision is merged from the second simulation input (src 1)
    [ -n "$TRU" ] && TA=",\"$TRU\",1"
    root -l -b -q "trkeff.C(\"$EMB\",\"$GT\",\"$PAIRS\",\"$VX\",\"$ET\",$PT0,$PT1,$Y0,$Y1$TA)" 2>&1 | grep "TRKEFF\| error" | sed "s/^/[x] /"
  ) >>$LOG 2>&1
  rm -rf $WK/kout
  [ -s $EV ] && [ -s $ET ] || {
    echo "EMBJOB STOP: no PYTHIA analysis output" >>$LOG
    st=6
  } # KFP writes no file when there is no candidate
fi

# ==================================================================================================
# 14. Final checks, return code and copy-back of the outputs
# ==================================================================================================
[ $st = 0 ] && [ -z "$PYM" ] && [ -z "$EMBDATAONLY" ] && [ $KIND != charm ] && { [ -s $E0 ] && [ -s $EX ] || {
  echo "EMBJOB STOP: no efficiency output" >>$LOG
  st=6
}; }
# [emb-slim] EMBTRUTHSLIM=1: the simulation files without the Geant4 hits and the hit association (the nodes of a
# file made without EMBTRUTH); the full file is kept if the copy fails or has another number of events
if [ $st = 0 ] && [ -n "$EMBTRUTHSLIM" ]; then
  (
    source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_ANA >/dev/null 2>&1
    mkdir sl
    cd sl
    cp $T/sim/simslim.C .
    for f in $S0 $SX; do
      [ -s $f ] || continue
      t1=$(date +%s)
      r=$(root -l -b -q "simslim.C(\"$f\",\"$f.slim.root\")" 2>&1 | grep "^SIMSLIM events" | tail -n 1)
      n=$(echo "$r" | awk '{print $3}')
      m=$(echo "$r" | awk '{print $6}')
      if [ -n "$n" ] && [ "$n" -gt 0 ] && [ "$n" = "$m" ] && [ -s $f.slim.root ]; then
        echo "EMBJOB EMBTRUTHSLIM $(basename $f | sed -E 's/^[0-9a-f]{8}_//'): $n events, $(stat -c %s $f) -> $(stat -c %s $f.slim.root) bytes, $(($(date +%s) - t1)) s"
        mv -f $f.slim.root $f
      else
        rm -f $f.slim.root
        echo "EMBJOB WARNING: EMBTRUTHSLIM failed for $(basename $f | sed -E 's/^[0-9a-f]{8}_//') ('$r'); the full file is kept"
      fi
    done
  ) >>$LOG 2>&1
fi
echo "EMBJOB END $TAG rc $st wall $(($(date +%s) - t0)) s" >>$LOG
lio_flush || st=1
exit $st
