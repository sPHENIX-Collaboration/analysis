#!/bin/bash
# data-only reconstruction of an embedding chunk (same release/macros as pass 2 of job_emb.sh, no embedded hits): run seg ch [N] [REL]
RUN=$1; SEG=$2; CH=$3; N=${4:-200}; REL=${5:-ana.585}; DBT=2026p005; PM=poly_emb3; JM=jobc_emb; OSUF=585
[ $REL = ana.591 ] && { DBT=2026p007; PM=poly_emb591; JM=jobc_emb591; OSUF=591; }
# optional: 6 = CDB tag override, 7 = output-dir suffix, 8 = 1 keeps the full TRKR_CLUSTER container
[ -n "$6" ] && [ "$6" != 0 ] && DBT=$6; [ -n "$7" ] && [ "$7" != 0 ] && OSUF=$OSUF$7; [ "$8" = 1 ] && export KEEPCLUS=1
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${LOGNAME}
D=/sphenix/tg/tg01/hf/yezhenyu/embedding/20261209/analysis/TrkEmbedding/emb; OD=$D/out_pp${RUN}_${OSUF}_dataonly; mkdir -p $OD
R8=$(printf %08d $RUN); S5=$(printf %05d $SEG); LO=$(( RUN / 100 * 100 )); RD=run_$(printf %08d $LO)_$(printf %08d $(( LO + 100 ))); SKIP=$(( CH * N ))
IN=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana581_2026p005_v001/DST_COMBINED/$RD/DST_COMBINED_run3pp_ana581_2026p005_v001-$R8-$S5.root
TAG=data${RUN}_s${S5}_c${CH}; LOG=$OD/log_$TAG.txt
WK=${_CONDOR_SCRATCH_DIR:-/tmp/yz_dr_$$}/work; mkdir -p $WK; cd $WK
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL > /dev/null 2>&1; export EMBSYS=pp
if [ $PM = poly_emb3 ]; then cp $D/emb3/poly_emb3.C $D/code/prod581/jobc_emb.C .; else cp $D/code/prod591/$PM.C $D/code/prod591/$JM.C .; fi; cp $D/emb3/EmbMerge3.h $D/emb3/HitOcc.h .
unset SIMDST SIMDST2; t1=$(date +%s)
EMBSKIP=$SKIP root.exe -q -b "$PM.C($N,\"$IN\",\"SEED_$TAG-$R8-$S5.root\",\"$DBT\")" > log_poly.txt 2>&1; s1=$?; t2=$(date +%s)
echo SEED_$TAG-$R8-$S5.root > jc.list; root.exe -q -b "$JM.C($N,\"TRK_$TAG-$R8-$S5.root\",\"$DBT\",\"jc.list\")" > log_jobc.txt 2>&1; s2=$?
cp TRK_$TAG-$R8-$S5.root $OD/dataonly_$TAG.root
{ echo "DATARECO $TAG input $IN skip $SKIP N $N release $REL CDB $DBT | poly rc $s1 $(( t2 - t1 )) s | jobc rc $s2 $(( $(date +%s) - t2 )) s"; grep -h "EMBSKIP\|EMBPROD" log_poly.txt | head -4; grep -h "error:\|segmentation\|\*\*\* Break" log_poly.txt log_jobc.txt | sort | uniq -c | head -4 | cut -c1-200; } > $LOG
exit $(( s1 + s2 ))
