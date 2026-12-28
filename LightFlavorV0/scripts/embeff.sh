#!/bin/bash
# V0 efficiency of an embedding sample, computed in this package from the saved chunk outputs (macros/embeff.C): the candidate selection is
# the one of the data (macros/cutvars.h) with the cuts of the set (ETADAU ...); no PID cut (its efficiency comes from data).
#   usage: embeff.sh SAMPLE [0|x ...]        SAMPLE = directory under $SETDIR/emb (e.g. v0); default: both crossing classes
# Inputs:  $SETDIR/emb/<SAMPLE>/<chunk>/ (TrkEmbedding run/job_emb.sh); seed tables of the data stage $SETDIR/data/run_*/nss/ (nSiSeeds class)
# Outputs: $SETDIR/eff/<SAMPLE>_{0,x}.root, $SETDIR/eff/<SAMPLE>_chunks.txt, $SETDIR/logs/embeff_<SAMPLE>_{0,x}.{txt,err}
source "$(dirname "$0")/env.sh"; S=$1; shift
[ -n "$S" ] && [ -d "$SETDIR/emb/$S" ] || { echo "usage: embeff.sh SAMPLE [0|x ...]   (no directory $SETDIR/emb/$S)"; exit 2; }
lfv0_root; W=$(PID7EFF_H= lfv0_work embeff) || exit 1;   # no PID table needed here
cd $W; mkdir -p $SETDIR/eff; L=$SETDIR/eff/${S}_chunks.txt
# chunk list: env EMBEFF_LIST = file with one chunk directory per line (e.g. the chunks of a production list that ended with rc 0);
# unset = every directory of the sample
if [ -n "$EMBEFF_LIST" ]; then [ -s "$EMBEFF_LIST" ] || { echo "embeff.sh: no list $EMBEFF_LIST"; exit 2; }; sort "$EMBEFF_LIST" > $L.new && mv $L.new $L
else find $SETDIR/emb/$S -mindepth 1 -maxdepth 1 -type d | sort > $L; fi
lfv0_prov embeff "sample $S chunks $(wc -l < $L) list ${EMBEFF_LIST:-all-directories} CV_ETADAU=${CV_ETADAU:-unset} CV_PTDAU=${CV_PTDAU:-unset}"; st=0
for k in ${*:-0 x}; do
  [ $k = x ] && q=1 || q=0
  env -u CV_PID7 $RS root -l -b -q "embeff.C+(\"$L\",$q,\"$SETDIR/eff/${S}_$k.root\",\"$SETDIR/data/run_{R8}/nss/nss_table_{R8}_{S5}.root\")" < /dev/null > $G/embeff_${S}_$k.txt 2> $G/embeff_${S}_$k.err; r=$?
  grep "^EMBEFF" $G/embeff_${S}_$k.txt | grep -v "\.\.\." | sed "s/^/[$k] /"; echo "EMBEFF.SH $S $k rc $r"
  [ $r -eq 0 ] && grep -q "^EMBEFF K_S0" $G/embeff_${S}_$k.txt || st=1
done
chmod -R go-rwx $SETDIR/eff $G; exit $st
