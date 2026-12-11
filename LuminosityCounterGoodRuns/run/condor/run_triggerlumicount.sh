#!/bin/bash
# Condor job: TriggerLumiCount on a group of DST segments, one output file per segment.
#   run_triggerlumicount.sh <segment list> <output dir> <release> <cdb tag> <install dir> <macro>
# The segment list has one line "run segment file" per segment.

LUMI_LIST=$1
LUMI_OUTDIR=$2
LUMI_RELEASE=$3
LUMI_CDBTAG=$4
LUMI_INSTALL=$5
LUMI_MACRO=$6

source /opt/sphenix/core/bin/sphenix_setup.sh -n "$LUMI_RELEASE" > /dev/null 2>&1
source /opt/sphenix/core/bin/setup_local.sh "$LUMI_INSTALL" > /dev/null 2>&1

cd "${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}" || exit 1

nfail=0
while read -r LUMI_RUN LUMI_SEG LUMI_DST; do
  LUMI_OUT=triggerlumicount_${LUMI_RUN}_${LUMI_SEG}.root
  root.exe -b -q -l "${LUMI_MACRO}(\"${LUMI_DST}\",\"${LUMI_OUT}\",${LUMI_RUN},${LUMI_SEG},0,\"${LUMI_CDBTAG}\")"
  rc=$?
  if [[ $rc -ne 0 || ! -s $LUMI_OUT ]]; then
    echo "SEGMENT FAILED run=$LUMI_RUN seg=$LUMI_SEG rc=$rc"
    nfail=$((nfail + 1))
    continue
  fi
  mkdir -p "$LUMI_OUTDIR/$LUMI_RUN"
  cp "$LUMI_OUT" "$LUMI_OUTDIR/$LUMI_RUN/"
  rm -f "$LUMI_OUT"
  echo "SEGMENT DONE run=$LUMI_RUN seg=$LUMI_SEG"
done < "$LUMI_LIST"

exit $((nfail > 0))
