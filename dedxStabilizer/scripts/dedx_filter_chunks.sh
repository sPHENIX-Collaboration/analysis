#!/bin/bash
# dedx_filter_chunks.sh (2026-12-16): keep segments without a dE/dx calibration out of a Collect pass.
#
# Runs after the check_<tag>_dsts.sh step that wrote <listdir>/jobs_<run>.list ("<segment> <tracks DST path>").
# Reads the segment status file from the observer prepass (observer/makeDedxTable.C -> dedxStatus_<tag>_<system>.txt:
# "run segLo segHi status", segHi -1 = open end, status 0 = ok) and, per run:
#   <listdir>/jobs_dedxok_<run>.list    segments with status 0
#   <listdir>/dedxskip_<run>.txt        "<segment> <status> <path>" for every segment left out (status -1 = run not in
#                                       the table: no calibration, never a fallback)
#   <listdir>/chunks_<run>/ + chunks_<run>.list   rebuilt from jobs_dedxok_<run>.list (same layout as the
#                                       check script: CHUNK consecutive kept segments per job, default 10)
# A run that is not in the status file loses all its segments. The status file's tag must appear in the DST paths.
#
# Usage: [CHUNK=10] ./dedx_filter_chunks.sh <dedxStatus_<tag>.txt> <listdir> <run> [<run> ...]

if [ $# -lt 3 ]; then
  echo "Usage: [CHUNK=10] $0 <dedxStatus file> <listdir> <run> [<run> ...]"
  exit 1
fi
STATUS=$1
OUT=$2
shift 2
CHUNK=${CHUNK:-10}

if [ ! -s "${STATUS}" ]; then
  echo "ERROR: status file ${STATUS} missing or empty"
  exit 1
fi
TAG=$(awk '$1=="#" && $2=="tag" {print $3; exit}' "${STATUS}")
if [ -z "${TAG}" ]; then
  echo "ERROR: no '# tag' line in ${STATUS}"
  exit 1
fi
echo "dE/dx status ${STATUS} (tag ${TAG}), chunks of ${CHUNK}"

for run in "$@"; do
  jobs="${OUT}/jobs_${run}.list"
  if [ ! -s "${jobs}" ]; then
    echo "run ${run}: ${jobs} missing or empty - skipped"
    continue
  fi
  if ! head -1 "${jobs}" | grep -q -- "${TAG}"; then
    echo "ERROR run ${run}: DST paths in ${jobs} do not carry tag ${TAG} - wrong status file? run not filtered"
    continue
  fi
  ok="${OUT}/jobs_dedxok_${run}.list"
  skip="${OUT}/dedxskip_${run}.txt"
  awk -v r="${run}" -v ok="${ok}" -v skip="${skip}" '
    FNR==NR { if ($1 ~ /^#/ || $1+0 != r) next; n++; lo[n]=$2+0; hi[n]=$3+0; st[n]=$4+0; next }
    { s=$1+0; status=-1
      for (i=1;i<=n;i++) if (s>=lo[i] && (hi[i]<0 || s<=hi[i])) { status=st[i]; break }
      if (status==0) { print > ok; nk++ } else { print $1, status, $2 > skip; ns++ } }
    END { if (!nk) printf "" > ok; if (!ns) printf "" > skip
          printf "run %s: %d segments kept, %d left out%s\n", r, nk, ns, (n ? "" : " (run not in the status file)") }' "${STATUS}" "${jobs}"

  cdir="${OUT}/chunks_${run}"
  rm -rf "${cdir}" "${OUT}/chunks_${run}.list"
  [ -s "${ok}" ] || continue
  mkdir -p "${cdir}"
  : > "${OUT}/chunks_${run}.list"
  awk -v n="${CHUNK}" -v d="${cdir}" -v r="${run}" -v idx="${OUT}/chunks_${run}.list" '
    { seg[NR]=$1; path[NR]=$2 }
    END{ for(i=1;i<=NR;i+=n){ j=(i+n-1<=NR)?i+n-1:NR; lab=seg[i] "-" seg[j]; f=d "/chunk_" r "_" lab ".list"
           for(k=i;k<=j;k++) print path[k] > f; close(f); print lab, f > idx; nc++ }
         printf "  -> %d chunks of up to %d kept segments in %s\n", nc, n, idx }' "${ok}"
done
