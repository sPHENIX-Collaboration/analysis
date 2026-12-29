# Input files that are not in the repository (TPC distortion maps, segment maps, dead-pad masks, hit-shift and per-run
# tables) live in a shared directory with the package's own layout: $SHAREDIR/maps/, $SHAREDIR/masks/,
# $SHAREDIR/tables/, and $SHAREDIR/hijing/ (MBD centile tables of the O+O HIJING sample). SHAREDIR in the configuration or the
# environment selects another one.
# Sourced by run/job_emb.sh, prep/job_prep.sh, prep/masks21.sh, prep/cdbdead.sh, diag/dzdata.sh.
SHAREDIR=${SHAREDIR:-/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared}
# shf maps/<file> | masks/<file> | tables/<file>: the file of the package directory if it exists (made there with the
#   prep/ tools), else the shared one
shf() {
  local d
  for d in ${SHF_TOP:-$T} $SHAREDIR; do [ -s $d/$1 ] && {
    echo $d/$1
    return
  }; done
  echo $SHAREDIR/$1
}
# Per-run tables (tables/vdrift_<tag>.txt, tables/tpcshift_<tag>.txt; lines "run value ..."): a run is looked up in the
# table of the package directory first (runs prepared here) and in the shared table second.
# shrun tables/<table> RUN: the value (second column) of the run, empty if the run is in neither table
shrun() {
  local d v
  for d in ${SHF_TOP:-$T} $SHAREDIR; do
    [ -s $d/$1 ] || continue
    v=$(awk -v r=$2 '$1 == r {print $2; exit}' $d/$1)
    [ -n "$v" ] && {
      echo $v
      return
    }
  done
}
# shhas tables/<table>: true if the table exists in the package directory or in the shared one
shhas() { [ -s ${SHF_TOP:-$T}/$1 ] || [ -s $SHAREDIR/$1 ]; }
# shruns tables/<table>: the run numbers of both tables
shruns() { cat ${SHF_TOP:-$T}/$1 $SHAREDIR/$1 2>/dev/null | awk '$1 ~ /^[0-9]+$/ {print $1}' | sort -un; }
