#!/bin/bash
# localio.sh - keep HTCondor job I/O on the worker node's scratch disk, touch the TG area only at the start and end.
#
# Source it at the top of a job script (after the sPHENIX setup):
#     source $LFV0_PKG/util/localio.sh
# then
#     IN=$(lio_in  /sphenix/tg/.../input.root)        # default: returns the TG path (read in place); copies only if LIO_COPY_INPUTS=1
#     OUT=$(lio_out /sphenix/tg/.../output.root)      # prints a scratch path; the file is copied to the TG path by lio_flush
#     ... run root with $IN / $OUT ...
#     lio_flush; exit $?                              # copies every registered output (tmp name + mv), returns #failures
#
# Outside HTCondor (no _CONDOR_SCRATCH_DIR) every call is a no-op: lio_in/lio_out return the TG path itself,
# so the same script still runs interactively.
# Submit files should use:  should_transfer_files = YES / when_to_transfer_output = ON_EXIT
# so that the job's stdout/stderr are also written to scratch and copied to the Output/Error paths once, at exit.
# Everything is kept under $_CONDOR_SCRATCH_DIR/lio/ (a subdirectory), so HTCondor's automatic output transfer
# (top-level files only) does not pick up these files.

if [ -n "${_CONDOR_SCRATCH_DIR:-}" ]; then
  LIO_DIR=${_CONDOR_SCRATCH_DIR}/lio
  mkdir -p ${LIO_DIR}/in ${LIO_DIR}/out
  : > ${LIO_DIR}/out.map
  LIO_ON=1
else
  LIO_ON=0
fi
# Inputs are read in place from TG by default (user preference). Set LIO_COPY_INPUTS=1 in a job's environment
# to stage inputs to scratch instead (lio_in / lio_list then copy).
LIO_COPY_INPUTS=${LIO_COPY_INPUTS:-0}

lio_in() {   # lio_in <tg_path> [<tg_path> ...]: copy inputs to scratch (once each), print the local paths
  local f
  for f in "$@"; do
    if [ "$LIO_ON" = 1 ] && [ "$LIO_COPY_INPUTS" = 1 ] && [ -s "$f" ]; then
      local l=${LIO_DIR}/in/$(echo "$f" | md5sum | cut -c1-8)_$(basename "$f")
      [ -s "$l" ] || cp "$f" "$l" || { echo "lio_in: copy failed for $f, reading in place" >&2; echo "$f"; continue; }
      echo "$l"
    else
      echo "$f"
    fi
  done
}

lio_list() {  # lio_list <tg_list> [max_GB=10]: copy all files of a ROOT file list to scratch, print a local list
  local list=$1 maxgb=${2:-10}
  { [ "$LIO_ON" = 1 ] && [ "$LIO_COPY_INPUTS" = 1 ]; } || { echo "$list"; return; }
  local tot=$(xargs -a "$list" du -cb 2>/dev/null | tail -1 | cut -f1)
  local free=$(df -B1 --output=avail ${LIO_DIR} | tail -1)
  if [ -z "$tot" ] || [ "$tot" -gt $((maxgb*1024*1024*1024)) ] || [ "$tot" -gt $((free/2)) ]; then
    echo "lio_list: $(basename $list) is $((${tot:-0}/1048576)) MB (limit ${maxgb} GB, half of free scratch) -> reading in place" >&2
    echo "$list"; return
  fi
  local out=${LIO_DIR}/in/$(basename "$list") f
  : > "$out"
  while read -r f; do [ -n "$f" ] && lio_in "$f" >> "$out"; done < "$list"
  echo "$out"
}

lio_out() {  # lio_out <tg_path>: print a scratch path for the output; remember where it must go
  local f=$1
  if [ "$LIO_ON" = 1 ]; then
    local l=${LIO_DIR}/out/$(echo "$f" | md5sum | cut -c1-8)_$(basename "$f")
    printf '%s %s\n' "$l" "$f" >> ${LIO_DIR}/out.map
    echo "$l"
  else
    echo "$f"
  fi
}

lio_drop_in() {  # free scratch space used by an input copy (optional, for jobs looping over many inputs)
  [ "$LIO_ON" = 1 ] || return 0
  local f; for f in "$@"; do case "$f" in ${LIO_DIR}/in/*) rm -f "$f";; esac; done
}

lio_flush() {  # copy all registered outputs that exist to their TG destinations; return the number of failures
  [ "$LIO_ON" = 1 ] || return 0
  local nfail=0 ncopy=0 l f
  while read -r l f; do
    [ -e "$l" ] || continue
    mkdir -p "$(dirname "$f")"
    if cp "$l" "$f.lio_tmp.$$" && mv -f "$f.lio_tmp.$$" "$f"; then ncopy=$((ncopy+1)); rm -f "$l"
    else echo "lio_flush: FAILED to copy $l -> $f" >&2; rm -f "$f.lio_tmp.$$"; nfail=$((nfail+1)); fi
  done < ${LIO_DIR}/out.map
  echo "lio_flush: copied ${ncopy} output file(s) to the TG area, ${nfail} failure(s)"
  return $nfail
}

# lio_outd <tg_path>: lio_out, and outside HTCondor (where lio_out returns the TG path itself) create its directory
lio_outd() { local p; p=$(lio_out "$1"); mkdir -p "$(dirname "$p")"; echo "$p"; }
