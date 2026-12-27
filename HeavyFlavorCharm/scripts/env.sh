#!/bin/bash
# HeavyFlavorCharm/scripts/env.sh: sourced by every stage script. Sets HFC_TOP (the package directory), reads config/hfc.cfg and the result set
# config/sets/$HFC_SET.cfg, sets up the release $HFC_REL and defines the helper functions of the stage scripts.
HFC_TOP=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source $HFC_TOP/config/hfc.cfg
if [ ! -s $HFC_TOP/config/sets/$HFC_SET.cfg ]; then echo "HFC STOP: no result set config/sets/$HFC_SET.cfg"; return 1; fi
source $HFC_TOP/config/sets/$HFC_SET.cfg
source /opt/sphenix/core/bin/sphenix_setup.sh -n $HFC_REL > /dev/null 2>&1
HFC_MAC=$HFC_TOP/macros

# hfc_newdir <stage> [tag]: creates the output directory of a stage, $HFC_OUT/$HFC_SET/<stage>[_<tag>], and prints it; fails if it exists.
hfc_newdir() {
  local d=$HFC_OUT/$HFC_SET/$1${2:+_$2}
  if [ -e $d ]; then echo "HFC STOP: $d exists (give another tag)" >&2; return 1; fi
  mkdir -p $d && echo $d
}
# hfc_copy <files>: copies macros and headers of the package into the current directory and prints their checksums.
hfc_copy() {
  local f
  for f in "$@"; do cp $HFC_MAC/$f . || return 1; echo "HFC md5 $f $(md5sum $f | cut -c1-12)"; done
}
# hfc_compile <macro names>: compiles each macro with ACLiC in the current directory.
hfc_compile() {
  local m
  for m in "$@"; do
    root -l -b -q -e ".L $m.C+" > compile_$m.log 2>&1
    if [ ! -e ${m}_C.so ]; then echo "HFC STOP: $m.C does not compile"; grep -i "error" compile_$m.log | head -8; return 1; fi
  done
  echo "HFC compiled $* $(date)"
}
# hfc_root <macro name> <call> <log file>: runs one call of a compiled macro.
hfc_root() { root -l -b -q -e "gSystem->Load(\"$1_C.so\"); $2" > $3 2>&1; }
