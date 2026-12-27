#!/bin/bash
# HeavyFlavorCharm stage "vpc": reconstructed vertices per embedded PYTHIA collision (mean number of vertices in the embedded crossing minus that in a
# data-only control crossing), for the PYTHIA D+- and the PYTHIA K0S samples and both runs. It converts an embedding ratio per generated collision into
# a ratio per reconstructed vertex, the denominator of the data.
# usage: scripts/vpc.sh [tag]      output: $HFC_OUT/$HFC_SET/vpc[_<tag>]/, log vpc.log with the marker "VPC DONE" or "VPC STOP"; result vpc.txt (VPC lines)
# Inputs: pyeff_<run>.root of the stages embpy ($VPC_PYD_DIR) and embks ($VPC_PYKS_DIR).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir vpc "$1") || exit 1
cd $A; exec > vpc.log 2>&1
echo "VPC start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy vpc.C || { echo "VPC STOP: macro missing"; exit 1; }
mkdir -p emb9py_dplus emb10ks   # vpc.C reads <top>/emb9py_dplus/ana_final/pyeff_<run>.root and <top>/emb10ks/ana_vtx/pyeff_<run>.root
ln -s $VPC_PYD_DIR emb9py_dplus/ana_final; ln -s $VPC_PYKS_DIR emb10ks/ana_vtx
for r in $RUN_HI $RUN_LO; do for f in emb9py_dplus/ana_final/pyeff_$r.root emb10ks/ana_vtx/pyeff_$r.root; do [ -s $f ] || { echo "VPC STOP: missing $f"; exit 1; }; done; done
hfc_compile vpc || { echo "VPC STOP: compilation"; exit 1; }
HFC_VPC_TOP=$A hfc_root vpc 'vpc()' vpc_root.log; grep "^VPC" vpc_root.log > vpc.txt
echo "VPC lines $(wc -l < vpc.txt) | error lines $(grep -c -i ' error' vpc_root.log)"; cat vpc.txt | cut -c1-200
[ "$(wc -l < vpc.txt)" -ge 4 ] && echo "VPC DONE $(date)" || echo "VPC STOP: fewer than four samples $(date)"
