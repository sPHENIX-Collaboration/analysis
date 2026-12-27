#!/bin/bash
# HeavyFlavorCharm stage "kscmp": K0S in data against the two K0S embeddings in the high-rate and the low-rate run, bin by bin: mass peak (position,
# width, yield from fits in slices), share of the signal per bin of the K0S and cut variables, and the high-rate / low-rate ratio per bin.
# usage: scripts/kscmp.sh [tag]      output: $HFC_OUT/$HFC_SET/kscmp[_<tag>]/, log kscmp.log with the marker "KSCMP DONE" or "KSCMP STOP"
#   kscd.C (data) and ksce.C (matched embedded candidates) fill the same fine histograms (variable x mass, selection and binning in kscb.h);
#   kscf2.C forms the bins, fits and prints kscmp.txt (lines KSC = peak, KSCSH = share per bin, KSCR = ratio of the runs) and two figures.
#   norm.txt: data vertices per run and reconstructed vertices per embedded PYTHIA collision (denominators of the per-vertex ratios).
# About 2 minutes on a login node.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir kscmp "$1") || exit 1
cd $A; exec > kscmp.log 2>&1
echo "KSCMP start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy kscb.h kscd.C ksce.C kscf2.C || { echo "KSCMP STOP: a macro is missing"; exit 1; }
hfc_compile kscd ksce kscf2 || { echo "KSCMP STOP: compilation"; exit 1; }
for r in $KS_RUNS; do
  for f in $KS_SEGLIST_DIR/s_$r.txt $KS_FILELIST_DIR/f_$r.txt $KS_EMBLIST_DIR/l_ks_$r.txt $KS_EMBLIST_DIR/l_pyks_$r.txt; do
    [ -s $f ] || { echo "KSCMP STOP: missing $f"; exit 1; }
  done
  echo "KSCMP $r: sample segments $(wc -l < $KS_SEGLIST_DIR/s_$r.txt) data files $(wc -l < $KS_FILELIST_DIR/f_$r.txt) chunks ks $(wc -l < $KS_EMBLIST_DIR/l_ks_$r.txt) pyks $(wc -l < $KS_EMBLIST_DIR/l_pyks_$r.txt)"
  (nice root -l -b -q -e "gSystem->Load(\"kscd_C.so\"); kscd(\"$KS_SEGLIST_DIR/s_$r.txt\",\"$KS_FILELIST_DIR/f_$r.txt\",\"d_$r.root\")" > d_$r.log 2>&1) &
done
for m in pyks ks; do
  for r in $KS_RUNS; do
    hfc_root ksce "ksce(\"$KS_EMBLIST_DIR/l_${m}_$r.txt\",\"${m}$r\",\"e_${m}_$r.root\")" e_${m}_$r.log; grep "^KSCE\|STOP" e_${m}_$r.log
  done
done
wait
for r in $KS_RUNS; do grep "^KSCD \|STOP" d_$r.log; done

# denominators: data vertices of the sample segments per run; vertices per embedded PYTHIA collision per run
for r in $KS_RUNS; do echo "nvx$r $(awk -v r=$r '$1 == "DVS" && $2 == r {s += $5} END {print s}' $KS_NORM_DVS)"; done > norm.txt
sed -n 's/^VPC pyks\([0-9]*\) .*nxc-nctl\/0.925 \([0-9.]*\) +- \([0-9.]*\) .*/v\1 \2 \3/p' $KS_NORM_VPC >> norm.txt
sed 's/^/KSCMP norm /' norm.txt

hfc_root kscf2 'kscf2(".")' kscf2.log; grep "^KSC" kscf2.log > kscmp.txt
echo "KSCMP fit lines $(grep -c '^KSC ' kscmp.txt) share lines $(grep -c '^KSCSH' kscmp.txt) ratio lines $(grep -c '^KSCR' kscmp.txt) | figures $(ls kscmp_mass.png kscmp_shape.png 2> /dev/null | wc -l) of 2 | error lines $(cat d_*.log e_*.log kscf2.log | grep -c -i 'error\|STOP\|segmentation')"
[ -s kscmp.txt ] && [ -s kscmp_mass.png ] && [ -s kscmp_shape.png ] && echo "KSCMP DONE $(date)" || echo "KSCMP STOP: fit step failed $(date)"
