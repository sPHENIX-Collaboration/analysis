#!/bin/bash
# HeavyFlavorCharm stage "ksvars": signal distributions of 32 K0S -> pi+ pi- quantities (kinematics, rapidity of the K0S and of its daughters, track
# quality, vertex and decay-topology variables) in data, in the single-K0S embedding (pT-reweighted to the data), in the PYTHIA-K0S embedding and in the
# reference simulation, per run and between the two runs; and the MVTX / INTT / TPC hit counts of the daughter tracks in the simulated samples.
# usage: scripts/ksvars.sh [tag]      output: $HFC_OUT/$HFC_SET/ksvars[_<tag>]/, log ksvars.log with the marker "KSVARS DONE" or "KSVARS STOP"
#   1. candidate trees, one entry per selected candidate: kvd4.C (data), kve4.C (embedding, truth-matched), kvm4.C (reference simulation)
#   2. kvf11.C: sideband-subtracted distributions, pT weights, chi2 between samples and between runs, figures. For K0S |y| < 0.5 and |y| < 1.0,
#      each with the signal window +-20 MeV (cmp_y05.txt, cmp_y10.txt, figures kvy05_*.png, kvy10_*.png) and +-12 MeV (cmp_y05_alt.txt,
#      cmp_y10_alt.txt), and without the rapidity cut (cmp_nocut.txt)
#   3. kvn2.C: hit counts with the PYTHIA embedding as reference (hit_y05.txt, hit_y10.txt, ..._alt.txt, figures kvny05_hit.png, kvny10_hit.png)
# About 6 minutes on a login node (up to three ROOT processes at a time). Selection: macros/kscb.h; variables: kvb.h; binning: kvb2.h, kvb4.h.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir ksvars "$1") || exit 1
cd $A; exec > ksvars.log 2>&1
echo "KSVARS start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP"
hfc_copy kscb.h kvb.h kvb2.h kvb4.h kvd4.C kve4.C kvm4.C kvf11.C kvn2.C || { echo "KSVARS STOP: a macro is missing"; exit 1; }
hfc_compile kvd4 kve4 kvm4 kvf11 kvn2 || { echo "KSVARS STOP: compilation"; exit 1; }
for r in $KS_RUNS; do
  for f in $KS_SEGLIST_DIR/s_$r.txt $KS_FILELIST_DIR/f_$r.txt $KS_EMBLIST_DIR/l_ks_$r.txt $KS_EMBLIST_DIR/l_pyks_$r.txt; do
    [ -s $f ] || { echo "KSVARS STOP: missing $f"; exit 1; }
  done
done

# 1a. reference simulation: the first $KS_SIM_NFILES files in three parts; one tree, linked under both run numbers (the sample has no run)
ls -f $KS_SIM_DIR | grep '^outputKFParticle_pipi_reco_[0-9]*\.root$' | sort | sed "s|^|$KS_SIM_DIR/|" > all.txt
head -n $KS_SIM_NFILES all.txt > use.txt; split -n l/3 -d use.txt part_
for p in part_0?; do (nice root -l -b -q -e "gSystem->Load(\"kvm4_C.so\"); kvm4(\"$p\",\"m_$p.root\")" > $p.log 2>&1) & done; wait
hadd -f e_mdc.root m_part_0?.root > hadd.log 2>&1; grep -h "^KMC " part_0?.log > kmc.txt
for r in $KS_RUNS; do ln -s e_mdc.root e_mdc_$r.root; done
echo "KSVARS reference simulation: $(wc -l < use.txt) files $(date)"

# 1b. data (in the background) and the two embedding samples
for r in $KS_RUNS; do
  (nice root -l -b -q -e "gSystem->Load(\"kvd4_C.so\"); kvd4(\"$KS_SEGLIST_DIR/s_$r.txt\",\"$KS_FILELIST_DIR/f_$r.txt\",\"d_$r.root\")" > d_$r.log 2>&1) &
done
for m in pyks ks; do
  for r in $KS_RUNS; do
    hfc_root kve4 "kve4(\"$KS_EMBLIST_DIR/l_${m}_$r.txt\",\"${m}$r\",\"e_${m}_$r.root\")" e_${m}_$r.log; grep "^KVE " e_${m}_$r.log
  done
done
wait
for r in $KS_RUNS; do grep "^KVD " d_$r.log; done
echo "KSVARS trees done $(date)"

# 2. and 3. comparison and hit counts for the two rapidity cuts and the two signal windows
bad=0
CAND="^KVF \|^KVY\|^KVN\|^KVW\|^KVE"   # lines with the candidate counts, weights and effective entries
for y in 05 10; do
  yc=1.0; [ $y = 05 ] && yc=0.5
  hfc_root kvf11 "kvf11(\".\", 0.020, \"kvy$y\", $yc)" kvf_y$y.log;       grep "^KV" kvf_y$y.log > cmp_y$y.txt
  hfc_root kvf11 "kvf11(\".\", 0.012, \"\", $yc)" kvf_y${y}_alt.log;      grep "^KV" kvf_y${y}_alt.log > cmp_y${y}_alt.txt
  hfc_root kvn2 "kvn2(\".\", 0.020, \"kvny$y\", $yc)" kvn_y$y.log;        grep "^KV\|^KH" kvn_y$y.log > hit_y$y.txt
  hfc_root kvn2 "kvn2(\".\", 0.012, \"\", $yc)" kvn_y${y}_alt.log;        grep "^KV\|^KH" kvn_y${y}_alt.log > hit_y${y}_alt.txt
  for a in "" _alt; do   # the hit macro must have used the same candidates and weights as the comparison macro
    grep "$CAND" hit_y$y$a.txt | cmp -s - <(grep "$CAND" cmp_y$y$a.txt) || { echo "KSVARS hit_y$y$a.txt: candidate lines differ from cmp_y$y$a.txt"; bad=1; }
  done
  echo "KSVARS |y| < $yc:"; grep "^KVY\|^KVN\|^KVE" cmp_y$y.txt
done
hfc_root kvf11 "kvf11(\".\", 0.020, \"\", 99)" kvf_nocut.log; grep "^KV" kvf_nocut.log > cmp_nocut.txt

nf=$(ls kvy05_*.png kvy10_*.png kvy05d_*.png kvy10d_*.png kvny05_hit.png kvny10_hit.png 2> /dev/null | wc -l)
nd=$(cat kvf_*.log kvn_*.log | grep -c 'KVF done')
echo "KSVARS figures $nf of 18 | macro passes finished $nd of 9 | error lines $(cat part_0?.log hadd.log d_*.log e_*.log kvf_*.log kvn_*.log 2> /dev/null | grep -c -i 'error\|STOP\|segmentation\|KMCBAD')"
[ $bad = 0 ] && [ $nd = 9 ] && [ $nf = 18 ] && echo "KSVARS DONE $(date)" || echo "KSVARS STOP: a step failed $(date)"
