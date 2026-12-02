#!/bin/bash
# Merge the trackCaloQA job outputs into one file per sim sample and one data file, for drawTrackCaloQA.C.
#   ./hadd_trackCaloQA.sh [baseDir]
# Writes $baseDir/merged/{sim_jetXX_nopileup,data_Jet10MBD_ana581}.root, all inputs in parallel.
# Uses mergeTrackCaloQA.C, not hadd: hadd breaks the TH3s (labelled cut-level axis). Files of jobs
# still running have no keys yet and are skipped, so rerun this once all jobs are done.
source /opt/sphenix/core/bin/sphenix_setup.sh -n new> /dev/null

# default: the v3 outputs (MBD-matched merged vertex); pass .../trackCaloQA_v2 to re-merge v2
base=${1:-/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v3}
out=$base/merged
here=$(cd $(dirname $0) && pwd)
mkdir -p $out

for d in sim_jet12_nopileup sim_jet20_nopileup sim_jet30_nopileup sim_jet40_nopileup sim_jet50_nopileup simPoly_jet10_nopileup simPoly_jet12_nopileup simPoly_jet20_nopileup simPoly_jet30_nopileup simPoly_jet40_nopileup simPoly_jet50_nopileup simPoly_mb_nopileup simPoly_mb200_pileup200khz data_Jet10MBD_ana581 data_Jet10MBD_ana573; do
  [ -d $base/$d ] || { echo "no $base/$d, skipped"; continue; }
  echo "$d: $(ls $base/$d | grep -c '\.root$') files"
  root -b -q -l "$here/mergeTrackCaloQA.C(\"$out/$d.root\", \"$base/$d\")" > $out/$d.merge.log 2>&1 &
done
wait
tail -qn1 $out/*.merge.log
# v12+: CDB provenance check of every merged file (one entry per job; outputs before v12 have no tree)
for f in $out/*.root; do
  if check_provenance $f > ${f%.root}.provenance.log 2>&1; then echo "$(basename $f): provenance OK"; else echo "$(basename $f): provenance check failed or differs, see ${f%.root}.provenance.log"; fi
done

echo
echo "cd $here; root -b -q 'drawTrackCaloQA.C+(\"$(ls $out/sim*_jet*.root 2> /dev/null | paste -sd, -)\", \"$out/data_Jet10MBD_ana581.root\", \"trackCaloQA_plots.pdf\")'"
