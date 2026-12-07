#!/bin/bash
# arg: chunk id (000-249). Scans the calo files in chunks/c<id>, writes out/c<id>.out
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.579 >/dev/null 2>&1
cd /sphenix/user/bkimelman/analysis/track_EEC/track_calo_QA/caloZeroScan
root -l -b -q "fscan.C(\"chunks/c$1\",\"out/c$1.out.tmp\",333)" && mv out/c$1.out.tmp out/c$1.out
