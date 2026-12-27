#!/bin/bash
# HeavyFlavorCharm: all analysis stages of the result set $HFC_SET, one after the other, with a common tag.
# usage: [HFC_SET=<set>] scripts/run_analysis.sh <tag>      (about 50 minutes on a login node)
S="$(dirname "${BASH_SOURCE[0]}")"
[ -n "$1" ] || { echo "usage: scripts/run_analysis.sh <tag>"; exit 1; }
for s in dpyield dpsplit ksrate probes ksfree dpfree kscmp ksvars embks embpy vpc; do bash $S/$s.sh $1 || { echo "RUN_ANALYSIS: stage $s did not start"; exit 1; }; done
