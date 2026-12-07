#!/bin/bash

TRACKEFF_FILEBASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection

hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_??????.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_pos.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_??????_pos.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_neg.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_??????_neg.root

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_pos.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_pos.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_neg.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_neg.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\",\"K_S0\",\"K_\{S\}^\{0\}\"\)
