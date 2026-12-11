#!/bin/bash

TRACKEFF_FILEBASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection

hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_??????.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_pos.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_??????_pos.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_neg.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_??????_neg.root

hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_??????.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_pos.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_??????_pos.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_neg.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_??????_neg.root

hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_MB_??????.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_pos_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_MB_??????_pos.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_neg_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79516_MB_??????_neg.root

hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_MB_??????.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_pos_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_MB_??????_pos.root
hadd -f -k -d . -j ${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_neg_MB.root ${TRACKEFF_FILEBASE}/output/tracking_efficiency_correction_79528_MB_??????_neg.root

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_pos.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516_pos.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_pos.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528_pos.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_neg.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516_neg.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_neg.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528_neg.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\",\"K_S0\",\"K_\{S\}^\{0\}\"\)


root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516_MB.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528_MB.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_pos_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516_pos_MB.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_pos_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528_pos_MB.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79516_neg_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79516_neg_MB.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_tracking_efficiency.C\(\"${TRACKEFF_FILEBASE}/output/merged_tracking_efficiency_79528_neg_MB.root\",\"${TRACKEFF_FILEBASE}/tracking_efficiency_correction_79528_neg_MB.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\",\"K_S0\",\"K_\{S\}^\{0\}\"\)
