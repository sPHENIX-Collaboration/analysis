#!/bin/bash

FILEBASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/cutEfficiencyCorrection

hadd -d . -f -k -j ${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed.root ${FILEBASE}/systematics_data_min/cut_efficiency_polyseed_0*.root
hadd -d . -f -k -j ${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed_pos.root ${FILEBASE}/systematics_data_min/cut_efficiency_polyseed_pos_0*.root
hadd -d . -f -k -j ${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed_neg.root ${FILEBASE}/systematics_data_min/cut_efficiency_polyseed_neg_0*.root

hadd -d . -f -k -j ${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed.root ${FILEBASE}/systematics_data_max/cut_efficiency_polyseed_0*.root
hadd -d . -f -k -j ${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed_pos.root ${FILEBASE}/systematics_data_max/cut_efficiency_polyseed_pos_0*.root
hadd -d . -f -k -j ${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed_neg.root ${FILEBASE}/systematics_data_max/cut_efficiency_polyseed_neg_0*.root

root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed.root\",\"${FILEBASE}/systematics_data_min/cut_efficiency_correction_polyseed.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed_pos.root\",\"${FILEBASE}/systematics_data_min/cut_efficiency_correction_polyseed_pos.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_min/merged_cut_efficiency_polyseed_neg.root\",\"${FILEBASE}/systematics_data_min/cut_efficiency_correction_polyseed_neg.root\",\"Lambda0\",\"K_S0\"\)

root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed.root\",\"${FILEBASE}/systematics_data_max/cut_efficiency_correction_polyseed.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed_pos.root\",\"${FILEBASE}/systematics_data_max/cut_efficiency_correction_polyseed_pos.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/systematics_data_max/merged_cut_efficiency_polyseed_neg.root\",\"${FILEBASE}/systematics_data_max/cut_efficiency_correction_polyseed_neg.root\",\"Lambda0\",\"K_S0\"\)
