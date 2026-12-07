#!/bin/bash

FILEBASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/cutEfficiencyCorrection/NN

hadd -d . -f -k -j ${FILEBASE}/merged_cut_efficiency.root ${FILEBASE}/cut_efficiency_0*.root 
hadd -d . -f -k -j ${FILEBASE}/merged_cut_efficiency_pos.root ${FILEBASE}/cut_efficiency_pos_0*.root 
hadd -d . -f -k -j ${FILEBASE}/merged_cut_efficiency_neg.root ${FILEBASE}/cut_efficiency_neg_0*.root 

root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/merged_cut_efficiency.root\",\"${FILEBASE}/cut_efficiency_correction.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/merged_cut_efficiency_pos.root\",\"${FILEBASE}/cut_efficiency_correction_pos.root\",\"Lambda0\",\"K_S0\"\)
root -l -q -b getCutEfficiency.C\(\"${FILEBASE}/merged_cut_efficiency_neg.root\",\"${FILEBASE}/cut_efficiency_correction_neg.root\",\"Lambda0\",\"K_S0\"\)
