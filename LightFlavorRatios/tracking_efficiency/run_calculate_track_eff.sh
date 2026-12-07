#!/bin/bash

NUMERATOR_INFILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/bcoSkimmedDataSample/Lambda_run3pp_looseCuts_20260608_bco_skimmed.root
DENOMINATOR_INFILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/bcoSkimmedDataSample/Kshort_run3pp_looseCuts_20260608_bco_skimmed.root
OCCUPANCY_RATIO_INFILE=occupancy_ratio.root

OUTFILE_BASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection

root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${NUMERATOR_INFILE}\",\"${DENOMINATOR_INFILE}\",\"${OCCUPANCY_RATIO_INFILE}\",\"${OUTFILE_BASE}/tracking_efficiency_correction.root\",BinInfo::Lambda0_data_mass_bins,StandardCuts::data_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_data_mass_bins,StandardCuts::data_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${NUMERATOR_INFILE}\",\"${DENOMINATOR_INFILE}\",\"${OCCUPANCY_RATIO_INFILE}\",\"${OUTFILE_BASE}/tracking_efficiency_correction_pos.root\",BinInfo::Lambda0_data_mass_bins,StandardCuts::data_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_data_mass_bins,StandardCuts::data_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${NUMERATOR_INFILE}\",\"${DENOMINATOR_INFILE}\",\"${OCCUPANCY_RATIO_INFILE}\",\"${OUTFILE_BASE}/tracking_efficiency_correction_neg.root\",BinInfo::Lambda0_data_mass_bins,StandardCuts::data_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_data_mass_bins,StandardCuts::data_K_S0_cuts,\"K_\{S\}^\{0\}\"\)
