#!/bin/bash

#hadd -f -k -j /sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_track_yield_NN.root output_NN/eff_hist_79516_*.root
#hadd -f -k -j /sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_MC_track_yield.root output/eff_hist_MC_*.root

root -l -q -b get_occupancy_ratio.C\(\"/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_track_yield_NN.root\",\"/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_MC_track_yield.root\",2.34494e8,10e6,\"/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio_NN.root\"\)
