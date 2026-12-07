#!/bin/bash

RUN79516_FILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_79516_track_yield.root
RUN79528_FILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_79528_track_yield.root
RUN79516_MB_FILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_79516_track_yield_MB.root
RUN79528_MB_FILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_79528_track_yield_MB.root
MC_FILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_MC_track_yield.root

RUN79516_LUMI=236560822.
RUN79516_MB_LUMI=37.8e6
RUN79528_LUMI=236560822.
RUN79528_MB_LUMI=39.6e6
MC_LUMI=10e6

OUTFILE_BASE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection

hadd -f -k -j $RUN79516_FILE output_NN/eff_hist_79516_*.root
hadd -f -k -j $RUN79528_FILE output_NN/eff_hist_79528_*.root
hadd -f -k -j $RUN79516_MB_FILE output_NN_MB/eff_hist79516_*.root
hadd -f -k -j $RUN79528_MB_FILE output_NN_MB/eff_hist79528_*.root
hadd -f -k -j $MC_FILE output_NN/eff_hist_MC_*.root

root -l -q -b get_occupancy_ratio.C\(\"${RUN79516_FILE}\",\"${MC_FILE}\",${RUN79516_LUMI},${MC_LUMI},\"${OUTFILE_BASE}/occupancy_ratio_79516.root\"\)
root -l -q -b get_occupancy_ratio.C\(\"${RUN79528_FILE}\",\"${MC_FILE}\",${RUN79528_LUMI},${MC_LUMI},\"${OUTFILE_BASE}/occupancy_ratio_79528.root\"\)

root -l -q -b get_occupancy_ratio.C\(\"${RUN79516_MB_FILE}\",\"${MC_FILE}\",${RUN79516_MB_LUMI},${MC_LUMI},\"${OUTFILE_BASE}/occupancy_ratio_79516_MB.root\"\)
root -l -q -b get_occupancy_ratio.C\(\"${RUN79528_MB_FILE}\",\"${MC_FILE}\",${RUN79528_MB_LUMI},${MC_LUMI},\"${OUTFILE_BASE}/occupancy_ratio_79528_MB.root\"\)
