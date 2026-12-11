#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

export SPHENIX=${HOME}
export MYINSTALL=$SPHENIX/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH

PROCESS=$1

INFILE_RUN79516_OCCUPANCY_RATIO=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio_79516.root
INFILE_RUN79528_OCCUPANCY_RATIO=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio_79528.root

INFILE_RUN79516_OCCUPANCY_RATIO_MB=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio_79516_MB.root
INFILE_RUN79528_OCCUPANCY_RATIO_MB=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio_79528_MB.root

for i in {0..9}; do
        SEGMENT=`printf "%06d" $(( 10*PROCESS + i ))`

	INFILE_NUMERATOR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/ppi_reco/outputKFParticle_ppi_reco_${SEGMENT}.root
        INFILE_DENOMINATOR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/pipi_reco/outputKFParticle_pipi_reco_${SEGMENT}.root

        OUTFILE_RUN79516=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/tracking_efficiency_correction_79516_${SEGMENT}
        OUTFILE_RUN79528=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/tracking_efficiency_correction_79528_${SEGMENT}

        OUTFILE_RUN79516_MB=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/tracking_efficiency_correction_79516_MB_${SEGMENT}
        OUTFILE_RUN79528_MB=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/tracking_efficiency_correction_79528_MB_${SEGMENT}

	root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79516}.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79528}.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79516}_pos.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79528}_pos.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79516}_neg.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO}\",\"${OUTFILE_RUN79528}_neg.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79516_MB}.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79528_MB}.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79516_MB}_pos.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79528_MB}_pos.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79516_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79516_MB}_neg.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_RUN79528_OCCUPANCY_RATIO_MB}\",\"${OUTFILE_RUN79528_MB}_neg.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)
done
