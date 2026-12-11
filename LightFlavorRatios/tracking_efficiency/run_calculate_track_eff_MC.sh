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

INFILE_OCCUPANCY_RATIO=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio.root

for i in {0..9}; do
        SEGMENT=`printf "%06d" $(( 10*PROCESS + i ))`

	INFILE_NUMERATOR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/ppi_reco/outputKFParticle_ppi_reco_${SEGMENT}.root
        INFILE_DENOMINATOR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/pipi_reco/outputKFParticle_pipi_reco_${SEGMENT}.root

        OUTFILE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/output/tracking_efficiency_correction_${SEGMENT}

	root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_OCCUPANCY_RATIO}\",\"${OUTFILE}.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_cuts,\"\(\#Lambda+\#bar\{\#Lambda\}\)\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_OCCUPANCY_RATIO}\",\"${OUTFILE}_pos.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_pos_cuts,\"\#Lambda\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)

        root -l -q -b calculate_resonance_tracking_efficiency.C\(\"${INFILE_NUMERATOR}\",\"${INFILE_DENOMINATOR}\",\"${INFILE_OCCUPANCY_RATIO}\",\"${OUTFILE}_neg.root\",BinInfo::Lambda0_MC_mass_bins,StandardCuts::MC_Lambda0_neg_cuts,\"\#bar\{\#Lambda\}\",BinInfo::K_S0_MC_mass_bins,StandardCuts::MC_K_S0_cuts,\"K_\{S\}^\{0\}\"\)
done
