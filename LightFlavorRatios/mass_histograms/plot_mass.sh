#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new

export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

export SPHENIX=${HOME}/sPHENIX
export MYINSTALL=$SPHENIX/install
export LD_LIBRARY_PATH=$MYINSTALL/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$MYINSTALL/include:$ROOT_INCLUDE_PATH

mkdir -p /tmp/log_mjpeters/

SEGMENT=$1

#INFILE_LAMBDA=/sphenix/tg/tg01/hf/mjpeters/lambdaKshortMB/lambdaKshort_20260422_DetroitMB_CR_2_mode_pTref_1p4/ppi_reco/outputKFParticle_ppi_reco_${SEGMENT}.root
#INFILE_KSHORT=/sphenix/tg/tg01/hf/mjpeters/lambdaKshortMB/lambdaKshort_20260422_DetroitMB_CR_2_mode_pTref_1p4/pipi_reco/outputKFParticle_pipi_reco_${SEGMENT}.root

INFILE_LAMBDA=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/ppi_reco/outputKFParticle_ppi_reco_${SEGMENT}.root
INFILE_KSHORT=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/pipi_reco/outputKFParticle_pipi_reco_${SEGMENT}.root

INFILE_LAMBDA_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/ppi_likesign_reco/outputKFParticle_ppi_likesign_reco_${SEGMENT}.root
INFILE_KSHORT_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/closureTestSample/pipi_likesign_reco/outputKFParticle_pipi_likesign_reco_${SEGMENT}.root

OUTFILE_LAMBDA=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC/lambda_${SEGMENT}.root
OUTFILE_KSHORT=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_POS=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_pos/lambda_${SEGMENT}.root
OUTFILE_KSHORT_POS=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_pos/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_NEG=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_neg/lambda_${SEGMENT}.root
OUTFILE_KSHORT_NEG=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_neg/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_likesign/lambda_${SEGMENT}.root
OUTFILE_KSHORT_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_likesign/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_LIKESIGN_POS=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_likesign_pos/lambda_${SEGMENT}.root
OUTFILE_LAMBDA_LIKESIGN_NEG=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/MC_likesign_neg/lambda_${SEGMENT}.root

rm $OUTFILE_LAMBDA
rm $OUTFILE_KSHORT
rm $OUTFILE_LAMBDA_POS
rm $OUTFILE_KSHORT_POS
rm $OUTFILE_LAMBDA_NEG
rm $OUTFILE_KSHORT_NEG

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA}\",StandardCuts::MC_Lambda0_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},true\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT}\",\"${OUTFILE_KSHORT}\",StandardCuts::MC_K_S0_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA_POS}\",StandardCuts::MC_Lambda0_pos_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},false\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT}\",\"${OUTFILE_KSHORT_POS}\",StandardCuts::MC_K_S0_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA_NEG}\",StandardCuts::MC_Lambda0_neg_cuts,BinInfo::Lambda0_MC_mass_bins,-3122,\{211,-2212\},false\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT}\",\"${OUTFILE_KSHORT_NEG}\",StandardCuts::MC_K_S0_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN}\",StandardCuts::MC_Lambda0_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},true\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT_LIKESIGN}\",\"${OUTFILE_KSHORT_LIKESIGN}\",StandardCuts::MC_K_S0_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN_POS}\",StandardCuts::MC_Lambda0_likesign_pos_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},false\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN_NEG}\",StandardCuts::MC_Lambda0_likesign_neg_cuts,BinInfo::Lambda0_MC_mass_bins,-3122,\{211,-2212\},false\)
