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

INFILE_LAMBDA=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/ppi_reco/outputKFParticle_ppi_reco_${SEGMENT}.root
INFILE_KSHORT=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/pipi_reco/outputKFParticle_pipi_reco_${SEGMENT}.root

INFILE_LAMBDA_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/ppi_likesign_reco/outputKFParticle_ppi_likesign_reco_${SEGMENT}.root
INFILE_KSHORT_LIKESIGN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/pipi_likesign_reco/outputKFParticle_pipi_likesign_reco_${SEGMENT}.root

OUTFILE_BASEDIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output

OUTFILE_LAMBDA=${OUTFILE_BASEDIR}/MC_polyseed/lambda_${SEGMENT}.root
OUTFILE_KSHORT=${OUTFILE_BASEDIR}/MC_polyseed/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_POS=${OUTFILE_BASEDIR}/MC_polyseed_pos/lambda_${SEGMENT}.root
OUTFILE_KSHORT_POS=${OUTFILE_BASEDIR}/MC_polyseed_pos/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_NEG=${OUTFILE_BASEDIR}/MC_polyseed_neg/lambda_${SEGMENT}.root
OUTFILE_KSHORT_NEG=${OUTFILE_BASEDIR}/MC_polyseed_neg/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_LIKESIGN=${OUTFILE_BASEDIR}/MC_polyseed_likesign/lambda_${SEGMENT}.root
OUTFILE_KSHORT_LIKESIGN=${OUTFILE_BASEDIR}/MC_polyseed_likesign/Kshort_${SEGMENT}.root

OUTFILE_LAMBDA_LIKESIGN_POS=${OUTFILE_BASEDIR}/MC_polyseed_likesign_pos/lambda_${SEGMENT}.root
OUTFILE_LAMBDA_LIKESIGN_NEG=${OUTFILE_BASEDIR}/MC_polyseed_likesign_neg/lambda_${SEGMENT}.root

OUTFILE_LAMBDA_PTCUT=${OUTFILE_BASEDIR}/MC_polyseed_160MeV/lambda_${SEGMENT}.root
OUTFILE_KSHORT_PTCUT=${OUTFILE_BASEDIR}/MC_polyseed_160MeV/Kshort_${SEGMENT}.root
OUTFILE_LAMBDA_PTCUT_POS=${OUTFILE_BASEDIR}/MC_polyseed_160MeV_pos/lambda_${SEGMENT}.root
OUTFILE_LAMBDA_PTCUT_NEG=${OUTFILE_BASEDIR}/MC_polyseed_160MeV_neg/lambda_${SEGMENT}.root
OUTFILE_LAMBDA_LIKESIGN_PTCUT=${OUTFILE_BASEDIR}/MC_polyseed_likesign_160MeV/lambda_${SEGMENT}.root
OUTFILE_KSHORT_LIKESIGN_PTCUT=${OUTFILE_BASEDIR}/MC_polyseed_likesign_160MeV/Kshort_${SEGMENT}.root
OUTFILE_LAMBDA_LIKESIGN_PTCUT_POS=${OUTFILE_BASEDIR}/MC_polyseed_likesign_160MeV_pos/lambda_${SEGMENT}.root
OUTFILE_LAMBDA_LIKESIGN_PTCUT_NEG=${OUTFILE_BASEDIR}/MC_polyseed_likesign_160MeV_neg/lambda_${SEGMENT}.root

rm $OUTFILE_LAMBDA
rm $OUTFILE_KSHORT
rm $OUTFILE_LAMBDA_POS
rm $OUTFILE_KSHORT_POS
rm $OUTFILE_LAMBDA_NEG
rm $OUTFILE_KSHORT_NEG
rm $OUTFILE_LAMBDA_LIKESIGN
rm $OUTFILE_KSHORT_LIKESIGN
rm $OUTFILE_LAMBDA_LIKESIGN_POS
rm $OUTFILE_LAMBDA_LIKESIGN_NEG
rm $OUTFILE_LAMBDA_PTCUT
rm $OUTFILE_KSHORT_PTCUT
rm $OUTFILE_LAMBDA_PTCUT_POS
rm $OUTFILE_LAMBDA_PTCUT_NEG
rm $OUTFILE_LAMBDA_LIKESIGN_PTCUT
rm $OUTFILE_KSHORT_LIKESIGN_PTCUT
rm $OUTFILE_LAMBDA_LIKESIGN_PTCUT_POS
rm $OUTFILE_LAMBDA_LIKESIGN_PTCUT_NEG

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

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA_PTCUT}\",StandardCuts::MC_Lambda0_160MeV_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},true\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT}\",\"${OUTFILE_KSHORT_PTCUT}\",StandardCuts::MC_K_S0_160MeV_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA_PTCUT_POS}\",StandardCuts::MC_Lambda0_160MeV_pos_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},false\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA}\",\"${OUTFILE_LAMBDA_PTCUT_NEG}\",StandardCuts::MC_Lambda0_160MeV_neg_cuts,BinInfo::Lambda0_MC_mass_bins,-3122,\{211,-2212\},false\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN_PTCUT}\",StandardCuts::MC_Lambda0_160MeV_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},true\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_KSHORT_LIKESIGN}\",\"${OUTFILE_KSHORT_LIKESIGN_PTCUT}\",StandardCuts::MC_K_S0_160MeV_cuts,BinInfo::K_S0_MC_mass_bins,310,\{211,-211\},true\)

root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN_PTCUT_POS}\",StandardCuts::MC_Lambda0_likesign_160MeV_pos_cuts,BinInfo::Lambda0_MC_mass_bins,3122,\{-211,2212\},false\)
root -l -q -b plot_mass_MC.C\(\"${INFILE_LAMBDA_LIKESIGN}\",\"${OUTFILE_LAMBDA_LIKESIGN_PTCUT_NEG}\",StandardCuts::MC_Lambda0_likesign_160MeV_neg_cuts,BinInfo::Lambda0_MC_mass_bins,-3122,\{211,-2212\},false\)
