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
RUN_NUMBER=$2

IN_DIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/PolyseedDataset_ana581_NN_coarse
OUT_DIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/data_polyseed_ana581_NN_coarse

ALL_LAMBDA_FILES=""
ALL_LAMBDA_POS_FILES=""
ALL_LAMBDA_NEG_FILES=""
ALL_KS_FILES=""

for i in {0..9}; do
	RUN_NUMBER_FMT=`printf "%08d" $RUN_NUMBER`
        SEGMENT=`printf "%05d" $(( 10*PROCESS + i ))`

        LAMBDA_INFILE=${IN_DIR}/ppi_reco/outputKFParticle_ppi_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root
	LAMBDA_OUTFILE=${OUT_DIR}/lambda_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_POS_OUTFILE=${OUT_DIR}/lambda_pos_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_NEG_OUTFILE=${OUT_DIR}/lambda_neg_${RUN_NUMBER_FMT}_${SEGMENT}.root

	KS_INFILE=${IN_DIR}/pipi_reco/outputKFParticle_pipi_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root
	KS_OUTFILE=${OUT_DIR}/K_S0_${RUN_NUMBER_FMT}_${SEGMENT}.root

	ALL_LAMBDA_FILES="${ALL_LAMBDA_FILES} ${LAMBDA_OUTFILE}"
	ALL_LAMBDA_POS_FILES="${ALL_LAMBDA_POS_FILES} ${LAMBDA_POS_OUTFILE}"
	ALL_LAMBDA_NEG_FILES="${ALL_LAMBDA_NEG_FILES} ${LAMBDA_NEG_OUTFILE}"
	ALL_KS_FILES="${ALL_KS_FILES} ${KS_OUTFILE}"

	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_OUTFILE}\",StandardCuts::data_Lambda0_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_POS_OUTFILE}\",StandardCuts::data_Lambda0_pos_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_NEG_OUTFILE}\",StandardCuts::data_Lambda0_neg_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${KS_INFILE}\",\"${KS_OUTFILE}\",StandardCuts::data_K_S0_cuts,BinInfo::K_S0_data_mass_bins\)
done

hadd -f ${OUT_DIR}/hists_Lambda0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_FILES}
hadd -f ${OUT_DIR}/hists_Lambda0_pos_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_POS_FILES}
hadd -f ${OUT_DIR}/hists_Lambda0_neg_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_NEG_FILES}
hadd -f ${OUT_DIR}/hists_K_S0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_KS_FILES}

rm ${ALL_LAMBDA_FILES} ${ALL_LAMBDA_POS_FILES} ${ALL_LAMBDA_NEG_FILES} ${ALL_KS_FILES}
