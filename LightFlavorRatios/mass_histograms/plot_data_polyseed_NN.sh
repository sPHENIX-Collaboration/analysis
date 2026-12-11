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

IN_DIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/PolyseedDataset_ana581_NN
OUT_DIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/data_polyseed_ana581_NN

ALL_LAMBDA_FILES=""
ALL_LAMBDA_POS_FILES=""
ALL_LAMBDA_NEG_FILES=""
ALL_KS_FILES=""

ALL_LAMBDA_LIKESIGN_FILES=""
ALL_LAMBDA_LIKESIGN_POS_FILES=""
ALL_LAMBDA_LIKESIGN_NEG_FILES=""
ALL_KS_LIKESIGN_FILES=""

ALL_LAMBDA_MB_FILES=""
ALL_LAMBDA_MB_POS_FILES=""
ALL_LAMBDA_MB_NEG_FILES=""
ALL_KS_MB_FILES=""

ALL_LAMBDA_MB_LIKESIGN_FILES=""
ALL_LAMBDA_MB_LIKESIGN_POS_FILES=""
ALL_LAMBDA_MB_LIKESIGN_NEG_FILES=""
ALL_KS_MB_LIKESIGN_FILES=""

for i in {0..9}; do
	RUN_NUMBER_FMT=`printf "%08d" $RUN_NUMBER`
        SEGMENT=`printf "%05d" $(( 10*PROCESS + i ))`

        LAMBDA_INFILE=${IN_DIR}/ppi_reco/outputKFParticle_ppi_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root
	LAMBDA_LIKESIGN_INFILE=${IN_DIR}/ppi_likesign_reco/outputKFParticle_ppi_likesign_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root

	LAMBDA_OUTFILE=${OUT_DIR}/lambda_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_POS_OUTFILE=${OUT_DIR}_pos/lambda_pos_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_NEG_OUTFILE=${OUT_DIR}_neg/lambda_neg_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_LIKESIGN_OUTFILE=${OUT_DIR}_likesign/lambda_likesign_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_LIKESIGN_POS_OUTFILE=${OUT_DIR}_likesign_pos/lambda_likesign_pos_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_LIKESIGN_NEG_OUTFILE=${OUT_DIR}_likesign_neg/lambda_likesign_neg_${RUN_NUMBER_FMT}_${SEGMENT}.root

        LAMBDA_MB_OUTFILE=${OUT_DIR}_MB/lambda_MB_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_MB_POS_OUTFILE=${OUT_DIR}_MB_pos/lambda_MB_pos_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_MB_NEG_OUTFILE=${OUT_DIR}_MB_neg/lambda_MB_neg_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_MB_LIKESIGN_OUTFILE=${OUT_DIR}_MB_likesign/lambda_MB_likesign_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_MB_LIKESIGN_POS_OUTFILE=${OUT_DIR}_MB_likesign_pos/lambda_MB_likesign_pos_${RUN_NUMBER_FMT}_${SEGMENT}.root
	LAMBDA_MB_LIKESIGN_NEG_OUTFILE=${OUT_DIR}_MB_likesign_neg/lambda_MB_likesign_neg_${RUN_NUMBER_FMT}_${SEGMENT}.root

	KS_INFILE=${IN_DIR}/pipi_reco/outputKFParticle_pipi_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root
	KS_LIKESIGN_INFILE=${IN_DIR}/pipi_likesign_reco/outputKFParticle_pipi_likesign_reco_${RUN_NUMBER_FMT}_${SEGMENT}_00000.root

	KS_OUTFILE=${OUT_DIR}/K_S0_${RUN_NUMBER_FMT}_${SEGMENT}.root
	KS_LIKESIGN_OUTFILE=${OUT_DIR}_likesign/K_S0_${RUN_NUMBER_FMT}_${SEGMENT}.root
	KS_MB_OUTFILE=${OUT_DIR}_MB/K_S0_MB_${RUN_NUMBER_FMT}_${SEGMENT}.root
	KS_MB_LIKESIGN_OUTFILE=${OUT_DIR}_MB_likesign/K_S0_MB_likesign_${RUN_NUMBER_FMT}_${SEGMENT}.root

	ALL_LAMBDA_FILES="${ALL_LAMBDA_FILES} ${LAMBDA_OUTFILE}"
	ALL_LAMBDA_POS_FILES="${ALL_LAMBDA_POS_FILES} ${LAMBDA_POS_OUTFILE}"
	ALL_LAMBDA_NEG_FILES="${ALL_LAMBDA_NEG_FILES} ${LAMBDA_NEG_OUTFILE}"
	ALL_KS_FILES="${ALL_KS_FILES} ${KS_OUTFILE}"

        ALL_LAMBDA_LIKESIGN_FILES="${ALL_LAMBDA_LIKESIGN_FILES} ${LAMBDA_LIKESIGN_OUTFILE}"
        ALL_LAMBDA_LIKESIGN_POS_FILES="${ALL_LAMBDA_LIKESIGN_POS_FILES} ${LAMBDA_LIKESIGN_POS_OUTFILE}"
        ALL_LAMBDA_LIKESIGN_NEG_FILES="${ALL_LAMBDA_LIKESIGN_NEG_FILES} ${LAMBDA_LIKESIGN_NEG_OUTFILE}"
        ALL_KS_LIKESIGN_FILES="${ALL_KS_LIKESIGN_FILES} ${KS_LIKESIGN_OUTFILE}"

	ALL_LAMBDA_MB_FILES="${ALL_LAMBDA_MB_FILES} ${LAMBDA_MB_OUTFILE}"
	ALL_LAMBDA_MB_POS_FILES="${ALL_LAMBDA_MB_POS_FILES} ${LAMBDA_MB_POS_OUTFILE}"
	ALL_LAMBDA_MB_NEG_FILES="${ALL_LAMBDA_MB_NEG_FILES} ${LAMBDA_MB_NEG_OUTFILE}"
	ALL_KS_MB_FILES="${ALL_KS_MB_FILES} ${KS_MB_OUTFILE}"

        ALL_LAMBDA_MB_LIKESIGN_FILES="${ALL_LAMBDA_MB_LIKESIGN_FILES} ${LAMBDA_MB_LIKESIGN_OUTFILE}"
        ALL_LAMBDA_MB_LIKESIGN_POS_FILES="${ALL_LAMBDA_MB_LIKESIGN_POS_FILES} ${LAMBDA_MB_LIKESIGN_POS_OUTFILE}"
        ALL_LAMBDA_MB_LIKESIGN_NEG_FILES="${ALL_LAMBDA_MB_LIKESIGN_NEG_FILES} ${LAMBDA_MB_LIKESIGN_NEG_OUTFILE}"
        ALL_KS_MB_LIKESIGN_FILES="${ALL_KS_MB_LIKESIGN_FILES} ${KS_MB_LIKESIGN_OUTFILE}"

	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_OUTFILE}\",StandardCuts::data_Lambda0_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_POS_OUTFILE}\",StandardCuts::data_Lambda0_pos_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_NEG_OUTFILE}\",StandardCuts::data_Lambda0_neg_cuts,BinInfo::Lambda0_data_mass_bins\)
	root -l -q -b plot_mass.C\(\"${KS_INFILE}\",\"${KS_OUTFILE}\",StandardCuts::data_K_S0_cuts,BinInfo::K_S0_data_mass_bins\)

        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_LIKESIGN_OUTFILE}\",StandardCuts::data_Lambda0_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_LIKESIGN_POS_OUTFILE}\",StandardCuts::data_Lambda0_likesign_pos_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_LIKESIGN_NEG_OUTFILE}\",StandardCuts::data_Lambda0_likesign_neg_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${KS_LIKESIGN_INFILE}\",\"${KS_LIKESIGN_OUTFILE}\",StandardCuts::data_K_S0_cuts,BinInfo::K_S0_data_mass_bins\)

        root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_MB_OUTFILE}\",StandardCuts::data_Lambda0_MB_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_MB_POS_OUTFILE}\",StandardCuts::data_Lambda0_MB_pos_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_INFILE}\",\"${LAMBDA_MB_NEG_OUTFILE}\",StandardCuts::data_Lambda0_MB_neg_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${KS_INFILE}\",\"${KS_MB_OUTFILE}\",StandardCuts::data_K_S0_MB_cuts,BinInfo::K_S0_data_mass_bins\)

        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_MB_LIKESIGN_OUTFILE}\",StandardCuts::data_Lambda0_MB_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_MB_LIKESIGN_POS_OUTFILE}\",StandardCuts::data_Lambda0_MB_likesign_pos_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${LAMBDA_LIKESIGN_INFILE}\",\"${LAMBDA_MB_LIKESIGN_NEG_OUTFILE}\",StandardCuts::data_Lambda0_MB_likesign_neg_cuts,BinInfo::Lambda0_data_mass_bins\)
        root -l -q -b plot_mass.C\(\"${KS_LIKESIGN_INFILE}\",\"${KS_MB_LIKESIGN_OUTFILE}\",StandardCuts::data_K_S0_MB_cuts,BinInfo::K_S0_data_mass_bins\)
done

hadd -f ${OUT_DIR}/hists_Lambda0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_FILES}
hadd -f ${OUT_DIR}_pos/hists_Lambda0_pos_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_POS_FILES}
hadd -f ${OUT_DIR}_neg/hists_Lambda0_neg_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_NEG_FILES}
hadd -f ${OUT_DIR}/hists_K_S0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_KS_FILES}

hadd -f ${OUT_DIR}_likesign/hists_Lambda0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_LIKESIGN_FILES}
hadd -f ${OUT_DIR}_likesign_pos/hists_Lambda0_pos_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_LIKESIGN_POS_FILES}
hadd -f ${OUT_DIR}_likesign_neg/hists_Lambda0_neg_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_LIKESIGN_NEG_FILES}
hadd -f ${OUT_DIR}_likesign/hists_K_S0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_KS_LIKESIGN_FILES}

hadd -f ${OUT_DIR}_MB/hists_Lambda0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_FILES}
hadd -f ${OUT_DIR}_MB_pos/hists_Lambda0_pos_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_POS_FILES}
hadd -f ${OUT_DIR}_MB_neg/hists_Lambda0_neg_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_NEG_FILES}
hadd -f ${OUT_DIR}_MB/hists_K_S0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_KS_MB_FILES}

hadd -f ${OUT_DIR}_MB_likesign/hists_Lambda0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_LIKESIGN_FILES}
hadd -f ${OUT_DIR}_MB_likesign_pos/hists_Lambda0_pos_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_LIKESIGN_POS_FILES}
hadd -f ${OUT_DIR}_MB_likesign_neg/hists_Lambda0_neg_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_LAMBDA_MB_LIKESIGN_NEG_FILES}
hadd -f ${OUT_DIR}_MB_likesign/hists_K_S0_proc_${RUN_NUMBER}_${PROCESS}.root ${ALL_KS_MB_LIKESIGN_FILES}

rm ${ALL_LAMBDA_FILES} ${ALL_LAMBDA_POS_FILES} ${ALL_LAMBDA_NEG_FILES} ${ALL_KS_FILES}
rm ${ALL_LAMBDA_LIKESIGN_FILES} ${ALL_LAMBDA_LIKESIGN_POS_FILES} ${ALL_LAMBDA_LIKESIGN_NEG_FILES} ${ALL_KS_LIKESIGN_FILES}
rm ${ALL_LAMBDA_MB_FILES} ${ALL_LAMBDA_MB_POS_FILES} ${ALL_LAMBDA_MB_NEG_FILES} ${ALL_KS_MB_FILES}
rm ${ALL_LAMBDA_MB_LIKESIGN_FILES} ${ALL_LAMBDA_MB_LIKESIGN_POS_FILES} ${ALL_LAMBDA_MB_LIKESIGN_NEG_FILES} ${ALL_KS_MB_LIKESIGN_FILES}
