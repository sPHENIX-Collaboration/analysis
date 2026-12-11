#!/bin/bash

runlist="79514 79515 79516 79528 79529 79530"

HDIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/data_polyseed_ana581
HDIR_NN=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/data_polyseed_ana581_NN
HDIR_NN_COARSE=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/mass_histogram_output/data_polyseed_ana581_NN_coarse

for run in $runlist
do
	#hadd -f -d . -k -j merged_Lambda0_${run}_polyseed.root ${HDIR}/hists_Lambda0_proc_${run}_*.root
	#hadd -f -d . -k -j merged_Lambda0_pos_${run}_polyseed.root ${HDIR}/hists_Lambda0_pos_proc_${run}_*.root
	#hadd -f -d . -k -j merged_Lambda0_neg_${run}_polyseed.root ${HDIR}/hists_Lambda0_neg_proc_${run}_*.root
	#hadd -f -d . -k -j merged_K_S0_${run}_polyseed.root ${HDIR}/hists_K_S0_proc_${run}_*.root
        hadd -f -d . -k -j merged_Lambda0_${run}_polyseed_NN.root ${HDIR_NN}/hists_Lambda0_proc_${run}_*.root
        hadd -f -d . -k -j merged_Lambda0_pos_${run}_polyseed_NN.root ${HDIR_NN}_pos/hists_Lambda0_pos_proc_${run}_*.root
        hadd -f -d . -k -j merged_Lambda0_neg_${run}_polyseed_NN.root ${HDIR_NN}_neg/hists_Lambda0_neg_proc_${run}_*.root
        hadd -f -d . -k -j merged_K_S0_${run}_polyseed_NN.root ${HDIR_NN}/hists_K_S0_proc_${run}_*.root

        #hadd -f -d . -k -j merged_Lambda0_${run}_likesign_polyseed_NN.root ${HDIR_NN}_likesign/hists_Lambda0_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_pos_${run}_likesign_polyseed_NN.root ${HDIR_NN}_likesign_pos/hists_Lambda0_pos_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_neg_${run}_likesign_polyseed_NN.root ${HDIR_NN}_likesign_neg/hists_Lambda0_neg_proc_${run}_*.root
        #hadd -f -d . -k -j merged_K_S0_${run}_likesign_polyseed_NN.root ${HDIR_NN}_likesign/hists_K_S0_proc_${run}_*.root

        hadd -f -d . -k -j merged_Lambda0_${run}_MB_polyseed_NN.root ${HDIR_NN}_MB/hists_Lambda0_proc_${run}_*.root
        hadd -f -d . -k -j merged_Lambda0_pos_${run}_MB_polyseed_NN.root ${HDIR_NN}_MB_pos/hists_Lambda0_pos_proc_${run}_*.root
        hadd -f -d . -k -j merged_Lambda0_neg_${run}_MB_polyseed_NN.root ${HDIR_NN}_MB_neg/hists_Lambda0_neg_proc_${run}_*.root
        hadd -f -d . -k -j merged_K_S0_${run}_MB_polyseed_NN.root ${HDIR_NN}_MB/hists_K_S0_proc_${run}_*.root

        #hadd -f -d . -k -j merged_Lambda0_${run}_likesign_MB_polyseed_NN.root ${HDIR_NN}_likesign_MB/hists_Lambda0_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_pos_${run}_likesign_MB_polyseed_NN.root ${HDIR_NN}_likesign_MB/hists_Lambda0_pos_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_neg_${run}_likesign_MB_polyseed_NN.root ${HDIR_NN}_likesign_MB/hists_Lambda0_neg_proc_${run}_*.root
        #hadd -f -d . -k -j merged_K_S0_${run}_likesign_MB_polyseed_NN.root ${HDIR_NN}_likesign_MB/hists_K_S0_proc_${run}_*.root

        #hadd -f -d . -k -j merged_Lambda0_${run}_polyseed_NN_coarse.root ${HDIR_NN_COARSE}/hists_Lambda0_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_pos_${run}_polyseed_NN_coarse.root ${HDIR_NN_COARSE}/hists_Lambda0_pos_proc_${run}_*.root
        #hadd -f -d . -k -j merged_Lambda0_neg_${run}_polyseed_NN_coarse.root ${HDIR_NN_COARSE}/hists_Lambda0_neg_proc_${run}_*.root
        #hadd -f -d . -k -j merged_K_S0_${run}_polyseed_NN_coarse.root ${HDIR_NN_COARSE}/hists_K_S0_proc_${run}_*.root
done

#hadd -f -d . -k -j merged_Lambda0_polyseed.root merged_Lambda0_?????_polyseed.root
#hadd -f -d . -k -j merged_Lambda0_polyseed_pos.root merged_Lambda0_pos_?????_polyseed.root
#hadd -f -d . -k -j merged_Lambda0_polyseed_neg.root merged_Lambda0_neg_?????_polyseed.root
#hadd -f -d . -k -j merged_K_S0_polyseed.root merged_K_S0_?????_polyseed.root
hadd -f -d . -k -j merged_Lambda0_polyseed_NN.root merged_Lambda0_?????_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_polyseed_pos_NN.root merged_Lambda0_pos_?????_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_polyseed_neg_NN.root merged_Lambda0_neg_?????_polyseed_NN.root
hadd -f -d . -k -j merged_K_S0_polyseed_NN.root merged_K_S0_?????_polyseed_NN.root

hadd -f -d . -k -j merged_Lambda0_likesign_polyseed_NN.root merged_Lambda0_?????_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_likesign_polyseed_pos_NN.root merged_Lambda0_pos_?????_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_likesign_polyseed_neg_NN.root merged_Lambda0_neg_?????_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_K_S0_likesign_polyseed_NN.root merged_K_S0_?????_likesign_polyseed_NN.root

hadd -f -d . -k -j merged_Lambda0_MB_polyseed_NN.root merged_Lambda0_?????_MB_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_MB_polyseed_pos_NN.root merged_Lambda0_pos_?????_MB_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_MB_polyseed_neg_NN.root merged_Lambda0_neg_?????_MB_polyseed_NN.root
hadd -f -d . -k -j merged_K_S0_MB_polyseed_NN.root merged_K_S0_?????_MB_polyseed_NN.root

hadd -f -d . -k -j merged_Lambda0_MB_likesign_polyseed_NN.root merged_Lambda0_?????_MB_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_MB_likesign_polyseed_pos_NN.root merged_Lambda0_pos_?????_MB_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_Lambda0_MB_likesign_polyseed_neg_NN.root merged_Lambda0_neg_?????_MB_likesign_polyseed_NN.root
hadd -f -d . -k -j merged_K_S0_MB_likesign_polyseed_NN.root merged_K_S0_?????_MB_likesign_polyseed_NN.root


#hadd -f -d . -k -j merged_Lambda0_polyseed_NN_coarse.root merged_Lambda0_?????_polyseed_NN_coarse.root
#hadd -f -d . -k -j merged_Lambda0_polyseed_pos_NN_coarse.root merged_Lambda0_pos_?????_polyseed_NN_coarse.root
#hadd -f -d . -k -j merged_Lambda0_polyseed_neg_NN_coarse.root merged_Lambda0_neg_?????_polyseed_NN_coarse.root
#hadd -f -d . -k -j merged_K_S0_polyseed_NN_coarse.root merged_K_S0_?????_polyseed_NN_coarse.root
