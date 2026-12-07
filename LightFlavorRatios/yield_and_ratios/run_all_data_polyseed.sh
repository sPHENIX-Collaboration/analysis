#!/bin/bash

root -l -q -b Lambda_Kshort_ratio_data_polyseed.C | tee out.txt
root -l -q -b Lambda_Kshort_ratio_data_polyseed_pos.C | tee out_pos.txt
root -l -q -b Lambda_Kshort_ratio_data_polyseed_neg.C | tee out_neg.txt
root -l -q -b Lambda_Kshort_ratio_data_polyseed_MB.C | tee out_MB.txt
root -l -q -b Lambda_Kshort_ratio_data_polyseed_pos_MB.C | tee out_MB_pos.txt
root -l -q -b Lambda_Kshort_ratio_data_polyseed_neg_MB.C | tee out_MB_neg.txt

root -l -q -b plot_results_data_polyseed.C

root -l -q -b plot_results_data_polyseed_systematics.C
