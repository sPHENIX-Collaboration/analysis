#!/bin/bash

root -l -q -b Lambda_Kshort_ratio_MC_polyseed.C | tee out.txt
root -l -q -b Lambda_Kshort_ratio_MC_polyseed_pos.C | tee out_pos.txt
root -l -q -b Lambda_Kshort_ratio_MC_polyseed_neg.C | tee out_neg.txt
root -l -q -b Lambda_Kshort_ratio_MC_polyseed_160MeV.C | tee out_160MeV.txt
root -l -q -b Lambda_Kshort_ratio_MC_polyseed_160MeV_pos.C | tee out_160MeV_pos.txt
root -l -q -b Lambda_Kshort_ratio_MC_polyseed_160MeV_neg.C | tee out_160MeV_neg.txt

root -l -q -b plot_results_MC_polyseed.C
