#!/bin/bash

#condor_submit -a "RunNumber = 79514" submit_data_polyseed.job
#condor_submit -a "RunNumber = 79515" submit_data_polyseed.job
#condor_submit -a "RunNumber = 79516" submit_data_polyseed.job
#condor_submit -a "RunNumber = 79528" submit_data_polyseed.job
#condor_submit -a "RunNumber = 79529" submit_data_polyseed.job
#condor_submit -a "RunNumber = 79530" submit_data_polyseed.job

condor_submit -a "RunNumber = 79514" submit_data_polyseed_NN.job
condor_submit -a "RunNumber = 79515" submit_data_polyseed_NN.job
condor_submit -a "RunNumber = 79516" submit_data_polyseed_NN.job
condor_submit -a "RunNumber = 79528" submit_data_polyseed_NN.job
condor_submit -a "RunNumber = 79529" submit_data_polyseed_NN.job
condor_submit -a "RunNumber = 79530" submit_data_polyseed_NN.job

#condor_submit -a "RunNumber = 79514" submit_data_polyseed_NN_coarse.job
#condor_submit -a "RunNumber = 79515" submit_data_polyseed_NN_coarse.job
#condor_submit -a "RunNumber = 79516" submit_data_polyseed_NN_coarse.job
#condor_submit -a "RunNumber = 79528" submit_data_polyseed_NN_coarse.job
#condor_submit -a "RunNumber = 79529" submit_data_polyseed_NN_coarse.job
#condor_submit -a "RunNumber = 79530" submit_data_polyseed_NN_coarse.job
