#!/bin/bash

RUNLIST="79514 79515 79516 79528 79529 79530"

for run in $RUNLIST
do
	#condor_submit -a "RunNumber = ${run}" submit_polyseeding.job
	condor_submit -a "RunNumber = ${run}" submit_polyseeding_NN.job
	#condor_submit -a "RunNumber = ${run}" submit_polyseeding_NN_coarse.job
done
