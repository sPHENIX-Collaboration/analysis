#!/bin/bash
cp INTT_Calo_trkUser.cpp ../INTT_Calo_trkUser.cpp
cp INTT_Calo_trkUser.h ../INTT_Calo_trkUser.h
cd ..
root -b -q INTT_Calo_Ana.cpp\(\"run3pp/79508/ana_79508_00000.root\",1\,\"AI_work/INTT_Calo_data.root\",-0.018,0.1259,0,100000\)
