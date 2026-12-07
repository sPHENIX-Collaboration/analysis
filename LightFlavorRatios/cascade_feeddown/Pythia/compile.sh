#!/bin/bash

g++ -O2 -std=c++17 main131.cc -o main131 $(root-config --cflags --libs) $(HepMC3-config --cflags --libs) -L/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/opt/sphenix/core/pythia8312_hepmc3-3.3.0_root-6.36.04/lib -lpythia8
