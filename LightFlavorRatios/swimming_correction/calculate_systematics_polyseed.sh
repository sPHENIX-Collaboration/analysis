#!/bin/bash

BASEDIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/cutEfficiencyCorrection

root -l -q -b getCutEfficiency_systematics.C\(\"${BASEDIR}/cut_efficiency_correction_polyseed.root\",\"${BASEDIR}/cut_efficiency_correction_160MeV_polyseed.root\",\"${BASEDIR}/systematics_data_min/cut_efficiency_correction_polyseed.root\",\"${BASEDIR}/systematics_data_max/cut_efficiency_correction_polyseed.root\",\"${BASEDIR}/cut_efficiency_correction_polyseed_syserr.root\",\"Lambda0\",\"K_S0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_{S}^{0}\"\)

root -l -q -b getCutEfficiency_systematics.C\(\"${BASEDIR}/cut_efficiency_correction_polyseed_pos.root\",\"${BASEDIR}/cut_efficiency_correction_160MeV_polyseed_pos.root\",\"${BASEDIR}/systematics_data_min/cut_efficiency_correction_polyseed_pos.root\",\"${BASEDIR}/systematics_data_max/cut_efficiency_correction_polyseed_pos.root\",\"${BASEDIR}/cut_efficiency_correction_pos_polyseed_syserr.root\",\"Lambda0\",\"K_S0\",\"\#Lambda\",\"K_{S}^{0}\"\)

root -l -q -b getCutEfficiency_systematics.C\(\"${BASEDIR}/cut_efficiency_correction_polyseed_neg.root\",\"${BASEDIR}/cut_efficiency_correction_160MeV_polyseed_neg.root\",\"${BASEDIR}/systematics_data_min/cut_efficiency_correction_polyseed_neg.root\",\"${BASEDIR}/systematics_data_max/cut_efficiency_correction_polyseed_neg.root\",\"${BASEDIR}/cut_efficiency_correction_neg_polyseed_syserr.root\",\"Lambda0\",\"K_S0\",\"\#bar\{\#Lambda\",\"K_{S}^{0}\"\)
