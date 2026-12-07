#!/bin/bash

BASEDIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/Polyseed_MC_MBenriched/geometricAcceptance
OUTDIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/geometricAcceptanceCorrection

# central values
root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/merged_inclusive_parity_polyseed.root\",\"${BASEDIR}/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_polyseed.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/merged_lambda_only_polyseed.root\",\"${BASEDIR}/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_polyseed.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/merged_lambdabar_only_polyseed.root\",\"${BASEDIR}/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_polyseed.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

# 160 MeV pT cut
root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/ptcut160/merged_inclusive_parity_polyseed.root\",\"${BASEDIR}/ptcut160/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_polyseed_160MeV.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/ptcut160/merged_lambda_only_polyseed.root\",\"${BASEDIR}/ptcut160/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_polyseed_160MeV.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/ptcut160/merged_lambdabar_only_polyseed.root\",\"${BASEDIR}/ptcut160/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_polyseed_160MeV.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

# loosest geometric acceptance thresholds
root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_minthreshold/merged_inclusive_parity_polyseed.root\",\"${BASEDIR}/systematics_minthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_minthreshold_polyseed.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_minthreshold/merged_lambda_only_polyseed.root\",\"${BASEDIR}/systematics_minthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_minthreshold_polyseed.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_minthreshold/merged_lambdabar_only_polyseed.root\",\"${BASEDIR}/systematics_minthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_minthreshold_polyseed.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

# tightest geometric acceptance thresholds
root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_maxthreshold/merged_inclusive_parity_polyseed.root\",\"${BASEDIR}/systematics_maxthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_maxthreshold_polyseed.root\",\"Lambda0\",\"\(\#Lambda+\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_maxthreshold/merged_lambda_only_polyseed.root\",\"${BASEDIR}/systematics_maxthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_maxthreshold_polyseed.root\",\"Lambda0\",\"\#Lambda\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

root -l -q -b get_geoAcceptance.C\(\"${BASEDIR}/systematics_maxthreshold/merged_lambdabar_only_polyseed.root\",\"${BASEDIR}/systematics_maxthreshold/merged_kshort_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_maxthreshold_polyseed.root\",\"Lambda0\",\"\#bar\{\#Lambda\}\)\",\"K_S0\",\"K_\{S\}^\{0\}\"\)

# systematic uncertainty calculation
root -l -q -b get_geoAcceptance_syserr.C\(\"${OUTDIR}/corrections/geo_acceptance_inclusive_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_polyseed_160MeV.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_minthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_maxthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_inclusive_syserr.root\"\)

root -l -q -b get_geoAcceptance_syserr.C\(\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_polyseed_160MeV.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_minthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_maxthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdaonly_syserr.root\"\)

root -l -q -b get_geoAcceptance_syserr.C\(\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_polyseed_160MeV.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_minthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_maxthreshold_polyseed.root\",\"${OUTDIR}/corrections/geo_acceptance_lambdabaronly_syserr.root\"\)
