#!/bin/bash

TRACKING_EFFICIENCY_DIR=/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection

root -l -q -b get_correction_and_systematics.C
root -l -q -b get_correction_and_systematics.C\(\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79516_pos.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79528_pos.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_withsystematics_pos.root\"\)
root -l -q -b get_correction_and_systematics.C\(\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79516_neg.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79528_neg.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_withsystematics_neg.root\"\)

root -l -q -b get_correction_and_systematics.C\(\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79516_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79528_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_withsystematics_MB.root\"\)
root -l -q -b get_correction_and_systematics.C\(\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79516_pos_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79528_pos_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_withsystematics_pos_MB.root\"\)
root -l -q -b get_correction_and_systematics.C\(\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79516_neg_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_79528_neg_MB.root\",\"${TRACKING_EFFICIENCY_DIR}/tracking_efficiency_correction_withsystematics_neg_MB.root\"\)
