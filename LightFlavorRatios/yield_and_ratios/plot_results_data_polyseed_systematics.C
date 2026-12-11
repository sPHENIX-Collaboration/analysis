#include "plot_results_systematics.C"

void plot_results_data_polyseed_systematics()
{
  std::string geoacc_basedir = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/geometricAcceptanceCorrection/corrections/";
  std::string cuteff_basedir = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/cutEfficiencyCorrection/";
  std::string trackeff_basedir = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/";
  

  plot_results_systematics();
  plot_results_systematics("fits_polyseed_pos.root",
                           geoacc_basedir+"geo_acceptance_lambdaonly_syserr.root",
                           cuteff_basedir+"cut_efficiency_correction_pos_polyseed_syserr.root",
                           trackeff_basedir+"tracking_efficiency_correction_withsystematics_pos.root",
                           //"../systematic_uncertainty/daughter_ptcut_syserr_pos.root",
                           "../systematic_uncertainty/MC_signal_shape_syserr_pos.root",
                           "../systematic_uncertainty/correction_closure_syserr_pos.root",
                           "plots_data_polyseed_pos",
                           "result_pos.root",
                           "#Lambda^{0}/K_{S}^{0}");
  plot_results_systematics("fits_polyseed_neg.root",
                           geoacc_basedir+"geo_acceptance_lambdabaronly_syserr.root",
                           cuteff_basedir+"cut_efficiency_correction_neg_polyseed_syserr.root",
                           trackeff_basedir+"tracking_efficiency_correction_withsystematics_neg.root",
                           //"../systematic_uncertainty/daughter_ptcut_syserr_neg.root",
                           "../systematic_uncertainty/MC_signal_shape_syserr_neg.root",
                           "../systematic_uncertainty/correction_closure_syserr_neg.root",
                           "plots_data_polyseed_neg",
                           "result_neg.root",
                           "#bar{#Lambda^{0}}/K_{S}^{0}");

  plot_results_systematics("fits_polyseed_MB.root",
                           geoacc_basedir+"geo_acceptance_inclusive_syserr.root",
                           cuteff_basedir+"cut_efficiency_correction_polyseed_syserr.root",
                           trackeff_basedir+"tracking_efficiency_correction_withsystematics_MB.root",
                           //"../systematic_uncertainty/daughter_ptcut_syserr.root",
                           "../systematic_uncertainty/MC_signal_shape_syserr.root",
                           "../systematic_uncertainty/correction_closure_syserr.root",
                           "plots_data_polyseed_MB",
                           "result_MB.root",
                           "(#Lambda^{0}+#bar{#Lambda}^{0})/2K_{S}^{0}");
  plot_results_systematics("fits_polyseed_MB_pos.root",
                           geoacc_basedir+"geo_acceptance_lambdaonly_syserr.root",
                           cuteff_basedir+"cut_efficiency_correction_pos_polyseed_syserr.root",
                           trackeff_basedir+"tracking_efficiency_correction_withsystematics_pos_MB.root",
                           //"../systematic_uncertainty/daughter_ptcut_syserr_pos.root",
                           "../systematic_uncertainty/MC_signal_shape_syserr_pos.root",
                           "../systematic_uncertainty/correction_closure_syserr_pos.root",
                           "plots_data_polyseed_MB_pos",
                           "result_MB_pos.root",
                           "#Lambda^{0}/K_{S}^{0}");
  plot_results_systematics("fits_polyseed_MB_neg.root",
                           geoacc_basedir+"geo_acceptance_lambdabaronly_syserr.root",
                           cuteff_basedir+"cut_efficiency_correction_neg_polyseed_syserr.root",
                           trackeff_basedir+"tracking_efficiency_correction_withsystematics_neg_MB.root",
                           //"../systematic_uncertainty/daughter_ptcut_syserr_neg.root",
                           "../systematic_uncertainty/MC_signal_shape_syserr_neg.root",
                           "../systematic_uncertainty/correction_closure_syserr_neg.root",
                           "plots_data_polyseed_MB_neg",
                           "result_MB_neg.root",
                           "#bar{#Lambda^{0}/K_{S}^{0}}");

}
