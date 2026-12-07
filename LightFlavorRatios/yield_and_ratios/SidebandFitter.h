#ifndef SIDEBAND_FITTER_H
#define SIDEBAND_FITTER_H

#include <TDatabasePDG.h>

// bin integration methods from ROOT tutorial rf614_binned_fit_problems.C

// Force numeric integration and do this numeric integration with the
// RooBinIntegrator, which sums the function values at the bin centers.
void enableBinIntegrator(RooAbsReal &func, int numBins)
{
   RooNumIntConfig customConfig(*func.getIntegratorConfig());
   customConfig.method1D().setLabel("RooBinIntegrator");
   customConfig.getConfigSection("RooBinIntegrator").setRealValue("numBins", numBins);
   func.setIntegratorConfig(customConfig);
   func.forceNumInt(true);
}
 
// Reset the integrator config to disable the RooBinIntegrator.
void disableBinIntegrator(RooAbsReal &func)
{
   func.setIntegratorConfig();
   func.forceNumInt(false);
}

class SidebandFitter
{
  public:

  SidebandFitter(const std::string& nametag, const int pdgid, 
                 const std::pair<double,double>& left_sideband, const std::pair<double,double>& right_sideband, bool binned, int nmassbins);

  bool is_valid_fit(RooFitResult* result) const;
  void fit_orderN(RooAbsData* data, RooRealVar* mass, int n);
  void fit_all_orders_toN(RooAbsData* data, RooRealVar* mass, int n);

  double get_AIC(RooFitResult* result, RooAbsData* data, int ndf);
  RooWorkspace* get_best_fit() const;
  double get_best_nsignal() const;
  double get_best_nsignal_err() const;
  double get_best_nbkg() const;
  double get_best_nbkg_err() const;

  RooPlot* plot_best_fit(RooAbsData* data, RooRealVar* mass);

  double get_yield_syserr() const;

  void set_valid_binned_ranges(RooAbsData* data, RooRealVar* mass, int order, double threshold);

  void refine_sidebands(RooAbsData* data, RooRealVar* mass, double threshold);

  private:
  std::string m_nametag;
  int m_pdgid;
  double m_pdg_mass;
  std::pair<double,double> m_left_sideband;
  std::pair<double,double> m_right_sideband;
  bool m_binned;
  int m_nmassbins;

  // for yield extraction systematic uncertainty
  std::vector<double> m_valid_yields;

  RooWorkspace* best_fit_ws = nullptr;
  double best_AIC = DBL_MAX;
  double best_nsignal = 0.;
  double best_nsignal_error = DBL_MAX;
  int best_order = -1;
};

SidebandFitter::SidebandFitter(const std::string& nametag, const int pdgid, 
                               const std::pair<double,double>& left_sideband, const std::pair<double,double>& right_sideband, bool binned, int nmassbins=1)
: m_nametag(nametag), m_pdgid(pdgid), m_left_sideband(left_sideband), m_right_sideband(right_sideband), m_binned(binned), m_nmassbins(nmassbins)
{
  m_pdg_mass = TDatabasePDG::Instance()->GetParticle(pdgid)->Mass();
}

void SidebandFitter::set_valid_binned_ranges(RooAbsData* data, RooRealVar* mass, int order, double threshold)
{
  TH1* h = data->createHistogram("h_temp",*mass);
  int n_bins_rightsideband = h->FindBin(m_right_sideband.second) - h->FindBin(m_right_sideband.first);
  std::cout << "n_bins_rightsideband " << n_bins_rightsideband << std::endl;
  double avg_background = h->Integral(h->FindBin(m_right_sideband.first),h->FindBin(m_right_sideband.second))/n_bins_rightsideband;
  std::cout << "avg_background " << avg_background << std::endl;
  int last_left_sideband_bin = h->FindBin(m_left_sideband.second);

  int last_bin_below_threshold = 1;
  for(int i=1;i<=last_left_sideband_bin;i++)
  {
    //std::cout << "bin content " << h->GetBinContent(i) << std::endl;
    if(h->GetBinContent(i)<threshold*avg_background)
    {
      last_bin_below_threshold = i;
    }
  }
  std::cout << "last bin below threshold: " << last_bin_below_threshold << std::endl;
  double left_sideband_newmin = h->GetBinLowEdge(last_bin_below_threshold);
  if(m_left_sideband.second < left_sideband_newmin) m_left_sideband.second = left_sideband_newmin;
  mass->setRange("left_sideband",left_sideband_newmin,m_left_sideband.second);
  mass->setRange("full_range",left_sideband_newmin,m_right_sideband.second);
}

void SidebandFitter::refine_sidebands(RooAbsData* data, RooRealVar* mass, double peak_width)
{
  TH1* h = data->createHistogram("h_temp",*mass);

  // get closest values to peak in left and right sidebands
  const int last_left_sideband_bin = h->FindBin(m_left_sideband.second);
  const int first_right_sideband_bin = h->FindBin(m_right_sideband.first);
  const double left_sideband_val = h->GetBinContent(last_left_sideband_bin);
  const double right_sideband_val = h->GetBinContent(first_right_sideband_bin);
  const double left_sideband_edge = h->GetBinLowEdge(last_left_sideband_bin) + h->GetBinWidth(last_left_sideband_bin);
  const double right_sideband_edge = h->GetBinLowEdge(first_right_sideband_bin);

  // start from peak, and find the first bin within (1 +- threshold) * sideband edge
  // that gives us the refined sideband edge
  const int peak_bin = h->GetMaximumBin();
  const double peak_mass = h->GetBinCenter(peak_bin);
  TF1* peak_fit = new TF1("peak_fit","gaus+[3]",peak_mass - peak_width, peak_mass + peak_width);
  peak_fit->SetParLimits(0,0.,data->sumEntries());
  peak_fit->SetParLimits(1,m_left_sideband.second,m_right_sideband.first);
  peak_fit->SetParLimits(3,0.,data->sumEntries());
  peak_fit->SetParLimits(2,0.02*(m_right_sideband.first-m_left_sideband.second),0.5*(m_right_sideband.first-m_left_sideband.second));
  peak_fit->SetParameters(10.,peak_mass,peak_width,1.);
  //peak_fit->FixParameter(1,peak_mass);
  h->Fit(peak_fit,"RM");
  std::cout << "pars " << peak_fit->GetParameter(0) << " " << peak_fit->GetParameter(1) << " " << peak_fit->GetParameter(2) << " " << peak_fit->GetParameter(3) << std::endl;
  const double peak_fitted_width = fabs(peak_fit->GetParameter(2));
/*
  int new_last_left_sideband_bin = last_left_sideband_bin;
  for(int i=peak_bin; i>=last_left_sideband_bin; i--)
  {
    if(h->GetBinContent(i)/left_sideband_val > (1. - threshold) && h->GetBinContent(i)/left_sideband_val < (1. + threshold))
    {
      new_last_left_sideband_bin = i;
      break;
    }
  }

  int new_first_right_sideband_bin = first_right_sideband_bin;
  for(int i=peak_bin; i<=first_right_sideband_bin; i++)
  {
    if(h->GetBinContent(i)/right_sideband_val > (1. - threshold) && h->GetBinContent(i)/right_sideband_val < (1. + threshold))
    {
      new_first_right_sideband_bin = i;
      break;
    }
  }

  double new_left_sideband_edge = h->GetBinLowEdge(new_last_left_sideband_bin) + h->GetBinWidth(new_last_left_sideband_bin);
  double new_right_sideband_edge = h->GetBinLowEdge(new_first_right_sideband_bin);
*/

  double new_left_sideband_edge = peak_mass - 2.5*peak_fitted_width;
  double new_right_sideband_edge = peak_mass + 2.5*peak_fitted_width;

  if(fabs(peak_fit->GetParameter(2) - 0.005*(m_right_sideband.first-m_left_sideband.second))<peak_fit->GetParError(2))
  {
    new_left_sideband_edge = m_left_sideband.second;
    new_right_sideband_edge = m_right_sideband.first;
  }

  if(new_left_sideband_edge < left_sideband_edge) new_left_sideband_edge = left_sideband_edge;
  if(new_right_sideband_edge > right_sideband_edge) new_right_sideband_edge = right_sideband_edge;

  std::cout << "sidebands: [" << m_left_sideband.first << ", " << new_left_sideband_edge << "], [" << new_right_sideband_edge << ", " << m_right_sideband.second << "]" << std::endl;

  mass->setRange("left_sideband",m_left_sideband.first,new_left_sideband_edge);
  mass->setRange("right_sideband",new_right_sideband_edge,m_right_sideband.second);
  mass->setRange("signal",new_left_sideband_edge,new_right_sideband_edge);

}

double SidebandFitter::get_AIC(RooFitResult* result, RooAbsData* data, int ndf)
{
  double NLL = result->minNll();

  std::cout << "minNll = " << NLL << std::endl;

  // Akaike information criterion (AIC) counters overfitting:
  // AIC = 2NDF - 2NLL
  // NDF = {background parameters} + (mean + width + alpha_L + n_L + alpha_R + n_R) + (nsignal + nbackground)
  double AIC = 2.*ndf + 2.*NLL + (2.*pow(ndf,2)+2.*ndf)/(data->sumEntries()-ndf-1);

  std::cout << "NDF = " << ndf << ", AIC = " << AIC << std::endl;
  return AIC;
}

void SidebandFitter::fit_orderN(RooAbsData* data, RooRealVar* mass, int n)
{
  std::vector<RooRealVar> sideband_parameters;

  refine_sidebands(data,mass,0.5*(m_right_sideband.first - m_left_sideband.second));
  //mass->setRange("left_sideband",m_left_sideband.first,m_left_sideband.second);
  //mass->setRange("right_sideband",m_right_sideband.first,m_right_sideband.second);
  //mass->setRange("signal",m_left_sideband.second,m_right_sideband.first);

  std::string suffix = "_order"+std::to_string(n)+"_"+m_nametag;

  double signal_window_width = mass->getBinning("right_sideband").lowBound()-mass->getBinning("left_sideband").highBound();
  double left_sideband_width = mass->getBinning("left_sideband").highBound() - mass->getBinning("left_sideband").lowBound();
  double right_sideband_width = mass->getBinning("right_sideband").highBound() - mass->getBinning("right_sideband").lowBound();

  double left_sideband_integral = data->sumEntries("1","left_sideband");
  double right_sideband_integral = data->sumEntries("1","right_sideband");

  double left_sideband_integral_err = sqrt(left_sideband_integral);
  double right_sideband_integral_err = sqrt(right_sideband_integral);

  double left_sideband_signalregion_estimate = data->sumEntries("1","left_sideband")*signal_window_width/left_sideband_width;
  double right_sideband_signalregion_estimate = data->sumEntries("1","right_sideband")*signal_window_width/right_sideband_width;

  double left_sideband_signalregion_estimate_err = left_sideband_integral_err * signal_window_width/left_sideband_width;
  double right_sideband_signalregion_estimate_err = right_sideband_integral_err * signal_window_width/right_sideband_width;

  double signalregion_integral = data->sumEntries("1","signal");

  double signalregion_integral_err = sqrt(signalregion_integral);

  // for binned fits with very low statistics, it doesn't make sense to use higher-order backgrounds
  // so we stop the process if the maximum sideband bin content is below 10 for non-linear fits
  if(m_binned)
  {
    TH1* h = data->createHistogram("h_temp_sbeval",*mass);
    double max_sideband = 0.;
    std::vector<double> sideband_bins;
    for(int i=1;i<h->GetNbinsX();i++)
    {
      double bin_x = h->GetBinCenter(i);
      if((bin_x>=mass->getBinning("left_sideband").lowBound() && bin_x<=mass->getBinning("left_sideband").highBound()) ||
         (bin_x>=mass->getBinning("right_sideband").lowBound() && bin_x>=mass->getBinning("right_sideband").highBound()))
      {
        max_sideband = std::max(max_sideband,h->GetBinContent(i));
        sideband_bins.push_back(h->GetBinContent(i));
      }
    }
    std::sort(sideband_bins.begin(),sideband_bins.end());
    double sideband_median;
    if(sideband_bins.size() % 2 == 0)
    {
      sideband_median = sideband_bins[sideband_bins.size()/2];
    }
    else
    {
      sideband_median = sideband_bins[sideband_bins.size()/2+1];
    }
    if(sideband_median<10. && n>2)
    {
      std::cout << "sideband statistics are too low for order-" << n << " fit, skipping" << std::endl;
      return;
    }
  }

  // constraining nSignal and nBkg is very very important to get right
  // minimum background is equal to the background content in the sidebands, plus the minimum signal-window estimate
  // BUT each of these numbers has an uncertainty, and to get the "true" minimum we have to subtract that (assume Poisson errors)

  double background_lower_bound = 0.95*((left_sideband_integral - 2.*left_sideband_integral_err) + (right_sideband_integral - 2.*right_sideband_integral_err) + std::min(left_sideband_signalregion_estimate - 2.*left_sideband_signalregion_estimate_err, right_sideband_signalregion_estimate - 2.*right_sideband_signalregion_estimate_err));
  double signal_upper_bound = 1.05*(data->sumEntries() + 2.*sqrt(data->sumEntries()) - background_lower_bound);

  double signal_lower_bound = 0.95*(signalregion_integral - 2.*signalregion_integral_err - std::max(left_sideband_signalregion_estimate + 2.*left_sideband_signalregion_estimate_err, right_sideband_signalregion_estimate + 2.*right_sideband_signalregion_estimate_err));
  if(signal_lower_bound<0.) signal_lower_bound = 0.;
  double background_upper_bound = 1.05*(data->sumEntries() + 2.*sqrt(data->sumEntries()) - signal_lower_bound);

  std::cout << "n_signal range: [" << signal_lower_bound << ", " << signal_upper_bound << "]" << std::endl;
  std::cout << "n_bkg range: [" << background_lower_bound << ", " << background_upper_bound << "]" << std::endl;

  RooRealVar n_signal_gaus("n_signal_gaus","nSignal",0.5*(signal_lower_bound+signal_upper_bound),signal_lower_bound,signal_upper_bound);
  RooRealVar n_bkg_gaus("n_bkg_gaus","nBackground",0.5*(background_lower_bound+background_upper_bound),background_lower_bound,background_upper_bound);
  RooRealVar n_signal_dblgaus("n_signal_dblgaus","nSignal",0.5*(signal_lower_bound+signal_upper_bound),signal_lower_bound,signal_upper_bound);
  RooRealVar n_bkg_dblgaus("n_bkg_dblgaus","nBackground",0.5*(background_lower_bound+background_upper_bound),background_lower_bound,background_upper_bound);
  RooRealVar n_signal_symm_dscb("n_signal_symm_dscb","nSignal",0.5*(signal_lower_bound+signal_upper_bound),signal_lower_bound,signal_upper_bound);
  RooRealVar n_bkg_symm_dscb("n_bkg_symm_dscb","nBackground",0.5*(background_lower_bound+background_upper_bound),background_lower_bound,background_upper_bound);
  RooRealVar n_signal_asymm_dscb("n_signal_asymm_dscb","nSignal",0.5*(signal_lower_bound+signal_upper_bound),signal_lower_bound,signal_upper_bound);
  RooRealVar n_bkg_asymm_dscb("n_bkg_asymm_dscb","nBackground",0.5*(background_lower_bound+background_upper_bound),background_lower_bound,background_upper_bound);

  for(int order=0; order<n; order++)
  {
    std::string sideband_name = "q"+std::to_string(order+1);
    sideband_parameters.emplace_back(sideband_name.c_str(),sideband_name.c_str(),0.,-100.,100.);
    //background_parameters.emplace_back(bkg_name.c_str(),bkg_name.c_str(),0.,-10.,10.);
  }

  RooChebychev sideband_pdf("sideband","sideband fit",*mass,RooArgList(sideband_parameters.begin(),sideband_parameters.end()));

  //enableBinIntegrator(sideband_pdf,m_nmassbins);

  if(m_binned)
  {
    sideband_pdf.fitTo(*data,RooFit::Range("left_sideband,right_sideband"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Offset("bin"),RooFit::Strategy(2),RooFit::PrintEvalErrors(-1),RooFit::PrintLevel(1),RooFit::EvalErrorWall(true));
  }
  else
  {
    sideband_pdf.fitTo(*data,RooFit::Range("left_sideband,right_sideband"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Offset(true),RooFit::Strategy(2),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1));
  }

  // find best signal peak function, based on AIC, for this background order
  // Gaussian, sum of two Gaussians with same mean, symmetric double-sided Crystal Ball, asymmetric double-sided Crystal Ball
  // (we should also add Voigtian to this later)

  // Gaussian
  RooRealVar gaus_mean("gaus_mean","mean",m_pdg_mass,(m_pdg_mass-0.5*signal_window_width),(m_pdg_mass+0.5*signal_window_width));
  RooRealVar gaus_width("gaus_width","width",0.3*signal_window_width,0.02*signal_window_width,0.5*signal_window_width);

  RooGaussian gaus_signal_pdf("gaus_signal_pdf","gaussian signal PDF",*mass,gaus_mean,gaus_width);

  // Double Gaussian
  RooRealVar dblgaus_mean("dblgaus_mean","mean",m_pdg_mass,(m_pdg_mass-0.5*signal_window_width),(m_pdg_mass+0.5*signal_window_width));
  RooRealVar dblgaus_mean2("dblgaus_mean2","mean2",m_pdg_mass,(m_pdg_mass-0.5*signal_window_width),(m_pdg_mass+0.5*signal_window_width));
  RooRealVar dblgaus_width("dblgaus_width","width",0.3*signal_window_width,0.02*signal_window_width,0.5*signal_window_width);
  RooRealVar dblgaus_width2("dblgaus_width2","width2",0.3*signal_window_width,0.02*signal_window_width,0.5*signal_window_width);
  RooRealVar second_gaus_frac("second_gaus_frac","second gaussian fraction",0.1,0.,1.);

  RooGaussian first_gaus_signal_pdf("first_gaus_signal_pdf","first gaussian signal PDF",*mass,dblgaus_mean,dblgaus_width);
  RooGaussian second_gaus_signal_pdf("second_gaus_signal_pdf","second gaussian signal PDF",*mass,dblgaus_mean2,dblgaus_width2);
  RooAddPdf double_gaus_signal_pdf("double_gaus_signal_pdf","double-gaussian signal PDF",RooArgList(first_gaus_signal_pdf,second_gaus_signal_pdf),RooArgList(second_gaus_frac));

  // Symmetric double-sided Crystal Ball
  RooRealVar symm_dscb_mean("symm_dscb_mean","mean",m_pdg_mass,(m_pdg_mass-0.5*signal_window_width),(m_pdg_mass+0.5*signal_window_width));
  RooRealVar symm_dscb_width("symm_dscb_width","width",0.3*signal_window_width,0.02*signal_window_width,0.5*signal_window_width);
  RooRealVar symm_dscb_alpha("symm_dscb_alpha","alpha",1.,0.01,1e6);
  RooRealVar symm_dscb_n("symm_dscb_n","n",3.,1.,1e6);

  RooCrystalBall symm_dscb_signal_pdf("symm_dscb_signal_pdf","symmetric double-sided Crystal Ball PDF",*mass,symm_dscb_mean,symm_dscb_width,symm_dscb_alpha,symm_dscb_n,true);

  std::vector<RooRealVar> gaus_background_params;
  std::vector<RooRealVar> dblgaus_background_params;
  std::vector<RooRealVar> symm_dscb_background_params;
  std::vector<RooRealVar> asymm_dscb_background_params;

  for(int i=0; i<sideband_parameters.size(); i++)
  {
    std::string bkg_name = "k"+std::to_string(i+1);
    double val = sideband_parameters[i].getVal();
    gaus_background_params.emplace_back(("gaus_"+bkg_name).c_str(),bkg_name.c_str(),val,-100.,100.);
    dblgaus_background_params.emplace_back(("dblgaus_"+bkg_name).c_str(),bkg_name.c_str(),val,-100.,100.);
    symm_dscb_background_params.emplace_back(("symm_dscb_"+bkg_name).c_str(),bkg_name.c_str(),val,-100.,100.);
    asymm_dscb_background_params.emplace_back(("asymm_dscb_"+bkg_name).c_str(),bkg_name.c_str(),val,-100.,100.);
    //gaus_background_params.back().setConstant();
    //dblgaus_background_params.back().setConstant();
    //symm_dscb_background_params.back().setConstant();
    //asymm_dscb_background_params.back().setConstant();
  }

  RooChebychev gaus_background_pdf("gaus_background","background",*mass,RooArgList(gaus_background_params.begin(),gaus_background_params.end()));
  RooChebychev dblgaus_background_pdf("dblgaus_background","background",*mass,RooArgList(dblgaus_background_params.begin(),dblgaus_background_params.end()));
  RooChebychev symm_dscb_background_pdf("symm_dscb_background","background",*mass,RooArgList(symm_dscb_background_params.begin(),symm_dscb_background_params.end()));

  RooAddPdf gaus_fit_pdf("gaus_fit","gaussian full fit",RooArgList(gaus_signal_pdf,gaus_background_pdf),RooArgList(n_signal_gaus,n_bkg_gaus));
  RooAddPdf double_gaus_fit_pdf("double_gaus_fit","double-gaussian full fit",RooArgList(double_gaus_signal_pdf,dblgaus_background_pdf),RooArgList(n_signal_dblgaus,n_bkg_dblgaus));
  RooAddPdf symmetric_dscb_fit_pdf("symm_fit","symmetric fit",RooArgList(symm_dscb_signal_pdf,symm_dscb_background_pdf),RooArgList(n_signal_symm_dscb,n_bkg_symm_dscb));

  //enableBinIntegrator(symmetric_fit_pdf,m_nmassbins);

  RooFitResult* gaus_fit_result;
  RooFitResult* double_gaus_fit_result;
  RooFitResult* symmetric_dscb_fit_result;

  if(m_binned)
  {
    gaus_fit_result = gaus_fit_pdf.fitTo(*data,RooFit::Range("full_range"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset("bin"),RooFit::PrintEvalErrors(-1),RooFit::PrintLevel(1),RooFit::EvalErrorWall(true),RooFit::Save(true),RooFit::RecoverFromUndefinedRegions(10.));

    double_gaus_fit_result = double_gaus_fit_pdf.fitTo(*data,RooFit::Range("full_range"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset("bin"),RooFit::PrintEvalErrors(-1),RooFit::PrintLevel(1),RooFit::EvalErrorWall(true),RooFit::Save(true),RooFit::RecoverFromUndefinedRegions(10.));

    symmetric_dscb_fit_result = symmetric_dscb_fit_pdf.fitTo(*data,RooFit::Range("full_range"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset("bin"),RooFit::PrintEvalErrors(-1),RooFit::PrintLevel(1),RooFit::EvalErrorWall(true),RooFit::Save(true),RooFit::RecoverFromUndefinedRegions(10.));
  }

  else
  {
    gaus_fit_result = gaus_fit_pdf.fitTo(*data,RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset(true),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1),RooFit::Save(true));

    double_gaus_fit_result = double_gaus_fit_pdf.fitTo(*data,RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset(true),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1),RooFit::Save(true));

    symmetric_dscb_fit_result = symmetric_dscb_fit_pdf.fitTo(*data,RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset(true),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1),RooFit::Save(true));
  }

  RooRealVar asymm_dscb_mean("asymm_dscb_mean","mean",m_pdg_mass,(m_pdg_mass-0.5*signal_window_width),(m_pdg_mass+0.5*signal_window_width));
  RooRealVar asymm_dscb_width("asymm_dscb_width","width",0.3*signal_window_width,0.02*signal_window_width,0.5*signal_window_width);
  RooRealVar asymm_dscb_alpha_L("asymm_dscb_alpha_L","alpha_L",1.,0.01,1e6);
  RooRealVar asymm_dscb_n_L("asymm_dscb_n_L","n_L",3.,1.,1e6);
  RooRealVar asymm_dscb_alpha_R("asymm_dscb_alpha_R","alpha_R",1.,0.01,1e6);
  RooRealVar asymm_dscb_n_R("asymm_dscb_n_R","n_R",3.,1.,1e6);

  asymm_dscb_mean.setVal(symm_dscb_mean.getVal());
  asymm_dscb_width.setVal(symm_dscb_width.getVal());
  asymm_dscb_alpha_L.setVal(symm_dscb_alpha.getVal());
  asymm_dscb_alpha_R.setVal(symm_dscb_alpha.getVal());
  asymm_dscb_n_L.setVal(symm_dscb_n.getVal());
  asymm_dscb_n_R.setVal(symm_dscb_n.getVal());

  for(int i=0;i<sideband_parameters.size();i++)
  {
    //asymm_dscb_background_params[i].setConstant();
  }

  RooCrystalBall asymm_dscb_signal_pdf("asymm_dscb_signal","signal",*mass,asymm_dscb_mean,asymm_dscb_width,asymm_dscb_alpha_L,asymm_dscb_n_L,asymm_dscb_alpha_R,asymm_dscb_n_R);
  //RooGaussian asymm_signal_pdf("signal","signal",*mass,mean,width);

  RooChebychev asymm_dscb_background_pdf("asymm_dscb_background","background",*mass,RooArgList(asymm_dscb_background_params.begin(),asymm_dscb_background_params.end()));
  asymm_dscb_background_pdf.setEvalErrorLoggingMode(RooAbsReal::ErrorLoggingMode::CountErrors);

  RooAddPdf asymmetric_dscb_fit_pdf("full_fit","full fit",RooArgList(asymm_dscb_signal_pdf,asymm_dscb_background_pdf),RooArgList(n_signal_asymm_dscb,n_bkg_asymm_dscb));

  //enableBinIntegrator(full_fit_pdf,m_nmassbins);

  RooFitResult* asymmetric_dscb_fit_result;
  if(m_binned)
  {
    asymmetric_dscb_fit_result = asymmetric_dscb_fit_pdf.fitTo(*data,RooFit::Range("full_range"),RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset("bin"),RooFit::Save(true),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1),RooFit::EvalErrorWall(true),RooFit::RecoverFromUndefinedRegions(10.));
  }
  else
  {
    asymmetric_dscb_fit_result = asymmetric_dscb_fit_pdf.fitTo(*data,RooFit::Minimizer("Minuit2","migrad"),RooFit::Strategy(2),RooFit::Offset(true),RooFit::Save(true),RooFit::PrintLevel(1),RooFit::PrintEvalErrors(-1));
  }

  std::cout << "nsignal error: " << n_signal_gaus.getPropagatedError(*gaus_fit_result) << " " << n_signal_dblgaus.getPropagatedError(*double_gaus_fit_result) << " " << n_signal_symm_dscb.getPropagatedError(*symmetric_dscb_fit_result) << " " << n_signal_asymm_dscb.getPropagatedError(*asymmetric_dscb_fit_result) << std::endl;

  std::vector<double> AICs;
  std::vector<RooRealVar*> nsignals;
  std::vector<RooRealVar*> nbkgs;
  std::vector<RooFitResult*> results;
  std::vector<RooAbsPdf*> pdfs;
  std::vector<RooAbsPdf*> bkg_pdfs;

  // get AIC for each
  if(is_valid_fit(gaus_fit_result))
  {
    results.push_back(gaus_fit_result);
    nsignals.push_back(&n_signal_gaus);
    nbkgs.push_back(&n_bkg_gaus);
    pdfs.push_back(&gaus_fit_pdf);
    bkg_pdfs.push_back(&gaus_background_pdf);
    // [background params] + mean + width + nSignal + nBkg
    int gaus_ndf = gaus_background_params.size() + 4;
    std::cout << "single-gaussian fit valid" << std::endl;
    double gaus_AIC = get_AIC(gaus_fit_result,data,gaus_ndf);
    AICs.push_back(gaus_AIC);
    m_valid_yields.push_back(n_signal_gaus.getVal());
  }

  if(is_valid_fit(double_gaus_fit_result))
  {
    results.push_back(double_gaus_fit_result);
    nsignals.push_back(&n_signal_dblgaus);
    nbkgs.push_back(&n_bkg_dblgaus);
    pdfs.push_back(&double_gaus_fit_pdf);
    bkg_pdfs.push_back(&dblgaus_background_pdf);
    // [background params] + mean1 + width1 + mean2 + width2 + gaus2_frac + nSignal + nBkg
    int double_gaus_ndf = dblgaus_background_params.size() + 7;
    std::cout << "double-gaussian fit valid" << std::endl;
    double double_gaus_AIC = get_AIC(double_gaus_fit_result,data,double_gaus_ndf);
    AICs.push_back(double_gaus_AIC);
    m_valid_yields.push_back(n_signal_dblgaus.getVal());
  }

  if(is_valid_fit(symmetric_dscb_fit_result))
  {
    results.push_back(symmetric_dscb_fit_result);
    nsignals.push_back(&n_signal_symm_dscb);
    nbkgs.push_back(&n_bkg_symm_dscb);
    pdfs.push_back(&symmetric_dscb_fit_pdf);
    bkg_pdfs.push_back(&symm_dscb_background_pdf);
    // [background params] + mean + width + alpha + n + nSignal + nBkg
    int symmetric_dscb_ndf = symm_dscb_background_params.size() + 6;
    std::cout << "symmetric double-sided Crystal Ball fit valid" << std::endl;
    double symmetric_dscb_AIC = get_AIC(symmetric_dscb_fit_result,data,symmetric_dscb_ndf);
    AICs.push_back(symmetric_dscb_AIC);
    m_valid_yields.push_back(n_signal_symm_dscb.getVal());
  }

  if(is_valid_fit(asymmetric_dscb_fit_result))
  {
    results.push_back(asymmetric_dscb_fit_result);
    nsignals.push_back(&n_signal_asymm_dscb);
    nbkgs.push_back(&n_bkg_asymm_dscb);
    pdfs.push_back(&asymmetric_dscb_fit_pdf);
    bkg_pdfs.push_back(&asymm_dscb_background_pdf);
    // [background params] + mean + width + alpha_L + n_L + alpha_R + n_R + nSignal + nBkg
    int asymmetric_dscb_ndf = asymm_dscb_background_params.size() + 8;
    std::cout << "asymmetric double-sided Crystal Ball fit valid" << std::endl;
    double asymmetric_dscb_AIC = get_AIC(asymmetric_dscb_fit_result,data,asymmetric_dscb_ndf);
    AICs.push_back(asymmetric_dscb_AIC);
    m_valid_yields.push_back(n_signal_asymm_dscb.getVal());
  }

  // best AIC for this order is the one that goes into the comparison

  if(AICs.size()>0)
  {
    int min_AIC_index = -1;
    double min_AIC = DBL_MAX;
    double min_AIC_nsignal = 0;
    double min_AIC_nsignal_error = DBL_MAX;

    for(int i=0;i<AICs.size();i++)
    {
      if(AICs[i]<min_AIC)
      {
        min_AIC_index = i;
        min_AIC = AICs[i];
        min_AIC_nsignal = nsignals.at(i)->getVal();
        min_AIC_nsignal_error = nsignals.at(i)->getPropagatedError(*(results.at(i)));
      }
    }

    //auto min_AIC_it = std::min_element(AICs.begin(),AICs.end());
    //int min_AIC_index = std::distance(AICs.begin(),min_AIC_it);

    //double min_AIC = AICs.at(min_AIC_index);
    const RooArgList& min_AIC_params = results.at(min_AIC_index)->floatParsFinal();
    //double min_AIC_nsignal = nsignals.at(min_AIC_index)->getVal();

    std::cout << "best AIC: " << best_AIC << std::endl;
    std::cout << "best nsignal error: " << best_nsignal_error << std::endl;
    std::cout << "current nsignal error: " << min_AIC_nsignal_error << std::endl;

    //m_valid_yields.push_back(min_AIC_nsignal);
    if(min_AIC<=best_AIC && min_AIC_nsignal_error<(2.*best_nsignal_error))
    {
      RooAbsPdf* pdf = pdfs.at(min_AIC_index);
      RooAbsPdf* bkg_pdf = bkg_pdfs.at(min_AIC_index);
      RooRealVar* nsignal = nsignals.at(min_AIC_index);
      RooFitResult* result = results.at(min_AIC_index);
      std::cout << "this nsignal error: " << nsignal->getError() << std::endl;
      RooRealVar* nbkg = nbkgs.at(min_AIC_index);
      pdf->SetName("full_fit");
      bkg_pdf->SetName("background");
      nsignal->SetName("n_signal");
      nbkg->SetName("n_bkg");
      if(best_fit_ws) delete best_fit_ws;
      RooWorkspace* ws = new RooWorkspace(("w"+suffix).c_str(),"workspace");
      ws->import(*(pdfs.at(min_AIC_index)));
      ws->import(*mass->Clone());

      best_fit_ws = ws;
      best_AIC = min_AIC;
      best_nsignal = min_AIC_nsignal;
      best_nsignal_error = min_AIC_nsignal_error;
      best_order = n;
    }
  }
  else
  {
    std::cout << "all trial fits for order-" << n << " background failed" << std::endl;
  }
}

bool SidebandFitter::is_valid_fit(RooFitResult* result) const
{
  int status = result->status();
  int cov_status = result->covQual();
  std::cout << "status " << status << " covQual " << cov_status << std::endl;
  return (status==0 || status==1) && (cov_status==3);
}

void SidebandFitter::fit_all_orders_toN(RooAbsData* data, RooRealVar* mass, int n)
{
  for(int order=1; order<=n; order++)
  {
    fit_orderN(data,mass,order);
  }
}

RooWorkspace* SidebandFitter::get_best_fit() const
{
  return best_fit_ws;
}

double SidebandFitter::get_best_nsignal() const
{
  RooRealVar* nsignal = best_fit_ws->var("n_signal");
  return nsignal->getVal();
}

double SidebandFitter::get_best_nsignal_err() const
{
  RooRealVar* nsignal = best_fit_ws->var("n_signal");
  return nsignal->getError();
}

double SidebandFitter::get_best_nbkg() const
{
  RooRealVar* nbkg = best_fit_ws->var("n_bkg");
  return nbkg->getVal();
}

double SidebandFitter::get_best_nbkg_err() const
{
  RooRealVar* nbkg = best_fit_ws->var("n_bkg");
  return nbkg->getError();
}

RooPlot* SidebandFitter::plot_best_fit(RooAbsData* data, RooRealVar* mass)
{
  RooAbsPdf* full_fit = best_fit_ws->pdf("full_fit");
  RooAbsPdf* background = best_fit_ws->pdf("background");
  RooRealVar* n_signal = best_fit_ws->var("n_signal");
  RooRealVar* n_bkg = best_fit_ws->var("n_bkg");
  //RooFormulaVar n_total("n_total","n_total","(n_signal+n_bkg)",RooArgList(*n_signal,*n_bkg));

  RooGenericPdf regularized_background_pdf("regularized_background_pdf","regularized background","max(background,0.)",RooArgList(*background));
  RooGenericPdf regularized_fullfit_pdf("regularized_fullfit_pdf","regularized full fit","max(full_fit,0.)",RooArgList(*full_fit));
  //RooExtendPdf regularized_background("regularized_background","regularized background",regularized_background_pdf,*n_bkg,"full_range");
  //RooExtendPdf regularized_fullfit("regularized_fullfit","regularized full fit",regularized_fullfit_pdf,n_total,"full_range");

  double total_N = data->sumEntries("1","full_range");
  double bkg_N = total_N * n_bkg->getVal()/(n_signal->getVal()+n_bkg->getVal());

  RooPlot* plot;
  if(m_binned)
  {
    plot = mass->frame(RooFit::Range("full_range"));
    data->plotOn(plot);
  }
  else
  {
    plot = mass->frame();
    data->plotOn(plot);
  }
  if(m_binned)
  {
    std::string range_name = "full_range";
    // suppress negative values to avoid graphical glitches
    regularized_background_pdf.plotOn(plot,RooFit::Normalization(bkg_N,RooAbsReal::NumEvent),RooFit::DrawOption("FL"),RooFit::Range(range_name.c_str()),RooFit::NormRange(range_name.c_str()),RooFit::FillColor(kGray),RooFit::VLines(),RooFit::MoveToBack());
    regularized_fullfit_pdf.plotOn(plot,RooFit::Normalization(total_N,RooAbsReal::NumEvent),RooFit::DrawOption("FL"),RooFit::Range(range_name.c_str()),RooFit::NormRange(range_name.c_str()),RooFit::FillColor(kAzure+1),RooFit::VLines(),RooFit::MoveToBack());
  }
  else
  {
    full_fit->plotOn(plot,RooFit::Components("background"),RooFit::DrawOption("FL"),RooFit::LineStyle(kDashed),RooFit::FillColor(kGray),RooFit::MoveToBack());
    full_fit->plotOn(plot,RooFit::DrawOption("FL"),RooFit::FillColor(kAzure+1),RooFit::MoveToBack());
  }

  return plot;
}

double SidebandFitter::get_yield_syserr() const
{
  //auto minmax_yield = std::minmax_element(m_valid_yields.begin(),m_valid_yields.end());
  //return (*minmax_yield.second-*minmax_yield.first)/(sqrt(12.)*get_best_nsignal());

  const double best_fit_yield = get_best_nsignal();

  std::vector<double> relative_diffs;
  for(double yield : m_valid_yields)
  {
    std::cout << "yield: " << yield << std::endl;
    relative_diffs.push_back(fabs(best_fit_yield - yield)/best_fit_yield);
  }
  std::sort(relative_diffs.begin(),relative_diffs.end());

  int median_i = relative_diffs.size() / 2;
  if(relative_diffs.size() % 2 == 0)
  {
    return (relative_diffs[median_i-1] + relative_diffs[median_i])/2.;
  }
  else
  {
    return relative_diffs[median_i];
  }

}

#endif
