#include "plot_util.C"
#include "../util/EtaRapidityConversion.h"

TGraphAsymmErrors* get_UA1_lambdasum_over_2ks_fromspectra(bool scale_by_rapidity)
{
  TFile* f_UA1_lambda = TFile::Open("HEPData-ins403648-v1-Table_4.root");
  TFile* f_UA1_kshort = TFile::Open("HEPData-ins403648-v1-Table_1.root");

  TGraphAsymmErrors* UA1_lambda = (TGraphAsymmErrors*)f_UA1_lambda->Get("Table 4/Graph1D_y1");
  TGraphAsymmErrors* UA1_kshort = (TGraphAsymmErrors*)f_UA1_kshort->Get("Table 1/Graph1D_y1");

  // The UA1 lambda and Kshort spectra are measured in fixed eta ranges (|eta|<2 for lambda, |eta|<2.5 for Kshort)
  // In order to compare with modern results, which are measured in fixed rapidity ranges,
  // the yields must be scaled by the width of the rapidity interval.

  if(scale_by_rapidity)
  {
    scale_by_rapidity_interval(UA1_lambda,3122,2.);
    scale_by_rapidity_interval(UA1_kshort,310,2.5);
  }

  // Unlike the STAR data, the UA1 data is differently binned between lambda and Kshort.
  // There are a few different ways to account for this:
  // 1) Use the lambda binning and extract the Kshort yield by extrapolating to the lambda bin center;
  //    take the uncertainty in Kshort yield to be that of the Kshort bin intersecting the lambda bin center.
  // 2) Like 1, but using the Kshort binning and extracting lambda yield by extrapolation.
  // 3) Use the lambda binning and take the Kshort yield and uncertainty to be the content and error of the bin intersecting the lambda bin center.
  // 4) Like 3, but using the Kshort binning.
  // 5) Use the lambda binning and extract the Kshort yield from the spectrum fit function published in the UA1 paper,
  //    with uncertainty given by the uncertainty in fit parameters.
  // 6) Like 5, but using the Kshort binning.
  //
  // The ALICE comparison plot [Eur.Phys.J.C 71 (2011) 1594, 2011] uses method 5.
  // It's unclear which method the STAR comparison plot [PRC 75, 064901 (2007)] uses. So we'll try them all for now.

  // The UA1 digitized data also doesn't include x errors at all; fortunately the lambda bin edges are easy to figure out from the plots
  std::vector<double> UA1_lambda_lowedges = {0.2,0.5,0.7,0.9,1.1,1.3,1.5,1.7,1.9,2.1,2.3,2.5,2.7,2.9,3.1,4.,5.};
  std::vector<double> UA1_lambda_upedges = {0.5,0.7,0.9,1.1,1.3,1.5,1.7,1.9,2.1,2.3,2.5,2.7,2.9,3.1,4.,5.,6.};
  std::vector<double> UA1_kshort_lowedges = {0.2,0.36,0.44,0.52,0.6,0.68,0.76,0.84,0.92,1.,1.08,1.16,1.24,1.32,1.4,1.48,1.56,1.64,1.72,1.8,1.88,1.96,2.2,2.4,2.6,2.8,3.,3.2,3.5,4.,4.5,5.,6.5};
  std::vector<double> UA1_kshort_upedges = {0.36,0.44,0.52,0.6,0.68,0.76,0.84,0.92,1.,1.08,1.16,1.24,1.32,1.4,1.48,1.56,1.64,1.72,1.8,1.88,1.96,2.2,2.4,2.6,2.8,3.,3.2,3.5,4.,4.5,5.,6.5,7.};

  std::vector<double> UA1_lambdabin_pT;
  std::vector<double> UA1_kshortbin_pT;
  std::vector<double> UA1_lambdabin_pT_err_low;
  std::vector<double> UA1_lambdabin_pT_err_high;
  std::vector<double> UA1_kshortbin_pT_err_low;
  std::vector<double> UA1_kshortbin_pT_err_high;

  std::vector<double> UA1_lambdabin_ratio_extrapolated;
  std::vector<double> UA1_kshortbin_ratio_extrapolated;
  std::vector<double> UA1_lambdabin_ratio_nearestbin;
  std::vector<double> UA1_kshortbin_ratio_nearestbin;
  std::vector<double> UA1_lambdabin_ratio_spectrumfit;
  std::vector<double> UA1_kshortbin_ratio_spectrumfit;
  std::vector<double> UA1_lambdabin_err_extrapolated;
  std::vector<double> UA1_kshortbin_err_extrapolated;
  std::vector<double> UA1_lambdabin_err_nearestbin;
  std::vector<double> UA1_kshortbin_err_nearestbin;
  std::vector<double> UA1_lambdabin_err_spectrumfit;
  std::vector<double> UA1_kshortbin_err_spectrumfit;

  // spectrum fit functions from UA1 paper
  // Kshort dN/dpT = A/(1+pT/pT0)^n
  // Lambda dN/dpT = a*exp(-b*pT)

  double UA1_kshort_A = 16.38;
  double UA1_kshort_A_err = 0.81;
  double UA1_kshort_pT0 = 1.565;
  double UA1_kshort_pT0_err = 0.019;
  double UA1_kshort_n = 8.9; // fixed

  TF1* UA1_kshort_fit = new TF1("UA1_kshort_fit","[0]/pow(1+x/[1],[2])");
  UA1_kshort_fit->SetParameter(0,UA1_kshort_A);
  UA1_kshort_fit->SetParameter(1,UA1_kshort_pT0);
  UA1_kshort_fit->FixParameter(2,UA1_kshort_n);
  UA1_kshort_fit->SetParError(0,UA1_kshort_A_err);
  UA1_kshort_fit->SetParError(1,UA1_kshort_pT0_err);

  double UA1_lambda_a = 1.90;
  double UA1_lambda_a_err = 0.11;
  double UA1_lambda_b = 2.21;
  double UA1_lambda_b_err = 0.03;

  TF1* UA1_lambda_fit = new TF1("UA1_lambda_fit","[0]*exp(-[1]*x)");
  UA1_lambda_fit->SetParameter(0,UA1_lambda_a);
  UA1_lambda_fit->SetParameter(1,UA1_lambda_b);
  UA1_lambda_fit->SetParError(0,UA1_lambda_a_err);
  UA1_lambda_fit->SetParError(1,UA1_lambda_b_err);

  for(int i=0;i<UA1_lambda->GetN();i++)
  {
    double lambda_pT = UA1_lambda->GetPointX(i);
    UA1_lambdabin_pT.push_back(lambda_pT);
    UA1_lambdabin_pT_err_low.push_back(lambda_pT - UA1_lambda_lowedges[i]);
    UA1_lambdabin_pT_err_high.push_back(UA1_lambda_upedges[i] - lambda_pT);
    double lambda_yield = UA1_lambda->GetPointY(i);
    double lambda_err = UA1_lambda->GetErrorYlow(i);

    double kshort_yield_extrapolated = UA1_kshort->Eval(lambda_pT);
    int kshort_bin = get_closest_point_to_X(lambda_pT,UA1_kshort);
    double kshort_err_extrapolated = UA1_kshort->GetErrorYlow(kshort_bin);
    double kshort_yield_nearestbin = UA1_kshort->GetPointY(kshort_bin);
    double kshort_err_nearestbin = kshort_err_extrapolated;
    double kshort_yield_spectrumfit = UA1_kshort_fit->Eval(lambda_pT);

    // In the absence of a fit, we have to calculate the uncertainty analytically:
    // d(spectrum)/dA = 1/(1+pT/pT0)^n
    // d(spectrum)/dpT0 = pT/pT0^2 n A/(1+pT/pT0)^(n-1)

    // EDIT: it seems ALICE just assigns the closest bin errors
    double kshort_err_spectrumfit = kshort_err_extrapolated;//sqrt( pow(1./pow(1.+lambda_pT/UA1_kshort_pT0,UA1_kshort_n),2)*pow(UA1_kshort_A_err,2) +
                                         //pow(lambda_pT/pow(UA1_kshort_pT0,2)*UA1_kshort_n*UA1_kshort_A/pow(1.+lambda_pT/UA1_kshort_pT0,UA1_kshort_n-1.),2)*pow(UA1_kshort_pT0_err,2) );
    std::cout << "lambdabin spectrum fit " << kshort_yield_spectrumfit << " +- " << kshort_err_spectrumfit << " (relative: " << kshort_err_spectrumfit/kshort_yield_spectrumfit << ")" << std::endl;

    // must also scale yields from fit functions by rapidity interval
    if(scale_by_rapidity)
    {
      double min_pT_lambdabin = UA1_lambda->GetPointX(i) - UA1_lambda->GetErrorXlow(i);
      double max_rapidity = max_rapidity_from_eta(2.5,min_pT_lambdabin,310);
      kshort_yield_spectrumfit = kshort_yield_spectrumfit / (2.*max_rapidity);
      kshort_err_spectrumfit = kshort_err_spectrumfit / (2.*max_rapidity);
    }

    double ratio_extrapolated = lambda_yield/(2.*kshort_yield_extrapolated);
    double ratio_nearestbin = lambda_yield/(2.*kshort_yield_nearestbin);
    double ratio_spectrumfit = lambda_yield/(2.*kshort_yield_spectrumfit);
    double err_extrapolated = ratio_extrapolated*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err_extrapolated/kshort_yield_extrapolated,2));
    double err_nearestbin = ratio_nearestbin*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err_nearestbin/kshort_yield_nearestbin,2));
    double err_spectrumfit = ratio_spectrumfit*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err_spectrumfit/kshort_yield_spectrumfit,2));

    UA1_lambdabin_ratio_extrapolated.push_back(ratio_extrapolated);
    UA1_lambdabin_ratio_nearestbin.push_back(ratio_nearestbin);
    UA1_lambdabin_ratio_spectrumfit.push_back(ratio_spectrumfit);
    UA1_lambdabin_err_extrapolated.push_back(err_extrapolated);
    UA1_lambdabin_err_nearestbin.push_back(err_nearestbin);
    UA1_lambdabin_err_spectrumfit.push_back(err_spectrumfit);
  }

  for(int i=0;i<UA1_kshort->GetN();i++)
  {
    double kshort_pT = UA1_kshort->GetPointX(i);
    UA1_kshortbin_pT.push_back(kshort_pT);
    UA1_kshortbin_pT_err_low.push_back(kshort_pT - UA1_kshort_lowedges[i]);
    UA1_kshortbin_pT_err_high.push_back(UA1_kshort_upedges[i] - kshort_pT);
    double kshort_yield = UA1_kshort->GetPointY(i);
    double kshort_err = UA1_kshort->GetErrorYlow(i);

    double lambda_yield_extrapolated = UA1_lambda->Eval(kshort_pT);
    int lambda_bin = get_closest_point_to_X(kshort_pT,UA1_lambda);
    double lambda_err_extrapolated = UA1_lambda->GetErrorYlow(lambda_bin);
    double lambda_yield_nearestbin = UA1_lambda->GetPointY(lambda_bin);
    double lambda_err_nearestbin = lambda_err_extrapolated;
    double lambda_yield_spectrumfit = UA1_lambda_fit->Eval(kshort_pT);
    // same as above, but different function:
    // d(spectrum)/da = exp(-b pT)
    // d(spectrum)/db = -ab exp(-b pT)
    double lambda_err_spectrumfit = sqrt( pow(exp(-UA1_lambda_b*kshort_pT),2)*pow(UA1_lambda_a_err,2) +
                                         pow(UA1_lambda_a*UA1_lambda_b*exp(-UA1_lambda_b*kshort_pT),2)*pow(UA1_lambda_b_err,2) );
    std::cout << "kshortbin spectrumfit " << lambda_yield_spectrumfit << " +- " << lambda_err_spectrumfit << " (relative: " << lambda_err_spectrumfit/lambda_yield_spectrumfit << ")" << std::endl;

    if(scale_by_rapidity)
    {
      double min_pT_kshortbin = UA1_kshort->GetPointX(i) - UA1_kshort->GetErrorXlow(i);
      double max_rapidity = max_rapidity_from_eta(2.,min_pT_kshortbin,3122);
      lambda_yield_spectrumfit = lambda_yield_spectrumfit / (2.*max_rapidity);
      lambda_err_spectrumfit = lambda_err_spectrumfit / (2.*max_rapidity);
    }

    double ratio_extrapolated = lambda_yield_extrapolated/(2.*kshort_yield);
    double ratio_nearestbin = lambda_yield_nearestbin/(2.*kshort_yield);
    double ratio_spectrumfit = lambda_yield_spectrumfit/(2.*kshort_yield);
    double err_extrapolated = ratio_extrapolated*sqrt(pow(lambda_err_extrapolated/lambda_yield_extrapolated,2)+pow(kshort_err/kshort_yield,2));
    double err_nearestbin = ratio_nearestbin*sqrt(pow(lambda_err_nearestbin/lambda_yield_nearestbin,2)+pow(kshort_err/kshort_yield,2));
    double err_spectrumfit = ratio_spectrumfit*sqrt(pow(lambda_err_spectrumfit/lambda_yield_spectrumfit,2)+pow(kshort_err/kshort_yield,2));

    UA1_kshortbin_ratio_extrapolated.push_back(ratio_extrapolated);
    UA1_kshortbin_ratio_nearestbin.push_back(ratio_nearestbin);
    UA1_kshortbin_ratio_spectrumfit.push_back(ratio_spectrumfit);
    UA1_kshortbin_err_extrapolated.push_back(err_extrapolated);
    UA1_kshortbin_err_nearestbin.push_back(err_nearestbin);
    UA1_kshortbin_err_spectrumfit.push_back(err_spectrumfit);
  }

  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_lambdabin_extrapolated = new TGraphAsymmErrors(UA1_lambdabin_pT.size(),UA1_lambdabin_pT.data(),UA1_lambdabin_ratio_extrapolated.data(),UA1_lambdabin_pT_err_low.data(),UA1_lambdabin_pT_err_high.data(),UA1_lambdabin_err_extrapolated.data(),UA1_lambdabin_err_extrapolated.data());
  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_lambdabin_nearestbin = new TGraphAsymmErrors(UA1_lambdabin_pT.size(),UA1_lambdabin_pT.data(),UA1_lambdabin_ratio_nearestbin.data(),UA1_lambdabin_pT_err_low.data(),UA1_lambdabin_pT_err_high.data(),UA1_lambdabin_err_nearestbin.data(),UA1_lambdabin_err_nearestbin.data());
  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_lambdabin_spectrumfit = new TGraphAsymmErrors(UA1_lambdabin_pT.size(),UA1_lambdabin_pT.data(),UA1_lambdabin_ratio_spectrumfit.data(),UA1_lambdabin_pT_err_low.data(),UA1_lambdabin_pT_err_high.data(),UA1_lambdabin_err_spectrumfit.data(),UA1_lambdabin_err_spectrumfit.data());
  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_kshortbin_extrapolated = new TGraphAsymmErrors(UA1_kshortbin_pT.size(),UA1_kshortbin_pT.data(),UA1_kshortbin_ratio_extrapolated.data(),UA1_kshortbin_pT_err_low.data(),UA1_kshortbin_pT_err_high.data(),UA1_kshortbin_err_extrapolated.data(),UA1_kshortbin_err_extrapolated.data());
  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_kshortbin_nearestbin = new TGraphAsymmErrors(UA1_kshortbin_pT.size(),UA1_kshortbin_pT.data(),UA1_kshortbin_ratio_nearestbin.data(),UA1_kshortbin_pT_err_low.data(),UA1_kshortbin_pT_err_high.data(),UA1_kshortbin_err_nearestbin.data(),UA1_kshortbin_err_nearestbin.data());
  TGraphAsymmErrors* g_UA1_lambdasum_over_2ks_kshortbin_spectrumfit = new TGraphAsymmErrors(UA1_kshortbin_pT.size(),UA1_kshortbin_pT.data(),UA1_kshortbin_ratio_spectrumfit.data(),UA1_kshortbin_pT_err_low.data(),UA1_kshortbin_pT_err_high.data(),UA1_kshortbin_err_spectrumfit.data(),UA1_kshortbin_err_spectrumfit.data());

  return g_UA1_lambdasum_over_2ks_lambdabin_spectrumfit;
}

TGraphAsymmErrors* get_UA1_ratio_uncorrected()
{
  return get_UA1_lambdasum_over_2ks_fromspectra(false);
}

TGraphAsymmErrors* get_UA1_ratio_corrected()
{
  return get_UA1_lambdasum_over_2ks_fromspectra(true);
}

