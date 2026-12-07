std::vector<TGraphAsymmErrors*> get_STAR_results_fromspectra()
{
  TFile* f_STAR_lambda = TFile::Open("HEPData-ins722757-v1-Figure_8_left_down.root");
  TFile* f_STAR_kshort = TFile::Open("HEPData-ins722757-v1-Figure_8_left_up.root");

  TGraphAsymmErrors* star_lambda = (TGraphAsymmErrors*)f_STAR_lambda->Get("Figure 8 left down/Graph1D_y1");
  TGraphAsymmErrors* star_lambdabar = (TGraphAsymmErrors*)f_STAR_lambda->Get("Figure 8 left down/Graph1D_y2");
  TGraphAsymmErrors* star_kshort = (TGraphAsymmErrors*)f_STAR_kshort->Get("Figure 8 left up/Graph1D_y1");

  // The STAR ratios can be computed almost directly from the spectra, with two caveats:
  // 1) The Kshort spectrum has one additional pT bin lower than the Lambda(bar) spectrum, so that bin must be skipped in the ratio
  // 2) A 4% normalization uncertainty has been added to each spectrum that must be taken out in the ratio
  //    (since it's fully correlated between numerator and denominator)

  std::vector<double> star_pT;
  std::vector<double> star_pT_err;
  std::vector<double> star_lambdasum_over_2ks_ratio;
  std::vector<double> star_lambdasum_over_2ks_err;
  std::vector<double> star_lambda_over_ks_ratio;
  std::vector<double> star_lambda_over_ks_err;
  std::vector<double> star_lambdabar_over_ks_ratio;
  std::vector<double> star_lambdabar_over_ks_err;

  for(int i=0; i<star_lambda->GetN(); i++)
  {
    star_pT.push_back(star_lambda->GetPointX(i));
    star_pT_err.push_back(star_lambda->GetErrorXlow(i));
    double lambda_yield = star_lambda->GetPointY(i);
    double lambda_err = sqrt(pow(star_lambda->GetErrorYlow(i),2));// - pow(0.04*lambda_yield,2));
    double lambdabar_yield = star_lambdabar->GetPointY(i);
    double lambdabar_err = sqrt(pow(star_lambdabar->GetErrorYlow(i),2));// - pow(0.04*lambdabar_yield,2));
    double kshort_yield = star_kshort->GetPointY(i+1);
    double kshort_err = sqrt(pow(star_kshort->GetErrorYlow(i+1),2));// - pow(0.04*kshort_yield,2));

    double lambdasum_yield = lambda_yield+lambdabar_yield;
    double lambdasum_err = sqrt(pow(lambda_err,2)+pow(lambdabar_err,2));//-pow(0.04*lambdasum_yield,2));

    //double lambdasum_over_2ks = (lambda_yield+lambdabar_yield)/(2.*kshort_yield);
    double lambdasum_over_2ks = lambdasum_yield/(2.*kshort_yield);

    double lambda_over_ks = lambda_yield/kshort_yield;
    double lambdabar_over_ks = lambdabar_yield/kshort_yield;

    //double lambdasum_over_2ks_err = sqrt( pow( (1. + lambdabar_yield)/(2.*kshort_yield)*lambda_err, 2 ) + pow( (lambda_yield + 1.)/(2.*kshort_yield)*lambdabar_err, 2 ) + pow( (lambda_yield + lambdabar_yield)/(2.*pow(kshort_yield,2))*kshort_err, 2 ));
    double lambdasum_over_2ks_err = lambdasum_over_2ks*sqrt(pow(lambdasum_err/lambdasum_yield,2)+pow(kshort_err/kshort_yield,2)-pow(0.04,2));

    double lambda_over_ks_err = lambda_over_ks*sqrt(pow(lambda_err/lambda_yield, 2) + pow(kshort_err/kshort_yield, 2)-pow(0.04,2));
    double lambdabar_over_ks_err = lambdabar_over_ks*sqrt(pow(lambda_err/lambda_yield, 2) + pow(lambdabar_err/lambdabar_yield, 2)-pow(0.04,2));

    std::cout << "bin " << i << std::endl;
    std::cout << "lambda yield: " << lambda_yield << " +- " << lambda_err << std::endl;
    std::cout << "lambdabar yield: " << lambdabar_yield << " +- " << lambdabar_err << std::endl;
    std::cout << "Ks yield: " << kshort_yield << " +- " << kshort_err << std::endl;
    std::cout << "lambda sum yield: " << lambdasum_yield << " +- " << lambdasum_err << std::endl;
    std::cout << "original lambda sum err: " << sqrt(pow(lambda_err,2)+pow(lambdabar_err,2)) << std::endl;
    std::cout << "lambdasum/2ks: " << lambdasum_over_2ks << " +- " << lambdasum_over_2ks_err << std::endl;
    std::cout << std::endl;

    star_lambdasum_over_2ks_ratio.push_back(lambdasum_over_2ks);
    star_lambdasum_over_2ks_err.push_back(lambdasum_over_2ks_err);
    star_lambda_over_ks_ratio.push_back(lambda_over_ks);
    star_lambda_over_ks_err.push_back(lambda_over_ks_err);
    star_lambdabar_over_ks_ratio.push_back(lambdabar_over_ks);
    star_lambdabar_over_ks_err.push_back(lambdabar_over_ks_err);
  }

  TGraphAsymmErrors* g_star_lambdasum_over_2ks = new TGraphAsymmErrors(star_pT.size(),star_pT.data(),star_lambdasum_over_2ks_ratio.data(),star_pT_err.data(),star_pT_err.data(),star_lambdasum_over_2ks_err.data(),star_lambdasum_over_2ks_err.data());
  std::vector<double> star_pT_pos = star_pT;
  std::vector<double> star_pT_neg = star_pT;
  TGraphAsymmErrors* g_star_lambda_over_ks = new TGraphAsymmErrors(star_pT.size(),star_pT_pos.data(),star_lambda_over_ks_ratio.data(),star_pT_err.data(),star_pT_err.data(),star_lambda_over_ks_err.data(),star_lambda_over_ks_err.data());
  TGraphAsymmErrors* g_star_lambdabar_over_ks = new TGraphAsymmErrors(star_pT.size(),star_pT_neg.data(),star_lambdabar_over_ks_ratio.data(),star_pT_err.data(),star_pT_err.data(),star_lambdabar_over_ks_err.data(),star_lambdabar_over_ks_err.data());

  return {g_star_lambdasum_over_2ks, g_star_lambda_over_ks, g_star_lambdabar_over_ks};
}
