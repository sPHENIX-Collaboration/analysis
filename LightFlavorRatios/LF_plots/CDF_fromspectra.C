#include "../util/EtaRapidityConversion.h"

  // The CDF results are _generally_ binned in 100MeV increments, but:
  // 1) the Kshort spectra cover a different pT range than the lambda spectra, and
  // 2) the bins are bigger than 100MeV at high pT, but in multiples of 100MeV
  // The bad news is this means we have to perform some bin compatibility checks;
  // The good news is that the solution is always to either reject a bin, include it, or merge an integer number of bins together

  // 630 GeV lambda: 1.0-4.9 [index 0-38]: 100 MeV bins
  //                 4.9-6.4 [index 39-43]: 300 MeV bins

  // 630 GeV kshort: 0.4-5.8 [index 0-53]: 100 MeV bins
  //                 5.8-7.8 [index 54-63]: 200 MeV bins

  // 1.8 TeV lambda: 1.0-6.3 [index 0-52]: 100 MeV bins
  //                 6.3-7.8 [index 53-57]: 300 MeV bins

  // 1.8 TeV kshort: 0.4-7.0 [index 0-65]: 100 MeV bins
  //                 7.0-9.1 [index 66-72]: 300 MeV bins
  //                 9.1-9.5 [index 73]: 400 MeV bin

  // So the merged plots should have:
  // 630 GeV: 1.0-4.9: 100 MeV bins [lambda index 0-38, kshort index 6-44]
  //          4.9-5.8: 300 MeV bins [lambda index 39-41, kshort index 45-53] (merge 3 kshort bins)
  //          5.8-6.4: 600 MeV bin  [lambda index 42-43, kshort index 54-56] (merge 2 lambda bins with 3 kshort bins)

  // 1.8 TeV: 1.0-6.3: 100 MeV bins [lambda index 0-52, kshort index 6-58]
  //          6.3-6.9: 300 MeV bins [lambda index 53-54, kshort index 59-64] (merge 3 kshort bins)
  //          (the region from 6.9-7.8 has both lambda and kshort with 300 MeV bins,
  //           but with a phase difference that makes them impossible to merge,
  //           so we leave them off for now)

  // Meanwhile, the binning used for the ALICE comparison plots seems to be the following:
  // 1.0-1.3 [lambda index 0-2, Kshort index 6-8]
  // 1.3-1.5 [lambda index 3-4, Kshort index 9-10]
  // 1.5-1.8 [lambda index 5-7, Kshort index 11-13]
  // 1.8-2.2 [lambda index 8-11, Kshort index 14-17]
  // 2.2-2.7 [lambda index 12-16, Kshort index 18-22]
  // 2.7-3.3 [lambda index 17-22, Kshort index 23-28]
  // 3.3-3.9 [lambda index 23-28, Kshort index 29-34]
  // 3.9-4.5 [lambda index 29-34, Kshort index 35-40]

TGraphAsymmErrors* get_CDF_630GeV_lambdasum_over_2ks_fromspectra(TGraphAsymmErrors* CDF_630GeV_lambda, TGraphAsymmErrors* CDF_630GeV_kshort)
{
  std::vector<double> CDF_630GeV_pT;
  std::vector<double> CDF_630GeV_pT_err_low;
  std::vector<double> CDF_630GeV_pT_err_high;
  std::vector<double> CDF_630GeV_lambdasum_over_2ks_ratio;
  std::vector<double> CDF_630GeV_lambdasum_over_2ks_err;

  for(int i=0;i<39;i++)
  {
    CDF_630GeV_pT.push_back(CDF_630GeV_lambda->GetPointX(i));
    CDF_630GeV_pT_err_low.push_back(CDF_630GeV_lambda->GetErrorXlow(i));
    CDF_630GeV_pT_err_high.push_back(CDF_630GeV_lambda->GetErrorXhigh(i));
    double lambda_yield = CDF_630GeV_lambda->GetPointY(i);
    double lambda_err = CDF_630GeV_lambda->GetErrorYlow(i);
    double kshort_yield = CDF_630GeV_kshort->GetPointY(i+6);
    double kshort_err = CDF_630GeV_kshort->GetErrorYlow(i+6);

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_630GeV_lambdasum_over_2ks_ratio.push_back(ratio_val);
    CDF_630GeV_lambdasum_over_2ks_err.push_back(ratio_err);
  }

  for(int i=39;i<42;i++)
  {
    CDF_630GeV_pT.push_back(CDF_630GeV_lambda->GetPointX(i));
    CDF_630GeV_pT_err_low.push_back(CDF_630GeV_lambda->GetErrorXlow(i));
    CDF_630GeV_pT_err_high.push_back(CDF_630GeV_lambda->GetErrorXhigh(i));
    double lambda_yield = CDF_630GeV_lambda->GetPointY(i);
    double lambda_err = CDF_630GeV_lambda->GetErrorYlow(i);
    int kshort_index = 3*(i-39)+45;
    double kshort_yield = CDF_630GeV_kshort->GetPointY(kshort_index)+CDF_630GeV_kshort->GetPointY(kshort_index+1)+CDF_630GeV_kshort->GetPointY(kshort_index+2);
    double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(kshort_index),2)+pow(CDF_630GeV_kshort->GetErrorYlow(kshort_index+1),2)+pow(CDF_630GeV_kshort->GetErrorYlow(kshort_index+2),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_630GeV_lambdasum_over_2ks_ratio.push_back(ratio_val);
    CDF_630GeV_lambdasum_over_2ks_err.push_back(ratio_err);
  }

  CDF_630GeV_pT.push_back(6.1);
  CDF_630GeV_pT_err_low.push_back(0.3);
  CDF_630GeV_pT_err_high.push_back(0.3);

  // anonymous scope for reusing variable names
  {
    double lambda_yield = CDF_630GeV_lambda->GetPointY(42) + CDF_630GeV_lambda->GetPointY(43);
    double lambda_err = sqrt(pow(CDF_630GeV_lambda->GetErrorYlow(42),2)+pow(CDF_630GeV_lambda->GetErrorYlow(43),2));
    double kshort_yield = CDF_630GeV_kshort->GetPointY(54) + CDF_630GeV_kshort->GetPointY(55) + CDF_630GeV_kshort->GetPointY(56);
    double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(54),2)+pow(CDF_630GeV_kshort->GetErrorYlow(55),2)+pow(CDF_630GeV_kshort->GetErrorYlow(56),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));
    CDF_630GeV_lambdasum_over_2ks_ratio.push_back(ratio_val);
    CDF_630GeV_lambdasum_over_2ks_err.push_back(ratio_err);
  }

  TGraphAsymmErrors* g_CDF_630GeV_lambdasum_over_2ks = new TGraphAsymmErrors(CDF_630GeV_pT.size(),CDF_630GeV_pT.data(),CDF_630GeV_lambdasum_over_2ks_ratio.data(),CDF_630GeV_pT_err_low.data(),CDF_630GeV_pT_err_high.data(),CDF_630GeV_lambdasum_over_2ks_err.data(),CDF_630GeV_lambdasum_over_2ks_err.data());

  return g_CDF_630GeV_lambdasum_over_2ks;
}

TGraphAsymmErrors* get_CDF_1p8TeV_lambdasum_over_2ks_fromspectra(TGraphAsymmErrors* CDF_1p8TeV_lambda, TGraphAsymmErrors* CDF_1p8TeV_kshort)
{
  std::vector<double> CDF_1p8TeV_pT;
  std::vector<double> CDF_1p8TeV_pT_err_low;
  std::vector<double> CDF_1p8TeV_pT_err_high;
  std::vector<double> CDF_1p8TeV_lambdasum_over_2ks_ratio;
  std::vector<double> CDF_1p8TeV_lambdasum_over_2ks_err;

  for(int i=0;i<53;i++)
  {
    CDF_1p8TeV_pT.push_back(CDF_1p8TeV_lambda->GetPointX(i));
    CDF_1p8TeV_pT_err_low.push_back(CDF_1p8TeV_lambda->GetErrorXlow(i));
    CDF_1p8TeV_pT_err_high.push_back(CDF_1p8TeV_lambda->GetErrorXhigh(i));

    double lambda_yield = CDF_1p8TeV_lambda->GetPointY(i);
    double lambda_err = CDF_1p8TeV_lambda->GetErrorYlow(i);
    double kshort_yield = CDF_1p8TeV_kshort->GetPointY(i+6);
    double kshort_err = CDF_1p8TeV_kshort->GetErrorYlow(i+6);

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_1p8TeV_lambdasum_over_2ks_ratio.push_back(ratio_val);
    CDF_1p8TeV_lambdasum_over_2ks_err.push_back(ratio_err);
  }

  for(int i=53;i<55;i++)
  {
    CDF_1p8TeV_pT.push_back(CDF_1p8TeV_lambda->GetPointX(i));
    CDF_1p8TeV_pT_err_low.push_back(CDF_1p8TeV_lambda->GetErrorXlow(i));
    CDF_1p8TeV_pT_err_high.push_back(CDF_1p8TeV_lambda->GetErrorXhigh(i));

    double lambda_yield = CDF_1p8TeV_lambda->GetPointY(i);
    double lambda_err = CDF_1p8TeV_lambda->GetErrorYlow(i);
    int kshort_index = 3*(i-53)+59;
    double kshort_yield = CDF_1p8TeV_kshort->GetPointY(kshort_index)+CDF_1p8TeV_kshort->GetPointY(kshort_index+1)+CDF_1p8TeV_kshort->GetPointY(kshort_index+2);
    double kshort_err = sqrt(pow(CDF_1p8TeV_kshort->GetErrorYlow(kshort_index),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(kshort_index+1),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(kshort_index+2),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_1p8TeV_lambdasum_over_2ks_ratio.push_back(ratio_val);
    CDF_1p8TeV_lambdasum_over_2ks_err.push_back(ratio_err);
  }

  TGraphAsymmErrors* g_CDF_1p8TeV_lambdasum_over_2ks = new TGraphAsymmErrors(CDF_1p8TeV_pT.size(),CDF_1p8TeV_pT.data(),CDF_1p8TeV_lambdasum_over_2ks_ratio.data(),CDF_1p8TeV_pT_err_low.data(),CDF_1p8TeV_pT_err_high.data(),CDF_1p8TeV_lambdasum_over_2ks_err.data(),CDF_1p8TeV_lambdasum_over_2ks_err.data());

  return g_CDF_1p8TeV_lambdasum_over_2ks;
}

  // Meanwhile, the binning used for the ALICE comparison plots seems to be the following:
  // 1.0-1.3 [lambda index 0-2, Kshort index 6-8]
  // 1.3-1.5 [lambda index 3-4, Kshort index 9-10]
  // 1.5-1.8 [lambda index 5-7, Kshort index 11-13]
  // 1.8-2.2 [lambda index 8-11, Kshort index 14-17]
  // 2.2-2.7 [lambda index 12-16, Kshort index 18-22]
  // 2.7-3.3 [lambda index 17-22, Kshort index 23-28]
  // 3.3-3.9 [lambda index 23-28, Kshort index 29-34]
  // 3.9-4.5 [lambda index 29-34, Kshort index 35-40]

TGraphAsymmErrors* get_CDF_630GeV_lambdasum_over_2ks_ALICElikebins(TGraphAsymmErrors* CDF_630GeV_lambda, TGraphAsymmErrors* CDF_630GeV_kshort)
{
  std::vector<double> CDF_ALICEbins_pT;
  std::vector<double> CDF_ALICEbins_pT_err_low;
  std::vector<double> CDF_ALICEbins_pT_err_high;
  std::vector<double> CDF_ALICEbins_630GeV_ratio;
  std::vector<double> CDF_ALICEbins_630GeV_err;

  std::vector<std::pair<int,int>> CDF_ALICEbins_edges =
  {
    {0,2}, {3,4}, {5,7}, {8,11}, {12,16}, {17,22}, {23,28}, {29,34}
  };

  std::vector<double> CDF_ALICEbins_xvals =
  {
    1.2, 1.4, 1.65, 2., 2.45, 3., 3.6, 4.2
  };

  for(int ipr=0; ipr<CDF_ALICEbins_edges.size();ipr++)
  {
    double bin_xval = CDF_ALICEbins_xvals[ipr];
    int low_index = CDF_ALICEbins_edges[ipr].first;
    int up_index = CDF_ALICEbins_edges[ipr].second;
    double bin_lowedge = CDF_630GeV_lambda->GetPointX(low_index) - CDF_630GeV_lambda->GetErrorXlow(low_index);
    double bin_upedge = CDF_630GeV_lambda->GetPointX(up_index) + CDF_630GeV_lambda->GetErrorXhigh(up_index);

    CDF_ALICEbins_pT.push_back(bin_xval);
    CDF_ALICEbins_pT_err_low.push_back(bin_xval - bin_lowedge);
    CDF_ALICEbins_pT_err_high.push_back(bin_upedge - bin_xval);

    double lambda_yield_sum_630GeV = 0.;
    double lambda_sumerr2_630GeV = 0.;
    double kshort_yield_sum_630GeV = 0.;
    double kshort_sumerr2_630GeV = 0.;
    for(int i=low_index; i<=up_index; i++)
    {
      lambda_yield_sum_630GeV += CDF_630GeV_lambda->GetPointY(i);
      lambda_sumerr2_630GeV += pow(CDF_630GeV_lambda->GetErrorYlow(i),2);
      kshort_yield_sum_630GeV += CDF_630GeV_kshort->GetPointY(i+6);
      kshort_sumerr2_630GeV += pow(CDF_630GeV_kshort->GetErrorYlow(i+6),2);
    }

    double lambda_yield_err_630GeV = sqrt(lambda_sumerr2_630GeV);
    double kshort_yield_err_630GeV = sqrt(kshort_sumerr2_630GeV);

    double ratio_630GeV = lambda_yield_sum_630GeV/(2.*kshort_yield_sum_630GeV);
    double err_630GeV = ratio_630GeV*sqrt(pow(lambda_yield_err_630GeV/lambda_yield_sum_630GeV,2) + pow(kshort_yield_err_630GeV/kshort_yield_sum_630GeV,2));

    CDF_ALICEbins_630GeV_ratio.push_back(ratio_630GeV);
    CDF_ALICEbins_630GeV_err.push_back(err_630GeV);

  }

  TGraphAsymmErrors* g_CDF_ALICEbins_630GeV = new TGraphAsymmErrors(CDF_ALICEbins_pT.size(),CDF_ALICEbins_pT.data(),CDF_ALICEbins_630GeV_ratio.data(),CDF_ALICEbins_pT_err_low.data(),CDF_ALICEbins_pT_err_high.data(),CDF_ALICEbins_630GeV_err.data(),CDF_ALICEbins_630GeV_err.data());

  return g_CDF_ALICEbins_630GeV;
}

TGraphAsymmErrors* get_CDF_1p8TeV_lambdasum_over_2ks_ALICElikebins(TGraphAsymmErrors* CDF_1p8TeV_lambda, TGraphAsymmErrors* CDF_1p8TeV_kshort)
{
  std::vector<double> CDF_ALICEbins_pT;
  std::vector<double> CDF_ALICEbins_pT_err_low;
  std::vector<double> CDF_ALICEbins_pT_err_high;
  std::vector<double> CDF_ALICEbins_1p8TeV_ratio;
  std::vector<double> CDF_ALICEbins_1p8TeV_err;

  std::vector<std::pair<int,int>> CDF_ALICEbins_edges =
  {
    {0,2}, {3,4}, {5,7}, {8,11}, {12,16}, {17,22}, {23,28}, {29,34}
  };

  std::vector<double> CDF_ALICEbins_xvals =
  {
    1.2, 1.4, 1.65, 2., 2.45, 3., 3.6, 4.2
  };

  for(int ipr=0; ipr<CDF_ALICEbins_edges.size();ipr++)
  {
    double bin_xval = CDF_ALICEbins_xvals[ipr];
    int low_index = CDF_ALICEbins_edges[ipr].first;
    int up_index = CDF_ALICEbins_edges[ipr].second;
    double bin_lowedge = CDF_1p8TeV_lambda->GetPointX(low_index) - CDF_1p8TeV_lambda->GetErrorXlow(low_index);
    double bin_upedge = CDF_1p8TeV_lambda->GetPointX(up_index) + CDF_1p8TeV_lambda->GetErrorXhigh(up_index);

    CDF_ALICEbins_pT.push_back(bin_xval);
    CDF_ALICEbins_pT_err_low.push_back(bin_xval - bin_lowedge);
    CDF_ALICEbins_pT_err_high.push_back(bin_upedge - bin_xval);

    double lambda_yield_sum_1p8TeV = 0.;
    double lambda_sumerr2_1p8TeV = 0.;
    double kshort_yield_sum_1p8TeV = 0.;
    double kshort_sumerr2_1p8TeV = 0.;
    for(int i=low_index; i<=up_index; i++)
    {
      lambda_yield_sum_1p8TeV += CDF_1p8TeV_lambda->GetPointY(i);
      lambda_sumerr2_1p8TeV += pow(CDF_1p8TeV_lambda->GetErrorYlow(i),2);
      kshort_yield_sum_1p8TeV += CDF_1p8TeV_kshort->GetPointY(i+6);
      kshort_sumerr2_1p8TeV += pow(CDF_1p8TeV_kshort->GetErrorYlow(i+6),2);
    }

    double lambda_yield_err_1p8TeV = sqrt(lambda_sumerr2_1p8TeV);
    double kshort_yield_err_1p8TeV = sqrt(kshort_sumerr2_1p8TeV);
    double ratio_1p8TeV = lambda_yield_sum_1p8TeV/(2.*kshort_yield_sum_1p8TeV);
    double err_1p8TeV = ratio_1p8TeV*sqrt(pow(lambda_yield_err_1p8TeV/lambda_yield_sum_1p8TeV,2) + pow(kshort_yield_err_1p8TeV/kshort_yield_sum_1p8TeV,2));

    CDF_ALICEbins_1p8TeV_ratio.push_back(ratio_1p8TeV);
    CDF_ALICEbins_1p8TeV_err.push_back(err_1p8TeV);                                                                                                 
  }

  TGraphAsymmErrors* g_CDF_ALICEbins_1p8TeV = new TGraphAsymmErrors(CDF_ALICEbins_pT.size(),CDF_ALICEbins_pT.data(),CDF_ALICEbins_1p8TeV_ratio.data(),CDF_ALICEbins_pT_err_low.data(),CDF_ALICEbins_pT_err_high.data(),CDF_ALICEbins_1p8TeV_err.data(),CDF_ALICEbins_1p8TeV_err.data());

  return g_CDF_ALICEbins_1p8TeV;
}

  // Meanwhile, CMS "doubles bin widths" (meaning "merges adjacent bins")
  // The reported x-value of the bin is just the center of the new bin, regardless of where the x-values were before

  // 630 GeV: 1.0-4.8: 200 MeV bins [lambda index 0-37, kshort index 6-43] (merge 2 lambda bins with 2 kshort bins)
  //          4.8-5.2: 400 (100+300) MeV bin  [lambda index 38-39, kshort index 44-47] (merge 2 lambda bins with 4 kshort bins)
  //          5.2-5.8: 600 MeV bin  [lambda index 40-41, kshort index 48-53] (merge 2 lambda bins with 6 kshort bins)

  // 1.8 TeV: 1.0-6.2: 200 MeV bins [lambda index 0-51, kshort index 6-57] (merge 2 lambda bins with 2 kshort bins)
  //          6.2-6.6: 400 (100+300) MeV bin  [lambda index 52-53, kshort index 58-61] (merge 2 lambda bins with 4 kshort bins)
  //          6.6-6.9: 300 MeV bin [lambda index 54, kshort index 61-64] (merge 3 kshort bins)

TGraphAsymmErrors* get_CDF_630GeV_CMSbins(TGraphAsymmErrors* CDF_630GeV_lambda, TGraphAsymmErrors* CDF_630GeV_kshort)
{
  std::vector<double> CDF_CMSbins_630GeV_pT;
  std::vector<double> CDF_CMSbins_630GeV_pT_err_low;
  std::vector<double> CDF_CMSbins_630GeV_pT_err_high;
  std::vector<double> CDF_CMSbins_630GeV_ratio;
  std::vector<double> CDF_CMSbins_630GeV_err;

  for(int i=0;i<19;i++)
  {
    CDF_CMSbins_630GeV_pT.push_back(1.1+0.2*i);
    CDF_CMSbins_630GeV_pT_err_low.push_back(0.1);
    CDF_CMSbins_630GeV_pT_err_high.push_back(0.1);

    double lambda_yield = CDF_630GeV_lambda->GetPointY(2*i)+CDF_630GeV_lambda->GetPointY(2*i+1);
    double kshort_yield = CDF_630GeV_kshort->GetPointY(2*i+6)+CDF_630GeV_kshort->GetPointY(2*i+7);
    double lambda_err = sqrt(pow(CDF_630GeV_lambda->GetErrorYlow(2*i),2)+pow(CDF_630GeV_lambda->GetErrorYlow(2*i+1),2));
    double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(2*i+6),2)+pow(CDF_630GeV_lambda->GetErrorYlow(2*i+7),2));
    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_630GeV_ratio.push_back(ratio_val);
    CDF_CMSbins_630GeV_err.push_back(ratio_err);
  }

  {
    CDF_CMSbins_630GeV_pT.push_back(5.0);
    CDF_CMSbins_630GeV_pT_err_low.push_back(0.2);
    CDF_CMSbins_630GeV_pT_err_high.push_back(0.2);

    double lambda_yield = CDF_630GeV_lambda->GetPointY(38)+CDF_630GeV_lambda->GetPointY(39);
    double kshort_yield = CDF_630GeV_kshort->GetPointY(44)+CDF_630GeV_kshort->GetPointY(45)+CDF_630GeV_kshort->GetPointY(46)+CDF_630GeV_kshort->GetPointY(47);
    //double kshort_yield = CDF_630GeV_kshort->GetPointY(46)+CDF_630GeV_kshort->GetPointY(47);

    double lambda_err = sqrt(pow(CDF_630GeV_lambda->GetErrorYlow(38),2)+pow(CDF_630GeV_lambda->GetErrorYlow(39),2));
    double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(44),2)+pow(CDF_630GeV_kshort->GetErrorYlow(45),2)+pow(CDF_630GeV_kshort->GetErrorYlow(46),2)+pow(CDF_630GeV_kshort->GetErrorYlow(47),2));
    //double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(46),2)+pow(CDF_630GeV_kshort->GetErrorYlow(47),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_630GeV_ratio.push_back(ratio_val);
    CDF_CMSbins_630GeV_err.push_back(ratio_err);
  }

  {
    CDF_CMSbins_630GeV_pT.push_back(5.5);
    CDF_CMSbins_630GeV_pT_err_low.push_back(0.3);
    CDF_CMSbins_630GeV_pT_err_high.push_back(0.3);

    double lambda_yield = CDF_630GeV_lambda->GetPointY(40)+CDF_630GeV_lambda->GetPointY(41);
    double kshort_yield = CDF_630GeV_kshort->GetPointY(48)+CDF_630GeV_kshort->GetPointY(49)+CDF_630GeV_kshort->GetPointY(50)+CDF_630GeV_kshort->GetPointY(51)+CDF_630GeV_kshort->GetPointY(52)+CDF_630GeV_kshort->GetPointY(53);
    //double kshort_yield = CDF_630GeV_kshort->GetPointY(48)+CDF_630GeV_kshort->GetPointY(53);
    //double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(48),2)+pow(CDF_630GeV_kshort->GetErrorYlow(53),2));

    double lambda_err = sqrt(pow(CDF_630GeV_lambda->GetErrorYlow(40),2)+pow(CDF_630GeV_lambda->GetErrorYlow(41),2));
    double kshort_err = sqrt(pow(CDF_630GeV_kshort->GetErrorYlow(48),2)+pow(CDF_630GeV_kshort->GetErrorYlow(49),2)+pow(CDF_630GeV_kshort->GetErrorYlow(50),2)+pow(CDF_630GeV_kshort->GetErrorYlow(51),2)+pow(CDF_630GeV_kshort->GetErrorYlow(52),2)+pow(CDF_630GeV_kshort->GetErrorYlow(53),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_630GeV_ratio.push_back(ratio_val);
    CDF_CMSbins_630GeV_err.push_back(ratio_err);
  }

  TGraphAsymmErrors* g_CDF_CMSbins_630GeV = new TGraphAsymmErrors(CDF_CMSbins_630GeV_pT.size(),CDF_CMSbins_630GeV_pT.data(),CDF_CMSbins_630GeV_ratio.data(),CDF_CMSbins_630GeV_pT_err_low.data(),CDF_CMSbins_630GeV_pT_err_high.data(),CDF_CMSbins_630GeV_err.data(),CDF_CMSbins_630GeV_err.data());

  return g_CDF_CMSbins_630GeV;
}

TGraphAsymmErrors* get_CDF_1p8TeV_CMSbins(TGraphAsymmErrors* CDF_1p8TeV_lambda, TGraphAsymmErrors* CDF_1p8TeV_kshort)
{
  std::vector<double> CDF_CMSbins_1p8TeV_pT;
  std::vector<double> CDF_CMSbins_1p8TeV_pT_err_low;
  std::vector<double> CDF_CMSbins_1p8TeV_pT_err_high;
  std::vector<double> CDF_CMSbins_1p8TeV_ratio;
  std::vector<double> CDF_CMSbins_1p8TeV_err;

  for(int i=0;i<26;i++)
  {
    CDF_CMSbins_1p8TeV_pT.push_back(1.1+0.2*i);
    CDF_CMSbins_1p8TeV_pT_err_low.push_back(0.1);
    CDF_CMSbins_1p8TeV_pT_err_high.push_back(0.1);

    double lambda_yield = CDF_1p8TeV_lambda->GetPointY(2*i)+CDF_1p8TeV_lambda->GetPointY(2*i+1);
    double kshort_yield = CDF_1p8TeV_kshort->GetPointY(2*i+6)+CDF_1p8TeV_kshort->GetPointY(2*i+7);
    double lambda_err = sqrt(pow(CDF_1p8TeV_lambda->GetErrorYlow(2*i),2)+pow(CDF_1p8TeV_lambda->GetErrorYlow(2*i+1),2));
    double kshort_err = sqrt(pow(CDF_1p8TeV_kshort->GetErrorYlow(2*i+6),2)+pow(CDF_1p8TeV_lambda->GetErrorYlow(2*i+7),2));
    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_1p8TeV_ratio.push_back(ratio_val);
    CDF_CMSbins_1p8TeV_err.push_back(ratio_err);
  }

  {
    CDF_CMSbins_1p8TeV_pT.push_back(6.4);
    CDF_CMSbins_1p8TeV_pT_err_low.push_back(0.2);                                                                                                       CDF_CMSbins_1p8TeV_pT_err_high.push_back(0.2);                                                                                                                                                                                                                                                          double lambda_yield = CDF_1p8TeV_lambda->GetPointY(52)+CDF_1p8TeV_lambda->GetPointY(53);                                                            double kshort_yield = CDF_1p8TeV_kshort->GetPointY(58)+CDF_1p8TeV_kshort->GetPointY(59)+CDF_1p8TeV_kshort->GetPointY(60)+CDF_1p8TeV_kshort->GetPointY(61);                                                                                                                                              double lambda_err = sqrt(pow(CDF_1p8TeV_lambda->GetErrorYlow(52),2)+pow(CDF_1p8TeV_lambda->GetErrorYlow(53),2));                                    double kshort_err = sqrt(pow(CDF_1p8TeV_kshort->GetErrorYlow(58),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(59),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(60),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(61),2));                                                                                              
    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_1p8TeV_ratio.push_back(ratio_val);
    CDF_CMSbins_1p8TeV_err.push_back(ratio_err);
  }

  {
    CDF_CMSbins_1p8TeV_pT.push_back(6.75);
    CDF_CMSbins_1p8TeV_pT_err_low.push_back(0.15);
    CDF_CMSbins_1p8TeV_pT_err_high.push_back(0.15);

    double lambda_yield = CDF_1p8TeV_lambda->GetPointY(54);
    double kshort_yield = CDF_1p8TeV_kshort->GetPointY(62)+CDF_1p8TeV_kshort->GetPointY(63)+CDF_1p8TeV_kshort->GetPointY(64);
    double lambda_err = CDF_1p8TeV_lambda->GetErrorYlow(54);
    double kshort_err = sqrt(pow(CDF_1p8TeV_kshort->GetErrorYlow(62),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(63),2)+pow(CDF_1p8TeV_kshort->GetErrorYlow(64),2));

    double ratio_val = lambda_yield/(2.*kshort_yield);
    double ratio_err = ratio_val*sqrt(pow(lambda_err/lambda_yield,2)+pow(kshort_err/kshort_yield,2));

    CDF_CMSbins_1p8TeV_ratio.push_back(ratio_val);
    CDF_CMSbins_1p8TeV_err.push_back(ratio_err);
  }

  TGraphAsymmErrors* g_CDF_CMSbins_1p8TeV = new TGraphAsymmErrors(CDF_CMSbins_1p8TeV_pT.size(),CDF_CMSbins_1p8TeV_pT.data(),CDF_CMSbins_1p8TeV_ratio.data(),CDF_CMSbins_1p8TeV_pT_err_low.data(),CDF_CMSbins_1p8TeV_pT_err_high.data(),CDF_CMSbins_1p8TeV_err.data(),CDF_CMSbins_1p8TeV_err.data());

  return g_CDF_CMSbins_1p8TeV;
}

// The CDF results are in a fixed eta window (|eta|<1 for both Lambda and Kshort)
// In order to compare with the fixed-rapidity-window results from modern experiments,
// the yields must be scaled by the width of the rapidity interval in the corresponding bin
// (with that width being defined by the mother mass, the eta cut, and the minimum pT of that bin)

std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> get_CDF_630GeV_yields(bool scale_by_rapidity)
{
  TFile* f_CDF_630GeV_lambda = TFile::Open("HEPData-ins681320-v1-Table_11.root");
  TFile* f_CDF_630GeV_kshort = TFile::Open("HEPData-ins681320-v1-Table_5.root");

  TGraphAsymmErrors* CDF_630GeV_lambda = (TGraphAsymmErrors*)f_CDF_630GeV_lambda->Get("Table 11/Graph1D_y1");
  TGraphAsymmErrors* CDF_630GeV_kshort = (TGraphAsymmErrors*)f_CDF_630GeV_kshort->Get("Table 5/Graph1D_y1");

  if(scale_by_rapidity)
  {
    scale_by_rapidity_interval(CDF_630GeV_lambda,3122,1.);
    scale_by_rapidity_interval(CDF_630GeV_kshort,310,1.);
  }

  return {CDF_630GeV_lambda, CDF_630GeV_kshort};
}

std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> get_CDF_1p8TeV_yields(bool scale_by_rapidity)
{
  TFile* f_CDF_1p8TeV_lambda = TFile::Open("HEPData-ins681320-v1-Table_8.root");
  TFile* f_CDF_1p8TeV_kshort = TFile::Open("HEPData-ins681320-v1-Table_2.root");

  TGraphAsymmErrors* CDF_1p8TeV_lambda = (TGraphAsymmErrors*)f_CDF_1p8TeV_lambda->Get("Table 8/Graph1D_y1");
  TGraphAsymmErrors* CDF_1p8TeV_kshort = (TGraphAsymmErrors*)f_CDF_1p8TeV_kshort->Get("Table 2/Graph1D_y1");

  if(scale_by_rapidity)
  {
    scale_by_rapidity_interval(CDF_1p8TeV_lambda,3122,1.);
    scale_by_rapidity_interval(CDF_1p8TeV_kshort,310,1.);
  }

  return {CDF_1p8TeV_lambda, CDF_1p8TeV_kshort};
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_fromspectra_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(false);
  return get_CDF_630GeV_lambdasum_over_2ks_fromspectra(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_fromspectra_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(true);
  return get_CDF_630GeV_lambdasum_over_2ks_fromspectra(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_fromspectra_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(false);
  return get_CDF_1p8TeV_lambdasum_over_2ks_fromspectra(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_fromspectra_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(true);
  return get_CDF_1p8TeV_lambdasum_over_2ks_fromspectra(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_ALICElikebins_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(false);
  return get_CDF_630GeV_lambdasum_over_2ks_ALICElikebins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_ALICElikebins_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(true);
  return get_CDF_630GeV_lambdasum_over_2ks_ALICElikebins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_ALICElikebins_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(false);
  return get_CDF_1p8TeV_lambdasum_over_2ks_ALICElikebins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_ALICElikebins_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(true);
  return get_CDF_1p8TeV_lambdasum_over_2ks_ALICElikebins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_CMSbins_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(false);
  return get_CDF_630GeV_CMSbins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_630GeV_ratio_CMSbins_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_630GeV_yields(true);
  return get_CDF_630GeV_CMSbins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_CMSbins_uncorrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(false);
  return get_CDF_1p8TeV_CMSbins(yields.first,yields.second);
}

TGraphAsymmErrors* get_CDF_1p8TeV_ratio_CMSbins_corrected()
{
  std::pair<TGraphAsymmErrors*,TGraphAsymmErrors*> yields = get_CDF_1p8TeV_yields(true);
  return get_CDF_1p8TeV_CMSbins(yields.first,yields.second);
}

