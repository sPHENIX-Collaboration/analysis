#include "../config/binning.h"
#include "plot_results.C"
#include <sPhenixStyle.C>

void plot_results_systematics(const std::string& yield_filename = "/sphenix/user/mjpeters/analysis/LightFlavorRatios/yield_and_ratios/fits_polyseed.root",
                              const std::string& geo_accept_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/geometricAcceptanceCorrection/corrections/geo_acceptance_inclusive_syserr.root",
                              const std::string& cut_eff_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/cutEfficiencyCorrection/cut_efficiency_correction_polyseed_syserr.root",
                              const std::string& tracking_eff_filename = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/tracking_efficiency_correction_withsystematics.root",
                              //const std::string& ptcut_unc_filename = "../systematic_uncertainty/daughter_ptcut_syserr.root",
                              const std::string& MC_signal_unc_filename = "../systematic_uncertainty/MC_signal_shape_syserr.root",
                              const std::string& correction_closure_unc_filename = "../systematic_uncertainty/correction_closure_syserr.root",
                              const std::string& plot_dir = "plots_data_polyseed",
                              const std::string& outfilename = "result.root",
                              const std::string& ratio_title = "(#Lambda^{0}+#bar{#Lambda}^{0})/2K_{S}^{0}")

{

  SetsPhenixStyle();

  TFile *fout = new TFile(outfilename.c_str(),"recreate");

  std::vector<HistogramInfo> variables =
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_phi_bins,
    BinInfo::final_rapidity_bins
  };

  for(HistogramInfo& hinfo : variables)
  {

    // get systematics from the component histograms
    //======================================  
    std::vector<std::string> fin;
    std::vector<std::string> hname;

    fin.push_back(geo_accept_filename);
    hname.push_back("Lambda0_over_K_S0_geo_acceptance_correction_syserr_threshold_vs"+hinfo.name);

    //fin.push_back(geo_accept_filename);
    //hname.push_back("Lambda0_over_K_S0_geo_acceptance_correction_syserr_ptcut_vs"+hinfo.name);

    fin.push_back(cut_eff_filename);
    hname.push_back("Lambda0_over_K_S0_cuteff_correction_syserr_PVSV_vs"+hinfo.name);

    //fin.push_back(cut_eff_filename);
    //hname.push_back("Lambda0_over_K_S0_cuteff_correction_syserr_ptcut_vs"+hinfo.name);

    //fin.push_back(ptcut_unc_filename);
    //hname.push_back("daughter_ptcut_syserr_vs"+hinfo.name);

    // daughter track pT cut systematic
    //fin.push_back("/sphenix/tg/tg01/hf/gregoryottino/lightFlavorPpg16/analysis/LightFlavorRatios/systematic_uncertainty/SystematicDetermination_output_ptmin.root");
    //hname.push_back("hDifference");

    // pT smearing systematic
    //fin.push_back("/sphenix/tg/tg01/hf/gregoryottino/lightFlavorPpg16/analysis/LightFlavorRatios/systematic_uncertainty/SystematicDetermination_output_ptsmear.root");
    //hname.push_back("hDifference");

    fin.push_back(tracking_eff_filename);
    hname.push_back("Lambda0_over_K_S0_tracking_efficiency_correction_syserr_vs"+hinfo.name);

    // The peak extraction systematic
    fin.push_back(yield_filename);
    hname.push_back("ratio_fit_syserr_vs"+hinfo.name);

    fin.push_back(MC_signal_unc_filename);
    hname.push_back("Lambda0_MC_signal_shape_syserr_vs"+hinfo.name);

    fin.push_back(MC_signal_unc_filename);
    hname.push_back("K_S0_MC_signal_shape_syserr_vs"+hinfo.name);

    fin.push_back(correction_closure_unc_filename);
    hname.push_back("Lambda0_correction_closure_syserr_vs"+hinfo.name);

    fin.push_back(correction_closure_unc_filename);
    hname.push_back("K_S0_correction_closure_syserr_vs"+hinfo.name);

    int nsys = fin.size();
    std::cout << " there are " << fin.size() << " systematics input files " << std::endl;  

    TH1F *hsys[nsys];
    int nbinsmax = 0;
    int nfilemax = -1;
  
    for(int i=0;i<nsys;++i)
    {
      TFile *f = new TFile(fin[i].c_str());
      if(!f)
      {
        std::cout << "Failed to open file named " << fin[i] << std::endl;
        return;
      }
      f->GetObject(hname[i].c_str(), hsys[i]);
      if(!hsys[i])
      {
        std::cout << "Failed to get histogram " << hname[i] << " from file " << fin[i] << std::endl;
        return;
      }
      std::cout << " file " << i << " named " << fin[i] << " has histogram " << hname[i] << " with " << hsys[i]->GetNbinsX()  << " bins " << std::endl;
      if(hsys[i]->GetNbinsX() > nbinsmax)
      {
        nbinsmax=hsys[i]->GetNbinsX();
        nfilemax = i;
      }
    }
    std::cout << std::endl << " nbinsmax is " << nbinsmax << " for " << fin[nfilemax] << std::endl;

    double x[nbinsmax];
    for(int j = 0; j<nbinsmax; ++j)
    {
      x[j] = hsys[nfilemax]->GetBinCenter(j+1);      
    }

    double syscum[nbinsmax];
    for(int i = 0; i < nsys; ++i)  // histograms
    {
      for(int k=0; k < hsys[i]->GetNbinsX();++k)  // bins
      {
        double xd=hsys[i]->GetBinLowEdge(k+1);
        double xu=xd+hsys[i]->GetBinWidth(k+1);
        double sys = hsys[i]->GetBinContent(k+1);
        // decide which of the fine bins this goes into
        for(int j=0; j<nbinsmax;++j)
        {
          if(x[j] > xd && x[j] < xu)
          {
            syscum[k] += sys*sys;
            std::cout << " file " << i << " file bin " << k << " fine bin " << j << " sys " << sys << " syscum " << syscum[k] << std::endl;
          }
        }
      }		
    }
/*
    // in addition we need to add a systematic for the tracking inefficiency correction to the ratio
    // we agreed on 3% flat in pT as a conservative estimate
    float track_inefficiency_percent = 0.03;
    for(int i=0;i<nbinsmax;++i)
    {
      syscum[i] += track_inefficiency_percent * track_inefficiency_percent;
      //  std::cout << " i " << i << " track_inefficiency_percent " << track_inefficiency_percent << " syscum is now " << syscum[i] << std::endl;
    }
*/  
    // get the ratios
    //===========  
    TFile* f = TFile::Open(yield_filename.c_str());
    if(!f)
    {
      std::cout << "Failed to open the file fits.root" << std::endl;
      return;
    }

    TH1F *ratio_hist;
    f->GetObject(("lambdaKsratio_vs"+hinfo.name+"_lambdafeeddowncorrected_trackingefficiencycorrected_geoacceptancecorrected_cutefficiencycorrected").c_str(),ratio_hist);
    double plotmax = ratio_hist->GetMaximum() * 1.3;

//  ratio_hist->GetXaxis()->SetMinimum(0.);

    ratio_hist->SetMinimum(0);
    ratio_hist->Draw();

    // convert ratio histogram to a TGraphMultiErrors
    // extract the arrays
    int nbins = ratio_hist->GetNbinsX();
    float gx[nbins];
    float gxelo[nbins];
    float gxehi[nbins];
    float ratio[nbins];
    float ratiostat[nbins];
    for (int ix=0;ix<nbins;++ix)
    {
      gx[ix] = ratio_hist->GetXaxis()->GetBinCenter(ix+1);
      float xlo = ratio_hist->GetXaxis()->GetBinLowEdge(ix+1);
      float xw = ratio_hist->GetXaxis()->GetBinWidth(ix+1);
      gxelo[ix] = x[ix] - xlo;
      gxehi[ix] = xlo + xw - gx[ix];

      ratio[ix] = ratio_hist->GetBinContent(ix+1);
      ratiostat[ix] = ratio_hist->GetBinError(ix+1);
    }
  
    // full systematic errors
    //=================
    double esyslo[nbinsmax];
    double esyshi[nbinsmax];
    for(int i=0;i<nbinsmax;++i)
    {
      esyslo[i] = ratio[i]*sqrt(syscum[i]);
      esyshi[i] = ratio[i]*sqrt(syscum[i]);
      std::cout << " i " << i << " x " << x[i] << " ratio " << ratio[i] << " syscum " << syscum[i] << " sqrt(syscum) " << sqrt(syscum[i]) << " esyslo " << esyslo[i] << " esyshi " << esyshi[i] << std::endl;      
    }

    // plot the ratio vs pT
    //===============
    TCanvas *c=new TCanvas("c","corrected double ratio plot", 50, 50, 800,600);
    //gPad->SetBottomMargin(0.12);
    //gPad->SetLeftMargin(0.12);
  
    TGraphMultiErrors *gr = new TGraphMultiErrors("gr",(ratio_title+";"+hinfo.axis_label+";"+ratio_title).c_str(), nbins,gx,ratio,gxelo,gxehi,ratiostat,ratiostat);
    gr->SetName(("ratio_sys_vs"+hinfo.name).c_str());
    gr->SetMinimum(0);
    gr->SetMaximum(plotmax);
    gr->SetMarkerStyle(20);
    //gr->GetXaxis()->SetRangeUser(0,5.0);

    gr->AddYError(nbins,esyslo,esyshi);
    gr->SetMarkerStyle(22);
    gr->SetMarkerSize(1.5);
    gr->SetLineColor(kBlack);
    gr->GetAttLine(0)->SetLineColor(kBlack);
    gr->GetAttLine(1)->SetLineColor(kBlue);
    gr->GetAttFill(1)->SetFillStyle(0);

    gr->Draw("APS ; Z ; 5 s=0.5");

    draw_sPHENIXlabel();

    c->SaveAs((plot_dir+"/png/ratio_allsyst_vs"+hinfo.name+".png").c_str());

    fout->cd();
    gr->Write();
  }

  fout->Close();
 
}
