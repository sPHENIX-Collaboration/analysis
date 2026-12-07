#include "../config/binning.h"

std::vector<TH1F*> get_all_bins_TH1F(TFile* f, const std::string& particle, const HistogramInfo& var)
{
  //DifferentialContainer dc(f,particle,var);
  //return dc.hists;

  std::vector<TH1F*> plot_dist;

  int nbins = var.bins.size()-1;
  for(int i=1; i<=nbins; i++)
  {
    std::string name = particle+"_mass_vs"+var.name+"_"+std::to_string(i);
    std::cout << name << std::endl;
    TH1F* dist = (TH1F*)f->Get(name.c_str());
    plot_dist.push_back(dist);
  }
  std::cout << "final size: " << plot_dist.size() << std::endl;
  return plot_dist;
}

std::vector<std::vector<TH1F*>> get_all_fits_all_variables_TH1F(TFile* f, std::string particle, std::vector<HistogramInfo> hinfos)
{
  std::vector<std::vector<TH1F*>> all_fits;
  for(HistogramInfo& hinfo : hinfos)
  {
    all_fits.push_back(get_all_bins_TH1F(f,particle,hinfo));
  }
  return all_fits;
}

void plot_ptbins()
{
  TFile* f_lambda = TFile::Open("merged_Lambda0_polyseed_NN.root");
  TFile* f_lambda_pos = TFile::Open("merged_Lambda0_polyseed_pos_NN.root");
  TFile* f_lambda_neg = TFile::Open("merged_Lambda0_polyseed_neg_NN.root");
  TFile* f_ks = TFile::Open("merged_K_S0_polyseed_NN.root");

  std::vector<HistogramInfo> variables =
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_rapidity_bins,
    BinInfo::final_phi_bins
  };

  std::string outdir = "plots";

  std::vector<std::vector<TH1F*>> Ks_fits = get_all_fits_all_variables_TH1F(f_ks,"K_S0",variables);
  std::vector<std::vector<TH1F*>> lambda_fits = get_all_fits_all_variables_TH1F(f_lambda,"Lambda0",variables);
  std::vector<std::vector<TH1F*>> lambda_pos_fits = get_all_fits_all_variables_TH1F(f_lambda_pos,"Lambda0",variables);
  std::vector<std::vector<TH1F*>> lambda_neg_fits = get_all_fits_all_variables_TH1F(f_lambda_neg,"Lambda0",variables);

  for(int i=0; i<variables.size(); i++)
  {
    // generate square figures
    int nbins = variables[i].bins.size()-1;
    std::cout << "nbins " << nbins << std::endl;
    int npix_x = 1500;
    int npix_y = 750;
    TCanvas* c_lin_ks = new TCanvas("c_lin_ks","c",npix_x,npix_y);
    TCanvas* c_log_ks = new TCanvas("c_log_ks","c",npix_x,npix_y);
    int n_columns = nbins/3;
    if(nbins % 3 == 1 || nbins % 3 == 2) n_columns++;
    c_lin_ks->Divide(n_columns,3);
    c_log_ks->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_ks->cd(bin);
      Ks_fits[i][bin-1]->Draw();
      c_log_ks->cd(bin);
      gPad->SetLogy();
      Ks_fits[i][bin-1]->Draw();
    }
    std::string Ks_filename_pdf = outdir+"/pdf/Ks_fits_vs"+variables[i].name+".pdf";
    std::string Ks_filename = outdir+"/png/Ks_fits_vs"+variables[i].name+".png";
    std::string Ks_filename_log_pdf = outdir+"/pdf/Ks_fits_logscale_vs"+variables[i].name+".pdf";
    std::string Ks_filename_log = outdir+"/png/Ks_fits_logscale_vs"+variables[i].name+".png";
    c_lin_ks->SaveAs(Ks_filename.c_str());
    c_lin_ks->SaveAs(Ks_filename_pdf.c_str());
    c_log_ks->SaveAs(Ks_filename_log.c_str());
    c_log_ks->SaveAs(Ks_filename_log_pdf.c_str());

    c_lin_ks->Close();
    c_log_ks->Close();

    TCanvas* c_lin_lambda = new TCanvas("c_lin_lambda","c1",npix_x,npix_y);
    TCanvas* c_log_lambda = new TCanvas("c_log_lambda","c1",npix_x,npix_y);
    c_lin_lambda->Divide(n_columns,3);
    c_log_lambda->Divide(n_columns,3);

    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda->cd(bin);
      lambda_fits[i][bin-1]->Draw();
      c_log_lambda->cd(bin);
      gPad->SetLogy();
      lambda_fits[i][bin-1]->Draw();
    }
    std::string lambda_filename_pdf = outdir+"/pdf/lambda_fits_vs"+variables[i].name+".pdf";
    std::string lambda_filename = outdir+"/png/lambda_fits_vs"+variables[i].name+".png";
    std::string lambda_filename_log_pdf = outdir+"/pdf/lambda_fits_logscale_vs"+variables[i].name+".pdf";
    std::string lambda_filename_log = outdir+"/png/lambda_fits_logscale_vs"+variables[i].name+".png";
    c_lin_lambda->SaveAs(lambda_filename.c_str());
    c_lin_lambda->SaveAs(lambda_filename_pdf.c_str());
    c_log_lambda->SaveAs(lambda_filename_log.c_str());
    c_log_lambda->SaveAs(lambda_filename_log_pdf.c_str());

    c_lin_lambda->Close();
    c_log_lambda->Close();

    TCanvas* c_lin_lambda_pos = new TCanvas("c_lin_lambda_pos","c1",npix_x,npix_y);
    TCanvas* c_log_lambda_pos = new TCanvas("c_log_lambda_pos","c1",npix_x,npix_y);
    c_lin_lambda_pos->Divide(n_columns,3);
    c_log_lambda_pos->Divide(n_columns,3);

    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_pos->cd(bin);
      lambda_pos_fits[i][bin-1]->Draw();
      c_log_lambda_pos->cd(bin);
      gPad->SetLogy();
      lambda_pos_fits[i][bin-1]->Draw();
    }
    std::string lambda_filename_pdf_pos = outdir+"/pdf/lambda_pos_fits_vs"+variables[i].name+".pdf";
    std::string lambda_filename_pos = outdir+"/png/lambda_pos_fits_vs"+variables[i].name+".png";
    std::string lambda_filename_log_pdf_pos = outdir+"/pdf/lambda_pos_fits_logscale_vs"+variables[i].name+".pdf";
    std::string lambda_filename_log_pos = outdir+"/png/lambda_pos_fits_logscale_vs"+variables[i].name+".png";
    c_lin_lambda_pos->SaveAs(lambda_filename_pos.c_str());
    c_lin_lambda_pos->SaveAs(lambda_filename_pdf_pos.c_str());
    c_log_lambda_pos->SaveAs(lambda_filename_log_pos.c_str());
    c_log_lambda_pos->SaveAs(lambda_filename_log_pdf_pos.c_str());

    c_lin_lambda_pos->Close();
    c_log_lambda_pos->Close();

    TCanvas* c_lin_lambda_neg = new TCanvas("c_lin_lambda_neg","c1",npix_x,npix_y);
    TCanvas* c_log_lambda_neg = new TCanvas("c_log_lambda_neg","c1",npix_x,npix_y);
    c_lin_lambda_neg->Divide(n_columns,3);
    c_log_lambda_neg->Divide(n_columns,3);

    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_neg->cd(bin);
      lambda_neg_fits[i][bin-1]->Draw();
      c_log_lambda_neg->cd(bin);
      gPad->SetLogy();
      lambda_neg_fits[i][bin-1]->Draw();
    }
    std::string lambda_filename_pdf_neg = outdir+"/pdf/lambda_neg_fits_vs"+variables[i].name+".pdf";
    std::string lambda_filename_neg = outdir+"/png/lambda_neg_fits_vs"+variables[i].name+".png";
    std::string lambda_filename_log_pdf_neg = outdir+"/pdf/lambda_neg_fits_logscale_vs"+variables[i].name+".pdf";
    std::string lambda_filename_log_neg = outdir+"/png/lambda_neg_fits_logscale_vs"+variables[i].name+".png";
    c_lin_lambda_neg->SaveAs(lambda_filename_neg.c_str());
    c_lin_lambda_neg->SaveAs(lambda_filename_pdf_neg.c_str());
    c_log_lambda_neg->SaveAs(lambda_filename_log_neg.c_str());
    c_log_lambda_neg->SaveAs(lambda_filename_log_pdf_neg.c_str());

    c_lin_lambda_neg->Close();
    c_log_lambda_neg->Close();
  }
}
