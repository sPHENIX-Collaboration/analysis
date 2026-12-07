#include "../config/binning.h"

std::vector<TH1F*> get_all_bins_TH1F(TFile* f, const std::string& prefix, const std::string& particle, const HistogramInfo& var)
{
  //DifferentialContainer dc(f,particle,var);
  //return dc.hists;

  std::vector<TH1F*> plot_dist;

  int nbins = var.bins.size()-1;
  for(int i=1; i<=nbins; i++)
  {
    std::string name = particle+"_mass_vs"+var.name+"_"+std::to_string(i);
    if(prefix!="") name = prefix+"_"+name;
    std::cout << name << std::endl;
    TH1F* dist = (TH1F*)f->Get(name.c_str());
    plot_dist.push_back(dist);
  }
  std::cout << "final size: " << plot_dist.size() << std::endl;
  return plot_dist;
}

std::vector<std::vector<TH1F*>> get_all_fits_all_variables_TH1F(TFile* f, std::string prefix, std::string particle, std::vector<HistogramInfo> hinfos)
{
  std::vector<std::vector<TH1F*>> all_fits;
  for(HistogramInfo& hinfo : hinfos)
  {
    all_fits.push_back(get_all_bins_TH1F(f,prefix,particle,hinfo));
  }
  return all_fits;
}

void plot_MC_bins()
{
  TFile* f_lambda = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_polyseed.root");
  TFile* f_lambda_pos = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_polyseed_pos.root");
  TFile* f_lambda_neg = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_polyseed_neg.root");
  TFile* f_ks = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_MC_polyseed.root");

  TFile* f_lambda_likesign = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC_polyseed.root");
  TFile* f_lambda_likesign_pos = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC_polyseed_pos.root");
  TFile* f_lambda_likesign_neg = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC_polyseed_neg.root");
  TFile* f_ks_likesign = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_likesign_MC_polyseed.root");

//  TFile* f_lambda = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC.root");
//  TFile* f_lambda_pos = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_pos.root");
//  TFile* f_lambda_neg = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_MC_neg.root");
//  TFile* f_ks = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_MC.root");

//  TFile* f_lambda_likesign = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC.root");
//  TFile* f_lambda_likesign_pos = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC_pos.root");
//  TFile* f_lambda_likesign_neg = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_lambda_likesign_MC_neg.root");
//  TFile* f_ks_likesign = TFile::Open("/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/merged_Kshort_likesign_MC.root");

  std::vector<HistogramInfo> variables =
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_rapidity_bins,
    BinInfo::final_phi_bins
  };

  std::string outdir = "plots";

  std::vector<std::vector<TH1F*>> Ks_fits = get_all_fits_all_variables_TH1F(f_ks,"","K_S0",variables);
  std::vector<std::vector<TH1F*>> lambda_fits = get_all_fits_all_variables_TH1F(f_lambda,"","Lambda0",variables);
  std::vector<std::vector<TH1F*>> lambda_pos_fits = get_all_fits_all_variables_TH1F(f_lambda_pos,"","Lambda0",variables);
  std::vector<std::vector<TH1F*>> lambda_neg_fits = get_all_fits_all_variables_TH1F(f_lambda_neg,"","Lambda0",variables);

  std::vector<std::vector<TH1F*>> truthsignal_Ks_fits = get_all_fits_all_variables_TH1F(f_ks,"truthsignal","K_S0",variables);
  std::vector<std::vector<TH1F*>> truthsignal_lambda_fits = get_all_fits_all_variables_TH1F(f_lambda,"truthsignal","Lambda0",variables);
  std::vector<std::vector<TH1F*>> truthsignal_lambda_pos_fits = get_all_fits_all_variables_TH1F(f_lambda_pos,"truthsignal","Lambda0",variables);
  std::vector<std::vector<TH1F*>> truthsignal_lambda_neg_fits = get_all_fits_all_variables_TH1F(f_lambda_neg,"truthsignal","Lambda0",variables);

  std::vector<std::vector<TH1F*>> truthbkg_Ks_fits = get_all_fits_all_variables_TH1F(f_ks,"truthbkg","K_S0",variables);
  std::vector<std::vector<TH1F*>> truthbkg_lambda_fits = get_all_fits_all_variables_TH1F(f_lambda,"truthbkg","Lambda0",variables);
  std::vector<std::vector<TH1F*>> truthbkg_lambda_pos_fits = get_all_fits_all_variables_TH1F(f_lambda_pos,"truthbkg","Lambda0",variables);
  std::vector<std::vector<TH1F*>> truthbkg_lambda_neg_fits = get_all_fits_all_variables_TH1F(f_lambda_neg,"truthbkg","Lambda0",variables);

  std::vector<std::vector<TH1F*>> pipi_likesign_fits = get_all_fits_all_variables_TH1F(f_ks_likesign,"","K_S0",variables);
  std::vector<std::vector<TH1F*>> ppi_likesign_fits = get_all_fits_all_variables_TH1F(f_lambda_likesign,"","Lambda0",variables);
  std::vector<std::vector<TH1F*>> ppi_pos_fits = get_all_fits_all_variables_TH1F(f_lambda_likesign_pos,"","Lambda0",variables);
  std::vector<std::vector<TH1F*>> ppi_neg_fits = get_all_fits_all_variables_TH1F(f_lambda_likesign_neg,"","Lambda0",variables);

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

    TCanvas* c_lin_ks_truth = new TCanvas("c_lin_ks_truth","c",npix_x,npix_y);
    TCanvas* c_log_ks_truth = new TCanvas("c_log_ks_truth","c",npix_x,npix_y);
    c_lin_ks_truth->Divide(n_columns,3);
    c_log_ks_truth->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_ks_truth->cd(bin);
      TH1F* combined_truth = (TH1F*)truthsignal_Ks_fits[i][bin-1]->Clone(("Ks_combined_truth_"+std::to_string(i)+"_"+std::to_string(bin)).c_str());
      combined_truth->Add(truthsignal_Ks_fits[i][bin-1],truthbkg_Ks_fits[i][bin-1]);
      combined_truth->SetLineColor(kBlack);
      combined_truth->SetFillColor(kAzure+1);
      combined_truth->Draw();
      truthbkg_Ks_fits[i][bin-1]->SetLineColor(kBlack);
      truthbkg_Ks_fits[i][bin-1]->SetFillColor(kGray);
      truthbkg_Ks_fits[i][bin-1]->Draw("SAME");
      c_log_ks_truth->cd(bin);
      gPad->SetLogy();
      combined_truth->Draw();
      truthbkg_Ks_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_ks_truth->SaveAs((outdir+"/png/Ks_fits_truth_vs"+variables[i].name+".png").c_str());
    c_lin_ks_truth->SaveAs((outdir+"/pdf/Ks_fits_truth_vs"+variables[i].name+".pdf").c_str());
    c_log_ks_truth->SaveAs((outdir+"/png/Ks_fits_truth_logscale_vs"+variables[i].name+".png").c_str());
    c_log_ks_truth->SaveAs((outdir+"/pdf/Ks_fits_truth_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_ks_truth->Close();
    c_log_ks_truth->Close();

    TCanvas* c_lin_ks_likesign = new TCanvas("c_lin_ks_likesign","c",npix_x,npix_y);
    TCanvas* c_log_ks_likesign = new TCanvas("c_log_ks_likesign","c",npix_x,npix_y);
    c_lin_ks_likesign->Divide(n_columns,3);
    c_log_ks_likesign->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_ks_likesign->cd(bin);
      Ks_fits[i][bin-1]->SetLineColor(kAzure+2);
      Ks_fits[i][bin-1]->Draw();
      pipi_likesign_fits[i][bin-1]->SetLineColor(kBlack);
      pipi_likesign_fits[i][bin-1]->Draw("SAME");
      c_log_ks_likesign->cd(bin);
      gPad->SetLogy();
      Ks_fits[i][bin-1]->Draw();
      pipi_likesign_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_ks_likesign->SaveAs((outdir+"/png/Ks_fits_likesign_vs"+variables[i].name+".png").c_str());
    c_lin_ks_likesign->SaveAs((outdir+"/pdf/Ks_fits_likesign_vs"+variables[i].name+".pdf").c_str());
    c_log_ks_likesign->SaveAs((outdir+"/png/Ks_fits_likesign_logscale_vs"+variables[i].name+".png").c_str());
    c_log_ks_likesign->SaveAs((outdir+"/pdf/Ks_fits_likesign_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_ks_likesign->Close();
    c_log_ks_likesign->Close();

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

    TCanvas* c_lin_lambda_truth = new TCanvas("c_lin_lambda_truth","c",npix_x,npix_y);
    TCanvas* c_log_lambda_truth = new TCanvas("c_log_lambda_truth","c",npix_x,npix_y);
    c_lin_lambda_truth->Divide(n_columns,3);
    c_log_lambda_truth->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_truth->cd(bin);
      TH1F* combined_truth = (TH1F*)truthsignal_lambda_fits[i][bin-1]->Clone(("Lambda_combined_truth_"+std::to_string(i)+"_"+std::to_string(bin)).c_str());
      combined_truth->Add(truthsignal_lambda_fits[i][bin-1],truthbkg_lambda_fits[i][bin-1]);
      combined_truth->SetLineColor(kBlack);
      combined_truth->SetFillColor(kAzure+1);
      combined_truth->Draw();
      truthbkg_lambda_fits[i][bin-1]->SetLineColor(kBlack);
      truthbkg_lambda_fits[i][bin-1]->SetFillColor(kGray);
      truthbkg_lambda_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_truth->cd(bin);
      gPad->SetLogy();
      combined_truth->Draw();
      truthbkg_lambda_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_truth->SaveAs((outdir+"/png/lambda_fits_truth_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_truth->SaveAs((outdir+"/pdf/lambda_fits_truth_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_truth->SaveAs((outdir+"/png/lambda_fits_truth_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_truth->SaveAs((outdir+"/pdf/lambda_fits_truth_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_truth->Close();
    c_log_lambda_truth->Close();

    TCanvas* c_lin_lambda_likesign = new TCanvas("c_lin_lambda_likesign","c",npix_x,npix_y);
    TCanvas* c_log_lambda_likesign = new TCanvas("c_log_lambda_likesign","c",npix_x,npix_y);
    c_lin_lambda_likesign->Divide(n_columns,3);
    c_log_lambda_likesign->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_likesign->cd(bin);
      lambda_fits[i][bin-1]->SetLineColor(kAzure+2);
      lambda_fits[i][bin-1]->Draw();
      ppi_likesign_fits[i][bin-1]->SetLineColor(kBlack);
      ppi_likesign_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_likesign->cd(bin);
      gPad->SetLogy();
      lambda_fits[i][bin-1]->Draw();
      ppi_likesign_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_likesign->SaveAs((outdir+"/png/lambda_fits_likesign_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_likesign->SaveAs((outdir+"/pdf/lambda_fits_likesign_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_likesign->SaveAs((outdir+"/png/lambda_fits_likesign_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_likesign->SaveAs((outdir+"/pdf/lambda_fits_likesign_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_likesign->Close();
    c_log_lambda_likesign->Close();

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

    TCanvas* c_lin_lambda_pos_truth = new TCanvas("c_lin_lambda_pos_truth","c",npix_x,npix_y);
    TCanvas* c_log_lambda_pos_truth = new TCanvas("c_log_lambda_pos_truth","c",npix_x,npix_y);
    c_lin_lambda_pos_truth->Divide(n_columns,3);
    c_log_lambda_pos_truth->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_pos_truth->cd(bin);
      TH1F* combined_truth = (TH1F*)truthsignal_lambda_pos_fits[i][bin-1]->Clone(("Lambda_pos_combined_truth_"+std::to_string(i)+"_"+std::to_string(bin)).c_str());
      combined_truth->Add(truthsignal_lambda_pos_fits[i][bin-1],truthbkg_lambda_pos_fits[i][bin-1]);
      combined_truth->SetLineColor(kBlack);
      combined_truth->SetFillColor(kAzure+1);
      combined_truth->Draw();
      truthbkg_lambda_pos_fits[i][bin-1]->SetLineColor(kBlack);
      truthbkg_lambda_pos_fits[i][bin-1]->SetFillColor(kGray);
      truthbkg_lambda_pos_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_pos_truth->cd(bin);
      gPad->SetLogy();
      combined_truth->Draw();
      truthbkg_lambda_pos_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_pos_truth->SaveAs((outdir+"/png/lambda_pos_fits_truth_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_pos_truth->SaveAs((outdir+"/pdf/lambda_pos_fits_truth_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_pos_truth->SaveAs((outdir+"/png/lambda_pos_fits_truth_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_pos_truth->SaveAs((outdir+"/pdf/lambda_pos_fits_truth_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_pos_truth->Close();
    c_log_lambda_pos_truth->Close();

    TCanvas* c_lin_lambda_likesign_pos = new TCanvas("c_lin_lambda_likesign_pos","c",npix_x,npix_y);
    TCanvas* c_log_lambda_likesign_pos = new TCanvas("c_log_lambda_likesign_pos","c",npix_x,npix_y);
    c_lin_lambda_likesign_pos->Divide(n_columns,3);
    c_log_lambda_likesign_pos->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_likesign_pos->cd(bin);
      lambda_pos_fits[i][bin-1]->SetLineColor(kAzure+2);
      lambda_pos_fits[i][bin-1]->Draw();
      ppi_neg_fits[i][bin-1]->SetLineColor(kBlack);
      ppi_neg_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_likesign_pos->cd(bin);
      gPad->SetLogy();
      lambda_pos_fits[i][bin-1]->Draw();
      ppi_neg_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_likesign_pos->SaveAs((outdir+"/png/lambda_fits_likesign_pos_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_likesign_pos->SaveAs((outdir+"/pdf/lambda_fits_likesign_pos_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_likesign_pos->SaveAs((outdir+"/png/lambda_fits_likesign_pos_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_likesign_pos->SaveAs((outdir+"/pdf/lambda_fits_likesign_pos_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_likesign_pos->Close();
    c_log_lambda_likesign_pos->Close();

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

    TCanvas* c_lin_lambda_neg_truth = new TCanvas("c_lin_lambda_neg_truth","c",npix_x,npix_y);
    TCanvas* c_log_lambda_neg_truth = new TCanvas("c_log_lambda_neg_truth","c",npix_x,npix_y);
    c_lin_lambda_neg_truth->Divide(n_columns,3);
    c_log_lambda_neg_truth->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_neg_truth->cd(bin);
      TH1F* combined_truth = (TH1F*)truthsignal_lambda_neg_fits[i][bin-1]->Clone(("Lambda_neg_combined_truth_"+std::to_string(i)+"_"+std::to_string(bin)).c_str());
      combined_truth->Add(truthsignal_lambda_neg_fits[i][bin-1],truthbkg_lambda_neg_fits[i][bin-1]);
      combined_truth->SetLineColor(kBlack);
      combined_truth->SetFillColor(kAzure+1);
      combined_truth->Draw();
      truthbkg_lambda_neg_fits[i][bin-1]->SetLineColor(kBlack);
      truthbkg_lambda_neg_fits[i][bin-1]->SetFillColor(kGray);
      truthbkg_lambda_neg_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_neg_truth->cd(bin);
      gPad->SetLogy();
      combined_truth->Draw();
      truthbkg_lambda_neg_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_neg_truth->SaveAs((outdir+"/png/lambda_neg_fits_truth_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_neg_truth->SaveAs((outdir+"/pdf/lambda_neg_fits_truth_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_neg_truth->SaveAs((outdir+"/png/lambda_neg_fits_truth_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_neg_truth->SaveAs((outdir+"/pdf/lambda_neg_fits_truth_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_neg_truth->Close();
    c_log_lambda_neg_truth->Close();

    TCanvas* c_lin_lambda_likesign_neg = new TCanvas("c_lin_lambda_likesign_neg","c",npix_x,npix_y);
    TCanvas* c_log_lambda_likesign_neg = new TCanvas("c_log_lambda_likesign_neg","c",npix_x,npix_y);
    c_lin_lambda_likesign_neg->Divide(n_columns,3);
    c_log_lambda_likesign_neg->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_likesign_neg->cd(bin);
      lambda_neg_fits[i][bin-1]->SetLineColor(kAzure+2);
      lambda_neg_fits[i][bin-1]->Draw();
      ppi_pos_fits[i][bin-1]->SetLineColor(kBlack);
      ppi_pos_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_likesign_neg->cd(bin);
      gPad->SetLogy();
      lambda_neg_fits[i][bin-1]->Draw();
      ppi_pos_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_likesign_neg->SaveAs((outdir+"/png/lambda_fits_likesign_neg_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_likesign_neg->SaveAs((outdir+"/pdf/lambda_fits_likesign_neg_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_likesign_neg->SaveAs((outdir+"/png/lambda_fits_likesign_neg_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_likesign_neg->SaveAs((outdir+"/pdf/lambda_fits_likesign_neg_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_likesign_neg->Close();
    c_log_lambda_likesign_neg->Close();

    TCanvas* c_lin_lambda_likesign_only = new TCanvas("c_lin_lambda_likesign_only","c",npix_x,npix_y);
    TCanvas* c_log_lambda_likesign_only = new TCanvas("c_log_lambda_likesign_only","c",npix_x,npix_y);
    c_lin_lambda_likesign_only->Divide(n_columns,3);
    c_log_lambda_likesign_only->Divide(n_columns,3);
    for(int bin=1; bin<=nbins; bin++)
    {
      c_lin_lambda_likesign_only->cd(bin);
      ppi_pos_fits[i][bin-1]->SetLineColor(kBlack);
      ppi_pos_fits[i][bin-1]->Draw();
      ppi_neg_fits[i][bin-1]->SetLineColor(kRed);
      ppi_neg_fits[i][bin-1]->Draw("SAME");
      c_log_lambda_likesign_only->cd(bin);
      gPad->SetLogy();
      ppi_pos_fits[i][bin-1]->Draw();
      ppi_neg_fits[i][bin-1]->Draw("SAME");
    }
    c_lin_lambda_likesign_only->SaveAs((outdir+"/png/lambda_fits_likesign_only_vs"+variables[i].name+".png").c_str());
    c_lin_lambda_likesign_only->SaveAs((outdir+"/pdf/lambda_fits_likesign_only_vs"+variables[i].name+".pdf").c_str());
    c_log_lambda_likesign_only->SaveAs((outdir+"/png/lambda_fits_likesign_only_logscale_vs"+variables[i].name+".png").c_str());
    c_log_lambda_likesign_only->SaveAs((outdir+"/pdf/lambda_fits_likesign_only_logscale_vs"+variables[i].name+".pdf").c_str());

    c_lin_lambda_likesign_only->Close();
    c_log_lambda_likesign_only->Close();
  }
}
