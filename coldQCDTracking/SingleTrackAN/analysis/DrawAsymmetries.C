#include <TTree.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>



void DrawAsymmetries(int Verbosity = 0)
{
    gStyle->SetOptStat(0);

    TFile *infile = TFile::Open("raw_trackTSSA.root");

    // Raw Asymmetries

    /// Square Root
    //// pT
    ///// Blue beam
    TH1D *h1pt_blue_rawANfit = (TH1D*)infile->Get("h1pt_blue_rawANfit");
    TH1D *h1pt_blue_pos_rawANfit = (TH1D*)infile->Get("h1pt_blue_pos_rawANfit");
    TH1D *h1pt_blue_neg_rawANfit = (TH1D*)infile->Get("h1pt_blue_neg_rawANfit");

    ///// Yellow beam
    TH1D *h1pt_yellow_rawANfit = (TH1D*)infile->Get("h1pt_yellow_rawANfit");
    TH1D *h1pt_yellow_pos_rawANfit = (TH1D*)infile->Get("h1pt_yellow_pos_rawANfit");
    TH1D *h1pt_yellow_neg_rawANfit = (TH1D*)infile->Get("h1pt_yellow_neg_rawANfit");

    ///// Weighted average
    TH1D *h1pt_rawANfit = (TH1D*)infile->Get("h1pt_rawANfit");
    TH1D *h1pt_pos_rawANfit = (TH1D*)infile->Get("h1pt_pos_rawANfit");
    TH1D *h1pt_neg_rawANfit = (TH1D*)infile->Get("h1pt_neg_rawANfit");

    //// xF
    ///// Blue beam
    TH1D *h1xf_blue_rawANfit = (TH1D*)infile->Get("h1xf_blue_rawANfit");
    TH1D *h1xf_blue_pos_rawANfit = (TH1D*)infile->Get("h1xf_blue_pos_rawANfit");
    TH1D *h1xf_blue_neg_rawANfit = (TH1D*)infile->Get("h1xf_blue_neg_rawANfit");

    ///// Yellow beam
    TH1D *h1xf_yellow_rawANfit = (TH1D*)infile->Get("h1xf_yellow_rawANfit");
    TH1D *h1xf_yellow_pos_rawANfit = (TH1D*)infile->Get("h1xf_yellow_pos_rawANfit");
    TH1D *h1xf_yellow_neg_rawANfit = (TH1D*)infile->Get("h1xf_yellow_neg_rawANfit");

    ///// Weighted average
    TH1D *h1xf_rawANfit = (TH1D*)infile->Get("h1xf_rawANfit");
    TH1D *h1xf_pos_rawANfit = (TH1D*)infile->Get("h1xf_pos_rawANfit");
    TH1D *h1xf_neg_rawANfit = (TH1D*)infile->Get("h1xf_neg_rawANfit");

    // Compare blue, yellow, and weighted average (+/-, sqrt) AN(pT)
    TCanvas *cAN_pt = new TCanvas("cAN_pt");
    cAN_pt->cd();

    h1pt_blue_rawANfit->SetMarkerStyle(8);
    h1pt_blue_rawANfit->SetMarkerColor(kBlue);
    h1pt_blue_rawANfit->SetLineColor(kBlue);

    h1pt_yellow_rawANfit->SetMarkerStyle(8);
    h1pt_yellow_rawANfit->SetMarkerColor(kYellow+2);
    h1pt_yellow_rawANfit->SetLineColor(kYellow+2);

    h1pt_rawANfit->SetMarkerStyle(8);
    h1pt_rawANfit->SetMarkerColor(kBlack);
    h1pt_rawANfit->SetLineColor(kBlack);

    h1pt_blue_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_rawANfit->Draw();
    h1pt_yellow_rawANfit->Draw("same");
    h1pt_rawANfit->Draw("same");
    cAN_pt->SaveAs("rawAN_pt.png");

    // Compare blue, yellow, and weighted average (+, sqrt) AN(pT)
    TCanvas *cAN_pos_pt = new TCanvas("cAN_pos_pt");
    cAN_pos_pt->cd();

    h1pt_blue_pos_rawANfit->SetMarkerStyle(8);
    h1pt_blue_pos_rawANfit->SetMarkerColor(kBlue);
    h1pt_blue_pos_rawANfit->SetLineColor(kBlue);

    h1pt_yellow_pos_rawANfit->SetMarkerStyle(8);
    h1pt_yellow_pos_rawANfit->SetMarkerColor(kYellow+2);
    h1pt_yellow_pos_rawANfit->SetLineColor(kYellow+2);

    h1pt_pos_rawANfit->SetMarkerStyle(8);
    h1pt_pos_rawANfit->SetMarkerColor(kBlack);
    h1pt_pos_rawANfit->SetLineColor(kBlack);

    h1pt_blue_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_pos_rawANfit->Draw();
    h1pt_yellow_pos_rawANfit->Draw("same");
    h1pt_pos_rawANfit->Draw("same");
    cAN_pos_pt->SaveAs("rawAN_pos_pt.png");

    // Compare blue, yellow, and weighted average (-, sqrt) AN(pT)
    TCanvas *cAN_neg_pt = new TCanvas("cAN_neg_pt");
    cAN_neg_pt->cd();

    h1pt_blue_neg_rawANfit->SetMarkerStyle(8);
    h1pt_blue_neg_rawANfit->SetMarkerColor(kBlue);
    h1pt_blue_neg_rawANfit->SetLineColor(kBlue);

    h1pt_yellow_neg_rawANfit->SetMarkerStyle(8);
    h1pt_yellow_neg_rawANfit->SetMarkerColor(kYellow+2);
    h1pt_yellow_neg_rawANfit->SetLineColor(kYellow+2);

    h1pt_neg_rawANfit->SetMarkerStyle(8);
    h1pt_neg_rawANfit->SetMarkerColor(kBlack);
    h1pt_neg_rawANfit->SetLineColor(kBlack);

    h1pt_blue_neg_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_neg_rawANfit->Draw();
    h1pt_yellow_neg_rawANfit->Draw("same");
    h1pt_neg_rawANfit->Draw("same");
    cAN_neg_pt->SaveAs("rawAN_neg_pt.png");

    // Compare blue, yellow, and weighted average (+/-, sqrt) AN(xF)
    TCanvas *cAN_xf = new TCanvas("cAN_xf");
    cAN_xf->cd();

    h1xf_blue_rawANfit->SetMarkerStyle(8);
    h1xf_blue_rawANfit->SetMarkerColor(kBlue);
    h1xf_blue_rawANfit->SetLineColor(kBlue);

    h1xf_yellow_rawANfit->SetMarkerStyle(8);
    h1xf_yellow_rawANfit->SetMarkerColor(kYellow+2);
    h1xf_yellow_rawANfit->SetLineColor(kYellow+2);

    h1xf_rawANfit->SetMarkerStyle(8);
    h1xf_rawANfit->SetMarkerColor(kBlack);
    h1xf_rawANfit->SetLineColor(kBlack);

    h1xf_blue_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_rawANfit->Draw();
    h1xf_yellow_rawANfit->Draw("same");
    h1xf_rawANfit->Draw("same");
    cAN_xf->SaveAs("rawAN_xf.png");

    // Compare blue, yellow, and weighted average (+, sqrt) AN(xF)
    TCanvas *cAN_pos_xf = new TCanvas("cAN_pos_xf");
    cAN_pos_xf->cd();

    h1xf_blue_pos_rawANfit->SetMarkerStyle(8);
    h1xf_blue_pos_rawANfit->SetMarkerColor(kBlue);
    h1xf_blue_pos_rawANfit->SetLineColor(kBlue);

    h1xf_yellow_pos_rawANfit->SetMarkerStyle(8);
    h1xf_yellow_pos_rawANfit->SetMarkerColor(kYellow+2);
    h1xf_yellow_pos_rawANfit->SetLineColor(kYellow+2);

    h1xf_pos_rawANfit->SetMarkerStyle(8);
    h1xf_pos_rawANfit->SetMarkerColor(kBlack);
    h1xf_pos_rawANfit->SetLineColor(kBlack);

    h1xf_blue_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_pos_rawANfit->Draw();
    h1xf_yellow_pos_rawANfit->Draw("same");
    h1xf_pos_rawANfit->Draw("same");
    cAN_pos_xf->SaveAs("rawAN_pos_xf.png");

    // Compare blue, yellow, and weighted average (-, sqrt) AN(xF)
    TCanvas *cAN_neg_xf = new TCanvas("cAN_neg_xf");
    cAN_neg_xf->cd();

    h1xf_blue_neg_rawANfit->SetMarkerStyle(8);
    h1xf_blue_neg_rawANfit->SetMarkerColor(kBlue);
    h1xf_blue_neg_rawANfit->SetLineColor(kBlue);

    h1xf_yellow_neg_rawANfit->SetMarkerStyle(8);
    h1xf_yellow_neg_rawANfit->SetMarkerColor(kYellow+2);
    h1xf_yellow_neg_rawANfit->SetLineColor(kYellow+2);

    h1xf_neg_rawANfit->SetMarkerStyle(8);
    h1xf_neg_rawANfit->SetMarkerColor(kBlack);
    h1xf_neg_rawANfit->SetLineColor(kBlack);

    h1xf_blue_neg_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_neg_rawANfit->Draw();
    h1xf_yellow_neg_rawANfit->Draw("same");
    h1xf_neg_rawANfit->Draw("same");
    cAN_neg_xf->SaveAs("rawAN_neg_xf.png");

    /// Relative Luminosity
    //// pT
    ///// Blue beam
    TH1D *h1pt_blue_rawANfit_RL = (TH1D*)infile->Get("h1pt_blue_rawANfit_RL");
    TH1D *h1pt_blue_pos_rawANfit_RL = (TH1D*)infile->Get("h1pt_blue_pos_rawANfit_RL");
    TH1D *h1pt_blue_neg_rawANfit_RL = (TH1D*)infile->Get("h1pt_blue_neg_rawANfit_RL");

    ///// Yellow beam
    TH1D *h1pt_yellow_rawANfit_RL = (TH1D*)infile->Get("h1pt_yellow_rawANfit_RL");
    TH1D *h1pt_yellow_pos_rawANfit_RL = (TH1D*)infile->Get("h1pt_yellow_pos_rawANfit_RL");
    TH1D *h1pt_yellow_neg_rawANfit_RL = (TH1D*)infile->Get("h1pt_yellow_neg_rawANfit_RL");

    ///// Weighted average
    TH1D *h1pt_rawANfit_RL = (TH1D*)infile->Get("h1pt_rawANfit_RL");
    TH1D *h1pt_pos_rawANfit_RL = (TH1D*)infile->Get("h1pt_pos_rawANfit_RL");
    TH1D *h1pt_neg_rawANfit_RL = (TH1D*)infile->Get("h1pt_neg_rawANfit_RL");

    ///// Blue beam
    TH1D *h1xf_blue_rawANfit_RL = (TH1D*)infile->Get("h1xf_blue_rawANfit_RL");
    TH1D *h1xf_blue_pos_rawANfit_RL = (TH1D*)infile->Get("h1xf_blue_pos_rawANfit_RL");
    TH1D *h1xf_blue_neg_rawANfit_RL = (TH1D*)infile->Get("h1xf_blue_neg_rawANfit_RL");

    ///// Yellow beam
    TH1D *h1xf_yellow_rawANfit_RL = (TH1D*)infile->Get("h1xf_yellow_rawANfit_RL");
    TH1D *h1xf_yellow_pos_rawANfit_RL = (TH1D*)infile->Get("h1xf_yellow_pos_rawANfit_RL");
    TH1D *h1xf_yellow_neg_rawANfit_RL = (TH1D*)infile->Get("h1xf_yellow_neg_rawANfit_RL");

    ///// Weighted average
    TH1D *h1xf_rawANfit_RL = (TH1D*)infile->Get("h1xf_rawANfit_RL");
    TH1D *h1xf_pos_rawANfit_RL = (TH1D*)infile->Get("h1xf_pos_rawANfit_RL");
    TH1D *h1xf_neg_rawANfit_RL = (TH1D*)infile->Get("h1xf_neg_rawANfit_RL");

    // Compare blue, yellow, and weighted average (+/-, RL) AN(pT)
    TCanvas *cAN_RL_pt = new TCanvas("cAN_RL_pt");
    cAN_RL_pt->cd();

    h1pt_blue_rawANfit_RL->SetMarkerStyle(8);
    h1pt_blue_rawANfit_RL->SetMarkerColor(kBlue);
    h1pt_blue_rawANfit_RL->SetLineColor(kBlue);

    h1pt_yellow_rawANfit_RL->SetMarkerStyle(8);
    h1pt_yellow_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1pt_yellow_rawANfit_RL->SetLineColor(kYellow+2);

    h1pt_rawANfit_RL->SetMarkerStyle(8);
    h1pt_rawANfit_RL->SetMarkerColor(kBlack);
    h1pt_rawANfit_RL->SetLineColor(kBlack);

    h1pt_blue_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_rawANfit_RL->Draw();
    h1pt_yellow_rawANfit_RL->Draw("same");
    h1pt_rawANfit_RL->Draw("same");
    cAN_RL_pt->SaveAs("rawAN_RL_pt.png");

    // Compare blue, yellow, and weighted average (+, RL) AN(pT)
    TCanvas *cAN_RL_pos_pt = new TCanvas("cAN_RL_pos_pt");
    cAN_RL_pos_pt->cd();

    h1pt_blue_pos_rawANfit_RL->SetMarkerStyle(8);
    h1pt_blue_pos_rawANfit_RL->SetMarkerColor(kBlue);
    h1pt_blue_pos_rawANfit_RL->SetLineColor(kBlue);

    h1pt_yellow_pos_rawANfit_RL->SetMarkerStyle(8);
    h1pt_yellow_pos_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1pt_yellow_pos_rawANfit_RL->SetLineColor(kYellow+2);

    h1pt_pos_rawANfit_RL->SetMarkerStyle(8);
    h1pt_pos_rawANfit_RL->SetMarkerColor(kBlack);
    h1pt_pos_rawANfit_RL->SetLineColor(kBlack);

    h1pt_blue_pos_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_pos_rawANfit_RL->Draw();
    h1pt_yellow_pos_rawANfit_RL->Draw("same");
    h1pt_pos_rawANfit_RL->Draw("same");
    cAN_RL_pos_pt->SaveAs("rawAN_RL_pos_pt.png");

    // Compare blue, yellow, and weighted average (-, RL) AN(pT)
    TCanvas *cAN_RL_neg_pt = new TCanvas("cAN_RL_neg_pt");
    cAN_RL_neg_pt->cd();

    h1pt_blue_neg_rawANfit_RL->SetMarkerStyle(8);
    h1pt_blue_neg_rawANfit_RL->SetMarkerColor(kBlue);
    h1pt_blue_neg_rawANfit_RL->SetLineColor(kBlue);

    h1pt_yellow_neg_rawANfit_RL->SetMarkerStyle(8);
    h1pt_yellow_neg_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1pt_yellow_neg_rawANfit_RL->SetLineColor(kYellow+2);

    h1pt_neg_rawANfit_RL->SetMarkerStyle(8);
    h1pt_neg_rawANfit_RL->SetMarkerColor(kBlack);
    h1pt_neg_rawANfit_RL->SetLineColor(kBlack);

    h1pt_blue_neg_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1pt_blue_neg_rawANfit_RL->Draw();
    h1pt_yellow_neg_rawANfit_RL->Draw("same");
    h1pt_neg_rawANfit_RL->Draw("same");
    cAN_RL_neg_pt->SaveAs("rawAN_RL_neg_pt.png");

    // Compare blue, yellow, and weighted average (+/-, RL) AN(xF)
    TCanvas *cAN_RL_xf = new TCanvas("cAN_RL_xf");
    cAN_RL_xf->cd();

    h1xf_blue_rawANfit_RL->SetMarkerStyle(8);
    h1xf_blue_rawANfit_RL->SetMarkerColor(kBlue);
    h1xf_blue_rawANfit_RL->SetLineColor(kBlue);

    h1xf_yellow_rawANfit_RL->SetMarkerStyle(8);
    h1xf_yellow_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1xf_yellow_rawANfit_RL->SetLineColor(kYellow+2);

    h1xf_rawANfit_RL->SetMarkerStyle(8);
    h1xf_rawANfit_RL->SetMarkerColor(kBlack);
    h1xf_rawANfit_RL->SetLineColor(kBlack);

    h1xf_blue_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_rawANfit_RL->Draw();
    h1xf_yellow_rawANfit_RL->Draw("same");
    h1xf_rawANfit_RL->Draw("same");
    cAN_RL_xf->SaveAs("rawAN_RL_xf.png");

    // Compare blue, yellow, and weighted average (+, RL) AN(xF)
    TCanvas *cAN_RL_pos_xf = new TCanvas("cAN_RL_pos_xf");
    cAN_RL_pos_xf->cd();

    h1xf_blue_pos_rawANfit_RL->SetMarkerStyle(8);
    h1xf_blue_pos_rawANfit_RL->SetMarkerColor(kBlue);
    h1xf_blue_pos_rawANfit_RL->SetLineColor(kBlue);

    h1xf_yellow_pos_rawANfit_RL->SetMarkerStyle(8);
    h1xf_yellow_pos_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1xf_yellow_pos_rawANfit_RL->SetLineColor(kYellow+2);

    h1xf_pos_rawANfit_RL->SetMarkerStyle(8);
    h1xf_pos_rawANfit_RL->SetMarkerColor(kBlack);
    h1xf_pos_rawANfit_RL->SetLineColor(kBlack);

    h1xf_blue_pos_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_pos_rawANfit_RL->Draw();
    h1xf_yellow_pos_rawANfit_RL->Draw("same");
    h1xf_pos_rawANfit_RL->Draw("same");
    cAN_RL_pos_xf->SaveAs("rawAN_RL_pos_xf.png");

    // Compare blue, yellow, and weighted average (-, RL) AN(xF)
    TCanvas *cAN_RL_neg_xf = new TCanvas("cAN_RL_neg_xf");
    cAN_RL_neg_xf->cd();

    h1xf_blue_neg_rawANfit_RL->SetMarkerStyle(8);
    h1xf_blue_neg_rawANfit_RL->SetMarkerColor(kBlue);
    h1xf_blue_neg_rawANfit_RL->SetLineColor(kBlue);

    h1xf_yellow_neg_rawANfit_RL->SetMarkerStyle(8);
    h1xf_yellow_neg_rawANfit_RL->SetMarkerColor(kYellow+2);
    h1xf_yellow_neg_rawANfit_RL->SetLineColor(kYellow+2);

    h1xf_neg_rawANfit_RL->SetMarkerStyle(8);
    h1xf_neg_rawANfit_RL->SetMarkerColor(kBlack);
    h1xf_neg_rawANfit_RL->SetLineColor(kBlack);

    h1xf_blue_neg_rawANfit_RL->GetYaxis()->SetTitleOffset(1.3);

    h1xf_blue_neg_rawANfit_RL->Draw();
    h1xf_yellow_neg_rawANfit_RL->Draw("same");
    h1xf_neg_rawANfit_RL->Draw("same");
    cAN_RL_neg_xf->SaveAs("rawAN_RL_neg_xf.png");

    // Compare weighted avg (+/-) sqrt and RL AN(pT)
    TCanvas *cAN_Sqrt_RL_pt = new TCanvas("cAN_Sqrt_RL_pt");
    cAN_Sqrt_RL_pt->cd();

    h1pt_rawANfit->SetMarkerStyle(8);
    h1pt_rawANfit->SetMarkerColor(kViolet-1);
    h1pt_rawANfit->SetLineColor(kViolet-1);

    h1pt_rawANfit_RL->SetMarkerStyle(8);
    h1pt_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1pt_rawANfit_RL->SetLineColor(kOrange+7);

    h1pt_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_rawANfit->Draw();
    h1pt_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_pt->SaveAs("rawAN_Sqrt_RL_pt.png");

    // Compare weighted avg (+) sqrt and RL AN(pT)
    TCanvas *cAN_Sqrt_RL_pos_pt = new TCanvas("cAN_Sqrt_RL_pos_pt");
    cAN_Sqrt_RL_pos_pt->cd();

    h1pt_pos_rawANfit->SetMarkerStyle(8);
    h1pt_pos_rawANfit->SetMarkerColor(kViolet-1);
    h1pt_pos_rawANfit->SetLineColor(kViolet-1);

    h1pt_pos_rawANfit_RL->SetMarkerStyle(8);
    h1pt_pos_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1pt_pos_rawANfit_RL->SetLineColor(kOrange+7);

    h1pt_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_pos_rawANfit->Draw();
    h1pt_pos_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_pos_pt->SaveAs("rawAN_Sqrt_RL_pos_pt.png");

    // Compare weighted avg (-) sqrt and RL AN(pT)
    TCanvas *cAN_Sqrt_RL_neg_pt = new TCanvas("cAN_Sqrt_RL_neg_pt");
    cAN_Sqrt_RL_neg_pt->cd();

    h1pt_neg_rawANfit->SetMarkerStyle(8);
    h1pt_neg_rawANfit->SetMarkerColor(kViolet-1);
    h1pt_neg_rawANfit->SetLineColor(kViolet-1);

    h1pt_neg_rawANfit_RL->SetMarkerStyle(8);
    h1pt_neg_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1pt_neg_rawANfit_RL->SetLineColor(kOrange+7);

    h1pt_neg_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_neg_rawANfit->Draw();
    h1pt_neg_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_neg_pt->SaveAs("rawAN_Sqrt_RL_neg_pt.png");

    // Compare weighted avg (+/-) sqrt and RL AN(xF)
    TCanvas *cAN_Sqrt_RL_xf = new TCanvas("cAN_Sqrt_RL_xf");
    cAN_Sqrt_RL_xf->cd();

    h1xf_rawANfit->SetMarkerStyle(8);
    h1xf_rawANfit->SetMarkerColor(kViolet-1);
    h1xf_rawANfit->SetLineColor(kViolet-1);

    h1xf_rawANfit_RL->SetMarkerStyle(8);
    h1xf_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1xf_rawANfit_RL->SetLineColor(kOrange+7);

    h1xf_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_rawANfit->Draw();
    h1xf_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_xf->SaveAs("rawAN_Sqrt_RL_xf.png");

    // Compare weighted avg (+) sqrt and RL AN(xF)
    TCanvas *cAN_Sqrt_RL_pos_xf = new TCanvas("cAN_Sqrt_RL_pos_xf");
    cAN_Sqrt_RL_pos_xf->cd();

    h1xf_pos_rawANfit->SetMarkerStyle(8);
    h1xf_pos_rawANfit->SetMarkerColor(kViolet-1);
    h1xf_pos_rawANfit->SetLineColor(kViolet-1);

    h1xf_pos_rawANfit_RL->SetMarkerStyle(8);
    h1xf_pos_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1xf_pos_rawANfit_RL->SetLineColor(kOrange+7);

    h1xf_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_pos_rawANfit->Draw();
    h1xf_pos_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_pos_xf->SaveAs("rawAN_Sqrt_RL_pos_xf.png");

    // Compare weighted avg (-) sqrt and RL AN(xF)
    TCanvas *cAN_Sqrt_RL_neg_xf = new TCanvas("cAN_Sqrt_RL_neg_xf");
    cAN_Sqrt_RL_neg_xf->cd();

    h1xf_neg_rawANfit->SetMarkerStyle(8);
    h1xf_neg_rawANfit->SetMarkerColor(kViolet-1);
    h1xf_neg_rawANfit->SetLineColor(kViolet-1);

    h1xf_neg_rawANfit_RL->SetMarkerStyle(8);
    h1xf_neg_rawANfit_RL->SetMarkerColor(kOrange+7);
    h1xf_neg_rawANfit_RL->SetLineColor(kOrange+7);

    h1xf_neg_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_neg_rawANfit->Draw();
    h1xf_neg_rawANfit_RL->Draw("same");
    cAN_Sqrt_RL_neg_xf->SaveAs("rawAN_Sqrt_RL_neg_xf.png");

    // Compare weighted average + and - (sqrt) AN(pT)
    TCanvas *cAN_Sqrt_pos_neg_pt = new TCanvas("cAN_Sqrt_pos_neg_pt");
    cAN_Sqrt_pos_neg_pt->cd();

    h1pt_pos_rawANfit->SetMarkerStyle(8);
    h1pt_pos_rawANfit->SetMarkerColor(kViolet-1);
    h1pt_pos_rawANfit->SetLineColor(kViolet-1);

    h1pt_neg_rawANfit->SetMarkerStyle(8);
    h1pt_neg_rawANfit->SetMarkerColor(kOrange+7);
    h1pt_neg_rawANfit->SetLineColor(kOrange+7);

    h1pt_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1pt_pos_rawANfit->Draw();
    h1pt_neg_rawANfit->Draw("same");
    cAN_Sqrt_pos_neg_pt->SaveAs("rawAN_Sqrt_pos_neg_pt.png");


    // Compare weighted average + and - (sqrt) AN(pT)
    TCanvas *cAN_Sqrt_pos_neg_xf = new TCanvas("cAN_Sqrt_pos_neg_xf");
    cAN_Sqrt_pos_neg_xf->cd();

    h1xf_pos_rawANfit->SetMarkerStyle(8);
    h1xf_pos_rawANfit->SetMarkerColor(kViolet-1);
    h1xf_pos_rawANfit->SetLineColor(kViolet-1);

    h1xf_neg_rawANfit->SetMarkerStyle(8);
    h1xf_neg_rawANfit->SetMarkerColor(kOrange+7);
    h1xf_neg_rawANfit->SetLineColor(kOrange+7);

    h1xf_pos_rawANfit->GetYaxis()->SetTitleOffset(1.3);

    h1xf_pos_rawANfit->Draw();
    h1xf_neg_rawANfit->Draw("same");
    cAN_Sqrt_pos_neg_xf->SaveAs("rawAN_Sqrt_pos_neg_xf.png");



    // TODO
    // - Conduct t-tests for blue-yellow beam asymmetries
    // - Conduct t-test for RL and Sqrt comparison?
}