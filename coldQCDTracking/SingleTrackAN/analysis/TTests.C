#include <TFile.h>
#include <TH1.h>

void TTest(TH1* tscore, TH1* h1, TH1* h2)
{
    for (int i=1; i <= h1->GetNbinsX(); i++)
    {
        double content = h1->GetBinContent(i) - h2->GetBinContent(i);
        content /= std::sqrt(std::pow(h1->GetBinError(i), 2) + std::pow(h2->GetBinError(i), 2));
        tscore->SetBinContent(i, content);
        tscore->SetBinError(i, 0.);
    }
}

void TTests()
{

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

    //// xF
    ///// Blue beam
    TH1D *h1xf_blue_rawANfit = (TH1D*)infile->Get("h1xf_blue_rawANfit");
    TH1D *h1xf_blue_pos_rawANfit = (TH1D*)infile->Get("h1xf_blue_pos_rawANfit");
    TH1D *h1xf_blue_neg_rawANfit = (TH1D*)infile->Get("h1xf_blue_neg_rawANfit");

    ///// Yellow beam
    TH1D *h1xf_yellow_rawANfit = (TH1D*)infile->Get("h1xf_yellow_rawANfit");
    TH1D *h1xf_yellow_pos_rawANfit = (TH1D*)infile->Get("h1xf_yellow_pos_rawANfit");
    TH1D *h1xf_yellow_neg_rawANfit = (TH1D*)infile->Get("h1xf_yellow_neg_rawANfit");

    // t tests
    TH1D *h1pt_blue_yellow_ttest = (TH1D*)h1pt_blue_rawANfit->Clone("h1pt_blue_yellow_ttest");
    TH1D *h1pt_pos_blue_yellow_ttest = (TH1D*)h1pt_blue_rawANfit->Clone("h1pt_pos_blue_yellow_ttest");
    TH1D *h1pt_neg_blue_yellow_ttest = (TH1D*)h1pt_blue_rawANfit->Clone("h1pt_neg_blue_yellow_ttest");

    TH1D *h1xf_blue_yellow_ttest = (TH1D*)h1xf_blue_rawANfit->Clone("h1xf_blue_yellow_ttest");
    TH1D *h1xf_pos_blue_yellow_ttest = (TH1D*)h1xf_blue_rawANfit->Clone("h1xf_pos_blue_yellow_ttest");
    TH1D *h1xf_neg_blue_yellow_ttest = (TH1D*)h1xf_blue_rawANfit->Clone("h1xf_neg_blue_yellow_ttest");

    TTest(h1pt_blue_yellow_ttest, h1pt_blue_rawANfit, h1pt_yellow_rawANfit);
    TTest(h1pt_pos_blue_yellow_ttest, h1pt_blue_pos_rawANfit, h1pt_yellow_pos_rawANfit);
    TTest(h1pt_neg_blue_yellow_ttest, h1pt_blue_neg_rawANfit, h1pt_yellow_neg_rawANfit);

    TTest(h1xf_blue_yellow_ttest, h1xf_blue_rawANfit, h1xf_yellow_rawANfit);
    TTest(h1xf_pos_blue_yellow_ttest, h1xf_blue_pos_rawANfit, h1xf_yellow_pos_rawANfit);
    TTest(h1xf_neg_blue_yellow_ttest, h1xf_blue_neg_rawANfit, h1xf_yellow_neg_rawANfit);

    // blue yellow t test (+/-, sqrt) AN(pT)
    TCanvas *cAN_ttest_pt = new TCanvas("cAN_ttest_pt");
    cAN_ttest_pt->cd();

    h1pt_blue_yellow_ttest->SetMarkerStyle(8);
    h1pt_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1pt_blue_yellow_ttest->SetLineColor(kBlack);
    h1pt_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1pt_blue_yellow_ttest->Draw("p");
    cAN_ttest_pt->SaveAs("ANpt_ttest.png");

    // blue yellow t test (+, sqrt) AN(pT)
    TCanvas *cAN_pos_ttest_pt = new TCanvas("cAN_pos_ttest_pt");
    cAN_pos_ttest_pt->cd();

    h1pt_pos_blue_yellow_ttest->SetMarkerStyle(8);
    h1pt_pos_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1pt_pos_blue_yellow_ttest->SetLineColor(kBlack);
    h1pt_pos_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1pt_pos_blue_yellow_ttest->Draw("p");
    cAN_pos_ttest_pt->SaveAs("ANpt_pos_ttest.png");

    // blue yellow t test (-, sqrt) AN(pT)
    TCanvas *cAN_neg_ttest_pt = new TCanvas("cAN_neg_ttest_pt");
    cAN_neg_ttest_pt->cd();

    h1pt_neg_blue_yellow_ttest->SetMarkerStyle(8);
    h1pt_neg_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1pt_neg_blue_yellow_ttest->SetLineColor(kBlack);
    h1pt_neg_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1pt_neg_blue_yellow_ttest->Draw("p");
    cAN_neg_ttest_pt->SaveAs("ANpt_neg_ttest.png");

    // blue yellow t test (+/-, sqrt) AN(xF)
    TCanvas *cAN_ttest_xf = new TCanvas("cAN_ttest_xf");
    cAN_ttest_xf->cd();

    h1xf_blue_yellow_ttest->SetMarkerStyle(8);
    h1xf_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1xf_blue_yellow_ttest->SetLineColor(kBlack);
    h1xf_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1xf_blue_yellow_ttest->Draw("p");
    cAN_ttest_xf->SaveAs("ANxf_ttest.png");

    // blue yellow t test (+, sqrt) AN(xF)
    TCanvas *cAN_pos_ttest_xf = new TCanvas("cAN_pos_ttest_xf");
    cAN_pos_ttest_xf->cd();

    h1xf_pos_blue_yellow_ttest->SetMarkerStyle(8);
    h1xf_pos_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1xf_pos_blue_yellow_ttest->SetLineColor(kBlack);
    h1xf_pos_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1xf_pos_blue_yellow_ttest->Draw("p");
    cAN_pos_ttest_xf->SaveAs("ANxf_pos_ttest.png");

    // blue yellow t test (-, sqrt) AN(xF)
    TCanvas *cAN_neg_ttest_xf = new TCanvas("cAN_neg_ttest_xf");
    cAN_neg_ttest_xf->cd();

    h1xf_neg_blue_yellow_ttest->SetMarkerStyle(8);
    h1xf_neg_blue_yellow_ttest->SetMarkerColor(kBlack);
    h1xf_neg_blue_yellow_ttest->SetLineColor(kBlack);
    h1xf_neg_blue_yellow_ttest->GetYaxis()->SetTitle("t");
    h1xf_neg_blue_yellow_ttest->Draw("p");
    cAN_neg_ttest_xf->SaveAs("ANxf_neg_ttest.png");    

}