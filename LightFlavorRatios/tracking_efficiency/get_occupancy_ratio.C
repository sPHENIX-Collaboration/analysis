double get_median(std::vector<double> v)
{
  std::sort(v.begin(),v.end());

  if(v.size() % 2 == 1)
  {
    return v[v.size()/2];
  }
  else
  {
    return 0.5*(v[v.size()/2-1] + v[v.size()/2]);
  }
}

void get_occupancy_ratio(const std::string& infile_data = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_data_track_yield.root", const std::string& infile_MC = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/merged_MC_track_yield.root", const double total_data_lumi = 236560822., const double total_MC_lumi = 10e6, const std::string& outfile = "/sphenix/tg/tg01/hf/mjpeters/LightFlavorProduction/trackingEfficiencyCorrection/occupancy_ratio.root")
{
  TFile* f_data_tracks = TFile::Open(infile_data.c_str());
  TFile* f_MC_tracks = TFile::Open(infile_MC.c_str());

  TFile* f_out = new TFile(outfile.c_str(),"RECREATE");

  TH3F* data_track_occupancy = (TH3F*)f_data_tracks->Get("track_occupancy_on_vertexpT_vseta_vsphi");
  TH3F* MC_track_occupancy = (TH3F*)f_MC_tracks->Get("track_occupancy_on_vertexpT_vseta_vsphi");
  TH3F* data_track_occupancy_pos = (TH3F*)f_data_tracks->Get("track_occupancy_positivepT_vseta_vsphi");
  TH3F* data_track_occupancy_neg = (TH3F*)f_data_tracks->Get("track_occupancy_negativepT_vseta_vsphi");
  TH3F* MC_track_occupancy_pos = (TH3F*)f_MC_tracks->Get("track_occupancy_positivepT_vseta_vsphi");
  TH3F* MC_track_occupancy_neg = (TH3F*)f_MC_tracks->Get("track_occupancy_negativepT_vseta_vsphi");

  data_track_occupancy->SetName("data_track_occupancy");
  MC_track_occupancy->SetName("MC_track_occupancy");
  data_track_occupancy_pos->SetName("data_track_occupancy_pos");
  data_track_occupancy_neg->SetName("data_track_occupancy_neg");
  MC_track_occupancy_pos->SetName("MC_track_occupancy_pos");
  MC_track_occupancy_neg->SetName("MC_track_occupancy_neg");

  std::vector<TH3F*> v_data_occupancy = {data_track_occupancy, data_track_occupancy_pos, data_track_occupancy_neg};
  std::vector<TH3F*> v_MC_occupancy = {MC_track_occupancy, MC_track_occupancy_pos, MC_track_occupancy_neg};
  std::vector<std::string> suffix = {"all","pos","neg"};
  std::vector<std::string> title_suffix = {"(all)","(q>0)","(q<0)"};

  for(int ih=0;ih<v_data_occupancy.size();ih++)
  {

    TH1F* data_track_occupancy_vspT = (TH1F*)v_data_occupancy[ih]->Project3D("x NOF NUF");
    TH1F* data_track_occupancy_vseta = (TH1F*)v_data_occupancy[ih]->Project3D("y NOF NUF");
    TH1F* data_track_occupancy_vsphi = (TH1F*)v_data_occupancy[ih]->Project3D("z NOF NUF");

    TH2F* data_track_occupancy_vspTeta = (TH2F*)v_data_occupancy[ih]->Project3D("xy NOF NUF");
    TH2F* data_track_occupancy_vspTphi = (TH2F*)v_data_occupancy[ih]->Project3D("xz NOF NUF");
    TH2F* data_track_occupancy_vsetaphi = (TH2F*)v_data_occupancy[ih]->Project3D("yz NOF NUF");

    TH1F* MC_track_occupancy_vspT = (TH1F*)v_MC_occupancy[ih]->Project3D("x NOF NUF");
    TH1F* MC_track_occupancy_vseta = (TH1F*)v_MC_occupancy[ih]->Project3D("y NOF NUF");
    TH1F* MC_track_occupancy_vsphi = (TH1F*)v_MC_occupancy[ih]->Project3D("z NOF NUF");

    TH2F* MC_track_occupancy_vspTeta = (TH2F*)v_MC_occupancy[ih]->Project3D("xy NOF NUF");
    TH2F* MC_track_occupancy_vspTphi = (TH2F*)v_MC_occupancy[ih]->Project3D("xz NOF NUF");
    TH2F* MC_track_occupancy_vsetaphi = (TH2F*)v_MC_occupancy[ih]->Project3D("yz NOF NUF");

    data_track_occupancy_vspT->Write();
    data_track_occupancy_vseta->Write();
    data_track_occupancy_vsphi->Write();
    data_track_occupancy_vspTeta->Write();
    data_track_occupancy_vspTphi->Write();
    data_track_occupancy_vsetaphi->Write();

    MC_track_occupancy_vspT->Write();
    MC_track_occupancy_vseta->Write();
    MC_track_occupancy_vsphi->Write();
    MC_track_occupancy_vspTeta->Write();
    MC_track_occupancy_vspTphi->Write();
    MC_track_occupancy_vsetaphi->Write();

    // normalize by number of crossings with one or more PVs
    TH3F* scaled_data_occupancy = (TH3F*)v_data_occupancy[ih]->Clone(("data_occupancy_scaled"+suffix[ih]).c_str());
    TH3F* scaled_MC_occupancy = (TH3F*)v_MC_occupancy[ih]->Clone(("MC_occupancy_scaled_"+suffix[ih]).c_str());

    TH1F* scaled_data_occupancy_vspT = (TH1F*)data_track_occupancy_vspT->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vspT").c_str());
    TH1F* scaled_data_occupancy_vseta = (TH1F*)data_track_occupancy_vseta->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vseta").c_str());
    TH1F* scaled_data_occupancy_vsphi = (TH1F*)data_track_occupancy_vsphi->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vsphi").c_str());

    TH2F* scaled_data_occupancy_vspTeta = (TH2F*)data_track_occupancy_vspTeta->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vspTeta").c_str());
    TH2F* scaled_data_occupancy_vspTphi = (TH2F*)data_track_occupancy_vspTphi->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vspTphi").c_str());
    TH2F* scaled_data_occupancy_vsetaphi = (TH2F*)data_track_occupancy_vsetaphi->Clone(("data_occupancy_scaled_"+suffix[ih]+"_vsetaphi").c_str());

    TH1F* scaled_MC_occupancy_vspT = (TH1F*)MC_track_occupancy_vspT->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vspT").c_str());
    TH1F* scaled_MC_occupancy_vseta = (TH1F*)MC_track_occupancy_vseta->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vseta").c_str());
    TH1F* scaled_MC_occupancy_vsphi = (TH1F*)MC_track_occupancy_vsphi->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vsphi").c_str());

    TH2F* scaled_MC_occupancy_vspTeta = (TH2F*)MC_track_occupancy_vspTeta->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vspTeta").c_str());
    TH2F* scaled_MC_occupancy_vspTphi = (TH2F*)MC_track_occupancy_vspTphi->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vspTphi").c_str());
    TH2F* scaled_MC_occupancy_vsetaphi = (TH2F*)MC_track_occupancy_vsetaphi->Clone(("MC_occupancy_scaled_"+suffix[ih]+"_vsetaphi").c_str());

    scaled_data_occupancy->Scale(1./total_data_lumi);
    scaled_MC_occupancy->Scale(1./total_MC_lumi);

    scaled_data_occupancy_vspT->Scale(1./total_data_lumi);
    scaled_data_occupancy_vseta->Scale(1./total_data_lumi);
    scaled_data_occupancy_vsphi->Scale(1./total_data_lumi);
    scaled_data_occupancy_vspTeta->Scale(1./total_data_lumi);
    scaled_data_occupancy_vspTphi->Scale(1./total_data_lumi);
    scaled_data_occupancy_vsetaphi->Scale(1./total_data_lumi);

    scaled_MC_occupancy_vspT->Scale(1./total_MC_lumi);
    scaled_MC_occupancy_vseta->Scale(1./total_MC_lumi);
    scaled_MC_occupancy_vsphi->Scale(1./total_MC_lumi);
    scaled_MC_occupancy_vspTeta->Scale(1./total_MC_lumi);
    scaled_MC_occupancy_vspTphi->Scale(1./total_MC_lumi);
    scaled_MC_occupancy_vsetaphi->Scale(1./total_MC_lumi);

    scaled_data_occupancy_vspT->Write();
    scaled_data_occupancy_vseta->Write();
    scaled_data_occupancy_vsphi->Write();
    scaled_data_occupancy_vspTeta->Write();
    scaled_data_occupancy_vspTphi->Write();
    scaled_data_occupancy_vsetaphi->Write();

    scaled_MC_occupancy_vspT->Write();
    scaled_MC_occupancy_vseta->Write();
    scaled_MC_occupancy_vsphi->Write();
    scaled_MC_occupancy_vspTeta->Write();
    scaled_MC_occupancy_vspTphi->Write();
    scaled_MC_occupancy_vsetaphi->Write();

    v_data_occupancy[ih]->Write();
    v_MC_occupancy[ih]->Write();
    scaled_data_occupancy->Write();
    scaled_MC_occupancy->Write();

    TH3F* occupancy_ratio = (TH3F*)scaled_data_occupancy->Clone(("occupancy_ratio_"+suffix[ih]).c_str());
    occupancy_ratio->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";pT;#eta;#phi").c_str());
    occupancy_ratio->Divide(scaled_data_occupancy,scaled_MC_occupancy);

    TH1F* occupancy_ratio_vspT = (TH1F*)scaled_data_occupancy_vspT->Clone(("occupancy_ratio_"+suffix[ih]+"_vspT").c_str());
    occupancy_ratio_vspT->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";pT").c_str());
    occupancy_ratio_vspT->Divide(scaled_data_occupancy_vspT,scaled_MC_occupancy_vspT);

    TH1F* occupancy_ratio_vseta = (TH1F*)scaled_data_occupancy_vseta->Clone(("occupancy_ratio_"+suffix[ih]+"_vseta").c_str());
    occupancy_ratio_vseta->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";#eta").c_str());
    occupancy_ratio_vseta->Divide(scaled_data_occupancy_vseta,scaled_MC_occupancy_vseta);

    TH1F* occupancy_ratio_vsphi = (TH1F*)scaled_data_occupancy_vsphi->Clone(("occupancy_ratio_"+suffix[ih]+"_vsphi").c_str());
    occupancy_ratio_vseta->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";#phi").c_str());
    occupancy_ratio_vsphi->Divide(scaled_data_occupancy_vsphi,scaled_MC_occupancy_vsphi);

    TH2F* occupancy_ratio_vspTeta = (TH2F*)scaled_data_occupancy_vspTeta->Clone(("occupancy_ratio_"+suffix[ih]+"_vspTeta").c_str());
    occupancy_ratio_vspTeta->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";pT;#eta").c_str());
    occupancy_ratio_vspTeta->Divide(scaled_data_occupancy_vspTeta,scaled_MC_occupancy_vspTeta);

    TH2F* occupancy_ratio_vspTphi = (TH2F*)scaled_data_occupancy_vspTphi->Clone(("occupancy_ratio_"+suffix[ih]+"_vspTphi").c_str());
    occupancy_ratio_vspTphi->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";pT;#phi").c_str());
    occupancy_ratio_vspTphi->Divide(scaled_data_occupancy_vspTphi,scaled_MC_occupancy_vspTphi);

    TH2F* occupancy_ratio_vsetaphi = (TH2F*)scaled_data_occupancy_vsetaphi->Clone(("occupancy_ratio_"+suffix[ih]+"_vsetaphi").c_str());
    occupancy_ratio_vsetaphi->SetTitle(("Occupancy ratio (data/MC) "+title_suffix[ih]+";#eta;#phi").c_str());
    occupancy_ratio_vsetaphi->Divide(scaled_data_occupancy_vsetaphi,scaled_MC_occupancy_vsetaphi);

    occupancy_ratio->Write();
    occupancy_ratio_vspT->Write();
    occupancy_ratio_vseta->Write();
    occupancy_ratio_vsphi->Write();
    occupancy_ratio_vspTeta->Write();
    occupancy_ratio_vspTphi->Write();
    occupancy_ratio_vsetaphi->Write();

    std::vector<double> data_max_occupancy_vspT;
    std::vector<double> data_median_occupancy_vspT;
    std::vector<double> MC_median_occupancy_vspT;
    std::vector<double> data_all_occupancy_bins;
    std::vector<double> MC_all_occupancy_bins;
    for(int i=1;i<=scaled_data_occupancy->GetNbinsX();i++)
    {
      double max_thisbin = 0.;
      double max_err_thisbin = 0.;
      std::vector<double> all_occ_data;
      std::vector<double> all_occ_MC;
      for(int j=1;j<=scaled_data_occupancy->GetNbinsY();j++)
      {
        for(int k=1;k<=scaled_data_occupancy->GetNbinsZ();k++)
        {
          const double data_occ = scaled_data_occupancy->GetBinContent(i,j,k);
          const double MC_occ = scaled_MC_occupancy->GetBinContent(i,j,k);
          all_occ_data.push_back(data_occ);
          all_occ_MC.push_back(MC_occ);
          data_all_occupancy_bins.push_back(data_occ);
          MC_all_occupancy_bins.push_back(MC_occ);
          if(data_occ >= max_thisbin)
          {
           max_thisbin = data_occ;
          }
        }
      }
      data_max_occupancy_vspT.push_back(max_thisbin);
      const double data_median = get_median(all_occ_data);
      const double MC_median = get_median(all_occ_MC);
      data_median_occupancy_vspT.push_back(data_median);
      MC_median_occupancy_vspT.push_back(MC_median);

      std::cout << "pT bin " << i << ": max data " << max_thisbin << ", median data " << data_median << ", median MC " << MC_median << std::endl;
    }

    const double data_all_median = get_median(data_all_occupancy_bins);
    const double MC_all_median = get_median(MC_all_occupancy_bins);
    const double overall_eff_scale = data_all_median/MC_all_median;

    std::cout << "overall data median " << data_all_median << " overall MC median " << MC_all_median << " overall eff scale " << overall_eff_scale << std::endl;

    TH3F* self_scaled_data_occupancy = (TH3F*)scaled_data_occupancy->Clone(("self_scaled_data_occupancy_"+suffix[ih]).c_str());
    self_scaled_data_occupancy->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";pT;#eta;#phi").c_str());
    for(int i=1;i<=self_scaled_data_occupancy->GetNbinsX();i++)
    {
      for(int j=1;j<=self_scaled_data_occupancy->GetNbinsY();j++)
      {
        for(int k=1;k<=self_scaled_data_occupancy->GetNbinsZ();k++)
        {
          self_scaled_data_occupancy->SetBinContent(i,j,k,scaled_data_occupancy->GetBinContent(i,j,k)/data_max_occupancy_vspT[i-1]);
        }
      }
    }

    TH1F* self_scaled_data_occupancy_vspT = (TH1F*)self_scaled_data_occupancy->Project3D("x NUF NOF");
    self_scaled_data_occupancy_vspT->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";pT").c_str());
    self_scaled_data_occupancy_vspT->Scale(1./(self_scaled_data_occupancy->GetNbinsY()*self_scaled_data_occupancy->GetNbinsZ()));

    TH1F* self_scaled_data_occupancy_vseta = (TH1F*)self_scaled_data_occupancy->Project3D("y NUF NOF");
    self_scaled_data_occupancy_vseta->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";#eta").c_str());
    self_scaled_data_occupancy_vseta->Scale(1./(self_scaled_data_occupancy->GetNbinsX()*self_scaled_data_occupancy->GetNbinsZ()));

    TH1F* self_scaled_data_occupancy_vsphi = (TH1F*)self_scaled_data_occupancy->Project3D("z NUF NOF");
    self_scaled_data_occupancy_vsphi->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";#phi").c_str());
    self_scaled_data_occupancy_vsphi->Scale(1./(self_scaled_data_occupancy->GetNbinsX()*self_scaled_data_occupancy->GetNbinsY()));

    TH2F* self_scaled_data_occupancy_vspTeta = (TH2F*)self_scaled_data_occupancy->Project3D("xy NUF NOF");
    self_scaled_data_occupancy_vspTeta->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";pT;#eta").c_str());
    self_scaled_data_occupancy_vspTeta->Scale(1./(self_scaled_data_occupancy->GetNbinsZ()));

    TH2F* self_scaled_data_occupancy_vspTphi = (TH2F*)self_scaled_data_occupancy->Project3D("xz NUF NOF");
    self_scaled_data_occupancy_vspTphi->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";pT;#phi").c_str());
    self_scaled_data_occupancy_vspTphi->Scale(1./(self_scaled_data_occupancy->GetNbinsY()));

    TH2F* self_scaled_data_occupancy_vsetaphi = (TH2F*)self_scaled_data_occupancy->Project3D("yz NUF NOF");
    self_scaled_data_occupancy_vsetaphi->SetTitle(("Self-scaled data occupancy "+title_suffix[ih]+";#eta;#phi").c_str());
    self_scaled_data_occupancy_vsetaphi->Scale(1./(self_scaled_data_occupancy->GetNbinsX()));

    self_scaled_data_occupancy->Write();
    self_scaled_data_occupancy_vspT->Write();
    self_scaled_data_occupancy_vseta->Write();
    self_scaled_data_occupancy_vsphi->Write();
    self_scaled_data_occupancy_vspTeta->Write();
    self_scaled_data_occupancy_vspTphi->Write();
    self_scaled_data_occupancy_vsetaphi->Write();

    TH3F* median_scaled_data_occupancy = (TH3F*)scaled_data_occupancy->Clone(("median_scaled_data_occupancy_"+suffix[ih]).c_str());
  
    for(int i=1;i<=median_scaled_data_occupancy->GetNbinsX();i++)
    {
      for(int j=1;j<=median_scaled_data_occupancy->GetNbinsY();j++)
      {
        for(int k=1;k<=median_scaled_data_occupancy->GetNbinsZ();k++)
        {
          double occ_ratio = scaled_data_occupancy->GetBinContent(i,j,k)*overall_eff_scale/data_median_occupancy_vspT[i-1];
          median_scaled_data_occupancy->SetBinContent(i,j,k,occ_ratio);
        }
      }
    }
  

    TH1F* median_scaled_data_occupancy_vspT = (TH1F*)median_scaled_data_occupancy->Project3D("x NUF NOF");
    median_scaled_data_occupancy_vspT->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";pT").c_str());
    median_scaled_data_occupancy_vspT->Scale(1./(median_scaled_data_occupancy->GetNbinsY()*median_scaled_data_occupancy->GetNbinsZ()));

    TH1F* median_scaled_data_occupancy_vseta = (TH1F*)median_scaled_data_occupancy->Project3D("y NUF NOF");
    median_scaled_data_occupancy_vseta->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";#eta").c_str());
    median_scaled_data_occupancy_vseta->Scale(1./(median_scaled_data_occupancy->GetNbinsX()*median_scaled_data_occupancy->GetNbinsZ()));

    TH1F* median_scaled_data_occupancy_vsphi = (TH1F*)median_scaled_data_occupancy->Project3D("z NUF NOF");
    median_scaled_data_occupancy_vsphi->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";#phi").c_str());
    median_scaled_data_occupancy_vsphi->Scale(1./(median_scaled_data_occupancy->GetNbinsX()*median_scaled_data_occupancy->GetNbinsY()));

    TH2F* median_scaled_data_occupancy_vspTeta = (TH2F*)median_scaled_data_occupancy->Project3D("xy NUF NOF");
    median_scaled_data_occupancy_vspTeta->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";pT;#eta").c_str());
    median_scaled_data_occupancy_vspTeta->Scale(1./(median_scaled_data_occupancy->GetNbinsZ()));

    TH2F* median_scaled_data_occupancy_vspTphi = (TH2F*)median_scaled_data_occupancy->Project3D("xz NUF NOF");
    median_scaled_data_occupancy_vspTphi->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";pT;#phi").c_str());
    median_scaled_data_occupancy_vspTphi->Scale(1./(median_scaled_data_occupancy->GetNbinsY()));

    TH2F* median_scaled_data_occupancy_vsetaphi = (TH2F*)median_scaled_data_occupancy->Project3D("yz NUF NOF");
    median_scaled_data_occupancy_vsetaphi->SetTitle(("Median-scaled data occupancy "+title_suffix[ih]+";#eta;#phi").c_str());
    median_scaled_data_occupancy_vsetaphi->Scale(1./(median_scaled_data_occupancy->GetNbinsX()));

    median_scaled_data_occupancy->Write();
    median_scaled_data_occupancy_vspT->Write();
    median_scaled_data_occupancy_vseta->Write();
    median_scaled_data_occupancy_vsphi->Write();
    median_scaled_data_occupancy_vspTeta->Write();
    median_scaled_data_occupancy_vspTphi->Write();
    median_scaled_data_occupancy_vsetaphi->Write();
  }

}
