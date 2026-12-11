#include "TTree.h"
#include "TFile.h"

#include "../config/cuts.h"
#include "../config/binning.h"
#include "../util/HistogramTools.h"

#include "../swimming_correction/CutEfficiency_mjp.C"

void plot_mass_MC(const std::string& infile = "Kshort_3runs.root",
               const std::string& outfile = "test_out.root",
               const CutSettings& cuts = StandardCuts::data_K_S0_cuts,
               const HistogramInfo& massbins = BinInfo::K_S0_data_mass_bins,
               int mother_pdgid = 310,
               std::vector<int> daughter_pdgids = {211,-211},
               bool include_opposite = true)
{
  TFile* f = TFile::Open(infile.c_str());
  TTree* t = (TTree*)f->Get("DecayTree");

  std::vector<HistogramInfo> differential_vars =
  {
    BinInfo::final_pt_bins,
    BinInfo::final_eta_bins,
    BinInfo::final_rapidity_bins,
    BinInfo::final_phi_bins,
  };

  TH1F* mass = makeHistogram(massbins);

  std::vector<std::vector<TH1F*>> differential_h;
  std::vector<std::vector<TH1F*>> differential_h_truthsignal;
  std::vector<std::vector<TH1F*>> differential_h_truthbkg;
  for(HistogramInfo& hinfo : differential_vars)
  {
    differential_h.push_back(makeDifferentialHistograms(massbins,hinfo));
    differential_h_truthsignal.push_back(makeDifferentialHistograms("truthsignal","truth signal",massbins,hinfo));
    differential_h_truthbkg.push_back(makeDifferentialHistograms("truthbkg","truth background",massbins,hinfo));
  }

  std::string draw_param = cuts.mother_name+"_mass>>"+mass->GetName();
  std::cout << "draw_param: " << draw_param << std::endl;

  TH1F* mass_truthsignal = makeHistogram(massbins,cuts.mother_name+"_mass_truthsignal",cuts.mother_name+" truth signal;mass [GeV/c^{2}];Candidates");
  TH1F* mass_truthbkg = makeHistogram(massbins,cuts.mother_name+"_mass_truthbkg",cuts.mother_name+" truth background;mass [GeV/c^{2}];Candidates");

  std::string truthsignal_draw_param = cuts.mother_name+"_mass>>"+mass_truthsignal->GetName();
  std::string truthbkg_draw_param = cuts.mother_name+"_mass>>"+mass_truthbkg->GetName();

  std::string mass_window_cut = cuts.mother_name + "_mass>=" + std::to_string(massbins.bins.front()) + " && " + cuts.mother_name + "_mass<=" + std::to_string(massbins.bins.back());
  std::string cutstring = generate_selection_cutstring(cuts,differential_vars) + " && " + mass_window_cut;

  std::cout << "cutstring: " << cutstring << std::endl;

  std::string truthsignal_cutstring = cutstring + " && " + full_reco_cut(cuts.mother_name,mother_pdgid,daughter_pdgids,include_opposite,cuts,differential_vars,massbins);
  std::string truthbkg_cutstring = cutstring + " && " + generate_selection_cutstring(cuts,differential_vars) + " && !(" + truthsignal_cutstring + ")";

  t->Draw(draw_param.c_str(),cutstring.c_str(),"goff");
  t->Draw(truthsignal_draw_param.c_str(),truthsignal_cutstring.c_str(),"goff");
  t->Draw(truthbkg_draw_param.c_str(),truthbkg_cutstring.c_str(),"goff");

  for(int ivar=0; ivar<differential_h.size(); ivar++)
  {
    for(int ibin=0; ibin<differential_h[ivar].size(); ibin++)
    {
      HistogramInfo& hinfo = differential_vars[ivar];
      TH1F* h = differential_h[ivar][ibin];
      TH1F* h_truthsignal = differential_h_truthsignal[ivar][ibin];
      TH1F* h_truthbkg = differential_h_truthbkg[ivar][ibin];
      std::cout << "plotting " << hinfo.title << " bin " << ibin << std::endl;
      std::string draw_param = cuts.mother_name+"_mass>>"+h->GetName();
      std::string cut_param =  hinfo.get_bin_selection(cuts.mother_name+"_"+hinfo.name,ibin);
      std::string truthsignal_draw = cuts.mother_name+"_mass>>"+h_truthsignal->GetName();
      std::string truthbkg_draw = cuts.mother_name+"_mass>>"+h_truthbkg->GetName();
      std::string truthsignal_cut = cut_param + " && " + full_reco_cut(cuts.mother_name,mother_pdgid,daughter_pdgids,include_opposite,cuts,differential_vars,massbins);
      std::string truthbkg_cut = cut_param + " && " + generate_selection_cutstring(cuts,differential_vars) + " && " + mass_window_cut + " && !(" + truthsignal_cut + ")";
      t->Draw(truthsignal_draw.c_str(),truthsignal_cut.c_str(),"goff");
      t->Draw(truthbkg_draw.c_str(),truthbkg_cut.c_str(),"goff");
      if(!cutstring.empty()) cut_param += " && "+cutstring;
      std::cout << "cut string: " << cut_param << std::endl;
      std::cout << "signal cut string: " << truthsignal_cut << std::endl;
      std::cout << "background cut string: " << truthbkg_cut << std::endl;
      t->Draw(draw_param.c_str(),cut_param.c_str(),"goff");
    }
  }

  TFile* outf = new TFile(outfile.c_str(),"RECREATE");
  mass->Write();

  for(const std::vector<std::vector<TH1F*>>& dv : {differential_h, differential_h_truthsignal, differential_h_truthbkg})
  {
    for(const std::vector<TH1F*>& var : dv)
    {
      for(TH1F* h : var)
      {
        h->Write();
      }
    }
  }
}

