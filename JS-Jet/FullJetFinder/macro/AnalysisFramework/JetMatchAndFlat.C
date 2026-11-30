#include <HepMC/GenEvent.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TCanvas.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <vector>
#include <iostream>
#include <TDatabasePDG.h>
#include <TString.h>
#include <set>
#include <TChain.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMath.h>
#include <TDirectory.h>
#include "fulljetfinder/FullJetFinder.h"

#include <ranges>




struct Flavour{
  bool isC, isB, isLF;
};

Flavour getFlavourHadron(FullJetFinder::TruthJets truth_jet);
Flavour getFlavourQuark(FullJetFinder::TruthJets truth_jet);
std::set<int> findDuplicates(std::vector<int> vec);
void printProgress(int cur, int total);


bool CheckValue(ROOT::Internal::TTreeReaderValueBase& value) {
   if (value.GetSetupStatus() < 0) {
      std::cerr << "Error " << value.GetSetupStatus()
                << "setting up reader for " << value.GetBranchName() << '\n';
      return false;
   }
   return true;
}

// Analyze the tree "MyTree" in the file passed into the function.
// Returns false in case of errors.
bool JetMatchAndFlat(
   const std::string &dataFiles = "/sphenix/tg/tg01/hf/jkvapil/JET_r29_10GeV_October/condorJob/myTestJets/outputData_*.root",
   const std::string &outPath = "/sphenix/tg/tg01/hf/jkvapil/JET_r29_10GeV_October/",
   const double minptT = 10.0,
   const double maxptT = 120.0,
   const double minptR = 5.0,
   const double maxptR = 120.0,
   const double jetR = 0.4
) {

   const double minArea = 0.6 * TMath::Pi() * jetR * jetR;

   TChain *tc = new TChain("AntiKt_r04/Data");
   tc->Add(dataFiles.data());
   TTreeReader reader(tc);
   
   TTreeReaderValue<FullJetFinder::Container> *jet_container_ = new TTreeReaderValue<FullJetFinder::Container>(reader,"JetContainer");

   TH1D *h_reco_all = new TH1D("h_reco_all","reco_all",400,0,100);
   h_reco_all->GetXaxis()->SetTitle("pt_jet_reco");

   TH1D *h_truth_all = new TH1D("h_truth_all","truth_all",400,0,100);
   h_truth_all->GetXaxis()->SetTitle("pt_jet^truth");

   TH1D *h_reco_unmatch = new TH1D("h_reco_unmatch","reco_unmatch",400,0,100);
   h_reco_unmatch->GetXaxis()->SetTitle("pt_jet^reco");

   TH1D *h_reco_match = new TH1D("h_reco_match","reco_match",400,0,100);
   h_reco_match->GetXaxis()->SetTitle("pt_jet^reco");

   TH1D *h_truth_match = new TH1D("h_truth_match","truth_match",400,0,100);
   h_truth_match->GetXaxis()->SetTitle("pt_jet^truth");

   TH1D *h_phi_all = new TH1D("h_phi_all","phi_all",800,-4,4);
   h_phi_all->GetXaxis()->SetTitle("phi");

   TH1D *h_phi_match = new TH1D("h_phi_match","phi_match",800,-4,4);
   h_phi_match->GetXaxis()->SetTitle("phi_match");

   TH1D *h_eta_all = new TH1D("h_eta_all","eta_all",300,-1.5,1.5);
   h_eta_all->GetXaxis()->SetTitle("eta");

   TH1D *h_eta_match = new TH1D("h_eta_match","eta_match",300,-1.5,1.5);
   h_eta_match->GetXaxis()->SetTitle("eta_match");

   TH1D *h_phi_truth_all = new TH1D("h_phi_truth_all","phi_truth_all",800,-4,4);
   h_phi_truth_all->GetXaxis()->SetTitle("phi");

   TH1D *h_phi_truth_match = new TH1D("h_phi_truth_match","phi_truth_match",800,-4,4);
   h_phi_truth_match->GetXaxis()->SetTitle("phi_match");

   TH1D *h_eta_truth_all = new TH1D("h_eta_truth_all","eta_truth_all",300,-1.5,1.5);
   h_eta_truth_all->GetXaxis()->SetTitle("eta");

   TH1D *h_eta_truth_match = new TH1D("h_eta_truth_match","eta_truth_match",300,-1.5,1.5);
   h_eta_match->GetXaxis()->SetTitle("eta_match");

   TH1D *h_eta_track = new TH1D("h_eta_track","h_eta_track",300,-1.5,1.5);
   h_eta_track->GetXaxis()->SetTitle("eta_match");

   TH1D *h_phi_track = new TH1D("h_phi_track","h_phi_track",800,-4,4);
   h_phi_track->GetXaxis()->SetTitle("phi");

   TH1D *h_eta_track_match = new TH1D("h_eta_track_match","h_eta_track_match",300,-1.5,1.5);
   h_eta_track_match->GetXaxis()->SetTitle("eta_match");

   TH1D *h_phi_track_match = new TH1D("h_phi_track_match","h_phi_track_match",800,-4,4);
   h_phi_track_match->GetXaxis()->SetTitle("phi");

   TH2D *h_phi_pt_track = new TH2D("h_phi_pt_track","h_phi_pt_track",60,0,30,800,-4,4);
   TH2D *h_dca_xy = new TH2D("h_dca_xy","dca_xy",60,0,30,100,-2,2);
   TH2D *h_dca_xy_unc = new TH2D("dca_xy_unc","dca_xy_unc",60,0,30,100,0,0.02);
   TH2D *h_nmvtx = new TH2D("h_nmvtx","h_nmvtx_all",60,0,30,6,0,6);
   TH2D *h_nintt = new TH2D("h_nintt","h_nintt_all",60,0,30,5,0,5);
   TH2D *h_ntpc = new TH2D("h_ntpc","h_ntpc_all",60,0,30,50,0,50);
   TH2D *h_chi2ndof = new TH2D("h_chi2ndof","h_chi2ndof_all",60,0,30,80,0,20);

   h_phi_pt_track->GetXaxis()->SetTitle("Track p_T");
   h_dca_xy->GetXaxis()->SetTitle("Track p_T");
   h_dca_xy_unc->GetXaxis()->SetTitle("Track p_T");
   h_nmvtx->GetXaxis()->SetTitle("Track p_T");
   h_nintt->GetXaxis()->SetTitle("Track p_T");
   h_ntpc->GetXaxis()->SetTitle("Track p_T");
   h_chi2ndof->GetXaxis()->SetTitle("Track p_T");

   TH2D *h_jet_area = new TH2D("h_jet_area","h_jet_area",60,0,1.2,60,0,1.2);
   h_jet_area->GetXaxis()->SetTitle("area_jet_truth");
   h_jet_area->GetYaxis()->SetTitle("area_jet_reco");
   
   TH1D *h_sDCA[5][3]; //variables, flavour (0 - lf, 1 - C, 2 - B)
    std::string tagName[5] = {"Sdxy","1_N","2_N","3_N","4_N"};//"dxy","dxy_unc",
    for(int i = 0; i<5;i++){ 
      TString name = "matching_"+tagName[i];
      h_sDCA[i][0] = new TH1D(name+"_LF",name+"_LF",100,-40,40);
      h_sDCA[i][1] = new TH1D(name+"_C",name+"_C",100,-40,40);
      h_sDCA[i][2] = new TH1D(name+"_B",name+"_B",100,-40,40);
      for(int j = 0; j<3;j++){ 
         h_sDCA[i][j]->GetYaxis()->SetTitle("Probability distribution");
         h_sDCA[i][j]->GetXaxis()->SetTitle("2D Impact Parameter significance");
      }
    }

   TCanvas *c2 = new TCanvas("c2","c2",2400,800);
   c2->Divide(5,1);

    TH1I *h_matching[4];
    std::string matName[4] = {"total","LF","C","B"};
    for(int i = 0; i<4;i++){ 
      TString name = "matching_"+matName[i];
      h_matching[i]= new TH1I(name,name,5,0,5);
      h_matching[i]->GetXaxis()->SetBinLabel(1,"Uniquely matched");
      h_matching[i]->GetXaxis()->SetBinLabel(2,"Unmatched R");
      h_matching[i]->GetXaxis()->SetBinLabel(3,"Unmatched T");
      h_matching[i]->GetXaxis()->SetBinLabel(4,"2T -> 1R");
      h_matching[i]->GetXaxis()->SetBinLabel(5,"1T -> 2R");
    }

    TH1I *h_pflow[4];
    std::string matName2[4] = {"Uniquely_matched","Unmatched_R","2T_to_1R","1T_to_2R"};
    for(int i = 0; i<4;i++){ 
      TString name = "h_pflow_"+matName2[i];
      h_pflow[i]= new TH1I(name,name,6,-1.5,4.5);
      h_pflow[i]->GetXaxis()->SetBinLabel(1,"UNASSIGNED");
      h_pflow[i]->GetXaxis()->SetBinLabel(2,"MATCHED_CHARGED_HADRON");
      h_pflow[i]->GetXaxis()->SetBinLabel(3,"UNMATCHED_CHARGED_HADRON");
      h_pflow[i]->GetXaxis()->SetBinLabel(4,"UNMATCHED_EM_PARTICLE");
      h_pflow[i]->GetXaxis()->SetBinLabel(5,"UNMATCHED_NEUTRAL_HADRON");
      h_pflow[i]->GetXaxis()->SetBinLabel(6,"LEFTOVER_EM_PARTICLE");
    }

   TCanvas *c3 = new TCanvas("c3","c3",2400,800);
    c3->Divide(8,1);

   TH1I *h_primvtx[6];
   std::string matName3[6] = {"All","z<10cm","matched_jets_to_vtx","c-jets","b-jets","unmatched R"};
   for(int i = 0; i<6;i++){ 
      TString name = "h_primvtx_"+matName3[i];
      h_primvtx[i]= new TH1I(name,name,3,-0.5,2.5);
      h_primvtx[i]->GetXaxis()->SetBinLabel(1,"SVTX_MBD");
      h_primvtx[i]->GetXaxis()->SetBinLabel(2,"SVTX");
      h_primvtx[i]->GetXaxis()->SetBinLabel(3,"MBD");
   }

   TH1I *h_n_vtx = new TH1I("h_n_vtx","number of primary vertices in event",5,0,5);
   TH1I *h_n_vtx_jet = new TH1I("h_n_vtx_jet","number of primary vertices inside jet",5,0,5);

   // Read a TriggerInfo object from the tree entries:
   // Now iterate through the TTree entries and fill a histogram.


   // Check number of events
   int nentries = tc->GetEntries();
   std::cout<<"events "<<nentries<<std::endl;

      // Create a new ROOT file
   TString outfile = outPath + "HF_matched_jets.root";
   TFile *file = new TFile(outfile, "RECREATE");

   std::cout<<"Writting to: "<<outfile<<std::endl;

   // Create a new TTree
   TTree *tree = new TTree("Data", "A tree with various branches");

   // Define variables for branches
   float id;
   float vertex_x, vertex_y, vertex_z;
   float vertex_x_unc, vertex_y_unc, vertex_z_unc;
   float vertex_chisq;
   int vertex_ndf;

   float reco_area;
   int reco_num_ChConstituents;
   float reco_px, reco_py, reco_pz, reco_pt, reco_eta, reco_phi, reco_m, reco_e;
   float truth_area;
   double reco_sdxy_1N, reco_sdxy_2N, reco_sdxy_3N, reco_sdxy_4N;
   int truth_num_ChConstituents;
   float truth_px, truth_py, truth_pz, truth_pt, truth_eta, truth_phi, truth_m, truth_e;
   int truth_flavour_hadron, truth_flavour_quark;

   // Define vectors for leaves
   std::vector<float> track_e, track_eta, track_phi, track_px, track_py, track_pz, track_pt;
   std::vector<int> track_charge;
   std::vector<float> track_DCA_xy, track_DCA_xy_unc, track_sDCA_xy, track_DCA3d, track_sDCA3d;
   std::vector<int> track_n_mvtx, track_n_intt, track_n_tpc;
   std::vector<float> track_chisq;
   std::vector<int> track_ndf;

   // Create branches
   tree->Branch("vertex_x", &vertex_x, "vertex_x/F");
   tree->Branch("vertex_y", &vertex_y, "vertex_y/F");
   tree->Branch("vertex_z", &vertex_z, "vertex_z/F");
   tree->Branch("vertex_x_unc", &vertex_x_unc, "vertex_x_unc/F");
   tree->Branch("vertex_y_unc", &vertex_y_unc, "vertex_y_unc/F");
   tree->Branch("vertex_z_unc", &vertex_z_unc, "vertex_z_unc/F");
   tree->Branch("vertex_chisq", &vertex_chisq, "vertex_chisq/F");
   tree->Branch("vertex_ndf", &vertex_ndf, "vertex_ndf/I");
   tree->Branch("id", &id, "id/F");
   tree->Branch("reco_area", &reco_area, "reco_area/F");
   tree->Branch("reco_num_ChConstituents", &reco_num_ChConstituents, "reco_num_ChConstituents/I");
   tree->Branch("reco_px", &reco_px, "reco_px/F");
   tree->Branch("reco_py", &reco_py, "reco_py/F");
   tree->Branch("reco_pz", &reco_pz, "reco_pz/F");
   tree->Branch("reco_pt", &reco_pt, "reco_pt/F");
   tree->Branch("reco_eta", &reco_eta, "reco_eta/F");
   tree->Branch("reco_phi", &reco_phi, "reco_phi/F");
   tree->Branch("reco_m", &reco_m, "reco_m/F");
   tree->Branch("reco_e", &reco_e, "reco_e/F");
   tree->Branch("reco_sdxy_1N", &reco_sdxy_1N, "reco_sdxy_1N/F");
   tree->Branch("reco_sdxy_2N", &reco_sdxy_2N, "reco_sdxy_2N/F");
   tree->Branch("reco_sdxy_3N", &reco_sdxy_3N, "reco_sdxy_3N/F");
   tree->Branch("truth_area", &truth_area, "truth_area/F");
   tree->Branch("truth_num_ChConstituents", &truth_num_ChConstituents, "truth_num_ChConstituents/I");
   tree->Branch("truth_px", &truth_px, "truth_px/F");
   tree->Branch("truth_py", &truth_py, "truth_py/F");
   tree->Branch("truth_pz", &truth_pz, "truth_pz/F");
   tree->Branch("truth_pt", &truth_pt, "truth_pt/F");
   tree->Branch("truth_eta", &truth_eta, "truth_eta/F");
   tree->Branch("truth_phi", &truth_phi, "truth_phi/F");
   tree->Branch("truth_m", &truth_m, "truth_m/F");
   tree->Branch("truth_e", &truth_e, "truth_e/F");
   tree->Branch("truth_flavour_hadron", &truth_flavour_hadron, "truth_flavour_hadron/I");
   tree->Branch("truth_flavour_quark", &truth_flavour_quark, "truth_flavour_quark/I");


   // Create leaves
   tree->Branch("track_e","std::vector<float>", &track_e);
   tree->Branch("track_eta", &track_eta);
   tree->Branch("track_phi", &track_phi);
   tree->Branch("track_px", &track_px);
   tree->Branch("track_py", &track_py);
   tree->Branch("track_pz", &track_pz);
   tree->Branch("track_pt", &track_pt);
   tree->Branch("track_charge", &track_charge);
   tree->Branch("track_DCA_xy", &track_DCA_xy);
   tree->Branch("track_DCA_xy_unc", &track_DCA_xy_unc);
   tree->Branch("track_sDCA_xy", &track_sDCA_xy);
   tree->Branch("track_DCA3d", &track_DCA3d);
   tree->Branch("track_sDCA3d", &track_sDCA3d);
   tree->Branch("track_n_mvtx", &track_n_mvtx);
   tree->Branch("track_n_intt", &track_n_intt);
   tree->Branch("track_n_tpc", &track_n_tpc);
   tree->Branch("track_chisq", &track_chisq);
   tree->Branch("track_ndf", &track_ndf);

   //loop over events
   while (reader.Next()) {
      if (!CheckValue(*jet_container_)) return false;
      printProgress(reader.GetCurrentEntry(),nentries);

      //vectors to hold jet ID for matching
      std::vector<int> matchedR;
      std::vector<int> matchedT;
      std::vector<int> JetIDR;
      std::vector<int> JetIDT;

      //if jet does not pass a selection it will not reach here and then can have single jet with id 1 while missing id 0
      //this is a map between jetid and vector position
      std::map<int,int> JetIDR_map;
      std::map<int,int> JetIDT_map;

      //IDs of reco jets
      const auto& recojets = (**jet_container_).recojets;
      for (size_t i = 0; i < recojets.size(); i++) {
         const auto& reco_jet = recojets[i];
         if(reco_jet.pt < minptR || reco_jet.pt > maxptR) continue;
         if(std::abs(reco_jet.eta) > 1.1-jetR) continue;
         if (reco_jet.area < minArea) continue;

         JetIDR.push_back(reco_jet.id);
         JetIDR_map.insert(std::pair<int, int>(reco_jet.id, i));  

         h_reco_all->Fill(reco_jet.pt);
         h_eta_all->Fill(reco_jet.eta);
         h_phi_all->Fill(reco_jet.phi);
         for (auto chtrk : reco_jet.chConstituents){
            h_phi_track->Fill(chtrk.phi);
            h_eta_track->Fill(chtrk.eta);
         }
      }

      //IDs of truth jet
      const auto& truthjets = (**jet_container_).truthjets;
      for (size_t i = 0; i < truthjets.size(); i++) {
         const auto& truth_jet = truthjets[i];
         if(truth_jet.pt < minptT || truth_jet.pt > maxptT) continue;
         if(std::abs(truth_jet.eta) > 1.1-jetR) continue;
         if(truth_jet.area < minArea) continue;

         JetIDT.push_back(truth_jet.id);
         JetIDT_map.insert(std::pair<int, int>(truth_jet.id, i));

         h_truth_all->Fill(truth_jet.pt);
         h_eta_truth_all->Fill(truth_jet.eta);
         h_phi_truth_all->Fill(truth_jet.phi);
      }

      //main matching loop
      std::vector<std::pair<int,int>> matchedPair;
      for (const auto& reco_jet : (**jet_container_).recojets) {
         if(reco_jet.pt < minptR || reco_jet.pt > maxptR) continue;
         if(std::abs(reco_jet.eta) > 1.1-jetR) continue;
         if (reco_jet.area < minArea) continue;
         for (const auto& truth_jet : (**jet_container_).truthjets) {
            if(truth_jet.pt < minptT || truth_jet.pt > maxptT) continue;
            if(std::abs(truth_jet.eta) > 1.1-jetR) continue;
            if(truth_jet.area < minArea) continue;
         
            const double dEta = reco_jet.eta - truth_jet.eta;
            const double dPhi = reco_jet.phi - truth_jet.phi;
            const double dR   = std::sqrt(dEta*dEta + dPhi*dPhi);
            if (dR > 0.3) continue;

            matchedPair.push_back(std::pair(reco_jet.id,truth_jet.id));
            matchedR.push_back(reco_jet.id);
            matchedT.push_back(truth_jet.id);
            
         }
      }

      //are there unmatched reco jets?
      std::vector<int> unmatchedR;
      std::set_difference(JetIDR.begin(), JetIDR.end(), matchedR.begin(), matchedR.end(), std::inserter(unmatchedR, unmatchedR.begin()));
      //unmatched truth
      std::vector<int> unmatchedT;
      std::set_difference(JetIDT.begin(), JetIDT.end(), matchedT.begin(), matchedT.end(), std::inserter(unmatchedT, unmatchedT.begin()));
      //are there doubly matched jets?
      //2 reco -> 1 truth
      std::set<int> doublymatchedR = findDuplicates(matchedR);
      //truth -> 2 reco
      std::set<int> doublymatchedT = findDuplicates(matchedT);

      // matching stats
      for (const auto& id : matchedPair) {
         // Skip if either side already marked as doubly matched
         if (std::find(doublymatchedR.begin(), doublymatchedR.end(), id.first)  != doublymatchedR.end()) continue;
         if (std::find(doublymatchedT.begin(), doublymatchedT.end(), id.second) != doublymatchedT.end()) continue;

         const int reco_idx  = JetIDR_map.at(id.first);
         const int truth_idx = JetIDT_map.at(id.second);

         const auto& reco_jet  = recojets.at(reco_idx);
         const auto& truth_jet = truthjets.at(truth_idx);

         Flavour flavour = getFlavourHadron(truth_jet);

         h_matching[0]->Fill(0.5);
         if (flavour.isLF)                h_matching[1]->Fill(0.5);
         if (flavour.isC && !flavour.isB) h_matching[2]->Fill(0.5);
         if (flavour.isB)                 h_matching[3]->Fill(0.5);

         h_reco_match->Fill(reco_jet.pt);
         h_truth_match->Fill(truth_jet.pt);

         h_phi_match->Fill(reco_jet.phi);
         h_eta_match->Fill(reco_jet.eta);

         h_phi_truth_match->Fill(truth_jet.phi);
         h_eta_truth_match->Fill(truth_jet.eta);
      }

      for (const auto id : unmatchedR) {
         h_matching[0]->Fill(1.5);
         const int reco_idx = JetIDR_map.at(id);
         const auto& reco_jet = recojets.at(reco_idx);
         h_reco_unmatch->Fill(reco_jet.pt);

         for (const auto& con : reco_jet.chConstituents) {
            h_pflow[1]->Fill(static_cast<int>(con.pflowtype));
            h_phi_track_match->Fill(con.phi);
            h_eta_track_match->Fill(con.eta);
            h_phi_pt_track->Fill(con.pt, con.phi);
         }

         for (const auto& con : reco_jet.neConstituents) {
            h_pflow[1]->Fill(static_cast<int>(con.pflowtype));
         }
      }

      // Unmatched truth jets
      for (const auto id : unmatchedT) {
         const int truth_idx = JetIDT_map.at(id);
         const auto& truth_jet = truthjets.at(truth_idx);

         const Flavour flavour = getFlavourHadron(truth_jet);

         h_matching[0]->Fill(2.5);
         if (flavour.isLF)                h_matching[1]->Fill(2.5);
         if (flavour.isC && !flavour.isB) h_matching[2]->Fill(2.5);
         if (flavour.isB)                 h_matching[3]->Fill(2.5);
      }

      // Doubly matched reco jets (count by associated truth flavour)
      for (const auto reco_id : doublymatchedR) {
         for (const auto& p : matchedPair) {
            if (p.first != reco_id) continue;
            const int truth_idx = JetIDT_map.at(p.second);
            const auto& truth_jet = truthjets.at(truth_idx);

            const Flavour flavour = getFlavourHadron(truth_jet);

            h_matching[0]->Fill(3.5);
            if (flavour.isLF)                h_matching[1]->Fill(3.5);
            if (flavour.isC && !flavour.isB) h_matching[2]->Fill(3.5);
            if (flavour.isB)                 h_matching[3]->Fill(3.5);
         }
      }

      // Doubly matched truth jets
      for (const auto truth_id : doublymatchedT) {
         for (const auto& p : matchedPair) {
            if (p.second != truth_id) continue;

            const int truth_idx = JetIDT_map.at(p.second);
            const auto& truth_jet = truthjets.at(truth_idx);

            const Flavour flavour = getFlavourHadron(truth_jet);

            h_matching[0]->Fill(4.5);
            if (flavour.isLF)                h_matching[1]->Fill(4.5);
            if (flavour.isC && !flavour.isB) h_matching[2]->Fill(4.5);
            if (flavour.isB)                 h_matching[3]->Fill(4.5);
         }
      }

  
         //Main analysis loop
         int iid = 0;
         for (auto truth_jet : (**jet_container_).truthjets){
            for (auto reco_jet : (**jet_container_).recojets){            
               //find matched combination
               if (std::find(matchedPair.begin(), matchedPair.end(), std::pair(reco_jet.id,truth_jet.id)) == matchedPair.end()) continue;
               //reject doubly matched reco jets  
               if(std::find(doublymatchedR.begin(), doublymatchedR.end(),reco_jet.id) != doublymatchedR.end()){
                  continue;
               } 
               //reject doubly matched truth jets
               if(std::find(doublymatchedT.begin(), doublymatchedT.end(),truth_jet.id) != doublymatchedT.end()){
                  continue;
               } 

               h_jet_area->Fill(truth_jet.area, reco_jet.area);
               
               vertex_x = (**jet_container_).primaryVertex.x;
               vertex_y = (**jet_container_).primaryVertex.y;
               vertex_z = (**jet_container_).primaryVertex.z;
               vertex_x_unc = (**jet_container_).primaryVertex.x_unc;
               vertex_y_unc = (**jet_container_).primaryVertex.y_unc;
               vertex_z_unc = (**jet_container_).primaryVertex.z_unc;
               vertex_chisq = (**jet_container_).primaryVertex.chisq;
               vertex_ndf = (**jet_container_).primaryVertex.ndf;
               id = iid;
               iid++;

               reco_area = reco_jet.area;
               reco_num_ChConstituents = reco_jet.num_ChConstituents;
               reco_px = reco_jet.px; 
               reco_py = reco_jet.py; 
               reco_pz = reco_jet.pz; 
               reco_pt = reco_jet.pt; 
               reco_eta = reco_jet.eta; 
               reco_phi = reco_jet.phi; 
               reco_m = reco_jet.m; 
               reco_e = reco_jet.e;
               truth_area = truth_jet.area;
               truth_num_ChConstituents = truth_jet.num_ChConstituents;
               truth_px = truth_jet.px; 
               truth_py = truth_jet.py; 
               truth_pz = truth_jet.pz; 
               truth_pt = truth_jet.pt; 
               truth_eta = truth_jet.eta; 
               truth_phi = truth_jet.phi; 
               truth_m = truth_jet.m; 
               truth_e = truth_jet.e; 

               Flavour flh = getFlavourHadron(truth_jet);
               if(flh.isB) truth_flavour_hadron = 2;
               else if(flh.isC) truth_flavour_hadron = 1;
               else truth_flavour_hadron = 0;

               Flavour flq = getFlavourQuark(truth_jet);
               if(flq.isB) truth_flavour_quark = 2;
               else if(flq.isC) truth_flavour_quark = 1;
               else truth_flavour_quark = 0;


               track_e.clear();
               track_eta.clear();
               track_phi.clear();
               track_px.clear();
               track_py.clear();
               track_pz.clear();
               track_pt.clear();
               track_charge.clear();
               track_DCA_xy.clear();
               track_DCA_xy_unc.clear();
               track_sDCA_xy.clear();
               track_DCA3d.clear();
               track_sDCA3d.clear();
               track_n_mvtx.clear();
               track_n_intt.clear();
               track_n_tpc.clear();
               track_chisq.clear();
               track_ndf.clear();
                  
               std::vector<double> sDCA_cut;
               
               for( auto chtrk : reco_jet.chConstituents){
                  h_dca_xy->Fill(chtrk.pt,chtrk.DCA_xy);
                  h_dca_xy_unc->Fill(chtrk.pt,chtrk.DCA_xy_unc);
                  h_nmvtx->Fill(chtrk.pt,chtrk.n_mvtx);
                  h_nintt->Fill(chtrk.pt,chtrk.n_intt);
                  h_ntpc->Fill(chtrk.pt,chtrk.n_tpc);
                  h_chi2ndof->Fill(chtrk.pt,chtrk.chisq/chtrk.ndf);


                  track_e.push_back(chtrk.e);
                  track_eta.push_back(chtrk.eta);
                  track_phi.push_back(chtrk.phi);
                  track_px.push_back(chtrk.pt * TMath::Cos(chtrk.phi));
                  track_py.push_back(chtrk.pt * TMath::Sin(chtrk.phi));
                  track_pz.push_back(chtrk.pt * TMath::SinH(chtrk.eta));
                  track_pt.push_back(chtrk.pt);
                  track_charge.push_back(chtrk.charge);
                  track_DCA_xy.push_back(chtrk.DCA_xy);
                  track_DCA_xy_unc.push_back(chtrk.DCA_xy_unc);
                  track_sDCA_xy.push_back(chtrk.sDCA_xy);
                  track_DCA3d.push_back(chtrk.DCA3d);
                  track_sDCA3d.push_back(chtrk.sDCA3d);
                  track_n_mvtx.push_back(chtrk.n_mvtx);
                  track_n_intt.push_back(chtrk.n_intt);
                  track_n_tpc.push_back(chtrk.n_tpc);
                  track_chisq.push_back(chtrk.chisq);
                  track_ndf.push_back(chtrk.ndf); 
               }

               double reco_sdxy_1N = -999;
               double reco_sdxy_2N = -999;
               double reco_sdxy_3N = -999;
               double reco_sdxy_4N = -999;

               //sort from greater to lowest
               std::nth_element(sDCA_cut.begin(), sDCA_cut.begin()+1, sDCA_cut.end(), std::greater<double>());

               //most displaced track
               if(sDCA_cut.size() >= 1){
                  reco_sdxy_1N = *(sDCA_cut.begin());
                  if (flh.isLF) h_sDCA[1][0]->Fill(reco_sdxy_1N);
                  if (flh.isC & !flh.isB) h_sDCA[1][1]->Fill(reco_sdxy_1N);
                  if (flh.isB) h_sDCA[1][2]->Fill(reco_sdxy_1N);   
               } 
               //secnd most displaced track
               if(sDCA_cut.size() >= 2){
                  reco_sdxy_2N = *(sDCA_cut.begin()+1);
                  if (flh.isLF) h_sDCA[1][0]->Fill(reco_sdxy_2N);
                  if (flh.isC & !flh.isB) h_sDCA[1][1]->Fill(reco_sdxy_2N);
                  if (flh.isB) h_sDCA[1][2]->Fill(reco_sdxy_2N);   
               } 
               //third most displaced track
               if(sDCA_cut.size() >= 3){
                  reco_sdxy_3N = *(sDCA_cut.begin()+2);
                  if (flh.isLF) h_sDCA[1][0]->Fill(reco_sdxy_3N);
                  if (flh.isC & !flh.isB) h_sDCA[1][1]->Fill(reco_sdxy_3N);
                  if (flh.isB) h_sDCA[1][2]->Fill(reco_sdxy_3N);   
               } 
               //fourth most dispalced track
               if(sDCA_cut.size() >= 4){
                  reco_sdxy_4N = *(sDCA_cut.begin()+3);
                  if (flh.isLF) h_sDCA[1][0]->Fill(reco_sdxy_4N);
                  if (flh.isC & !flh.isB) h_sDCA[1][1]->Fill(reco_sdxy_4N);
                  if (flh.isB) h_sDCA[1][2]->Fill(reco_sdxy_4N);   
               } 

               tree->Fill();
            }
         }
      } // TTree entry / event loop

   
      TDirectory *qadir = file->mkdir("QA_histo");
      qadir->cd();
      h_reco_all->Write();
      h_truth_all->Write();
      h_reco_unmatch->Write();
      h_reco_match->Write();
      h_truth_match->Write();
      h_phi_all->Write();
      h_phi_match->Write();
      h_eta_all->Write();
      h_eta_match->Write();
      h_phi_truth_all->Write();
      h_phi_truth_match->Write();
      h_eta_truth_all->Write();
      h_eta_truth_match->Write();
      h_phi_track->Write();
      h_eta_track->Write();
      h_phi_track_match->Write();
      h_eta_track_match->Write();
      h_phi_pt_track->Write();
      h_dca_xy->Write();
      h_dca_xy_unc->Write();
      h_nmvtx->Write();
      h_nintt->Write();
      h_ntpc->Write();
      h_chi2ndof->Write();
      for(int i = 0; i<5;i++){ 
         for(int j = 0; j<3;j++){ 
            h_sDCA[i][j]->Write();
         }
      }
      for(int i = 0; i<4;i++){ 
         h_matching[i]->Write();
      }
      for(int i = 0; i<4;i++){ 
         h_pflow[i]->Write();
      }
      for(int i = 0; i<6;i++){ 
         h_primvtx[i]->Write();
      }
      h_n_vtx->Write();
      h_n_vtx_jet->Write();
      h_jet_area->Write();

      file->cd();
      tree->Write("Data", TObject::kOverwrite);
      file->Close();
      return true;
   }

   Flavour getFlavourHadron(FullJetFinder::TruthJets truth_jet){
      Flavour flavour = {false, false, false};
      if(!(truth_jet.constituents_PDG_ID.empty())){
         for(auto iPDGid : truth_jet.constituents_PDG_ID){
            if(TString((TDatabasePDG::Instance()->GetParticle(iPDGid))->ParticleClass()) == "CharmedMeson" || TString((TDatabasePDG::Instance()->GetParticle(iPDGid))->ParticleClass()) == "CharmedBaryon"){
               flavour.isC = true;    
            }
            if(TString((TDatabasePDG::Instance()->GetParticle(iPDGid))->ParticleClass()) == "B-Meson" || TString((TDatabasePDG::Instance()->GetParticle(iPDGid))->ParticleClass()) == "B-Baryon"){
               flavour.isB = true;
            }
         }
      }
      else{
         flavour.isLF = true;
      }
      return flavour;
   } 


   Flavour getFlavourQuark(FullJetFinder::TruthJets truth_jet)
   {
   Flavour flavour = {false, false, false};
   if (!truth_jet.constituents_origin_quark.empty()) {
      for (const auto& q : truth_jet.constituents_origin_quark) {
         const int apdg = std::abs(q.pdgid);
         if (apdg == 4) {          // charm quark
         flavour.isC = true;
         } 
         if (apdg == 5) {   // bottom quark
         flavour.isB = true;
         }
      }
   }
   else {
      flavour.isLF = true;
   }
   return flavour;
   }

   std::set<int> findDuplicates(std::vector<int> vec){
      std::set<int> duplicates;
      std::sort(vec.begin(), vec.end());
      std::set<int> distinct(vec.begin(), vec.end());
      std::set_difference(vec.begin(), vec.end(), distinct.begin(), distinct.end(),
      std::inserter(duplicates, duplicates.end()));
      return duplicates;
   }

   void printProgress(int cur, int total){  
      if((cur % (total/100))==0){
         float frac = float(cur)/float(total) + 0.01;
         int barWidth = 70;
         std::cout << "[";
         int pos = barWidth * frac;
         for (int i = 0; i < barWidth; ++i) {
            if (i < pos) std::cout << "=";
            else if (i == pos) std::cout << ">";
            else std::cout << " ";
         }
         std::cout << "] " << int(frac * 100.0) << " %\r";
         std::cout.flush();
         if(cur >= total*0.99) std::cout<<std::endl;
      }
   }
