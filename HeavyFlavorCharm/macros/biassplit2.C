// [hf-p007] biassplit2.C: daughter momentum bias (pT_reco/pT_true - 1, loose-matched) by species (pid from trkdiag2) and charge, vs pT and z side
void biassplit2(const char* f, const char* tag) {
  TTree* d = (TTree*) TFile::Open(f)->Get("d"); TH1D h("h", "", 600, -0.3, 0.3);
  const char* base = "abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3&&pt>=0.5&&pt<10";
  const int P[4] = {-321, 321, -211, 211}; const char* PN[4] = {"K-", "K+", "pi-", "pi+"};
  const char* CL[5] = {"1", "pt<1", "pt>=1&&pt<3", "pt>=3", "z<0"}; const char* CN[5] = {"all", "pT 0.5-1", "pT 1-3", "pT 3-10", "z<0"};
  for (int c = 0; c < 5; c++) for (int p = 0; p < 4; p++) { d->Draw("rat-1>>h", Form("%s&&%s&&pid==%d", base, CL[c], P[p]), "goff");
      printf("BSP2 %-8s %-9s %-4s N %5.0f mean %+.4f +- %.4f rms %.4f\n", tag, CN[c], PN[p], h.GetEntries(), h.GetMean(), h.GetMeanError(), h.GetRMS()); }
  for (int p = 0; p < 4; p++) { d->Draw("matched>>h2(2,0,2)", Form("pid==%d&&pt>=0.5&&pt<10", P[p]), "goff"); TH1* m = (TH1*) gDirectory->Get("h2");
    printf("BSP2 %-8s matched %-4s N %5.0f frac %.3f\n", tag, PN[p], m->GetEntries(), m->GetMean()); } }
