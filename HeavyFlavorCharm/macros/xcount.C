// [hf-p007] xcount.C: per run/part, nEventsProcessed and EventInfo entries (all 34), D+ entries, from Xin's merged files
void xcount(const char* dir) {
  TSystemDirectory d("d", dir); double sE = 0, sN = 0, sD = 0;
  std::vector<TString> f; for (auto o : *d.GetListOfFiles()) { TString n = o->GetName(); if (n.BeginsWith("KFP_EventInfo_run")) f.push_back(n); } std::sort(f.begin(), f.end());
  for (auto& n : f) { TFile F(Form("%s/%s", dir, n.Data())); auto* p = (TParameter<Long64_t>*) F.Get("nEventsProcessed"); TTree* t = (TTree*) F.Get("EventInfo");
    TString nd = n; nd.ReplaceAll("EventInfo", "Dplus"); TFile G(Form("%s/%s", dir, nd.Data())); TTree* g = G.IsZombie() ? nullptr : (TTree*) G.Get("DecayTree"); auto* pd = G.IsZombie() ? nullptr : (TParameter<Long64_t>*) G.Get("nEventsProcessed");
    const double ne = p ? p->GetVal() : -1, nt = t ? t->GetEntries() : -1, nd2 = g ? g->GetEntries() : -1;
    printf("XC %s nEvP %.0f EventInfo %.0f DplusNevP %lld Dplus %.0f\n", n.Data(), ne, nt, pd ? pd->GetVal() : -1LL, nd2); sE += ne; sN += nt; sD += nd2; }
  printf("XC TOTAL files %zu nEventsProcessed %.0f EventInfo entries %.0f Dplus candidates %.0f\n", f.size(), sE, sN, sD); }
