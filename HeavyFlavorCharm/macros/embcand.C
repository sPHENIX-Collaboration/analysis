// embcand.C: the candidates (DecayTree) of two KFParticle files in an event range, compared by event number, mother mass and pT.
// Used by scripts/emb.sh test to compare a test chunk (a) with the chunk of an earlier sample (b). Run interpreted.
void embcand(const char* a, const char* b, long lo, long hi)
{
  std::vector<std::array<double, 3>> v[2];
  const char* f[2] = {a, b};
  for (int i = 0; i < 2; i++)
  {
    TFile* F = TFile::Open(f[i]);
    TTree* t = F ? (TTree*) F->Get("DecayTree") : nullptr;
    if (!t)
    {
      printf("EMBCAND %s: no DecayTree (no candidate)\n", i ? "B" : "A");
      continue;
    }
    TString mn = "", pn = "";
    for (auto* br : *t->GetListOfBranches())
    {
      TString n = br->GetName();
      if (n.Contains("track") || n.Contains("phi_")) continue;
      if (n.EndsWith("_mass") && mn == "") mn = n;
      if (n.EndsWith("_pT") && pn == "") pn = n;
    }
    if (mn == "" || pn == "" || !t->GetBranch("eventNumber"))
    {
      printf("EMBCAND %s: no mother mass, pT or eventNumber branch\n", i ? "B" : "A");
      continue;
    }
    t->SetEstimate(t->GetEntries() + 1);
    const Long64_t n = t->Draw("eventNumber:" + mn + ":" + pn, Form("eventNumber >= %ld && eventNumber <= %ld", lo, hi), "goff");
    for (Long64_t k = 0; k < n; k++) v[i].push_back({t->GetV1()[k], t->GetV2()[k], t->GetV3()[k]});
    if (i == 0) printf("EMBCAND branches %s %s\n", mn.Data(), pn.Data());
  }
  int nm = 0;
  for (auto& x : v[0])
    for (auto& y : v[1])
      if (x[0] == y[0] && fabs(x[1] - y[1]) < 1e-5 && fabs(x[2] - y[2]) < 1e-4)
      {
        nm++;
        break;
      }
  printf("EMBCAND events %ld-%ld | candidates A %zu, B %zu | A found in B (same event, mass within 1e-5, pT within 1e-4) %d\n", lo, hi,
         v[0].size(), v[1].size(), nm);
}
