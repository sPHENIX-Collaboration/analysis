// embcands.C: the candidates (DecayTree) of pairs of KFParticle files compared by event number, mother mass and pT, summed over a list.
// List lines: "<file A> <file B>" ("-" = no file). Used by scripts/emb.sh compare (A = chunk of this package, B = chunk of an earlier sample).
// Run interpreted.
static bool embcands_read(const std::string& f, std::vector<std::array<double, 3>>& v)
{
  v.clear();
  if (f == "-") return false;
  TFile* F = TFile::Open(f.c_str());
  if (!F || F->IsZombie()) return false;
  TTree* t = (TTree*) F->Get("DecayTree");
  if (t && t->GetEntries() > 0)
  {
    TString mn = "", pn = "";
    for (auto* br : *t->GetListOfBranches())
    {
      TString n = br->GetName();
      if (n.Contains("track") || n.Contains("phi_")) continue;
      if (n.EndsWith("_mass") && mn == "") mn = n;
      if (n.EndsWith("_pT") && pn == "") pn = n;
    }
    t->SetEstimate(t->GetEntries() + 1);
    const Long64_t n = t->Draw("eventNumber:" + mn + ":" + pn, "", "goff");
    for (Long64_t k = 0; k < n; k++) v.push_back({t->GetV1()[k], t->GetV2()[k], t->GetV3()[k]});
  }
  F->Close();
  return true;
}

void embcands(const char* list)
{
  std::ifstream in(list);
  std::string a, b;
  long np = 0, nfa = 0, nfb = 0, na = 0, nb = 0, nc = 0, ndiff = 0, nshown = 0;
  std::vector<std::array<double, 3>> va, vb;
  while (in >> a >> b)
  {
    np++;
    nfa += embcands_read(a, va);
    nfb += embcands_read(b, vb);
    std::vector<char> used(vb.size(), 0);
    long c = 0;
    for (auto& x : va)
      for (size_t j = 0; j < vb.size(); j++)
        if (!used[j] && x[0] == vb[j][0] && fabs(x[1] - vb[j][1]) < 1e-5 && fabs(x[2] - vb[j][2]) < 1e-4)
        {
          used[j] = 1;
          c++;
          break;
        }
    na += va.size();
    nb += vb.size();
    nc += c;
    if (c != (long) va.size() || c != (long) vb.size())
    {
      ndiff++;
      if (nshown++ < 5)
        printf("EMBCANDS differing pair: A %zu B %zu common %ld | %s\n", va.size(), vb.size(), c, a.substr(a.rfind('/') + 1).c_str());
    }
  }
  printf("EMBCANDS pairs %ld (files read: A %ld, B %ld) | candidates A %ld, B %ld | in both (same event, mass within 1e-5, pT within 1e-4) %ld | only in A %ld | only in B %ld | pairs with a difference %ld\n",
         np, nfa, nfb, na, nb, nc, na - nc, nb - nc, ndiff);
}
