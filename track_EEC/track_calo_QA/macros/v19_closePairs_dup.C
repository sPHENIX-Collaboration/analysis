#include <TFile.h>
#include <TH3.h>
#include <TH1.h>
#include <cstdio>
#include <vector>
// pair R_L shape: pairs at R_L in small bins / pairs at R_L 0.1-0.2 (unweighted), stage 0 and stage 5, data, sim jets, truth
const char *D = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v19/merged/";
TH3 *sumS(const char *n)
{
  const char *sn[6] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50"};
  TH3 *s = nullptr;
  for (int i = 0; i < 6; i++)
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", D, sn[i]));
    double w = 1 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    auto *h = (TH3 *) f->Get(n);
    if (!s) { s = (TH3 *) h->Clone(Form("%s_s", n)); s->SetDirectory(0); s->Reset(); }
    s->Add(h, w);
  }
  return s;
}
void v19_closePairs_dup()
{
  auto *fd = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", D));
  auto *hd = (TH3 *) fd->Get("h19_pairRL"), *hs = sumS("h19_pairRL"), *ht = sumS("h19_truthRL");
  auto *nd = (TH1 *) fd->Get("h19_nJet");
  double edges[] = {0.01, 0.0134, 0.02, 0.03, 0.05, 0.1, 0.2, 0.4};
  auto row = [&](const char *lab, TH3 *h, int ylo, int z, double nj)
  {
    auto *p = h->ProjectionX(Form("p%p%d%d", (void *) h, ylo, z), ylo, ylo, z + 1, z + 1);
    double ref = p->Integral(p->FindBin(0.1 + 1e-6), p->FindBin(0.2 - 1e-6));
    printf("  %-26s", lab);
    for (int i = 0; i < 7; i++) printf(" %7.3f", p->Integral(p->FindBin(edges[i] + 1e-6), p->FindBin(edges[i + 1] - 1e-6)) / ref);
    printf("   ref/jet %.3f\n", nj > 0 ? ref / nj : 0);
  };
  printf("pairs in R_L bins (<0.0134, -0.02, -0.03, -0.05, -0.1, -0.2, -0.4) / pairs at 0.1-0.2 (unweighted)\n");
  const char *jbn[4] = {"10-15", "15-20", "20-30", ">=30"};
  for (int jb = 0; jb < 3; jb++)
  {
    printf("reco jet raw %s\n", jbn[jb]);
    row("data probe pairs s0", hd, 1, jb, nd->GetBinContent(jb + 1));
    row("data track pairs s5", hd, 6, jb, nd->GetBinContent(jb + 1));
    row("sim probe pairs s0", hs, 1, jb, 0);
    row("sim track pairs s5", hs, 6, jb, 0);
    row("sim truth pairs (reco bin)", ht, 1, 5 + jb, 0);
    row("sim truth both 1:1 matched", ht, 3, 5 + jb, 0);
  }
}
