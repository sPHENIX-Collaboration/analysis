#include <TFile.h>
#include <TH3.h>
#include <TH1.h>
#include <cstdio>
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
void v19_closePairs_dup2()
{
  auto *fd = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", D));
  TH3 *H[2][2] = {{(TH3 *) fd->Get("h19_pairRL"), (TH3 *) fd->Get("h19_pairShare")}, {sumS("h19_pairRL"), sumS("h19_pairShare")}};
  double edges[] = {0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.4};
  printf("EEC-weighted pairs: stage5/stage0 in R_L bins (<0.02,-0.03,-0.05,-0.1,-0.2,-0.4), all jet bins 10-30\n");
  for (int s = 0; s < 2; s++)
  {
    auto *h = H[s][0];
    double n[6] = {0}, d[6] = {0}, n0[6] = {0}, d0[6] = {0};
    for (int jb = 0; jb < 3; jb++)
    {
      auto *p5 = h->ProjectionX(Form("a%d%d", s, jb), 6, 6, 5 + jb, 5 + jb), *p0 = h->ProjectionX(Form("b%d%d", s, jb), 1, 1, 5 + jb, 5 + jb);
      auto *q5 = h->ProjectionX(Form("c%d%d", s, jb), 6, 6, 1 + jb, 1 + jb), *q0 = h->ProjectionX(Form("e%d%d", s, jb), 1, 1, 1 + jb, 1 + jb);
      for (int i = 0; i < 6; i++)
      {
        int a = p5->FindBin(edges[i] + 1e-6), b = p5->FindBin(edges[i + 1] - 1e-6);
        n[i] += p5->Integral(a, b); d[i] += p0->Integral(a, b); n0[i] += q5->Integral(a, b); d0[i] += q0->Integral(a, b);
      }
    }
    printf("  %s weighted  :", s ? "sim " : "data");
    for (int i = 0; i < 6; i++) printf(" %.3f", n[i] / d[i]);
    printf("\n  %s unweighted:", s ? "sim " : "data");
    for (int i = 0; i < 6; i++) printf(" %.3f", n0[i] / d0[i]);
    printf("\n");
  }
  // pairShare: z = ((sh*3+out)*3+pc)*4+jb. Fine cell |dphi|<0.05, |deta|<0.1 vs |dphi| 0.6-2 any deta
  printf("\npairShare (all pc, jb): in cell |dphi|<0.05,|deta|<0.1 / reference |dphi| 0.6-2\n");
  for (int s = 0; s < 2; s++)
  {
    auto *h = H[s][1];
    auto cnt = [&](int sh, int out, int x1, int x2, int y1, int y2)
    {
      double v = 0;
      for (int pc = 0; pc < 3; pc++)
        for (int jb = 0; jb < 4; jb++)
        {
          int z = ((sh * 3 + out) * 3 + pc) * 4 + jb + 1;
          v += h->Integral(x1, x2, y1, y2, z, z);
        }
      return v;
    };
    for (int cell = 0; cell < 3; cell++)
    {
      int x1 = cell == 0 ? 1 : (cell == 1 ? 2 : 13), x2 = cell == 0 ? 1 : (cell == 1 ? 6 : 40), y1 = 1, y2 = cell == 2 ? 8 : 1;
      double all = 0, both = 0, shAll = 0, shBoth = 0, one = 0, shOne = 0;
      for (int sh = 0; sh < 2; sh++)
        for (int out = 0; out < 3; out++)
        {
          double v = cnt(sh, out, x1, x2, y1, y2);
          all += v;
          if (out == 0) both += v;
          if (out == 1) one += v;
          if (sh) { shAll += v; if (out == 0) shBoth += v; if (out == 1) shOne += v; }
        }
      const char *cn[3] = {"|dphi|<0.05,|deta|<0.1", "|dphi|0.05-0.3,|deta|<0.1", "|dphi|0.6-2 all deta"};
      printf("  %s %-28s P(both)=%.3f P(one)=%.3f  shared frac %.3f  P(both|shared)=%.3f P(both|not)=%.3f  frac of both-kept pairs that share %.3f\n",
             s ? "sim " : "data", cn[cell], both / all, one / all, shAll / all, shAll > 0 ? shBoth / shAll : 0, (both - shBoth) / (all - shAll), shBoth / both);
    }
  }
}
