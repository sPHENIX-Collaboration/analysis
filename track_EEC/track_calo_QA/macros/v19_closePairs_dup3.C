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
void v19_closePairs_dup3()
{
  auto *fd = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", D));
  TH3 *H[2] = {(TH3 *) fd->Get("h19_pairQ"), sumS("h19_pairQ")};
  // z = (like*2 + at5)*4 + jb
  for (int s = 0; s < 2; s++)
    for (int like = 0; like < 2; like++)
    {
      auto c = [&](int at5, int x1, int x2, int y1, int y2)
      {
        double v = 0;
        for (int jb = 0; jb < 4; jb++) { int z = (like * 2 + at5) * 4 + jb + 1; v += H[s]->Integral(x1, x2, y1, y2, z, z); }
        return v;
      };
      double s0a = c(0, 1, 1, 1, 1), s5a = c(1, 1, 1, 1, 1), s0b = c(0, 2, 6, 1, 1), s5b = c(1, 2, 6, 1, 1), s0r = c(0, 13, 40, 1, 8), s5r = c(1, 13, 40, 1, 8);
      printf("%s %-6s stage-0 pairs in |dphi|<0.05,|deta|<0.1 per ref pair %.4f; S5: cell %.3f, |dphi|0.05-0.3 %.3f, ref %.3f\n", s ? "sim " : "data",
             like ? "like" : "unlike", s0a / s0r, s5a / s0a, s5b / s0b, s5r / s0r);
    }
}
