// v22 closure: trackJetEEC (MBD-closest vertex instance, requirement r = 2 = v21 good jet) vs trackCaloQA v21 h21_eecRL
// from the same job (WITHQA=1). Unweighted pair counts per R_L bin must agree exactly for T0 and T1 in the raw bins
// 10-15, 15-20, 20-30, >= 30; good-jet counts are compared with h19_nJet bins 0-3.
//   root -b -q 'v22_closure.C("qa.root", "eec_mbdVtx.root")'
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>

#include <cmath>
#include <iostream>

void v22_closure(const char *qaFile, const char *eecFile)
{
  TFile fq(qaFile), fe(eecFile);
  auto *q = (TH3D *) fq.Get("h21_eecRL");
  auto *qn = (TH1D *) fq.Get("h19_nJet");
  auto *e = (TH3D *) fe.Get("h22_eecRaw");
  auto *en = (TH2D *) fe.Get("h22_nJetRaw");
  if (!q || !e || !qn || !en)
  {
    std::cout << "missing histograms" << std::endl;
    return;
  }
  // trackJetEEC raw edges {5, 10, 15, 20, 25, 30, 40, 60, 200}: bins 1..8; v21 jb 0..3 = raw 10-15, 15-20, 20-30, >= 30
  const int lo[4] = {2, 3, 4, 6}, hi[4] = {2, 3, 5, 8};
  const int r = 2;
  double maxDiff = 0;
  for (int jb = 0; jb < 4; jb++)
  {
    double nE = 0;
    for (int b = lo[jb]; b <= hi[jb]; b++) nE += en->GetBinContent(b, r + 1);
    std::cout << "jb " << jb << ": good jets trackCaloQA " << qn->GetBinContent(jb + 1) << ", trackJetEEC " << nE << std::endl;
    for (int v = 0; v < 2; v++)
    {
      double sQ = 0, sE = 0, d = 0;
      for (int x = 1; x <= q->GetNbinsX(); x++)
      {
        const double a = q->GetBinContent(x, v * 2 + 1, jb + 1);
        double b = 0;
        for (int z = lo[jb]; z <= hi[jb]; z++) b += e->GetBinContent(x, (v * 3 + r) * 2 + 1, z);
        sQ += a;
        sE += b;
        d = std::max(d, std::abs(a - b));
      }
      maxDiff = std::max(maxDiff, d);
      std::cout << "   T" << v << " pairs: trackCaloQA " << sQ << ", trackJetEEC " << sE << ", max |diff| per R_L bin " << d << std::endl;
    }
  }
  std::cout << (maxDiff == 0 ? "CLOSURE OK: identical unweighted pair counts" : "CLOSURE FAILED") << std::endl;
}
