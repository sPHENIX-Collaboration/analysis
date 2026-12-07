// checkTrackTag.C: test a jet requirement of >= 1 track (pT > 0.5 GeV) in the cone at a given cumulative cut level,
// data vs PYTHIA8 (jet samples, and jet samples + full MB), from the v18 per-jet trees (jet17).
// Levels (nLvl[8]): 0 all, 1 crossing 0, 2 selected vertex, 3 DCA, 4 nINTT>=1, 5 nMVTX>=2, 6 nTPC>=25, 7 quality (= all cuts).
// Prints, per calibrated-pT bin: tag efficiency by sample and by Si class, and all-cut tracks per jet data/sim for tagged jets.
//   root -l -b -q 'checkTrackTag.C+'
#include <TFile.h>
#include <TH1.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <vector>

namespace ctt
{
const char *kDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
const std::vector<double> kB = {14, 16, 18, 20, 23, 30, 40};
const int kNB = 6;
struct J
{
  float calPt, rawPt, w;
  int siDef, nLvl[8];
  bool mb;
};
void read(const char *fn, double norm, bool isMB, std::vector<J> &out)
{
  auto *f = TFile::Open(fn);
  auto *t = (TTree *) f->Get("jet17");
  t->SetBranchStatus("*", 0);
  for (auto *b : {"calPt", "rawPt", "w", "siDef", "nLvl"}) t->SetBranchStatus(b, 1);
  J j{};
  t->SetBranchAddress("calPt", &j.calPt);
  t->SetBranchAddress("rawPt", &j.rawPt);
  t->SetBranchAddress("w", &j.w);
  t->SetBranchAddress("siDef", &j.siDef);
  t->SetBranchAddress("nLvl", j.nLvl);
  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; i++)
  {
    t->GetEntry(i);
    if (j.calPt < kB.front() || j.calPt >= kB.back()) continue;
    J c = j;
    c.w = norm > 0 ? j.w * norm : 1.0;
    c.mb = isMB;
    out.push_back(c);
  }
  f->Close();
}
int bin(float x)
{
  for (int b = 0; b < kNB; b++)
    if (x >= kB[b] && x < kB[b + 1]) return b;
  return -1;
}
// class: 0 no-charged (no d1, no d2), 1 Si-partner (no d1, d2), 2 Si (d1)
int cls(int s) { return (s & 1) ? 2 : ((s & 2) ? 1 : 0); }
}  // namespace ctt

void checkTrackTag()
{
  using namespace ctt;
  std::vector<J> D, S;
  read(Form("%s/data_Jet10MBD_ana581.root", kDir), -1, false, D);
  for (const char *s : {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"})
  {
    TString fn = Form("%s/simPoly_%s_nopileup.root", kDir, s);
    auto *f = TFile::Open(fn);
    const double N = ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    f->Close();
    read(fn, 1.0 / N, TString(s) == "mb", S);
  }
  printf("data jets %zu, sim jets %zu\n", D.size(), S.size());
  const char *cn[3] = {"no-charged", "Si-partner", "Si"};
  for (int lvl : {2, 3, 7})
  {
    printf("\n===== tag: >= 1 track at level %d (0 all,1 xing0,2 vtx,3 DCA,7 all cuts)\n", lvl);
    printf("calPt   | tag eff data  simJ  simJ+MB | data eff by class (nc, sp, si) | sim+MB eff by class | <Ntrk all-cut> tagged: data  simJ  simJ+MB  d/sJ  d/sJMB | class frac data (nc,sp,si) | nMB\n");
    for (int b = 0; b < kNB; b++)
    {
      double dn = 0, dt = 0, dc[3] = {0}, dct[3] = {0}, dtrk = 0;
      for (auto &j : D)
      {
        if (bin(j.calPt) != b) continue;
        const bool t = j.nLvl[lvl] >= 1;
        const int c = cls(j.siDef);
        dn++, dc[c]++;
        if (t) dt++, dct[c]++, dtrk += j.nLvl[7];
      }
      double sn[2] = {0}, st[2] = {0}, sc[3] = {0}, sct[3] = {0}, strk[2] = {0};
      int nmb = 0;
      for (auto &j : S)
      {
        if (bin(j.calPt) != b) continue;
        const bool t = j.nLvl[lvl] >= 1;
        const int c = cls(j.siDef);
        for (int k = 0; k < 2; k++)
        {
          if (k == 0 && j.mb) continue;
          sn[k] += j.w;
          if (t) st[k] += j.w, strk[k] += j.w * j.nLvl[7];
        }
        sc[c] += j.w;
        if (t) sct[c] += j.w;
        if (j.mb) nmb++;
      }
      const double md = dtrk / dt, m0 = strk[0] / st[0], m1 = strk[1] / st[1];
      printf("%4.0f-%-3.0f | %.3f %.3f %.3f | %.2f %.2f %.3f | %.2f %.2f %.3f | %.3f %.3f %.3f  %.3f %.3f | %.3f %.3f %.3f | %d\n", kB[b], kB[b + 1], dt / dn, st[0] / sn[0],
             st[1] / sn[1], dct[0] / dc[0], dct[1] / dc[1], dct[2] / dc[2], sct[0] / sc[0], sct[1] / sc[1], sct[2] / sc[2], md, m0, m1, md / m0, md / m1, dc[0] / dn, dc[1] / dn,
             dc[2] / dn, nmb);
    }
  }
}
