// Run-by-run luminosity table from the output of TriggerLumi.C.
//   root -b -q 'PrintLumi.C("triggerlumi.root", 2)'       |z| < 200 cm, all runs
//   root -b -q 'PrintLumi.C("triggerlumi.root", 0, 2)'    |z| < 30 cm, 1.5 mrad runs only
// iz:   0..5 = |z| < 30, 60, 200, 10, 1000 cm, no cut
// xing: 0 all runs, 1 crossing angle 0 mrad, 2 crossing angle 1.5 mrad
//       (runs with unknown crossing angle are only in 0)

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

void PrintLumi(const std::string &infile, int iz, int xing = 0)
{
  const std::vector<int> bits = {10, 18, 22, 30};
  const char *zname[6] = {"|z| < 30 cm", "|z| < 60 cm", "|z| < 200 cm", "|z| < 10 cm", "|z| < 1000 cm", "no z cut"};
  const char *xname[3] = {"all runs", "0 mrad runs", "1.5 mrad runs"};
  if (iz < 0 || iz > 5 || xing < 0 || xing > 2)
  {
    printf("iz must be 0..5 and xing 0..2\n");
    return;
  }

  TFile *f = TFile::Open(infile.c_str());
  if (!f || f->IsZombie())
  {
    printf("cannot open %s\n", infile.c_str());
    return;
  }
  TTree *t = static_cast<TTree *>(f->Get("runlumi"));
  if (!t)
  {
    printf("no tree runlumi in %s\n", infile.c_str());
    return;
  }
  int run;
  int fill;
  int nbunch;
  float xangle;
  double lumi[6][64];
  double lumiuc[6][64];
  t->SetBranchAddress("run", &run);
  t->SetBranchAddress("fill", &fill);
  t->SetBranchAddress("nbunch", &nbunch);
  t->SetBranchAddress("xangle", &xangle);
  t->SetBranchAddress("lumi", lumi);
  t->SetBranchAddress("lumiuc", lumiuc);

  printf("# %s, %s, luminosity in pb^-1, uc = without pileup correction\n", zname[iz], xname[xing]);
  printf("# run fill nbunch xangle");
  for (const int b : bits)
  {
    printf(" bit%d bit%d_uc", b, b);
  }
  printf("\n");

  std::vector<double> sum(bits.size(), 0);
  std::vector<double> sumuc(bits.size(), 0);
  int nrun = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i)
  {
    t->GetEntry(i);
    const float ax = std::fabs(xangle);
    const bool is0 = ax < 0.75;
    const bool is15 = ax >= 0.75 && ax < 5;
    if ((xing == 1 && !is0) || (xing == 2 && !is15))
    {
      continue;
    }
    ++nrun;
    printf("%d %d %d %.3f", run, fill, nbunch, xangle);
    for (size_t j = 0; j < bits.size(); ++j)
    {
      printf(" %.7f %.7f", lumi[iz][bits[j]], lumiuc[iz][bits[j]]);
      sum[j] += lumi[iz][bits[j]];
      sumuc[j] += lumiuc[iz][bits[j]];
    }
    printf("\n");
  }
  printf("# total of %d runs:", nrun);
  for (size_t j = 0; j < bits.size(); ++j)
  {
    printf(" bit%d %.5f (uc %.5f)", bits[j], sum[j], sumuc[j]);
  }
  printf(" pb^-1\n");
  f->Close();
}
