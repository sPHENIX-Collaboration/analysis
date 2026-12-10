// Luminosity per run from the per-run TriggerLumiCount files (run/merge.sh).
//   root -b -q 'TriggerLumi.C("runs.list")'
//
// For each segment:
//   p     = MBD N&S >= 1 raw scaler / filled-bunch crossings   (crossings with an MBD coincidence)
//   mu    = -ln(1 - p)                                         (MBD collisions per crossing)
//   k     = mu / p                                             (pileup correction)
//   L(b,z) = counts[z][10] * ps[10] / ps[b] * k / sigma_MBD    (corrected)
//   L_uc   = the same without k                                (uncorrected)
// Per run: sums over segments, for all 64 trigger bits and 6 z windows.
// Number of filled bunches: fill file, except runs forced to 111 (see kForced111).
//
// Output: tree "runlumi" in triggerlumi.root, one entry per run, luminosity in pb^-1.
// Print tables with PrintLumi.C.

#include <TFile.h>
#include <TSQLResult.h>
#include <TSQLRow.h>
#include <TSQLServer.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace
{
  const double kSigmaMBD = 25.2e9;  // MBD N&S >= 1 cross section in pb (25.2 mb)
  const int kMBD = 10;              // MBD N&S >= 1 trigger bit
  const int kNZ = 6;                // |z| < 30, 60, 200, 10, 1000 cm, no cut
  const int kNSlot = 120;           // bunch slots per revolution; BCO counts every slot
  const int kDefaultBunch = 111;    // used when the fill is not in the fill file

  // runs whose fill file entry (6 bunches) is wrong: their MBD rate matches 111 bunches
  const std::set<int> kForced111 = {48863, 48864, 48865, 48866, 48867, 51506, 51507, 51508, 52444};

  struct RunInfo
  {
    int fill{-999};
    float xangle{-999};  // crossing angle in mrad, -999 if unknown
  };

  std::vector<int> ReadRuns(const std::string &file)
  {
    std::vector<int> runs;
    std::ifstream in(file);
    int run;
    while (in >> run)
    {
      runs.push_back(run);
    }
    return runs;
  }

  // fill number -> number of colliding bunches
  std::map<int, int> ReadFills(const std::string &file)
  {
    std::map<int, int> fills;
    std::ifstream in(file);
    int fill;
    int nbunch;
    while (in >> fill >> nbunch)
    {
      fills[fill] = nbunch;
    }
    return fills;
  }

  // fill number and crossing angle of every run in [first, last], one query
  std::map<int, RunInfo> ReadSpinDB(int first, int last)
  {
    std::map<int, RunInfo> info;
    TSQLServer *db = TSQLServer::Connect("pgsql://sphnxdbreplica:5432/spinDB", "phnxrc", "");
    if (!db)
    {
      return info;
    }
    TSQLResult *res = db->Query(Form("select runnumber, fillnumber, crossingangle from spin "
                                     "where runnumber between %d and %d order by runnumber, qa_level",
                                     first, last));
    if (res)
    {
      while (TSQLRow *row = res->Next())
      {
        const int run = std::atoi(row->GetField(0));
        if (info.count(run) == 0)
        {
          RunInfo ri;
          if (row->GetField(1))
          {
            ri.fill = std::atoi(row->GetField(1));
          }
          if (row->GetField(2))
          {
            ri.xangle = std::atof(row->GetField(2));
          }
          info[run] = ri;
        }
        delete row;
      }
      delete res;
    }
    delete db;
    return info;
  }
}  // namespace

void TriggerLumi(const std::string &runlist,
                 const std::string &indir = "/sphenix/tg/tg01/bulk/lumicount/merged",
                 const std::string &outfile = "triggerlumi.root",
                 const std::string &fillfile = "")
{
  const std::string ffile = fillfile.empty() ? std::string(gSystem->GetDirName(__FILE__).Data()) + "/fillnumbers.txt" : fillfile;

  const std::vector<int> runs = ReadRuns(runlist);
  if (runs.empty())
  {
    std::cout << "no runs in " << runlist << std::endl;
    return;
  }
  const std::map<int, int> fills = ReadFills(ffile);
  if (fills.empty())
  {
    std::cout << "no fills in " << ffile << std::endl;
    return;
  }
  const auto range = std::minmax_element(runs.begin(), runs.end());
  const std::map<int, RunInfo> spin = ReadSpinDB(*range.first, *range.second);
  if (spin.empty())
  {
    std::cout << "no fill numbers from the spin DB" << std::endl;
    return;
  }

  TFile *fout = TFile::Open(outfile.c_str(), "RECREATE");
  TTree *tout = new TTree("runlumi", "luminosity per run in pb^-1");
  int o_run;
  int o_fill;
  int o_nbunch;
  int o_nseg;
  int o_nbadseg;
  float o_xangle;
  ULong64_t o_nevt;
  double o_lumi[kNZ][64];
  double o_lumiuc[kNZ][64];
  tout->Branch("run", &o_run, "run/I");
  tout->Branch("fill", &o_fill, "fill/I");
  tout->Branch("nbunch", &o_nbunch, "nbunch/I");
  tout->Branch("xangle", &o_xangle, "xangle/F");
  tout->Branch("nseg", &o_nseg, "nseg/I");
  tout->Branch("nbadseg", &o_nbadseg, "nbadseg/I");
  tout->Branch("nevt", &o_nevt, "nevt/l");
  tout->Branch("lumi", o_lumi, "lumi[6][64]/D");
  tout->Branch("lumiuc", o_lumiuc, "lumiuc[6][64]/D");

  int seg;
  ULong64_t nevt;
  ULong64_t bco[2];
  ULong64_t raw[2][64];
  ULong64_t counts[kNZ][64];
  double ps[64];

  int nrun = 0;
  for (const int run : runs)
  {
    TFile *fin = TFile::Open(Form("%s/triggerlumicount_%d.root", indir.c_str(), run));
    TTree *tin = fin ? static_cast<TTree *>(fin->Get("lumi")) : nullptr;
    if (!tin)
    {
      std::cout << "run " << run << ": no file or no tree, skipped" << std::endl;
      delete fin;
      continue;
    }

    RunInfo ri;
    const auto is = spin.find(run);
    if (is != spin.end())
    {
      ri = is->second;
    }
    int nbunch = kDefaultBunch;
    if (kForced111.count(run) == 0)
    {
      const auto ifill = fills.find(ri.fill);
      if (ifill != fills.end())
      {
        nbunch = ifill->second;
      }
      else
      {
        std::cout << "run " << run << ": fill " << ri.fill << " not in the fill file, use " << kDefaultBunch << " bunches" << std::endl;
      }
    }

    tin->SetBranchStatus("*", false);
    for (const char *b : {"seg", "nevt", "bco", "raw", "counts", "ps"})
    {
      tin->SetBranchStatus(b, true);
    }
    tin->SetBranchAddress("seg", &seg);
    tin->SetBranchAddress("nevt", &nevt);
    tin->SetBranchAddress("bco", bco);
    tin->SetBranchAddress("raw", raw);
    tin->SetBranchAddress("counts", counts);
    tin->SetBranchAddress("ps", ps);

    o_run = run;
    o_fill = ri.fill;
    o_nbunch = nbunch;
    o_xangle = ri.xangle;
    o_nseg = 0;
    o_nbadseg = 0;
    o_nevt = 0;
    for (int iz = 0; iz < kNZ; ++iz)
    {
      for (int b = 0; b < 64; ++b)
      {
        o_lumi[iz][b] = 0;
        o_lumiuc[iz][b] = 0;
      }
    }

    const Long64_t nseg = tin->GetEntries();
    for (Long64_t i = 0; i < nseg; ++i)
    {
      tin->GetEntry(i);
      ++o_nseg;
      o_nevt += nevt;

      const double ncross = (bco[1] > bco[0]) ? double(bco[1] - bco[0]) * nbunch / kNSlot : 0;
      const double nmbd = double(raw[1][kMBD] - raw[0][kMBD]);
      if (ncross <= 0 || nmbd >= ncross || ps[kMBD] <= 0)
      {
        std::cout << "run " << run << " segment " << seg << ": skipped (crossings " << ncross
                  << ", MBD raw " << nmbd << ", MBD prescale " << ps[kMBD] << ")" << std::endl;
        ++o_nbadseg;
        continue;
      }
      const double p = nmbd / ncross;
      const double k = (p > 0) ? -std::log(1 - p) / p : 1;

      for (int b = 0; b < 64; ++b)
      {
        if (ps[b] <= 0)
        {
          continue;
        }
        for (int iz = 0; iz < kNZ; ++iz)
        {
          const double luc = counts[iz][kMBD] * ps[kMBD] / ps[b] / kSigmaMBD;
          o_lumiuc[iz][b] += luc;
          o_lumi[iz][b] += luc * k;
        }
      }
    }
    fin->Close();
    delete fin;
    tout->Fill();
    ++nrun;
    std::cout << "run " << run << " fill " << ri.fill << " bunches " << nbunch << " segments " << o_nseg
              << " skipped " << o_nbadseg << std::endl;
  }

  fout->cd();
  tout->Write();
  fout->Close();
  std::cout << nrun << " of " << runs.size() << " runs written to " << outfile << std::endl;
}
