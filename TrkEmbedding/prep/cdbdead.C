// [emb-deadcdb] CDB TPC_DEADCHANNELMAP payload (what TpcHitPruner, coresoftware PR 4612, removes from TRKR_HITSET) ->
// TrkEmbedding dead-pad list "layer side sector pad" (pad = pad index within the layer, as TpcDefs::getPad), the format
// of masks/tpcdead_<run>.txt read by EmbMerge3.h.
// One CDB tag per ROOT process (CDBInterface keeps the first global tag). Old-format payloads (no reason column) are
//   converted too and labelled.
#include <ffamodules/CDBInterface.h>
#include <phool/recoConsts.h>
R__LOAD_LIBRARY(libffamodules.so)
void cdbdead(const char* runs, const char* tag, const char* outdir)
{
  auto* rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", tag);
  std::istringstream is(runs);
  int run;
  FILE* idx = fopen(Form("%s/index_%s.txt", outdir, tag), "a");
  while (is >> run)
  {
    rc->set_uint64Flag("TIMESTAMP", run);
    std::string u = CDBInterface::instance()->getUrl("TPC_DEADCHANNELMAP");
    if (u.empty())
    {
      printf("CDBDEAD %d %s: no payload\n", run, tag);
      continue;
    }
    TFile* f = TFile::Open(u.c_str());
    TTree* t = f ? (TTree*) f->Get("Multiple") : nullptr;
    if (!t || !t->GetLeaf("Ilayer") || !t->GetLeaf("Ipad") || !t->GetLeaf("Isector") || !t->GetLeaf("Iside"))
    {
      printf("CDBDEAD %d %s: unreadable payload %s\n", run, tag, u.c_str());
      continue;
    }
    const bool isnew = t->GetLeaf("Ireason") && t->GetLeaf("Fepsilon");
    std::set<std::array<int, 4>> pads;
    std::set<double> bco;
    int nr[5] = {0}, bad = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++)
    {
      t->GetEntry(i);
      int l = t->GetLeaf("Ilayer")->GetValue(), p = t->GetLeaf("Ipad")->GetValue(),
          sc = t->GetLeaf("Isector")->GetValue(), sd = t->GetLeaf("Iside")->GetValue();
      int n = (l < 7 || l > 54) ? 0 : (l < 23 ? 94 : (l < 39 ? 128 : 192));
      if (sd < 0 || sd > 1 || sc < 0 || sc > 11 || !n || p < sc * n || p >= (sc + 1) * n)
      {
        bad++;
        continue;
      }
      if (isnew)
      {
        int rs = t->GetLeaf("Ireason")->GetValue();
        nr[(rs == 0 || rs == 1 || rs == 2 || rs == 4) ? rs : 3]++;
      }
      if (t->GetLeaf("gbco")) bco.insert(t->GetLeaf("gbco")->GetValue());
      pads.insert({l, sd, sc, p});
    }
    if (bco.size() > 1)
    {
      printf("CDBDEAD %d %s: time-dependent payload (%zu BCO keys) is not supported, skipped\n", run, tag, bco.size());
      f->Close();
      continue;
    }
    FILE* o = fopen(Form("%s/tpcdead_%d_%s.txt", outdir, run, tag), "w");
    for (const auto& a : pads) fprintf(o, "%d %d %d %d\n", a[0], a[1], a[2], a[3]);
    fclose(o);
    std::string b = u.substr(u.rfind('/') + 1);
    printf("CDBDEAD %d %s: %zu pads (%s format; HV %d FEE %d SAMPA %d low-response %d; invalid rows %d) from %s\n", run,
           tag, pads.size(), isnew ? "new" : "old", nr[1], nr[2], nr[4], nr[0], bad, b.c_str());
    fprintf(idx, "%d %zu %s %s\n", run, pads.size(), isnew ? "new" : "old", u.c_str());
    f->Close();
  }
  fclose(idx);
}
