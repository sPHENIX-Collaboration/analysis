// v22 sim stitching: each per-sample merged trackJetEEC file is filled with weight xsec (pb); it is scaled by
// 1 / N_events (h_sampleNorm bin 2, x = 1, which includes the MB pre-filtered events) and the samples are summed.
// The jet22 tree is not copied (its w branch is xsec only; divide by the per-sample N_events printed here).
//   root -b -q 'v22_stitch.C("nom")'   (or "mbdVtx")
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <iostream>
#include <map>
#include <string>
void v22_stitch(const char *type = "nom")
{
  const std::string B = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v22_eec/merged/";
  const char *s[7] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"};
  std::map<std::string, TH1 *> sum;
  for (auto *x : s)
  {
    TFile f((B + "simPoly_" + x + "_" + type + ".root").c_str());
    auto *hn = (TH1 *) f.Get("h_sampleNorm");
    const double n = hn->GetBinContent(2);
    std::cout << x << ": N_events " << n << ", xsec " << hn->GetBinContent(3) / n << " pb, pass " << hn->GetBinContent(4) << std::endl;
    for (auto *k : *f.GetListOfKeys())
    {
      auto *o = ((TKey *) k)->ReadObj();
      auto *h = dynamic_cast<TH1 *>(o);
      if (!h) continue;
      std::string nm = h->GetName();
      if (nm == "h_sampleNorm") continue;
      if (!sum.count(nm))
      {
        sum[nm] = (TH1 *) h->Clone();
        sum[nm]->SetDirectory(nullptr);
        sum[nm]->Reset();
      }
      sum[nm]->Add(h, 1.0 / n);
    }
  }
  TFile o((B + "sim_stitched_" + type + ".root").c_str(), "RECREATE");
  for (auto &p : sum) p.second->Write();
  std::cout << "wrote " << o.GetName() << " (" << sum.size() << " histograms, units pb per jet-sample event)" << std::endl;
}
