/*
 * mergeTrackCaloQA.C: sum the trackCaloQA job outputs in a directory bin by bin (TH1::Add).
 *
 *   root -b -q 'mergeTrackCaloQA.C("out.root", "/path/to/job/outputs")'
 *
 * Use this instead of hadd: the TH3s carry bin labels on their cut-level (z) axis, and hadd's
 * label-aware TH3 merge (ROOT 6.32) moves every level into one extra bin. All job outputs have
 * identical binning, so a plain bin-by-bin sum is exact. Files without keys (jobs still running,
 * the module writes at End) and unreadable files are skipped and counted.
 * From v12 the job outputs also hold a MetaDataTree "provenance" tree (one entry per job); those are
 * chained into one "provenance" tree in the output (check it with: check_provenance out.root).
 */
#include <TChain.h>
#include <TClass.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TList.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TTree.h>

#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

void mergeTrackCaloQA(const std::string &outFile, const std::string &inDir, const std::string &suffix = ".root")
{
  TH1::AddDirectory(false);
  gErrorIgnoreLevel = kError;  // "no keys" warnings from files of running jobs

  std::vector<std::string> files;
  TSystemDirectory dir("in", inDir.c_str());
  std::unique_ptr<TList> list(dir.GetListOfFiles());
  if (list)
  {
    list->Sort();
    for (TObject *o : *list)
    {
      const std::string n = o->GetName();
      // v22: suffix selects one output type when a directory holds several (e.g. "_trackJetEEC.root" vs "_trackJetEEC_mbdVtx.root")
      if (n.size() > suffix.size() && n.compare(n.size() - suffix.size(), suffix.size(), suffix) == 0) files.push_back(inDir + "/" + n);
    }
  }

  std::vector<TH1 *> sum;
  std::map<std::string, size_t> idx;
  int nOk = 0, nSkip = 0;
  std::vector<std::string> provFiles;  // files with a provenance tree
  std::vector<std::string> j17Files;   // v17: files with the per-jet tree jet17
  std::vector<std::string> t20Files;   // v20: files with the close-pair tree t20
  std::vector<std::string> j22Files;   // v22: files with the trackJetEEC per-jet tree jet22
  for (const auto &fn : files)
  {
    std::unique_ptr<TFile> f(TFile::Open(fn.c_str(), "READ"));
    if (!f || f->IsZombie() || f->GetListOfKeys()->GetSize() == 0)
    {
      nSkip++;
      continue;
    }
    if (f->GetListOfKeys()->FindObject("provenance")) provFiles.push_back(fn);
    if (f->GetListOfKeys()->FindObject("jet17")) j17Files.push_back(fn);
    if (f->GetListOfKeys()->FindObject("t20")) t20Files.push_back(fn);
    if (f->GetListOfKeys()->FindObject("jet22")) j22Files.push_back(fn);
    std::set<std::string> seen;  // highest cycle only
    for (TObject *ko : *f->GetListOfKeys())
    {
      auto *k = static_cast<TKey *>(ko);
      TClass *cl = TClass::GetClass(k->GetClassName());
      if (!cl || !cl->InheritsFrom(TH1::Class()) || !seen.insert(k->GetName()).second) continue;
      std::unique_ptr<TH1> h(static_cast<TH1 *>(k->ReadObj()));
      auto it = idx.find(k->GetName());
      if (it == idx.end())
      {
        h->SetDirectory(nullptr);
        idx[k->GetName()] = sum.size();
        sum.push_back(h.release());
      }
      else
        sum[it->second]->Add(h.get());
    }
    nOk++;
    if (nOk % 200 == 0) std::cout << "  " << nOk << " files" << std::endl;
  }

  if (sum.empty())
  {
    std::cout << "mergeTrackCaloQA: nothing to merge in " << inDir << " (" << nSkip << " files skipped)" << std::endl;
    return;
  }
  TFile out(outFile.c_str(), "RECREATE");
  for (TH1 *h : sum) h->Write();
  Long64_t nProv = 0;
  if (!provFiles.empty())
  {
    TChain ch("provenance");
    for (const auto &fn : provFiles) ch.Add(fn.c_str());
    out.cd();
    if (TTree *t = ch.CloneTree(-1, "fast"))
    {
      nProv = t->GetEntries();
      t->Write();
    }
  }
  // v17: per-jet tree, chained (entries keep the per-job fill weight w; divide by the sample's events offline)
  Long64_t nJ17 = 0;
  if (!j17Files.empty())
  {
    TChain ch("jet17");
    for (const auto &fn : j17Files) ch.Add(fn.c_str());
    out.cd();
    if (TTree *t = ch.CloneTree(-1, "fast"))
    {
      nJ17 = t->GetEntries();
      t->Write();
    }
  }
  if (nJ17 > 0) std::cout << "mergeTrackCaloQA: jet17 entries " << nJ17 << std::endl;
  // v22: trackJetEEC per-jet tree, chained the same way
  Long64_t nJ22 = 0;
  if (!j22Files.empty())
  {
    TChain ch("jet22");
    for (const auto &fn : j22Files) ch.Add(fn.c_str());
    out.cd();
    if (TTree *t = ch.CloneTree(-1, "fast"))
    {
      nJ22 = t->GetEntries();
      t->Write();
    }
  }
  if (nJ22 > 0) std::cout << "mergeTrackCaloQA: jet22 entries " << nJ22 << std::endl;
  // v20: close-pair tree, chained the same way
  Long64_t nT20 = 0;
  if (!t20Files.empty())
  {
    TChain ch("t20");
    for (const auto &fn : t20Files) ch.Add(fn.c_str());
    out.cd();
    if (TTree *t = ch.CloneTree(-1, "fast"))
    {
      nT20 = t->GetEntries();
      t->Write();
    }
  }
  if (nT20 > 0) std::cout << "mergeTrackCaloQA: t20 entries " << nT20 << std::endl;
  out.Close();
  std::cout << "mergeTrackCaloQA: " << outFile << " from " << nOk << " files (" << nSkip << " empty or unreadable skipped), " << sum.size()
            << " histograms, provenance entries " << nProv << std::endl;
}
