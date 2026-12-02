// fig_nocharged_origin.C: origin of the no-charged jets (no d1, no d2) in simulation (PYTHIA8 jet samples jet10-50, v18 per-jet
// tree jet17; weight = w * 1 / h_sampleNorm[1]; the MB sample is left out as in plotV18.C G: its 20 jets carry weights ~4e3).
// (a) fraction of selected jets that are no-charged vs z_lead = leading visible truth particle pT / matched truth-jet pT;
// (b) the same fraction by the species of the leading truth particle (charged hadron/lepton, photon/pi0/eta, neutral hadron
// n/K0L/K0S/Lambda; leadCat of plotV18.C). Raw jet pT 10-15 and 15-30 GeV. Errors: weighted binomial variance.
// root -l -b -q 'fig_nocharged_origin.C+'
#include "fig_mbnosi_common.h"

#include <TTree.h>

#include <map>

using namespace mbns;

namespace
{
int leadCat(int pid)
{
  const int a = std::abs(pid);
  if (a == 211 || a == 321 || a == 2212 || a == 11 || a == 13 || a == 3222 || a == 3112) return 0;
  if (a == 22 || a == 111 || a == 221) return 1;
  if (a == 2112 || a == 130 || a == 310 || a == 3122) return 2;
  return 3;
}
// weighted fraction pass / all per bin; returns graph with weighted-binomial errors
struct Acc
{
  std::vector<double> n, n2, k, k2;
  explicit Acc(int nb) : n(nb, 0), n2(nb, 0), k(nb, 0), k2(nb, 0) {}
  void fill(int b, double w, bool pass)
  {
    if (b < 0 || b >= (int) n.size()) return;
    n[b] += w;
    n2[b] += w * w;
    if (pass) k[b] += w, k2[b] += w * w;
  }
  double f(int b) const { return n[b] > 0 ? k[b] / n[b] : 0; }
  double e(int b) const
  {
    if (n[b] <= 0) return 0;
    const double x = f(b);
    return std::sqrt((1 - x) * (1 - x) * k2[b] + x * x * (n2[b] - k2[b])) / n[b];
  }
  double neff(int b) const { return n2[b] > 0 ? n[b] * n[b] / n2[b] : 0; }
};
}  // namespace

void fig_nocharged_origin()
{
  note::setStyle();
  const std::string dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged";
  const int nz = 10;
  Acc az[2] = {Acc(nz), Acc(nz)}, as[2] = {Acc(4), Acc(4)};
  std::map<int, double> other;  // pid -> weight, category 3
  double nAll[2] = {0, 0}, nNoTruth[2] = {0, 0}, nZgt1[2] = {0, 0};
  for (int pt : {10, 12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir.c_str(), pt));
    const double norm = 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    auto *t = (TTree *) f->Get("jet17");
    float rawPt, w, tPt, tLeadPt;
    int def, pid;
    t->SetBranchStatus("*", 0);
    for (const char *b : {"rawPt", "w", "tPt", "tLeadPt", "siDef", "tLeadPid"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("rawPt", &rawPt);
    t->SetBranchAddress("w", &w);
    t->SetBranchAddress("tPt", &tPt);
    t->SetBranchAddress("tLeadPt", &tLeadPt);
    t->SetBranchAddress("siDef", &def);
    t->SetBranchAddress("tLeadPid", &pid);
    const Long64_t ne = t->GetEntries();
    for (Long64_t i = 0; i < ne; i++)
    {
      t->GetEntry(i);
      const int ip = (rawPt >= 10 && rawPt < 15) ? 0 : ((rawPt >= 15 && rawPt < 30) ? 1 : -1);
      if (ip < 0) continue;
      const double ww = w * norm;
      const bool nc = !(def & 1) && !(def & 2);
      nAll[ip] += ww;
      if (!(tPt > 0))
      {
        nNoTruth[ip] += ww;
        continue;
      }
      const double z = tLeadPt / tPt;
      if (z > 1 + 1e-6) nZgt1[ip] += ww;  // leading particle outside the matched truth jet: not in panel (a)
      else az[ip].fill(std::min(int(z * nz), nz - 1), ww, nc);  // z = 1 (single-particle jet) in the last bin
      const int cat = leadCat(pid);
      as[ip].fill(cat, ww, nc);
      if (ip == 0 && cat == 3) other[pid] += ww;
    }
    printf("jet%d: %lld jets in tree\n", pt, ne);
    f->Close();
  }
  const char *kPb[2] = {"raw 10-15", "raw 15-30"};
  const char *kCat[4] = {"charged", "photon/pi0/eta", "neutral hadron", "other"};
  for (int ip = 0; ip < 2; ip++)
  {
    printf("[%s] jets without matched truth jet: %.4f of the weight; z > 1: %.4f\n", kPb[ip], nNoTruth[ip] / nAll[ip], nZgt1[ip] / nAll[ip]);
    double tot = 0, tk = 0;
    for (int b = 0; b < nz; b++) tot += az[ip].n[b], tk += az[ip].k[b];
    printf("[%s] inclusive no-charged (matched): %.4f\n", kPb[ip], tk / tot);
    for (int b = 0; b < nz; b++) printf("[%s] z %.1f-%.1f: share %.3f  no-charged %.4f +- %.4f (Neff %.0f)\n", kPb[ip], b * 0.1, (b + 1) * 0.1, az[ip].n[b] / tot, az[ip].f(b), az[ip].e(b), az[ip].neff(b));
    double ts = 0;
    for (int c = 0; c < 4; c++) ts += as[ip].n[c];
    for (int c = 0; c < 4; c++) printf("[%s] lead %-15s: share %.3f  no-charged %.4f +- %.4f (Neff %.0f)\n", kPb[ip], kCat[c], as[ip].n[c] / ts, as[ip].f(c), as[ip].e(c), as[ip].neff(c));
  }
  {
    std::vector<std::pair<double, int>> v;
    double s = 0;
    for (auto &[p, w] : other) v.push_back({w, p}), s += w;
    std::sort(v.rbegin(), v.rend());
    printf("[other] leading pid composition (raw 10-15):");
    for (size_t i = 0; i < std::min<size_t>(8, v.size()); i++) printf(" %d:%.3f", v[i].second, v[i].first / s);
    printf("\n");
  }

  // ---- drawing
  auto *c = note::canvas("c", 2, 1);
  const int roles[2] = {note::kSim, note::kAlt1};
  const char *leg[2] = {"#it{p}_{T}^{raw} = 10-15 GeV", "#it{p}_{T}^{raw} = 15-30 GeV"};
  const double dxz[2] = {-0.012, 0.012};
  c->cd(1);
  gPad->SetLogy();
  auto *fa = frame(";#it{z}_{lead} = #it{p}_{T}^{lead} / #it{p}_{T}^{truth jet};Fraction of jets that are no-charged", 0, 1, 2e-4, 2);
  fa->Draw("axis");
  TGraphErrors *gz[2];
  for (int ip = 0; ip < 2; ip++)
  {
    gz[ip] = new TGraphErrors();
    for (int b = 0; b < nz; b++)
    {
      if (az[ip].k[b] <= 0) continue;
      const int k = gz[ip]->GetN();
      gz[ip]->SetPoint(k, (b + 0.5) / nz + dxz[ip], az[ip].f(b));
      gz[ip]->SetPointError(k, 0, az[ip].e(b));
    }
    note::style(gz[ip], roles[ip]);
    gz[ip]->Draw("p same");
  }
  note::label(0.20, 0.88, "PYTHIA8 jet samples, #it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4");
  auto *la = note::legend(0.45, 0.20, 0.90, 0.32);
  la->AddEntry(gz[0], leg[0], "p");
  la->AddEntry(gz[1], leg[1], "p");
  la->Draw();

  c->cd(2);
  gPad->SetLogy();
  auto *fb = frame(";Leading truth particle;Fraction of jets that are no-charged", 0, 4, 2e-4, 2);
  fb->SetBins(4, 0, 4);
  const char *bl[4] = {"charged", "#gamma/#pi^{0}/#eta", "n/K^{0}_{L}/K^{0}_{S}/#Lambda", "K^{0}/D"};
  for (int i = 0; i < 4; i++) fb->GetXaxis()->SetBinLabel(i + 1, bl[i]);
  fb->GetXaxis()->SetLabelSize(0.062);
  fb->GetXaxis()->SetLabelFont(42);
  fb->GetXaxis()->SetLabelOffset(0.012);
  fb->SetMinimum(2e-4);
  fb->SetMaximum(2);
  fb->Draw("axis");
  TGraphErrors *gs[2];
  for (int ip = 0; ip < 2; ip++)
  {
    gs[ip] = new TGraphErrors();
    for (int cat = 0; cat < 4; cat++)
    {
      const int k = gs[ip]->GetN();
      gs[ip]->SetPoint(k, cat + 0.5 + (ip ? 0.12 : -0.12), as[ip].f(cat));
      gs[ip]->SetPointError(k, 0.1, as[ip].e(cat));  // horizontal bar: bar-like points
    }
    note::style(gs[ip], roles[ip]);
    gs[ip]->Draw("p same");
  }
  note::label(0.20, 0.88, "PYTHIA8 jet samples, #it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "anti-#it{k}_{t} #it{R} = 0.4");
  auto *lb = note::legend(0.45, 0.20, 0.90, 0.32);
  lb->AddEntry(gs[0], leg[0], "p");
  lb->AddEntry(gs[1], leg[1], "p");
  lb->Draw();
  note::save(c, "fig_nocharged_origin");
}
