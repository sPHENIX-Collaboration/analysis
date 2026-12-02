// ncBkg_v2.C: are the excess no-charged jets (no d1, no d2) non-collision or out-of-time background?
// Reads the v18 jet17 trees. Classes: good = siDef & 3 != 0, no-charged (NC) = siDef & 3 == 0.
// Compares data NC with data good, sim NC and sim good, as normalised shapes, the NC fraction vs each variable,
// and the double ratio (data NC / data good) / (sim NC / sim good): flat if the data excess is "more of the sim NC
// kind", structured where a background population sits.
// v2: sim = jet samples + MB everywhere (the 20 MB jets carry weight ~4e3 and make spikes; they are the low-truth population).
// Output: ncBkg_v2_plots.pdf, ncBkg_v2_png/, stdout -> ncBkg_v2.log
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TMath.h>
#include <functional>
#include <string>
#include <vector>

namespace ncb
{
struct J
{
  int run, bunch, siDef, nJ, lead, leadCal;
  float w, rawPt, eta, phi, emF, ihF, ohF, jetT, leadT, tLead, leadFrac, lead3x3, etaRms, phiRms, zMbd, zVtx, mbdQS, mbdQN,
      vtxNtrk, rate, xj, recoil, partPt, sumPerp, trgOwn, deep, front, width;
};
struct V
{
  std::string name, title;
  int nb;
  double lo, hi;
  std::function<double(const J &)> f;
};

// [sample 0 data, 1 sim][class 0 good, 1 NC][pt bin 0 raw 10-15, 1 raw 15-30][var]
std::vector<TH1D *> H[2][2][2];
double N[2][2][2];            // weighted jet counts
double NMB[2][2];             // sim incl. MB [class][pt]
std::vector<V> gV;
std::string gPdf, gPng;
TCanvas *gC = nullptr;
int gPage = 0;

int ptBin(float raw) { return raw < 10 ? -1 : raw < 15 ? 0 : raw < 30 ? 1 : -1; }

void book()
{
  const double pi = TMath::Pi();
  gV = {
      {"jetT", "jet time [samples]", 40, -6, 4, [](const J &j) { return j.jetT; }},
      {"leadT", "lead tower time [samples]", 40, -2, 2, [](const J &j) { return j.leadT; }},
      {"tLead", "t_{lead} - <t_{other}> [samples]", 40, -2, 2, [](const J &j) { return j.tLead; }},
      {"zMbd", "z_{MBD} [cm]", 24, -12, 12, [](const J &j) { return j.zMbd; }},
      {"dz", "z_{vtx} - z_{MBD} [cm]", 40, -10, 10, [](const J &j) { return j.zVtx - j.zMbd; }},
      {"mbdQ", "MBD charge N+S", 40, 0, 40, [](const J &j) { return j.mbdQS + j.mbdQN; }},
      {"mbdA", "MBD (S-N)/(S+N)", 20, -1, 1, [](const J &j) { return (j.mbdQS - j.mbdQN) / std::max(1e-3f, j.mbdQS + j.mbdQN); }},
      {"vtxNtrk", "tracks in the event vertex", 40, 0, 40, [](const J &j) { return j.vtxNtrk; }},
      {"sumPerp", "perp-cone charged p_{T} sum [GeV]", 30, 0, 3, [](const J &j) { return j.sumPerp; }},
      {"rate", "MBD rate (GL1 scaler)", 30, 0, 600, [](const J &j) { return j.rate; }},
      {"bunch", "bunch crossing number", 30, 0, 120, [](const J &j) { return j.bunch; }},
      {"hasPart", "dijet partner (raw p_{T}>5, |#Delta#phi|>2.7)", 2, -0.5, 1.5, [](const J &j) { return j.partPt > 0 ? 1 : 0; }},
      {"xj", "x_{J} (partner / jet raw p_{T}), partner only", 25, 0, 1.5, [](const J &j) { return j.partPt > 0 ? j.xj : NAN; }},
      {"recoil", "charged recoil -#Sigma p_{T}cos#Delta#phi (out of cone) / raw p_{T}", 30, -0.5, 1.5, [](const J &j) { return j.recoil; }},
      {"nJ", "selected jets in the event", 4, 0.5, 4.5, [](const J &j) { return j.nJ; }},
      {"eta", "jet #eta", 24, -1.2, 1.2, [](const J &j) { return j.eta; }},
      {"phi", "jet #phi", 32, -pi, pi, [](const J &j) { return j.phi; }},
      {"etaRms", "jet #eta RMS [towers]", 30, 0, 3, [](const J &j) { return j.etaRms; }},
      {"phiRms", "jet #phi RMS [towers]", 30, 0, 3, [](const J &j) { return j.phiRms; }},
      {"emF", "EMCal fraction", 25, 0, 1, [](const J &j) { return j.emF; }},
      {"ohF", "OHCal fraction", 25, 0, 1, [](const J &j) { return j.ohF; }},
      {"leadFrac", "lead tower E / jet E", 25, 0, 1, [](const J &j) { return j.leadFrac; }},
      {"lead3x3", "lead tower / 3x3", 25, 0.5, 1.0001, [](const J &j) { return j.lead3x3; }},
      {"leadCal", "lead tower layer (0 EM, 1 IH, 2 OH)", 3, -0.5, 2.5, [](const J &j) { return j.leadCal; }},
      {"deep", "deep-only OHCal E / E", 25, 0, 1, [](const J &j) { return j.deep; }},
      {"trgOwn", "own trigger patch E_{T} [GeV]", 30, 0, 30, [](const J &j) { return j.trgOwn; }},
  };
  for (int s = 0; s < 2; s++)
    for (int c = 0; c < 2; c++)
      for (int p = 0; p < 2; p++)
      {
        N[s][c][p] = 0;
        for (auto &v : gV)
        {
          auto *h = new TH1D(Form("h_%s_%d%d%d", v.name.c_str(), s, c, p), "", v.nb, v.lo, v.hi);
          h->Sumw2();
          H[s][c][p].push_back(h);
        }
      }
}

void readTree(TFile *f, int s, double norm, bool shapes, bool isMB)
{
  auto *t = (TTree *) f->Get("jet17");
  if (!t) return;
  J j{};
  t->SetBranchStatus("*", 0);
  auto B = [&](const char *n, void *a) { t->SetBranchStatus(n, 1); t->SetBranchAddress(n, a); };
  B("run", &j.run); B("bunch", &j.bunch); B("siDef", &j.siDef); B("nJ", &j.nJ); B("lead", &j.lead); B("leadCal", &j.leadCal);
  B("w", &j.w); B("rawPt", &j.rawPt); B("eta", &j.eta); B("phi", &j.phi); B("emF", &j.emF); B("ihF", &j.ihF); B("ohF", &j.ohF);
  B("jetT", &j.jetT); B("leadT", &j.leadT); B("tLead", &j.tLead); B("leadFrac", &j.leadFrac); B("lead3x3", &j.lead3x3);
  B("etaRms", &j.etaRms); B("phiRms", &j.phiRms); B("zMbd", &j.zMbd); B("zVtx", &j.zVtx); B("mbdQS", &j.mbdQS); B("mbdQN", &j.mbdQN);
  B("vtxNtrk", &j.vtxNtrk); B("rate", &j.rate); B("xj", &j.xj); B("recoil", &j.recoil); B("partPt", &j.partPt);
  B("sumPerp", &j.sumPerp); B("trgOwn", &j.trgOwn); B("deep", &j.deep); B("front", &j.front); B("width", &j.width);
  for (Long64_t i = 0; i < t->GetEntries(); i++)
  {
    t->GetEntry(i);
    const int p = ptBin(j.rawPt);
    if (p < 0) continue;
    const int c = (j.siDef & 3) ? 0 : 1;
    const double w = j.w * norm;
    if (s == 1) NMB[c][p] += w;
    // v2: MB jets included in the shapes
    if (!shapes) continue;
    N[s][c][p] += w;
    for (size_t k = 0; k < gV.size(); k++)
    {
      const double x = gV[k].f(j);
      if (std::isfinite(x)) H[s][c][p][k]->Fill(std::clamp(x, gV[k].lo + 1e-6, gV[k].hi - 1e-6), w);
    }
  }
}

void print()
{
  gC->Print(gPdf.c_str());
  if (!gPng.empty()) gC->Print(Form("%s/p%02d.png", gPng.c_str(), ++gPage));
}

TH1D *norm(TH1D *h)
{
  auto *c = (TH1D *) h->Clone();
  if (c->Integral() > 0) c->Scale(1.0 / c->Integral());
  return c;
}

// NC fraction vs x and the double ratio
TH1D *frac(TH1D *nc, TH1D *good)
{
  auto *a = (TH1D *) nc->Clone();
  auto *d = (TH1D *) nc->Clone();
  d->Add(good);
  a->Divide(a, d, 1, 1, "B");
  return a;
}

void pageVar(int k, int p)
{
  const auto &v = gV[k];
  gC->Clear();
  gC->Divide(3, 1);
  const int col[2][2] = {{kBlack, kRed + 1}, {kGray + 2, kAzure + 1}};
  const char *lab[2][2] = {{"data good", "data no-charged"}, {"sim good", "sim no-charged"}};
  // 1: shapes
  gC->cd(1);
  double mx = 0;
  TH1D *n[2][2];
  for (int s = 0; s < 2; s++)
    for (int c = 0; c < 2; c++)
    {
      n[s][c] = norm(H[s][c][p][k]);
      mx = std::max(mx, n[s][c]->GetMaximum());
    }
  auto *leg = new TLegend(0.5, 0.7, 0.88, 0.88);
  bool first = true;
  for (int s = 0; s < 2; s++)
    for (int c = 0; c < 2; c++)
    {
      auto *h = n[s][c];
      h->SetLineColor(col[s][c]);
      h->SetMarkerColor(col[s][c]);
      h->SetLineWidth(2);
      h->SetLineStyle(s ? 2 : 1);
      h->SetMaximum(1.3 * mx);
      h->SetMinimum(0);
      h->SetTitle(Form("%s, raw %s GeV;%s;normalised", v.name.c_str(), p ? "15-30" : "10-15", v.title.c_str()));
      h->Draw(first ? "hist" : "hist same");
      first = false;
      leg->AddEntry(h, lab[s][c], "l");
    }
  leg->Draw();
  // 2: NC fraction
  gC->cd(2);
  auto *fd = frac(H[0][1][p][k], H[0][0][p][k]);
  auto *fs = frac(H[1][1][p][k], H[1][0][p][k]);
  fd->SetLineColor(kRed + 1); fd->SetMarkerColor(kRed + 1); fd->SetMarkerStyle(20);
  fs->SetLineColor(kAzure + 1); fs->SetMarkerColor(kAzure + 1); fs->SetMarkerStyle(24);
  fd->SetTitle(Form("no-charged fraction;%s;no-charged / all", v.title.c_str()));
  fd->SetMinimum(0);
  fd->SetMaximum(std::max(0.05, 1.4 * std::max(fd->GetMaximum(), fs->GetMaximum())));
  fd->Draw("e");
  fs->Draw("e same");
  auto *l2 = new TLegend(0.15, 0.78, 0.6, 0.88);
  l2->AddEntry(fd, "data", "lp");
  l2->AddEntry(fs, "sim + MB", "lp");
  l2->Draw();
  // 3: double ratio
  gC->cd(3);
  auto *dr = (TH1D *) n[0][1]->Clone();
  auto *ds = (TH1D *) n[1][1]->Clone();
  dr->Divide(n[0][0]);
  ds->Divide(n[1][0]);
  dr->Divide(ds);
  dr->SetLineColor(kBlack); dr->SetMarkerColor(kBlack); dr->SetMarkerStyle(20); dr->SetLineStyle(1);
  dr->SetTitle(Form("shape double ratio;%s;(data NC/good) / (sim NC/good)", v.title.c_str()));
  dr->SetMinimum(0);
  dr->SetMaximum(3);
  dr->Draw("e");
  TLine one(v.lo, 1, v.hi, 1);
  one.SetLineStyle(2);
  one.DrawClone();
  print();
}

void summary(int p)
{
  printf("\n== raw %s GeV: jets (weighted) data good %.0f NC %.0f (frac %.4f) | sim (shapes, +MB) NC frac %.4f | sim+MB NC frac %.4f ==\n",
         p ? "15-30" : "10-15", N[0][0][p], N[0][1][p], N[0][1][p] / (N[0][0][p] + N[0][1][p]),
         N[1][1][p] / (N[1][0][p] + N[1][1][p]), NMB[1][p] / (NMB[0][p] + NMB[1][p]));
  printf("%-10s %10s %10s %10s %10s   %8s %8s\n", "var", "data good", "data NC", "sim good", "sim NC", "KS dNC-sNC", "KS dG-sG");
  for (size_t k = 0; k < gV.size(); k++)
  {
    double m[2][2];
    for (int s = 0; s < 2; s++)
      for (int c = 0; c < 2; c++) m[s][c] = H[s][c][p][k]->GetMean();
    const double ksNC = H[0][1][p][k]->KolmogorovTest(H[1][1][p][k], "M");
    const double ksG = H[0][0][p][k]->KolmogorovTest(H[1][0][p][k], "M");
    printf("%-10s %10.3f %10.3f %10.3f %10.3f   %8.3f %8.3f\n", gV[k].name.c_str(), m[0][0], m[0][1], m[1][0], m[1][1], ksNC, ksG);
  }
}
}  // namespace ncb

void ncBkg_v2(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v18/merged",
              const char *pdf = "ncBkg_v2_plots.pdf", const char *png = "ncBkg_v2_png")
{
  using namespace ncb;
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  TH1::AddDirectory(false);
  gPdf = pdf;
  gPng = png;
  if (!gPng.empty()) gSystem->mkdir(gPng.c_str(), true);
  book();
  auto *fd = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  readTree(fd, 0, 1, true, false);
  const char *sn[7] = {"jet10", "jet12", "jet20", "jet30", "jet40", "jet50", "mb"};
  for (int s = 0; s < 7; s++)
  {
    auto *f = TFile::Open(Form("%s/simPoly_%s_nopileup.root", dir, sn[s]));
    const double nrm = 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1);
    readTree(f, 1, nrm, true, s == 6);
  }
  gC = new TCanvas("c", "", 1500, 500);
  gC->Print(Form("%s[", pdf));
  for (int p = 0; p < 2; p++)
  {
    summary(p);
    for (size_t k = 0; k < gV.size(); k++) pageVar(k, p);
  }
  gC->Print(Form("%s]", pdf));
}
