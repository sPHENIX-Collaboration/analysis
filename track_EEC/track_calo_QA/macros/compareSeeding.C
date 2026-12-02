/*
 * compareSeeding.C: CA seeding vs poly seeding, each as data vs simulation reconstructed the same way.
 *
 *   root -b -q 'compareSeeding.C+("caData.root", "caSim1.root,caSim2.root,...", "polyData.root", "polySim1.root,...", "out.pdf")'
 *
 *   CA:   data ana573_2026p003_v001 (trackCaloQA_v5/merged/data_Jet10MBD_ana573.root, track segments present in
 *         both productions) vs MDC2 sim with the MDC2 CA tracking (trackCaloQA_v4/merged/sim_jet*_nopileup.root)
 *   poly: data ana581_2026p005_v001 (trackCaloQA_v5/merged/data_Jet10MBD_ana581.root) vs MDC2 sim re-tracked with
 *         the data poly chain (trackCaloQA_v5/merged/simPoly_jet*_nopileup.root)
 * If data/sim moves toward 1 with CA, poly seeding loses particles CA keeps; if both show the same deficit, the
 * cause is common to both (detector, calibration, clustering, or the calo jets themselves).
 *
 * Markers: data circles, sim triangles. Colours: CA blue, poly red. Ratios are data / sim of each seeding.
 * Sim samples are stitched as sum_s h_s / N_s (fills carry sigma_s). Jets 15 < pT < 30 GeV unless noted;
 * objects pT > 0.5 GeV. Caveat for the sim efficiency page: CA sim tracks are truth-matched with
 * SvtxPHG4ParticleMap, poly sim tracks kinematically (no truth map for the re-tracked sim); seeds are matched
 * kinematically in both.
 */
#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace cmpseed
{
int uid = 0;
std::string U() { return "cs_" + std::to_string(uid++); }

struct Set
{
  std::string lab;
  TFile *d{nullptr};
  std::vector<std::pair<TFile *, double>> s;  // file, events processed
  int col;
};
Set sets[2];  // 0 CA, 1 poly
TCanvas *can = nullptr;
TPad *mainPad = nullptr;
std::string pdf;
int nPages = 0;
const double jLo = 15, jHi = 30;
const char *oName[4] = {"trk", "tpc", "si", "match"};
const char *oTitle[4] = {"tracks", "TPC seeds", "Si seeds", "matched seeds"};
const int oNL[4] = {8, 3, 3, 3};
const int oFinal[4] = {7, 1, 1, 1};  // level shown vs jet pT: tracks all cuts, seeds crossing 0

TH1 *clone(TH1 *h)
{
  if (!h) return nullptr;
  auto *c = (TH1 *) h->Clone(U().c_str());
  c->SetDirectory(nullptr);
  return c;
}
TH1 *D(int k, const std::string &n) { return sets[k].d ? clone((TH1 *) sets[k].d->Get(n.c_str())) : nullptr; }
TH1 *S(int k, const std::string &n)
{
  TH1 *sum = nullptr;
  for (auto &[f, np] : sets[k].s)
  {
    TH1 *h = clone((TH1 *) f->Get(n.c_str()));
    if (!h) continue;
    if (np > 0) h->Scale(1. / np);
    if (!sum)
      sum = h;
    else
    {
      sum->Add(h);
      delete h;
    }
  }
  return sum;
}
TH1 *get(int k, bool sim, const std::string &n) { return sim ? S(k, n) : D(k, n); }

int bLo(const TAxis *a, double v) { return std::max(1, a->FindFixBin(v + 1e-6)); }
int bHi(const TAxis *a, double v) { return std::min(a->GetNbins(), a->FindFixBin(v - 1e-6)); }

// mean count (y) of a (jet pT, count, level) TH3 at level L, jets in [lo, hi]; nonzero: jets with count > 0
double meanN(TH1 *in, int L, double lo, double hi, double *err = nullptr)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h) return NAN;
  std::unique_ptr<TH1D> p(h->ProjectionY(U().c_str(), bLo(h->GetXaxis(), lo), bHi(h->GetXaxis(), hi), L + 1, L + 1, "e"));
  if (p->GetEffectiveEntries() <= 0) return NAN;
  if (err) *err = p->GetMeanError();
  return p->GetMean();
}
// fraction of jets with count 0 at level L vs jet pT
TH1D *zeroFracVsPt(TH1 *in, int L)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h) return nullptr;
  std::unique_ptr<TH1D> all(h->ProjectionX(U().c_str(), 1, h->GetNbinsY(), L + 1, L + 1, "e"));
  std::unique_ptr<TH1D> zero(h->ProjectionX(U().c_str(), 1, 1, L + 1, L + 1, "e"));
  auto *r = (TH1D *) zero->Clone(U().c_str());
  r->SetDirectory(nullptr);
  r->Divide(zero.get(), all.get(), 1, 1, "B");
  return r;
}
// <count> vs jet pT at level L
TH1D *meanVsPt(TH1 *in, int L)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h) return nullptr;
  h->GetZaxis()->SetRange(L + 1, L + 1);
  std::unique_ptr<TH2D> s((TH2D *) h->Project3D("yxe"));
  h->GetZaxis()->SetRange(0, 0);
  std::unique_ptr<TProfile> p(s->ProfileX(U().c_str()));
  auto *r = p->ProjectionX(U().c_str());
  r->SetDirectory(nullptr);
  return r;
}
// per-level histogram of meanN (cone = "jet", "perp" or "diff" = jet - perp)
TH1D *vsLevel(int k, bool sim, int o, int c, const std::string &cone)
{
  const std::string base = std::string("h_n_") + oName[o] + "_pt" + (c == 0 ? "02" : c == 1 ? "05" : "10") + "_";
  std::unique_ptr<TH1> hj(get(k, sim, base + "jet")), hp(get(k, sim, base + "perp"));
  if (!hj) return nullptr;
  auto *r = new TH1D(U().c_str(), "", oNL[o], -0.5, oNL[o] - 0.5);
  r->SetDirectory(nullptr);
  for (int L = 0; L < oNL[o]; L++)
  {
    double ej = 0, ep = 0;
    double v = meanN(hj.get(), L, jLo, jHi, &ej);
    if (cone == "perp") v = meanN(hp.get(), L, jLo, jHi, &ej);
    if (cone == "diff")
    {
      v -= meanN(hp.get(), L, jLo, jHi, &ep);
      ej = std::hypot(ej, ep);
    }
    if (std::isnan(v)) continue;
    r->SetBinContent(L + 1, v);
    r->SetBinError(L + 1, ej);
    r->GetXaxis()->SetBinLabel(L + 1, hj->GetZaxis()->GetBinLabel(L + 1));
  }
  return r;
}
TH1 *ratio(TH1 *n, TH1 *d)
{
  if (!n || !d) return nullptr;
  TH1 *r = clone(n);
  r->Divide(d);
  return r;
}
// background-subtracted area density per jet vs dR (background from 0.8 < dR < 1), objects pT > 0.5
TH1D *density(TH1 *in, int L, double nj)
{
  auto *h = dynamic_cast<TH3 *>(in);
  if (!h || nj <= 0) return nullptr;
  auto *p = h->ProjectionX(U().c_str(), bLo(h->GetYaxis(), 0.5), h->GetNbinsY(), L + 1, L + 1, "e");
  p->SetDirectory(nullptr);
  for (int i = 1; i <= p->GetNbinsX(); i++)
  {
    const double r1 = p->GetXaxis()->GetBinLowEdge(i), r2 = p->GetXaxis()->GetBinUpEdge(i), A = M_PI * (r2 * r2 - r1 * r1) * nj;
    p->SetBinContent(i, p->GetBinContent(i) / A);
    p->SetBinError(i, p->GetBinError(i) / A);
  }
  double bg = 0;
  int nb = 0;
  for (int i = p->FindBin(0.81); i <= p->FindBin(0.99); i++, nb++) bg += p->GetBinContent(i);
  if (nb) bg /= nb;
  for (int i = 1; i <= p->GetNbinsX(); i++) p->SetBinContent(i, p->GetBinContent(i) - bg);
  p->GetXaxis()->SetRangeUser(0, 0.5);
  return p;
}
double nJets(int k, bool sim)
{
  std::unique_ptr<TH1> h(get(k, sim, "h_nJets"));
  return h ? h->GetBinContent(1) : 0;
}

//____________________________________________________________ drawing
struct Cv
{
  TH1 *h;
  std::string lab;
  int col, mk;
};
void padTitle(const std::string &t)
{
  TLatex l;
  l.SetNDC();
  l.SetTextFont(42);
  l.SetTextSize(0.05);
  l.DrawLatex(gPad->GetLeftMargin(), 1 - gPad->GetTopMargin() + 0.025, t.c_str());
}
void draw(std::vector<Cv> cs, const std::string &title, const std::string &xt, const std::string &yt, double ylo = NAN, double yhi = NAN,
          double xlo = NAN, double xhi = NAN, double refLine = NAN)
{
  cs.erase(std::remove_if(cs.begin(), cs.end(), [](const Cv &c) { return !c.h; }), cs.end());
  if (cs.empty())
  {
    padTitle(title + "   [no input]");
    return;
  }
  double mx = -1e300, mn = 1e300;
  for (auto &c : cs)
  {
    for (int i = 1; i <= c.h->GetNbinsX(); i++)
    {
      const double x = c.h->GetXaxis()->GetBinCenter(i), v = c.h->GetBinContent(i), e = c.h->GetBinError(i);
      if ((v == 0 && e == 0) || !std::isfinite(v)) continue;
      if (!std::isnan(xlo) && (x < xlo || x > xhi)) continue;
      mx = std::max(mx, v + e);
      mn = std::min(mn, v - e);
    }
  }
  if (mx < -1e299)
  {
    mx = 1;
    mn = 0;
  }
  TH1 *fr = clone(cs[0].h);
  fr->Reset("ICES");
  fr->SetStats(false);
  fr->SetTitle("");
  if (!std::isnan(xlo)) fr->GetXaxis()->SetRangeUser(xlo, xhi);
  fr->SetMinimum(std::isnan(ylo) ? std::min(0.0, mn) : ylo);
  fr->SetMaximum(std::isnan(yhi) ? mx + 0.45 * (mx - std::min(0.0, mn)) : yhi);
  fr->GetXaxis()->SetTitle(xt.c_str());
  fr->GetYaxis()->SetTitle(yt.c_str());
  fr->Draw("AXIS");
  if (!std::isnan(refLine))
  {
    auto *l = new TLine(fr->GetXaxis()->GetBinLowEdge(fr->GetXaxis()->GetFirst()), refLine, fr->GetXaxis()->GetBinUpEdge(fr->GetXaxis()->GetLast()), refLine);
    l->SetLineStyle(2);
    l->SetLineColor(kGray + 2);
    l->Draw();
  }
  auto *leg = new TLegend(0.5, 0.88 - 0.055 * cs.size(), 0.95, 0.89);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.04);
  for (auto &c : cs)
  {
    auto *g = new TGraphErrors();
    for (int i = 1; i <= c.h->GetNbinsX(); i++)
    {
      const double x = c.h->GetXaxis()->GetBinCenter(i), v = c.h->GetBinContent(i), e = c.h->GetBinError(i);
      if ((v == 0 && e == 0) || !std::isfinite(v)) continue;
      if (!std::isnan(xlo) && (x < xlo || x > xhi)) continue;
      const int n = g->GetN();
      g->SetPoint(n, x, v);
      g->SetPointError(n, 0.5 * c.h->GetXaxis()->GetBinWidth(i), e);
    }
    g->SetLineColor(c.col);
    g->SetMarkerColor(c.col);
    g->SetMarkerStyle(c.mk);
    g->SetMarkerSize(c.mk == 22 || c.mk == 26 ? 1.15 : 0.9);
    g->Draw("P SAME");
    if (!c.lab.empty()) leg->AddEntry(g, c.lab.c_str(), "pe");
  }
  leg->Draw();
  padTitle(title);
}
// data and sim of both seedings
std::vector<Cv> four(TH1 *caD, TH1 *caS, TH1 *pD, TH1 *pS)
{
  return {{caD, "CA data", sets[0].col, 20}, {caS, "CA sim", sets[0].col, 22}, {pD, "poly data", sets[1].col, 20}, {pS, "poly sim", sets[1].col, 22}};
}
std::vector<Cv> two(TH1 *ca, TH1 *p) { return {{ca, "CA: data / sim", sets[0].col, 20}, {p, "poly: data / sim", sets[1].col, 21}}; }

void page(const std::string &title, int nx, int ny)
{
  can->Clear();
  can->cd();
  auto *tp = new TPad(U().c_str(), "", 0, 0.955, 1, 1);
  tp->Draw();
  mainPad = new TPad(U().c_str(), "", 0, 0, 1, 0.955);
  mainPad->Draw();
  tp->cd();
  TLatex l;
  l.SetNDC();
  l.SetTextFont(62);
  l.SetTextSize(0.5);
  l.DrawLatex(0.01, 0.3, title.c_str());
  mainPad->Divide(nx, ny, 0.002, 0.002);
}
void flush(const std::string &bm)
{
  can->cd();
  can->Print(pdf.c_str(), ("Title:" + bm).c_str());
  nPages++;
}
void cd(int i) { mainPad->cd(i); }

//____________________________________________________________ pages
void pageVsLevel(const std::string &cone, int c)
{
  const char *ct[3] = {"p_{T} > 0.2", "p_{T} > 0.5", "p_{T} > 1.0"};
  page(std::string("<N> per jet vs cut level, ") + (cone == "diff" ? "jet cone - perp cone" : cone == "jet" ? "jet cone" : "perp cone") + ", " + ct[c] +
           " GeV, 15 < p_{T}^{jet} < 30 GeV (top: data / sim of both seedings, bottom: data / sim)",
       4, 2);
  for (int o = 0; o < 4; o++)
  {
    TH1 *v[2][2];
    for (int k = 0; k < 2; k++)
    {
      for (int s = 0; s < 2; s++) v[k][s] = vsLevel(k, s, o, c, cone);
    }
    cd(o + 1);
    gPad->SetBottomMargin(0.2);
    draw(four(v[0][0], v[0][1], v[1][0], v[1][1]), oTitle[o], "", "<N> per jet");
    cd(o + 5);
    gPad->SetBottomMargin(0.2);
    draw(two(ratio(v[0][0], v[0][1]), ratio(v[1][0], v[1][1])), std::string(oTitle[o]) + ": data / sim", "", "data / sim", 0, 1.6, NAN, NAN, 1);
  }
  flush(std::string("vs level ") + cone + " pT" + std::to_string(c));
}

void pageVsJetPt()
{
  page("<N> per jet vs jet p_{T}, p_{T} > 0.5 GeV (tracks: all cuts, seeds: crossing 0); bottom: data / sim", 4, 2);
  for (int o = 0; o < 4; o++)
  {
    const std::string n = std::string("h_n_") + oName[o] + "_pt05_jet";
    TH1 *v[2][2];
    for (int k = 0; k < 2; k++)
    {
      for (int s = 0; s < 2; s++)
      {
        std::unique_ptr<TH1> h(get(k, s, n));
        v[k][s] = meanVsPt(h.get(), oFinal[o]);
      }
    }
    cd(o + 1);
    draw(four(v[0][0], v[0][1], v[1][0], v[1][1]), oTitle[o], "p_{T}^{jet} [GeV]", "<N> per jet", NAN, NAN, 15, 60);
    cd(o + 5);
    draw(two(ratio(v[0][0], v[0][1]), ratio(v[1][0], v[1][1])), std::string(oTitle[o]) + ": data / sim", "p_{T}^{jet} [GeV]", "data / sim", 0, 1.6, 15, 60, 1);
  }
  flush("vs jet pT");
}

void pageDR()
{
  page("Background-subtracted density per jet vs #DeltaR to the jet axis, data / sim, p_{T} > 0.5 GeV (all selected jets)", 4, 1);
  const char *n[3] = {"h_dR_pt_tpc", "h_dR_pt_si", "h_dR_pt_trk"};
  const int L[3] = {0, 0, 7};
  const char *t[3] = {"TPC seeds, no crossing cut", "Si seeds, no crossing cut", "tracks, all cuts"};
  TH1 *r[2][3];
  for (int k = 0; k < 2; k++)
  {
    const double njD = nJets(k, false), njS = nJets(k, true);
    for (int i = 0; i < 3; i++)
    {
      std::unique_ptr<TH1> hd(D(k, n[i])), hs(S(k, n[i]));
      r[k][i] = ratio(density(hd.get(), L[i], njD), density(hs.get(), L[i], njS));
    }
  }
  for (int i = 0; i < 3; i++)
  {
    cd(i + 1);
    draw(two(r[0][i], r[1][i]), t[i], "#DeltaR to jet axis", "data / sim", 0, 1.6, 0, 0.5, 1);
  }
  cd(4);
  draw(two(ratio(r[0][0], r[0][1]), ratio(r[1][0], r[1][1])), "TPC / Si (axis smearing cancels)", "#DeltaR to jet axis", "(data / sim)_{TPC} / (data / sim)_{Si}", 0, 1.6, 0, 0.5, 1);
  flush("vs dR");
}

void pageZeroAndEff()
{
  page("Jets without objects (top), and simulation truth efficiency (bottom; tracks: CA truth map vs poly kinematic match)", 4, 2);
  {
    TH1 *v[2][2];
    for (int k = 0; k < 2; k++)
    {
      for (int s = 0; s < 2; s++)
      {
        std::unique_ptr<TH1> h(get(k, s, "h_n_trk_pt05_jet"));
        v[k][s] = zeroFracVsPt(h.get(), 7);
      }
    }
    cd(1);
    draw(four(v[0][0], v[0][1], v[1][0], v[1][1]), "jets with no track p_{T} > 0.5 passing all cuts", "p_{T}^{jet} [GeV]", "fraction of jets", 0, 0.8, 15, 60);
    for (int k = 0; k < 2; k++)
    {
      for (int s = 0; s < 2; s++)
      {
        std::unique_ptr<TH1> h(get(k, s, "h_n_si_pt05_jet"));
        v[k][s] = zeroFracVsPt(h.get(), 1);
      }
    }
    cd(2);
    draw(four(v[0][0], v[0][1], v[1][0], v[1][1]), "jets with no crossing-0 Si seed p_{T} > 0.5", "p_{T}^{jet} [GeV]", "fraction of jets", 0, 0.8, 15, 60);
  }
  // duplicates: mean number of TPC seeds matched per charged primary (merging lowers, splitting raises it)
  cd(3);
  {
    std::vector<Cv> cs;
    for (int k = 0; k < 2; k++)
    {
      std::unique_ptr<TH1> h(S(k, "h_dupl_tpc"));
      auto *h3 = dynamic_cast<TH3 *>(h.get());
      if (!h3) continue;
      h3->GetZaxis()->SetRange(1, 1);
      std::unique_ptr<TH2D> s((TH2D *) h3->Project3D("yxe"));
      std::unique_ptr<TProfile> p(s->ProfileX(U().c_str(), 2, s->GetNbinsY()));  // particles with >= 1 seed
      auto *r = p->ProjectionX(U().c_str());
      r->SetDirectory(nullptr);
      cs.push_back({r, k ? "poly sim" : "CA sim", sets[k].col, 22});
    }
    gPad->SetLogx();
    draw(cs, "sim: TPC seeds per found charged primary", "truth p_{T} [GeV]", "<seeds | #geq 1>", 0.9, 1.6, 0.2, 20, 1);
  }
  cd(4);
  {
    // the same in jet cones is not stored; show the efficiency vs dR to the closest truth jet instead
    std::vector<Cv> cs;
    for (int k = 0; k < 2; k++)
    {
      std::unique_ptr<TH1> num(S(k, "h_effNum_tpc_dRjet")), den(S(k, "h_effDen_dRjet"));
      auto *n3 = dynamic_cast<TH3 *>(num.get());
      auto *d2 = dynamic_cast<TH2 *>(den.get());
      if (!n3 || !d2) continue;
      std::unique_ptr<TH1D> pn(n3->ProjectionX(U().c_str(), 1, 1, 1, 1, "e")), pd(d2->ProjectionX(U().c_str(), 1, 1, "e"));
      auto *r = (TH1D *) pn->Clone(U().c_str());
      r->SetDirectory(nullptr);
      r->Divide(pn.get(), pd.get(), 1, 1, "B");
      cs.push_back({r, k ? "poly sim" : "CA sim", sets[k].col, 22});
    }
    draw(cs, "sim: TPC seed efficiency vs #DeltaR to the closest truth jet", "#DeltaR to closest truth jet", "efficiency", 0, 1.2, 0, 1);
  }
  // efficiency vs truth pT, all particles and particles in truth jet cones
  const char *eo[2] = {"tpc", "trk"};
  const char *et[2] = {"TPC seeds (any crossing)", "tracks (all cuts)"};
  const int eL[2] = {0, 7};
  for (int i = 0; i < 2; i++)
  {
    for (int inJ = 0; inJ < 2; inJ++)
    {
      std::vector<Cv> cs;
      for (int k = 0; k < 2; k++)
      {
        std::unique_ptr<TH1> num(S(k, std::string("h_effNum_") + eo[i] + "_pt")), den(S(k, "h_effDen_pt"));
        auto *n3 = dynamic_cast<TH3 *>(num.get());
        auto *d2 = dynamic_cast<TH2 *>(den.get());
        if (!n3 || !d2) continue;
        std::unique_ptr<TH1D> pn(n3->ProjectionX(U().c_str(), inJ + 1, inJ + 1, eL[i] + 1, eL[i] + 1, "e")), pd(d2->ProjectionX(U().c_str(), inJ + 1, inJ + 1, "e"));
        auto *r = (TH1D *) pn->Clone(U().c_str());
        r->SetDirectory(nullptr);
        r->Divide(pn.get(), pd.get(), 1, 1, "B");
        cs.push_back({r, k ? "poly sim" : "CA sim", sets[k].col, 22});
      }
      cd(5 + 2 * i + inJ);
      gPad->SetLogx();
      draw(cs, std::string("sim efficiency: ") + et[i] + (inJ ? ", in truth jet cones" : ", all"), "truth p_{T} [GeV]", "efficiency", 0, 1.2, 0.2, 20);
    }
  }
  flush("jets without objects, sim efficiency");
}

void load(Set &st, const std::string &data, const std::string &sims)
{
  if (!data.empty())
  {
    st.d = TFile::Open(data.c_str());
    if (!st.d || st.d->IsZombie())
    {
      std::cout << "compareSeeding: cannot open " << data << std::endl;
      st.d = nullptr;
    }
  }
  std::stringstream ss(sims);
  std::string f;
  while (std::getline(ss, f, ','))
  {
    if (f.empty()) continue;
    auto *tf = TFile::Open(f.c_str());
    if (!tf || tf->IsZombie()) continue;
    auto *sn = (TH1 *) tf->Get("h_sampleNorm");
    st.s.push_back({tf, sn ? sn->GetBinContent(1) : 0});
  }
  std::cout << st.lab << ": data " << (st.d ? "yes" : "no") << ", " << st.s.size() << " sim files" << std::endl;
}
}  // namespace cmpseed

void compareSeeding(const std::string &caData = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/data_Jet10MBD_ana573.root",
                    const std::string &caSims =
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v4/merged/sim_jet12_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v4/merged/sim_jet20_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v4/merged/sim_jet30_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v4/merged/sim_jet40_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v4/merged/sim_jet50_nopileup.root",
                    const std::string &polyData = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/data_Jet10MBD_ana581.root",
                    const std::string &polySims =
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/simPoly_jet12_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/simPoly_jet20_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/simPoly_jet30_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/simPoly_jet40_nopileup.root,"
                        "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v5/merged/simPoly_jet50_nopileup.root",
                    const std::string &outPdf = "compareSeeding.pdf")
{
  using namespace cmpseed;
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  gErrorIgnoreLevel = kWarning;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadLeftMargin(0.15);
  gStyle->SetPadRightMargin(0.04);
  gStyle->SetPadTopMargin(0.1);
  gStyle->SetPadBottomMargin(0.14);
  gStyle->SetLabelSize(0.045, "xyz");
  gStyle->SetTitleSize(0.05, "xyz");
  gStyle->SetTitleOffset(1.45, "y");

  sets[0].lab = "CA";
  sets[0].col = kAzure + 2;
  sets[1].lab = "poly";
  sets[1].col = kRed + 1;
  load(sets[0], caData, caSims);
  load(sets[1], polyData, polySims);

  pdf = outPdf;
  can = new TCanvas("cs_can", "", 1800, 1050);
  can->Print((pdf + "[").c_str());
  for (const std::string cone : {"jet", "diff", "perp"}) pageVsLevel(cone, 1);
  pageVsLevel("diff", 0);
  pageVsJetPt();
  pageDR();
  pageZeroAndEff();
  can->Clear();
  can->Print((pdf + "]").c_str());
  std::cout << "compareSeeding: " << nPages << " pages written to " << pdf << std::endl;
}
