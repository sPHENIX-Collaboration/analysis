/*
 * 2D event displays from the "evd" tree written by trackCaloEventDisplay (Fun4All_eventDisplay_data.C).
 *
 *   root -b -q 'drawEventDisplay.C+("eventDisplay_79510.root", "eventDisplay_79510.pdf")'
 *
 * Colours everywhere: track crossing 0 = blue, crossing != 0 = red, crossing unset = orange.
 * Tracks within dR < 0.4 of a calo jet (pT > 15 GeV) are drawn thick, the others thin and faint.
 *
 * Two crossing tests per track. A TPC cluster moves in z by dzdx (about 0.8 cm) per crossing;
 * z0 = cluster z for crossing 0, s = helix path length in the transverse plane.
 *  x_Si : z = a + b s is fitted to the MVTX / INTT clusters (>= 2), and x_Si is the crossing that
 *         best lines the TPC clusters (>= 5) up with that line,
 *           x_Si = -sum dzdx_i (z0_i - f(s_i)) / sum dzdx_i^2
 *         It assumes the TPC and silicon clusters come from the same particle: a wrong TPC-Si
 *         match gives a large residual RMS even at x_Si.
 *  x_vtx: the TPC clusters alone are fitted with a line for each crossing, and x_vtx is the
 *         crossing whose line points back to the MBD vertex. Independent of the silicon, but the
 *         extrapolation from r > 30 cm to r = 0 makes it a few crossings wide.
 *
 * Pages: 1 summary over all events (tests minus assigned crossing for jet tracks), then per event
 *   page 1: a) x-y  b) r-z (r signed by the hemisphere of the leading jet)
 *           c) eta-phi calo towers (eta from the MBD vertex), jets and tracks  d) table of jet tracks
 *   page 2 (jet tracks): a) r-z with silicon fit lines  b) TPC z residual to the silicon fit at the
 *           assigned crossing (filled) and at x_Si (open)  c) x-y around the jets
 *           d) residual RMS vs crossing hypothesis relative to the assigned crossing
 */
#include <TCanvas.h>
#include <TEllipse.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMarker.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace evd
{
  const int kXUnset = 32767;  // SHRT_MAX: crossing not set
  const double kB = 1.4;      // T

  struct Ev
  {
    int run{0}, evt{0};
    float mbdZ{0}, vdrift{0};
    std::vector<float> *v_x{nullptr}, *v_y{nullptr}, *v_z{nullptr};
    std::vector<int> *v_id{nullptr}, *v_xing{nullptr}, *v_ntrk{nullptr};
    std::vector<float> *j_pt{nullptr}, *j_eta{nullptr}, *j_phi{nullptr}, *j_e{nullptr};
    std::vector<int> *t_calo{nullptr};
    std::vector<float> *t_eta{nullptr}, *t_etaV{nullptr}, *t_phi{nullptr}, *t_e{nullptr};
    std::vector<float> *c_x{nullptr}, *c_y{nullptr}, *c_z0{nullptr}, *c_dzdx{nullptr}, *c_adc{nullptr};
    std::vector<int> *c_layer{nullptr}, *c_det{nullptr}, *c_dispXing{nullptr};
    std::vector<int> *k_id{nullptr}, *k_q{nullptr}, *k_xing{nullptr}, *k_nmvtx{nullptr}, *k_nintt{nullptr}, *k_ntpc{nullptr};
    std::vector<int> *k_ntpot{nullptr}, *k_vtxid{nullptr}, *k_siIdx{nullptr}, *k_tpcIdx{nullptr}, *k_first{nullptr}, *k_n{nullptr};
    std::vector<float> *k_pt{nullptr}, *k_eta{nullptr}, *k_phi{nullptr}, *k_quality{nullptr}, *k_dcaxy{nullptr}, *k_dcaz{nullptr};
    std::vector<float> *k_dRjet{nullptr}, *k_pcax{nullptr}, *k_pcay{nullptr}, *k_pcaz{nullptr};
    std::vector<int> *trkClu{nullptr};
    std::vector<int> *s_idx{nullptr}, *s_xing{nullptr}, *s_first{nullptr}, *s_n{nullptr};
    std::vector<float> *s_pt{nullptr}, *s_eta{nullptr}, *s_phi{nullptr}, *s_z{nullptr};
    std::vector<int> *siClu{nullptr};
    std::vector<int> *p_idx{nullptr}, *p_q{nullptr}, *p_xing{nullptr}, *p_first{nullptr}, *p_n{nullptr};
    std::vector<float> *p_pt{nullptr}, *p_eta{nullptr}, *p_phi{nullptr}, *p_z{nullptr};
    std::vector<int> *tpcClu{nullptr};
    std::vector<int> *m_tpcIdx{nullptr}, *m_siIdx{nullptr}, *m_xing{nullptr}, *m_est{nullptr}, *m_cat{nullptr};
  };

  void attach(TTree *t, Ev &e)
  {
    t->SetBranchAddress("run", &e.run);
    t->SetBranchAddress("evt", &e.evt);
    t->SetBranchAddress("mbdZ", &e.mbdZ);
    t->SetBranchAddress("vdrift", &e.vdrift);
#define B(n) t->SetBranchAddress(#n, &e.n)
    B(v_x); B(v_y); B(v_z); B(v_id); B(v_xing); B(v_ntrk);
    B(j_pt); B(j_eta); B(j_phi); B(j_e);
    B(t_calo); B(t_eta); B(t_etaV); B(t_phi); B(t_e);
    B(c_x); B(c_y); B(c_z0); B(c_dzdx); B(c_adc); B(c_layer); B(c_det); B(c_dispXing);
    B(k_id); B(k_q); B(k_xing); B(k_nmvtx); B(k_nintt); B(k_ntpc); B(k_ntpot); B(k_vtxid); B(k_siIdx); B(k_tpcIdx);
    B(k_first); B(k_n); B(k_pt); B(k_eta); B(k_phi); B(k_quality); B(k_dcaxy); B(k_dcaz); B(k_dRjet);
    B(k_pcax); B(k_pcay); B(k_pcaz); B(trkClu);
    B(s_idx); B(s_xing); B(s_first); B(s_n); B(s_pt); B(s_eta); B(s_phi); B(s_z); B(siClu);
    B(p_idx); B(p_q); B(p_xing); B(p_first); B(p_n); B(p_pt); B(p_eta); B(p_phi); B(p_z); B(tpcClu);
    B(m_tpcIdx); B(m_siIdx); B(m_xing); B(m_est); B(m_cat);
#undef B
  }

  int xingColor(int x) { return x == 0 ? kAzure + 1 : (x == kXUnset ? kOrange + 1 : kRed + 1); }
  std::string xs(int x) { return x == kXUnset ? "unset" : std::to_string(x); }
  double dphi(double a, double b) { return std::remainder(a - b, 2 * M_PI); }
  int dispX(int x) { return x == kXUnset ? 0 : x; }

  // transverse path length to radius r for a helix of transverse momentum pt [GeV]
  double pathS(double r, double pt)
  {
    const double R = 100. * pt / (0.3 * kB);  // cm
    const double a = r / (2 * R);
    return a < 1 ? 2 * R * std::asin(a) : r;
  }

  struct XTest
  {
    bool ok{false};          // silicon test done
    double a{0}, b{0};       // silicon fit z = a + b s
    double xBest{NAN};       // continuous best crossing, silicon test
    int xRound{kXUnset};
    double rmsAssigned{NAN}, rmsBest{NAN};
    bool okVtx{false};       // vertex test done
    double xVtx{NAN};
    int nSi{0}, nTpc{0};
    std::vector<int> tpc;    // TPC cluster indices
  };

  double rmsAt(const Ev &e, int t, const XTest &r, double x)
  {
    double s2 = 0;
    for (int c : r.tpc)
    {
      const double f = r.a + r.b * pathS(std::hypot(e.c_x->at(c), e.c_y->at(c)), e.k_pt->at(t));
      const double d = e.c_z0->at(c) + x * e.c_dzdx->at(c) - f;
      s2 += d * d;
    }
    return r.tpc.empty() ? NAN : std::sqrt(s2 / r.tpc.size());
  }

  // both crossing tests for track t (see the header)
  XTest crossingTest(const Ev &e, int t)
  {
    XTest r;
    const double pt = e.k_pt->at(t);
    double S = 0, Ss = 0, Sz = 0, Sss = 0, Ssz = 0;
    for (int i = e.k_first->at(t); i < e.k_first->at(t) + e.k_n->at(t); i++)
    {
      const int c = e.trkClu->at(i);
      const int det = e.c_det->at(c);
      if (det == 2)
      {
        r.tpc.push_back(c);
        continue;
      }
      if (det != 0 && det != 1) continue;
      const double s = pathS(std::hypot(e.c_x->at(c), e.c_y->at(c)), pt);
      const double sig = det == 0 ? 0.005 : 0.5;  // MVTX pixels / INTT strips along z [cm]
      const double w = 1 / (sig * sig);
      S += w;
      Ss += w * s;
      Sz += w * e.c_z0->at(c);
      Sss += w * s * s;
      Ssz += w * s * e.c_z0->at(c);
      r.nSi++;
    }
    r.nTpc = r.tpc.size();
    if (r.nTpc < 5) return r;

    // vertex test: line fits of z0(s) and dzdx(s) to the TPC clusters, intercepts a0 and a1
    {
      double n = 0, sS = 0, sSS = 0, sZ = 0, sSZ = 0, sD = 0, sSD = 0;
      for (int c : r.tpc)
      {
        const double s = pathS(std::hypot(e.c_x->at(c), e.c_y->at(c)), pt);
        n++;
        sS += s;
        sSS += s * s;
        sZ += e.c_z0->at(c);
        sSZ += s * e.c_z0->at(c);
        sD += e.c_dzdx->at(c);
        sSD += s * e.c_dzdx->at(c);
      }
      const double D = n * sSS - sS * sS;
      if (std::abs(D) > 0)
      {
        const double a0 = (sZ * sSS - sS * sSZ) / D;
        const double a1 = (sD * sSS - sS * sSD) / D;
        if (std::abs(a1) > 1e-3 && std::isfinite(e.mbdZ))
        {
          r.xVtx = (e.mbdZ - a0) / a1;
          r.okVtx = true;
        }
      }
    }

    const double D = S * Sss - Ss * Ss;
    if (r.nSi < 2 || !(std::abs(D) > 0)) return r;
    r.b = (S * Ssz - Ss * Sz) / D;
    r.a = (Sz - r.b * Ss) / S;
    double num = 0, den = 0;
    for (int c : r.tpc)
    {
      const double f = r.a + r.b * pathS(std::hypot(e.c_x->at(c), e.c_y->at(c)), pt);
      num += e.c_dzdx->at(c) * (e.c_z0->at(c) - f);
      den += e.c_dzdx->at(c) * e.c_dzdx->at(c);
    }
    if (!(den > 0)) return r;
    r.xBest = -num / den;
    r.xRound = std::lround(r.xBest);
    const int xa = e.k_xing->at(t);
    r.rmsAssigned = xa == kXUnset ? NAN : rmsAt(e, t, r, xa);
    r.rmsBest = rmsAt(e, t, r, r.xRound);
    r.ok = true;
    return r;
  }

  void detectorCircles()
  {
    for (double rr : {2.5, 4.0, 7.2, 10.3, 30.0, 78.0})
    {
      auto *el = new TEllipse(0, 0, rr, rr);
      el->SetFillStyle(0);
      el->SetLineColor(kGray);
      el->SetLineStyle(rr > 20 ? 1 : 3);
      el->Draw();
    }
  }

  TLegend *xingLegend(double x1, double y1, double x2, double y2)
  {
    auto *leg = new TLegend(x1, y1, x2, y2);
    leg->SetTextSize(0.035);
    leg->SetFillStyle(0);
    leg->SetBorderSize(0);
    const char *lab[3] = {"track crossing 0", "track crossing #neq 0", "track crossing unset"};
    const int xv[3] = {0, 1, kXUnset};
    for (int i = 0; i < 3; i++)
    {
      auto *g = new TGraph();
      g->SetLineColor(xingColor(xv[i]));
      g->SetMarkerColor(xingColor(xv[i]));
      g->SetMarkerStyle(20);
      g->SetLineWidth(3);
      leg->AddEntry(g, lab[i], "l");
    }
    return leg;
  }
}  // namespace evd

void drawEventDisplay(const char *infile = "eventDisplay_79510.root", const char *pdf = "eventDisplay_79510.pdf",
                      const float trkPtMin = 0.5, const int maxEvents = 50)
{
  using namespace evd;
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetNumberContours(50);
  gStyle->SetPaperSize(29.7, 21);  // A4 landscape: the 4:3 canvases fill the (rotated) PDF page
  gStyle->SetTitleFontSize(0.045);

  TFile *f = TFile::Open(infile);
  if (!f || f->IsZombie()) return;
  TTree *t = (TTree *) f->Get("evd");
  if (!t) return;
  Ev e;
  attach(t, e);
  const int nEv = std::min<int>(t->GetEntries(), maxEvents);

  // ---------------- summary over all events: jet tracks
  TH1F *hSi[2], *hVtx[2];
  const char *grp[2] = {"assigned crossing 0", "assigned crossing #neq 0"};
  for (int g = 0; g < 2; g++)
  {
    hSi[g] = new TH1F(Form("hSi%d", g), ";x_{Si} - assigned crossing;jet tracks", 60, -15, 15);
    hVtx[g] = new TH1F(Form("hVtx%d", g), ";x_{vtx} - assigned crossing;jet tracks", 60, -30, 30);
  }
  auto *hSiSeed = new TH1F("hSiSeed", ";x_{Si} - seed crossing;jet tracks", 60, -15, 15);
  auto *hTpcSeed = new TH1F("hTpcSeed", ";x_{Si} - seed crossing;jet tracks", 60, -15, 15);
  auto *hRms = new TH2F("hRms", ";TPC residual RMS at assigned crossing [cm];at x_{Si} [cm]", 40, 0, 4, 40, 0, 4);
  int nJT = 0, nOk = 0, nUnset = 0;
  for (int i = 0; i < nEv; i++)
  {
    t->GetEntry(i);
    std::map<int, int> siRow, tpcRow;
    for (size_t k = 0; k < e.s_idx->size(); k++) siRow[e.s_idx->at(k)] = k;
    for (size_t k = 0; k < e.p_idx->size(); k++) tpcRow[e.p_idx->at(k)] = k;
    for (size_t k = 0; k < e.k_id->size(); k++)
    {
      if (e.k_pt->at(k) < trkPtMin || e.k_dRjet->at(k) > 0.4) continue;
      nJT++;
      const int xa = e.k_xing->at(k);
      if (xa == kXUnset)
      {
        nUnset++;
        continue;
      }
      const XTest xt = crossingTest(e, k);
      const int g = xa == 0 ? 0 : 1;
      if (xt.okVtx) hVtx[g]->Fill(std::clamp(xt.xVtx - xa, -29.9, 29.9));
      if (!xt.ok) continue;
      nOk++;
      hSi[g]->Fill(std::clamp(xt.xBest - xa, -14.9, 14.9));
      hRms->Fill(std::min(xt.rmsAssigned, 3.99), std::min(xt.rmsBest, 3.99));
      if (siRow.count(e.k_siIdx->at(k)) && e.s_xing->at(siRow[e.k_siIdx->at(k)]) != kXUnset)
        hSiSeed->Fill(std::clamp(xt.xBest - e.s_xing->at(siRow[e.k_siIdx->at(k)]), -14.9, 14.9));
      if (tpcRow.count(e.k_tpcIdx->at(k)) && e.p_xing->at(tpcRow[e.k_tpcIdx->at(k)]) != kXUnset)
        hTpcSeed->Fill(std::clamp(xt.xBest - e.p_xing->at(tpcRow[e.k_tpcIdx->at(k)]), -14.9, 14.9));
    }
  }
  TCanvas *cs = new TCanvas("cs", "", 1600, 1200);
  cs->Divide(2, 2);
  auto overlay = [&](int pad, TH1F *a, TH1F *b, const char *la, const char *lb, int ca, int cb, const char *title)
  {
    cs->cd(pad);
    gPad->SetLeftMargin(0.12);
    a->SetLineColor(ca);
    b->SetLineColor(cb);
    a->SetLineWidth(2);
    b->SetLineWidth(2);
    b->SetLineStyle(2);
    a->SetMaximum(1.25 * std::max({a->GetMaximum(), b->GetMaximum(), 1.0}));
    a->SetTitle(title);
    a->Draw("hist");
    b->Draw("hist same");
    auto *leg = new TLegend(0.14, 0.75, 0.6, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.04);
    leg->AddEntry(a, Form("%s (%.0f)", la, a->GetEntries()), "l");
    leg->AddEntry(b, Form("%s (%.0f)", lb, b->GetEntries()), "l");
    leg->Draw();
  };
  overlay(1, hSi[0], hSi[1], grp[0], grp[1], kAzure + 1, kRed + 1, "Silicon test: TPC clusters lined up with the track's own MVTX/INTT clusters");
  overlay(2, hVtx[0], hVtx[1], grp[0], grp[1], kAzure + 1, kRed + 1, "Vertex test: TPC-only line pointing to the MBD vertex");
  overlay(3, hSiSeed, hTpcSeed, "x_{Si} - Si-seed crossing", "x_{Si} - TPC-seed crossing", kViolet + 1, kGreen + 2, "Which seed crossing agrees with the silicon test");
  cs->cd(4);
  gPad->SetLeftMargin(0.12);
  gPad->SetRightMargin(0.13);
  hRms->SetTitle("TPC z residual to the silicon fit");
  hRms->Draw("colz");
  TLatex tl;
  tl.SetNDC();
  tl.SetTextSize(0.035);
  tl.DrawLatex(0.15, 0.84, Form("%d events, %d jet tracks (p_{T} > %.1f, #DeltaR < 0.4)", nEv, nJT, trkPtMin));
  tl.DrawLatex(0.15, 0.79, Form("%d with the silicon test, %d unset crossing", nOk, nUnset));
  cs->Print(nEv > 0 ? Form("%s(", pdf) : pdf);

  // ---------------- per event
  for (int i = 0; i < nEv; i++)
  {
    t->GetEntry(i);
    std::map<int, int> siRow, tpcRow;
    for (size_t k = 0; k < e.s_idx->size(); k++) siRow[e.s_idx->at(k)] = k;
    for (size_t k = 0; k < e.p_idx->size(); k++) tpcRow[e.p_idx->at(k)] = k;
    int lead = -1;
    for (size_t j = 0; j < e.j_pt->size(); j++)
    {
      if (std::abs(e.j_eta->at(j)) < 0.7 && (lead < 0 || e.j_pt->at(j) > e.j_pt->at(lead))) lead = j;
    }
    const double phiLead = lead >= 0 ? e.j_phi->at(lead) : 0;
    std::vector<char> onTrack(e.c_x->size(), 0);
    for (size_t k = 0; k < e.k_id->size(); k++)
    {
      if (e.k_pt->at(k) < trkPtMin) continue;
      for (int q = e.k_first->at(k); q < e.k_first->at(k) + e.k_n->at(k); q++) onTrack[e.trkClu->at(q)] = 1;
    }
    auto sgnOf = [&](int c) { return std::cos(dphi(std::atan2(e.c_y->at(c), e.c_x->at(c)), phiLead)) >= 0 ? 1.0 : -1.0; };
    // track drawn as its clusters in radius order (x-y, or z and signed r)
    auto trackGraph = [&](int k, bool rz) -> TGraph *
    {
      const int x = dispX(e.k_xing->at(k));
      std::vector<std::array<double, 3>> p;  // r, u, v
      for (int q = e.k_first->at(k); q < e.k_first->at(k) + e.k_n->at(k); q++)
      {
        const int c = e.trkClu->at(q);
        const double r = std::hypot(e.c_x->at(c), e.c_y->at(c));
        if (rz)
          p.push_back({r, e.c_z0->at(c) + x * e.c_dzdx->at(c), sgnOf(c) * r});
        else
          p.push_back({r, (double) e.c_x->at(c), (double) e.c_y->at(c)});
      }
      if (p.size() < 2) return nullptr;
      std::sort(p.begin(), p.end());
      auto *g = new TGraph();
      for (auto &pp : p) g->AddPoint(pp[1], pp[2]);
      const bool inJet = e.k_dRjet->at(k) < 0.4;
      g->SetLineColorAlpha(xingColor(e.k_xing->at(k)), inJet ? 1.0 : 0.3);
      g->SetMarkerColorAlpha(xingColor(e.k_xing->at(k)), inJet ? 1.0 : 0.3);
      g->SetMarkerStyle(inJet ? 20 : 1);
      g->SetMarkerSize(0.35);
      g->SetLineWidth(inJet ? 3 : 1);
      return g;
    };
    auto grayClusters = [&](bool rz)
    {
      auto *g = new TGraph();
      for (size_t q = 0; q < e.c_x->size(); q++)
      {
        if (onTrack[q]) continue;
        const double r = std::hypot(e.c_x->at(q), e.c_y->at(q));
        if (rz)
          g->AddPoint(e.c_z0->at(q) + e.c_dispXing->at(q) * e.c_dzdx->at(q), sgnOf(q) * r);
        else
          g->AddPoint(e.c_x->at(q), e.c_y->at(q));
      }
      g->SetMarkerStyle(1);
      g->SetMarkerColor(kGray + 1);
      if (g->GetN()) g->Draw("P");
    };
    std::vector<int> jt;
    for (size_t k = 0; k < e.k_id->size(); k++)
    {
      if (e.k_pt->at(k) >= trkPtMin && e.k_dRjet->at(k) < 0.4) jt.push_back(k);
    }
    std::sort(jt.begin(), jt.end(), [&](int a, int b) { return e.k_pt->at(a) > e.k_pt->at(b); });

    TCanvas *c = new TCanvas(Form("c%d", i), "", 1600, 1200);
    c->Divide(2, 2);
    const std::string title = Form("Run %d, event %d, MBD z = %.1f cm", e.run, e.evt, e.mbdZ);

    // a) x-y
    c->cd(1);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(-80, -80, 80, 80, (title + ";x [cm];y [cm]").c_str());
    detectorCircles();
    grayClusters(false);
    for (int pass = 0; pass < 2; pass++)  // other tracks first, jet tracks on top
    {
      for (size_t k = 0; k < e.k_id->size(); k++)
      {
        if (e.k_pt->at(k) < trkPtMin || (e.k_dRjet->at(k) < 0.4) != (pass == 1)) continue;
        if (auto *g = trackGraph(k, false)) g->Draw("LP");
      }
    }
    for (size_t j = 0; j < e.j_pt->size(); j++)
    {
      if (e.j_pt->at(j) < 10) continue;
      auto *l = new TLine(0, 0, 80 * std::cos(e.j_phi->at(j)), 80 * std::sin(e.j_phi->at(j)));
      l->SetLineStyle(2);
      l->SetLineWidth(2);
      l->SetLineColor(kGreen + 2);
      l->Draw();
      TLatex jl;
      jl.SetTextSize(0.035);
      jl.SetTextColor(kGreen + 2);
      jl.DrawLatex(66 * std::cos(e.j_phi->at(j)), 66 * std::sin(e.j_phi->at(j)), Form("%.0f GeV", e.j_pt->at(j)));
    }

    // b) r-z
    c->cd(2);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(-105, -80, 105, 80, "tracks drawn at their crossing;z [cm];r [cm] (+ = leading-jet hemisphere)");
    for (double rr : {-78.0, -30.0, 30.0, 78.0})
    {
      auto *l = new TLine(-105, rr, 105, rr);
      l->SetLineColor(kGray);
      l->Draw();
    }
    grayClusters(true);
    for (int pass = 0; pass < 2; pass++)
    {
      for (size_t k = 0; k < e.k_id->size(); k++)
      {
        if (e.k_pt->at(k) < trkPtMin || (e.k_dRjet->at(k) < 0.4) != (pass == 1)) continue;
        if (auto *g = trackGraph(k, true)) g->Draw("LP");
      }
    }
    for (size_t v = 0; v < e.v_z->size(); v++)
    {
      auto *m = new TMarker(e.v_z->at(v), 0, 24);
      m->SetMarkerColor(xingColor(e.v_xing->at(v)));
      m->SetMarkerSize(1.5);
      m->Draw();
    }
    auto *mMbd = new TMarker(e.mbdZ, 0, 29);
    mMbd->SetMarkerColor(kGreen + 2);
    mMbd->SetMarkerSize(2.5);
    mMbd->Draw();
    {
      auto *leg = xingLegend(0.13, 0.12, 0.5, 0.34);
      leg->AddEntry(mMbd, "MBD vertex", "p");
      auto *gv = new TGraph();
      gv->SetMarkerStyle(24);
      leg->AddEntry(gv, "SVTX vertices (colour = crossing)", "p");
      leg->Draw();
    }

    // c) eta-phi
    c->cd(3);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.14);
    auto *hT = new TH2F(Form("hT%d", i), "towers (all calorimeters), jets, tracks (size #propto p_{T});#eta (from the MBD vertex);#phi;tower E [GeV]", 24, -1.1, 1.1, 64, -M_PI, M_PI);
    for (size_t q = 0; q < e.t_e->size(); q++) hT->Fill(e.t_etaV->at(q), e.t_phi->at(q), e.t_e->at(q));
    hT->SetMinimum(0.1);
    hT->Draw("colz");
    for (size_t j = 0; j < e.j_pt->size(); j++)
    {
      if (e.j_pt->at(j) < 10) continue;
      auto *el = new TEllipse(e.j_eta->at(j), e.j_phi->at(j), 0.4, 0.4);
      el->SetFillStyle(0);
      el->SetLineColor(kGreen + 2);
      el->SetLineWidth(2);
      el->Draw();
      TLatex jl;
      jl.SetTextSize(0.035);
      jl.SetTextColor(kGreen + 2);
      jl.DrawLatex(e.j_eta->at(j) - 0.25, e.j_phi->at(j) + 0.45, Form("%.1f GeV", e.j_pt->at(j)));
    }
    for (size_t k = 0; k < e.k_id->size(); k++)
    {
      if (e.k_pt->at(k) < trkPtMin) continue;
      auto *m = new TMarker(e.k_eta->at(k), e.k_phi->at(k), 20);
      m->SetMarkerColor(xingColor(e.k_xing->at(k)));
      m->SetMarkerSize(std::min(3.0, 0.6 + 0.3 * e.k_pt->at(k)));
      m->Draw();
    }

    // d) table of jet tracks
    c->cd(4);
    TLatex tx;
    tx.SetNDC();
    tx.SetTextFont(82);
    const int nRow = std::min<int>(jt.size(), 24);
    const double dy = nRow > 16 ? 0.034 : 0.045;
    tx.SetTextSize(nRow > 16 ? 0.028 : 0.033);
    tx.DrawLatex(0.01, 0.95, Form("Jet tracks (pT > %.1f GeV, dR < 0.4): %zu", trkPtMin, jt.size()));
    tx.DrawLatex(0.01, 0.95 - dy, "  pT   eta  xTrk  xSi xTPC pair M/I/ T  x_Si x_vtx rmsA rmsSi");
    const char *catName[5] = {"S=T", "Si", "TPC", "uns", "oth"};
    for (int r = 0; r < nRow; r++)
    {
      const int k = jt[r];
      const int sx = siRow.count(e.k_siIdx->at(k)) ? e.s_xing->at(siRow[e.k_siIdx->at(k)]) : kXUnset;
      const int px = tpcRow.count(e.k_tpcIdx->at(k)) ? e.p_xing->at(tpcRow[e.k_tpcIdx->at(k)]) : kXUnset;
      int cat = -1;
      for (size_t m = 0; m < e.m_tpcIdx->size(); m++)
      {
        if (e.m_tpcIdx->at(m) == e.k_tpcIdx->at(k) && e.m_siIdx->at(m) == e.k_siIdx->at(k)) cat = e.m_cat->at(m);
      }
      const XTest xt = crossingTest(e, k);
      tx.SetTextColor(xingColor(e.k_xing->at(k)));
      tx.DrawLatex(0.01, 0.95 - (r + 2) * dy,
                   Form("%5.1f %5.2f %5s %4s %4s %4s %d/%d/%2d %5s %5s %4s %4s", e.k_pt->at(k), e.k_eta->at(k), xs(e.k_xing->at(k)).c_str(),
                        xs(sx).c_str(), xs(px).c_str(), cat >= 0 ? catName[cat] : "-", e.k_nmvtx->at(k), e.k_nintt->at(k), e.k_ntpc->at(k),
                        xt.ok ? Form("%.1f", xt.xBest) : "-", xt.okVtx ? Form("%.0f", xt.xVtx) : "-",
                        xt.ok && std::isfinite(xt.rmsAssigned) ? Form("%.2f", xt.rmsAssigned) : "-", xt.ok ? Form("%.2f", xt.rmsBest) : "-"));
    }
    tx.SetTextColor(kBlack);
    tx.SetTextFont(42);
    tx.SetTextSize(0.028);
    tx.DrawLatex(0.01, 0.07, "xTrk/xSi/xTPC: track / Si-seed / TPC-seed crossing; pair: how the matching chose the crossing");
    tx.DrawLatex(0.01, 0.025, "x_Si, x_vtx: crossing tests (see summary); rmsA / rmsSi: TPC z residual [cm] at assigned / x_Si");
    c->Print(pdf);

    // ---------------- page 2: jet tracks
    TCanvas *c2 = new TCanvas(Form("c2_%d", i), "", 1600, 1200);
    c2->Divide(2, 2);
    double zlo = e.mbdZ, zhi = e.mbdZ;
    for (int k : jt)
    {
      for (int q = e.k_first->at(k); q < e.k_first->at(k) + e.k_n->at(k); q++)
      {
        const int cc = e.trkClu->at(q);
        const double z = e.c_z0->at(cc) + dispX(e.k_xing->at(k)) * e.c_dzdx->at(cc);
        zlo = std::min(zlo, z);
        zhi = std::max(zhi, z);
      }
    }
    c2->cd(1);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(0, zlo - 5, 80, zhi + 5, (title + ": jet tracks;r [cm];z [cm]").c_str());
    c2->cd(2);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(0, -6, 80, 6, "TPC z - silicon fit: filled = assigned crossing, open = x_{Si};r [cm];#Deltaz [cm]");
    auto *l0 = new TLine(0, 0, 80, 0);
    l0->SetLineStyle(2);
    l0->Draw();
    c2->cd(4);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(-10.5, 0, 10.5, 4, "TPC residual RMS to the silicon fit;crossing hypothesis - assigned crossing;RMS [cm]");
    for (int k : jt)
    {
      const XTest xt = crossingTest(e, k);
      const int col = xingColor(e.k_xing->at(k));
      const int xa = dispX(e.k_xing->at(k));
      auto *gT = new TGraph(), *gS = new TGraph(), *gA = new TGraph(), *gB = new TGraph();
      for (int q = e.k_first->at(k); q < e.k_first->at(k) + e.k_n->at(k); q++)
      {
        const int cc = e.trkClu->at(q);
        const double r = std::hypot(e.c_x->at(cc), e.c_y->at(cc));
        if (e.c_det->at(cc) == 2)
        {
          const double z = e.c_z0->at(cc) + xa * e.c_dzdx->at(cc);
          gT->AddPoint(r, z);
          if (xt.ok)
          {
            const double fz = xt.a + xt.b * pathS(r, e.k_pt->at(k));
            gA->AddPoint(r, z - fz);
            gB->AddPoint(r, e.c_z0->at(cc) + xt.xRound * e.c_dzdx->at(cc) - fz);
          }
        }
        else if (e.c_det->at(cc) <= 1)
        {
          gS->AddPoint(r, e.c_z0->at(cc));
        }
      }
      c2->cd(1);
      gT->SetMarkerStyle(20);
      gT->SetMarkerSize(0.5);
      gT->SetMarkerColor(col);
      if (gT->GetN()) gT->Draw("P");
      gS->SetMarkerStyle(21);
      gS->SetMarkerSize(0.9);
      gS->SetMarkerColor(kBlack);
      if (gS->GetN()) gS->Draw("P");
      if (!xt.ok) continue;
      auto *fl = new TGraph();
      for (double r = 0; r <= 80; r += 2) fl->AddPoint(r, xt.a + xt.b * pathS(r, e.k_pt->at(k)));
      fl->SetLineColor(col);
      fl->SetLineStyle(2);
      fl->Draw("L");
      c2->cd(2);
      gA->SetMarkerStyle(20);
      gA->SetMarkerSize(0.6);
      gA->SetMarkerColor(col);
      gA->Draw("P");
      if (xt.xRound != xa)
      {
        gB->SetMarkerStyle(24);
        gB->SetMarkerSize(0.6);
        gB->SetMarkerColor(col);
        gB->Draw("P");
      }
      c2->cd(4);
      if (e.k_xing->at(k) != kXUnset)
      {
        auto *gr = new TGraph();
        for (int d = -10; d <= 10; d++) gr->AddPoint(d, std::min(rmsAt(e, k, xt, xa + d), 3.99));
        gr->SetLineColor(col);
        gr->SetLineWidth(2);
        gr->Draw("L");
      }
    }
    c2->cd(1);
    auto *m2 = new TMarker(0, e.mbdZ, 29);
    m2->SetMarkerColor(kGreen + 2);
    m2->SetMarkerSize(2.5);
    m2->Draw();
    {
      auto *leg = xingLegend(0.14, 0.7, 0.55, 0.89);
      auto *gs = new TGraph();
      gs->SetMarkerStyle(21);
      leg->AddEntry(gs, "MVTX / INTT clusters", "p");
      auto *gl = new TGraph();
      gl->SetLineStyle(2);
      leg->AddEntry(gl, "silicon fit", "l");
      leg->AddEntry(m2, "MBD vertex", "p");
      leg->Draw();
    }
    // c) x-y around the jets
    c2->cd(3);
    gPad->SetLeftMargin(0.12);
    gPad->DrawFrame(-80, -80, 80, 80, "jet tracks (x-y);x [cm];y [cm]");
    detectorCircles();
    for (int k : jt)
    {
      if (auto *g = trackGraph(k, false)) g->Draw("LP");
    }
    for (size_t j = 0; j < e.j_pt->size(); j++)
    {
      if (e.j_pt->at(j) < 10) continue;
      auto *l = new TLine(0, 0, 80 * std::cos(e.j_phi->at(j)), 80 * std::sin(e.j_phi->at(j)));
      l->SetLineStyle(2);
      l->SetLineColor(kGreen + 2);
      l->Draw();
    }
    c2->Print(i == nEv - 1 ? Form("%s)", pdf) : pdf);
  }
  std::cout << "wrote " << pdf << " (" << nEv << " events)" << std::endl;
}
