// plotV14.C: pages for the trackCaloQA v14 histograms (h12_* with raw jet pT selection, h13_*, h14_*; docs/v14_plan.md).
// From v13 every jet-pT axis is RAW jet pT (selection raw >= 10 GeV in data and sim).
// Data (Jet10MBD ana581) vs sim (simPoly jet10-50, PYTHIA no pile-up). Jet classes: inclusive, with a crossing-0 Si seed
// in the cone ("Si"), without one ("no Si"); roles all / tag / probe / untagged. Tracks are at the all-cuts level unless
// the page says otherwise (the cut-tracing page shows every level). Sim reco jets are not JES calibrated (data are).
// root -l -b -q 'plotV14.C+("<merged dir>", "v14_plots.pdf", "<png dir>")'
#include <TFile.h>
#include <TSystem.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TMath.h>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <cstdio>
#include <cmath>

namespace
{
  TFile *gD = nullptr;
  std::vector<std::pair<TFile *, double>> gS;  // sim file, 1 / N
  TCanvas *gC = nullptr;
  std::string gPdf;
  double gNevD = 1, gNevS = 1;  // selected events (cutflow last bin)
  int uid = 0;
  std::vector<TObject *> keep;  // objects drawn on the current page

  TH1 *getD(const char *n)
  {
    auto *h = (TH1 *) gD->Get(n);
    if (!h) printf("missing data %s\n", n);
    return h;
  }
  TH1 *getS(const char *n)
  {
    TH1 *sum = nullptr;
    for (auto &[f, w] : gS)
    {
      auto *h = (TH1 *) f->Get(n);
      if (!h)
      {
        printf("missing sim %s\n", n);
        return nullptr;
      }
      if (!sum)
      {
        sum = (TH1 *) h->Clone(Form("%s_sim%d", n, uid++));
        sum->SetDirectory(nullptr);
        sum->Reset();
      }
      sum->Add(h, w);
    }
    return sum;
  }
  TH1 *get(bool sim, const char *n) { return sim ? getS(n) : getD(n); }

  template <class T>
  T *K(T *o)
  {
    keep.push_back(o);
    return o;
  }

  // 1D projection on axis ax ('x' or 'y') of a TH3, summing the z classes zs (values, bin = v + 1) and restricting the
  // other of x/y to bins [lo, hi] (hi < 0: all, including under/overflow). For a TH2 the class is on y and ax must be 'x'.
  TH1D *P(TH1 *h, std::vector<int> zs, char ax = 'x', int lo = 0, int hi = -1)
  {
    TH1D *out = nullptr;
    if (auto *h3 = dynamic_cast<TH3 *>(h))
    {
      TAxis *o = ax == 'x' ? h3->GetYaxis() : h3->GetXaxis();
      if (hi >= 0) o->SetRange(lo, hi);
      for (int z : zs)
      {
        h3->GetZaxis()->SetRange(z + 1, z + 1);
        auto *p = (TH1D *) h3->Project3D(ax == 'x' ? "xe" : "ye");
        if (!out)
        {
          out = (TH1D *) p->Clone(Form("p_%d", uid++));
          out->SetDirectory(nullptr);
        }
        else
          out->Add(p);
      }
      h3->GetZaxis()->SetRange(0, 0);
      o->SetRange(0, 0);
    }
    else
    {
      auto *h2 = (TH2 *) h;
      for (int z : zs)
      {
        auto *p = h2->ProjectionX(Form("px_%d", uid++), z + 1, z + 1, "e");
        if (!out)
        {
          out = p;
          out->SetDirectory(nullptr);
        }
        else
        {
          out->Add(p);
          delete p;
        }
      }
    }
    return out;
  }
  // 2D map (vertical = vy, horizontal = vx axis letters) of a TH3 summed over z classes
  TH2D *P2(TH3 *h, std::vector<int> zs, const char *opt = "yx")
  {
    TH2D *out = nullptr;
    for (int z : zs)
    {
      h->GetZaxis()->SetRange(z + 1, z + 1);
      auto *p = (TH2D *) h->Project3D(opt);
      if (!out)
      {
        out = (TH2D *) p->Clone(Form("p2_%d", uid++));
        out->SetDirectory(nullptr);
      }
      else
        out->Add(p);
    }
    h->GetZaxis()->SetRange(0, 0);
    return out;
  }
  // integral of a TH3 over z classes zs and x bins [x1,x2], y bins [y1,y2] (-1: all)
  double I3(TH3 *h, std::vector<int> zs, int x1 = 0, int x2 = -1, int y1 = 0, int y2 = -1)
  {
    if (x2 < 0) x2 = h->GetNbinsX() + 1;
    if (y2 < 0) y2 = h->GetNbinsY() + 1;
    double s = 0;
    for (int z : zs) s += h->Integral(x1, x2, y1, y2, z + 1, z + 1);
    return s;
  }

  void style(TH1 *h, int col, int ms = 20, int ls = 1)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetLineStyle(ls);
    h->SetLineWidth(2);
    h->SetMarkerStyle(ms);
    h->SetMarkerSize(0.7);
  }
  void norm(TH1 *h, double n = -1)
  {
    if (n < 0) n = h->Integral(0, h->GetNbinsX() + 1);
    if (n > 0) h->Scale(1.0 / n);
  }
  void binw(TH1 *h)
  {
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      const double w = h->GetBinWidth(i);
      h->SetBinContent(i, h->GetBinContent(i) / w);
      h->SetBinError(i, h->GetBinError(i) / w);
    }
  }
  TH1D *hRatio(TH1 *a, TH1 *b, const char *yt = "")
  {
    auto *r = (TH1D *) a->Clone(Form("r_%d", uid++));
    r->SetDirectory(nullptr);
    r->Divide(b);
    r->GetYaxis()->SetTitle(yt);
    return r;
  }
  // mean of x vs y for a TH3 restricted to z classes (x is the variable, y the binning variable)
  TH1D *meanVsY(TH3 *h, std::vector<int> zs, int minN = 20)
  {
    TH2D *m = P2(h, zs, "xy");  // horizontal y, vertical x
    auto *pr = m->ProfileX(Form("pf_%d", uid++));
    auto *out = pr->ProjectionX(Form("pm_%d", uid++), "e");
    out->SetDirectory(nullptr);
    for (int i = 1; i <= out->GetNbinsX(); i++)
      if (pr->GetBinEntries(i) < minN)
      {
        out->SetBinContent(i, 0);
        out->SetBinError(i, 0);
      }
    delete pr;
    delete m;
    return out;
  }

  void page(int nx, int ny)
  {
    for (auto *o : keep) delete o;
    keep.clear();
    gC->Clear();
    gC->Divide(nx, ny, 0.004, 0.004);
  }
  std::string gPng;  // if set, also write each page as <gPng>/pNN.png
  int gPage = 0;
  void flush()
  {
    gC->Print(gPdf.c_str());
    gPage++;
    if (!gPng.empty()) gC->Print(Form("%s/p%02d.png", gPng.c_str(), gPage));
  }
  TLegend *leg(double x1 = 0.55, double y1 = 0.6, double x2 = 0.88, double y2 = 0.88)
  {
    auto *l = K(new TLegend(x1, y1, x2, y2));
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(0.04);
    return l;
  }
  void label(const char *t, double x = 0.13, double y = 0.92, double sz = 0.045)
  {
    auto *l = K(new TLatex(x, y, t));
    l->SetNDC();
    l->SetTextSize(sz);
    l->Draw();
  }
  void hline(double y, double x1, double x2, int st = 2)
  {
    auto *l = K(new TLine(x1, y, x2, y));
    l->SetLineStyle(st);
    l->SetLineColor(kGray + 1);
    l->Draw();
  }
  // draw a list of histograms with common y range
  void drawAll(std::vector<TH1 *> hs, const char *opt, double ylo, double yhi, bool logy = false)
  {
    bool first = true;
    for (auto *h : hs)
    {
      if (!h) continue;
      K(h);
      if (first)
      {
        h->SetMinimum(ylo);
        h->SetMaximum(yhi);
        h->Draw(opt);
        first = false;
      }
      else
        h->Draw(Form("%s same", opt));
    }
    gPad->SetLogy(logy);
  }
  double maxOf(std::vector<TH1 *> hs)
  {
    double m = 0;
    for (auto *h : hs)
      if (h) m = std::max(m, h->GetMaximum());
    return m;
  }

  // Jet classes c = si + 2 role. cls(k, role): k 0 inclusive, 1 Si, 2 no Si
  std::vector<int> cls(int k, int role = 0)
  {
    if (k == 0) return {2 * role, 2 * role + 1};
    if (k == 1) return {2 * role + 1};
    return {2 * role};
  }
  const char *kClsName[3] = {"inclusive", "with xing-0 Si seed", "no xing-0 Si seed"};
  const char *kRoleName[4] = {"all", "tag", "probe", "untagged"};
  const int kClsCol[3] = {kBlack, kAzure + 2, kRed + 1};
  // raw jet pT bins of the jb5 axes: 1 10-12, 2 12-15, 3 15-20, 4 20-30, 5 30-60 (+overflow 6)
  struct JB
  {
    int lo, hi;
    const char *t;
  };
  const JB kJB[3] = {{1, 2, "raw 10-15 GeV"}, {3, 3, "raw 15-20 GeV"}, {4, 6, "raw 20+ GeV"}};

  // number of jets of class list zs in jet pT bins [b1,b2] (from h12_chFrac, filled once per jet per class)
  double nJets(TH3 *chFrac, std::vector<int> zs, int b1, int b2) { return I3(chFrac, zs, 0, -1, b1, b2); }
  // classes list for z = (c * 2 + q) * 2 + s
  std::vector<int> zcq(std::vector<int> cs, int q, int s)
  {
    std::vector<int> o;
    for (int c : cs) o.push_back((c * 2 + q) * 2 + s);
    return o;
  }
  std::vector<int> zc1(std::vector<int> cs, int q)
  {
    std::vector<int> o;
    for (int c : cs) o.push_back(c * 2 + q);
    return o;
  }
  int bin(TAxis *a, double v) { return a->FindFixBin(v); }
}  // namespace

// ------------------------------------------------------------------------------------------------------------------
void pageText(const std::vector<std::string> &lines)
{
  page(1, 1);
  gC->cd(1);
  double y = 0.93;
  for (const auto &s : lines)
  {
    label(s.c_str(), 0.05, y, 0.028);
    y -= 0.042;
  }
  flush();
}

// ---- section 1: jet QA by Si class
void secJets()
{
  // jet spectra and no-Si fraction
  page(3, 1);
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(1 + sim);
    auto *h = (TH2 *) get(sim, "h12_jetPt");
    std::vector<TH1 *> hs;
    for (int k = 0; k < 3; k++)
    {
      auto *p = P(h, cls(k));
      p->Rebin(2);
      norm(p, sim ? gNevS : gNevD);
      binw(p);
      style(p, kClsCol[k], 20 + 4 * sim);
      p->SetTitle(Form("%s selected calo jets;raw p_{T}^{jet} [GeV];jets / event / GeV", sim ? "sim" : "data"));
      hs.push_back(p);
    }
    hs[0]->GetXaxis()->SetRangeUser(10, 80);
    drawAll(hs, "e", maxOf(hs) * 1e-5, maxOf(hs) * 3, true);
    auto *l = leg();
    for (int k = 0; k < 3; k++) l->AddEntry(hs[k], kClsName[k], "lp");
    l->Draw();
  }
  gC->cd(3);
  std::vector<TH1 *> fr;
  auto *l = leg(0.15, 0.62, 0.6, 0.88);
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH2 *) get(sim, "h12_jetPt");
    for (int r = 0; r < (sim ? 1 : 4); r++)
    {
      auto *a = P(h, cls(2, r)), *b = P(h, cls(0, r));
      a->Rebin(5);
      b->Rebin(5);
      auto *f = hRatio(a, b, "fraction without a xing-0 Si seed");
      f->SetTitle(";raw p_{T}^{jet} [GeV];fraction without a xing-0 Si seed");
      style(f, sim ? kGray + 2 : (r == 0 ? kBlack : (r == 1 ? kRed + 1 : (r == 2 ? kAzure + 2 : kGreen + 2))), sim ? 24 : 20);
      f->GetXaxis()->SetRangeUser(10, 60);
      fr.push_back(f);
      l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", kRoleName[r]), "lp");
    }
  }
  drawAll(fr, "e", 0, 0.7);
  l->Draw();
  flush();

  // eta-phi maps: no-Si fraction
  page(2, 2);
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(sim, "h12_jetEtaPhi");
    auto *a = P2(h, cls(2)), *b = P2(h, cls(0));
    a->Divide(b);
    a->SetTitle(Form("%s: fraction of jets without a xing-0 Si seed;#eta;#phi", sim ? "sim" : "data"));
    gC->cd(1 + sim);
    K(a)->SetMinimum(0);
    a->SetMaximum(sim ? 0.2 : 0.6);
    a->Draw("colz");
  }
  for (int ax = 0; ax < 2; ax++)
  {
    gC->cd(3 + ax);
    std::vector<TH1 *> hs;
    auto *l2 = leg(0.15, 0.7, 0.5, 0.88);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_jetEtaPhi");
      auto *a = P(h, cls(2), ax ? 'y' : 'x'), *b = P(h, cls(0), ax ? 'y' : 'x');
      auto *f = hRatio(a, b);
      f->SetTitle(Form(";%s;fraction without a xing-0 Si seed", ax ? "jet #phi" : "jet #eta"));
      style(f, sim ? kGray + 2 : kBlack, sim ? 24 : 20);
      hs.push_back(f);
      l2->AddEntry(f, sim ? "sim" : "data", "lp");
    }
    drawAll(hs, "e", 0, 0.6);
    l2->Draw();
  }
  flush();

  // OHCal / EMCal fraction and charged fraction, per jet pT bin
  const char *hn[3] = {"h12_ohFrac", "h12_emFrac", "h12_chFrac"};
  const char *xt[3] = {"OHCal fraction", "EMCal fraction", "#Sigma p_{T}^{trk} / p_{T}^{jet} (all cuts, p_{T}>0.2)"};
  page(3, 2);
  for (int b = 0; b < 2; b++)
    for (int v = 0; v < 3; v++)
    {
      gC->cd(1 + v + 3 * b);
      std::vector<TH1 *> hs;
      auto *l2 = leg(0.5, 0.6, 0.88, 0.88);
      for (int sim = 0; sim < 2; sim++)
        for (int k = 1; k < 3; k++)
        {
          auto *h = (TH3 *) get(sim, hn[v]);
          auto *p = P(h, cls(k), 'x', kJB[b].lo, kJB[b].hi);
          if (v == 2) p->Rebin(2);
          norm(p);
          style(p, kClsCol[k], sim ? 24 : 20, sim ? 2 : 1);
          p->SetTitle(Form("jets %s;%s;normalized", kJB[b].t, xt[v]));
          hs.push_back(p);
          l2->AddEntry(p, Form("%s %s", sim ? "sim" : "data", k == 1 ? "Si" : "no Si"), "lp");
          printf("[jets] %s %s %s %s mean %.3f\n", hn[v], kJB[b].t, sim ? "sim" : "data", k == 1 ? "Si" : "noSi", p->GetMean());
        }
      drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
      l2->Draw();
    }
  flush();
}

// track pT spectra per jet, by charge, cone and perp cone
void secTrkPt()
{
  for (int b = 0; b < 2; b++)
  {
    page(3, 2);
    for (int k = 0; k < 3; k++)
    {
      std::vector<TH1 *> sp, rr;
      auto *l = leg(0.5, 0.55, 0.88, 0.88);
      auto *l2 = leg(0.15, 0.65, 0.6, 0.88);
      for (int sim = 0; sim < 2; sim++)
      {
        auto *h = (TH3 *) get(sim, "h12_trkPt");
        auto *cf = (TH3 *) get(sim, "h12_chFrac");
        const double nj = nJets(cf, cls(k), kJB[b].lo, kJB[b].hi);
        TH1D *q[2][2];
        for (int qq = 0; qq < 2; qq++)
          for (int s = 0; s < 2; s++)
          {
            q[qq][s] = P(h, zcq(cls(k), qq, s), 'x', kJB[b].lo, kJB[b].hi);
            norm(q[qq][s], nj);
            binw(q[qq][s]);
          }
        for (int qq = 0; qq < 2; qq++)
        {
          style(q[qq][0], qq ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
          q[qq][0]->SetTitle(Form("%s, jets %s;p_{T} [GeV];tracks in cone / jet / GeV", kClsName[k], kJB[b].t));
          sp.push_back(q[qq][0]);
          l->AddEntry(q[qq][0], Form("%s %s", sim ? "sim" : "data", qq ? "+" : "-"), "lp");
        }
        for (int s = 0; s < 2; s++)
        {
          auto *r = hRatio(q[1][s], q[0][s]);
          r->SetTitle(Form("%s, jets %s;p_{T} [GeV];N_{+} / N_{-}", kClsName[k], kJB[b].t));
          style(r, s ? kGray + 2 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
          if (s) r->SetMarkerColor(kGreen + 2), r->SetLineColor(kGreen + 2);
          rr.push_back(r);
          l2->AddEntry(r, Form("%s %s", sim ? "sim" : "data", s ? "perp cone" : "cone"), "lp");
        }
        delete q[0][1];
        delete q[1][1];
      }
      gC->cd(1 + k);
      gPad->SetLogx();
      drawAll(sp, "e", 1e-4, maxOf(sp) * 3, true);
      l->Draw();
      gC->cd(4 + k);
      gPad->SetLogx();
      drawAll(rr, "e", 0.6, 1.8);
      hline(1, 0.2, 20);
      l2->Draw();
    }
    flush();
  }
}

// dphi / deta to the jet axis by charge, low-pT jets (raw 10-15), per jet
void secDPhi(const char *hn, const char *xt)
{
  const double ptE[4] = {0.5, 1, 2, 5};
  page(3, 2);
  for (int row = 0; row < 2; row++)
    for (int pb = 0; pb < 3; pb++)
    {
      gC->cd(1 + pb + 3 * row);
      const int k = row ? 2 : 1;
      std::vector<TH1 *> hs;
      auto *l = leg(0.6, 0.65, 0.89, 0.89);
      for (int sim = 0; sim < 2; sim++)
      {
        auto *h = (TH3 *) get(sim, hn);
        auto *cf = (TH3 *) get(sim, "h12_chFrac");
        const double nj = nJets(cf, cls(k), 0, 2);
        const int y1 = bin(h->GetYaxis(), ptE[pb] + 1e-3), y2 = bin(h->GetYaxis(), ptE[pb + 1] - 1e-3);
        for (int q = 0; q < 2; q++)
        {
          auto *p = P(h, zcq(cls(k), q, 0), 'x', y1, y2);
          p->Rebin(2);
          norm(p, nj);
          binw(p);
          style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
          p->SetTitle(Form("%s, raw jets 10-15 GeV, p_{T} %.1f-%.0f;%s;tracks / jet / rad", kClsName[k], ptE[pb], ptE[pb + 1], xt));
          hs.push_back(p);
          l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        }
      }
      drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
      l->Draw();
    }
  flush();
}

// radial profile around the calo axis and the charged axis, per charge; data/sim ratio
void secDR(const char *h0 = "h12_dR", const char *t0 = "calo", const char *h1 = "h12_dRch", const char *t1 = "charged")
{
  page(3, 2);
  const char *hn[2] = {h0, h1};
  const char *tn[2] = {t0, t1};
  for (int a = 0; a < 2; a++)
    for (int k = 1; k < 3; k++)
    {
      gC->cd(k + 3 * a);
      std::vector<TH1 *> hs;
      auto *l = leg(0.55, 0.65, 0.89, 0.89);
      TH1D *pp[2][2];
      for (int sim = 0; sim < 2; sim++)
      {
        auto *h = (TH3 *) get(sim, hn[a]);
        for (int q = 0; q < 2; q++)
        {
          auto *p = P(h, zc1(cls(k), q), 'x', bin(h->GetYaxis(), 0.51), h->GetNbinsY() + 1);
          norm(p);
          // divide by annulus area
          for (int i = 1; i <= p->GetNbinsX(); i++)
          {
            const double ar = M_PI * (std::pow(p->GetXaxis()->GetBinUpEdge(i), 2) - std::pow(p->GetXaxis()->GetBinLowEdge(i), 2));
            p->SetBinContent(i, p->GetBinContent(i) / ar);
            p->SetBinError(i, p->GetBinError(i) / ar);
          }
          style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
          p->SetTitle(Form("%s, %s axis, p_{T} > 0.5;#DeltaR;normalized dN / dA", kClsName[k], tn[a]));
          hs.push_back(p);
          pp[sim][q] = p;
          l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        }
      }
      drawAll(hs, "e", 0, maxOf(hs) * 1.3);
      l->Draw();
      // ratio data/sim per charge on pad 3 / 6
      gC->cd(3 + 3 * a);
      for (int q = 0; q < 2; q++)
      {
        auto *r = hRatio(pp[0][q], pp[1][q]);
        r->SetTitle(Form("data / sim, %s axis;#DeltaR;data / sim (shape)", tn[a]));
        style(r, q ? kRed + 1 : kAzure + 2, k == 1 ? 20 : 24, k == 1 ? 1 : 2);
        K(r);
        r->SetMinimum(0.4);
        r->SetMaximum(1.6);
        r->Draw(k == 1 && q == 0 ? "e" : "e same");
        for (int i = 1; i <= 4; i++)
          printf("[dR] %s %s q%d dR %.2f data/sim %.3f\n", hn[a], kClsName[k], q, r->GetBinCenter(i), r->GetBinContent(i));
      }
      if (k == 2)
      {
        auto *l2 = leg(0.5, 0.15, 0.89, 0.35);
        l2->AddEntry((TObject *) nullptr, "full: Si, open: no Si", "");
        l2->AddEntry((TObject *) nullptr, "blue -, red +", "");
        l2->Draw();
        hline(1, 0, 1);
      }
    }
  flush();
}

// ---- section 2: tag and probe
void secTagProbe()
{
  const char *pcN[4] = {"neither Si", "tag Si only", "probe Si only", "both Si"};
  const int pcC[4] = {kRed + 1, kOrange + 1, kGreen + 2, kAzure + 2};
  page(3, 2);
  // pair category fractions vs tag pT
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(1 + sim);
    auto *h = (TH3 *) get(sim, "h12_tpPair");
    auto *all = P(h, {0, 1, 2, 3}, 'x');
    all->Rebin(5);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.6, 0.5, 0.88);
    for (int pc = 0; pc < 4; pc++)
    {
      auto *p = P(h, {pc}, 'x');
      p->Rebin(5);
      auto *f = hRatio(p, all);
      f->SetTitle(Form("%s back-to-back tag-probe pairs;raw p_{T}^{tag} [GeV];fraction of pairs", sim ? "sim" : "data"));
      style(f, pcC[pc], sim ? 24 : 20);
      hs.push_back(f);
      l->AddEntry(f, pcN[pc], "lp");
      printf("[tp] %s %s fraction %.4f (N %.0f)\n", sim ? "sim" : "data", pcN[pc], p->Integral() / all->Integral(), p->Integral());
    }
    drawAll(hs, "e", 0, 1.05);
    l->Draw();
  }
  // balance by category, tag raw 10-15 GeV
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(4 + sim);
    auto *h = (TH3 *) get(sim, "h12_tpBal");
    std::vector<TH1 *> hs;
    auto *l = leg(0.55, 0.6, 0.89, 0.88);
    for (int pc = 0; pc < 4; pc++)
    {
      auto *p = P(h, {pc}, 'x', 1, 2);
      p->Rebin(2);
      norm(p);
      style(p, pcC[pc], sim ? 24 : 20);
      p->SetTitle(Form("%s pairs, raw p_{T}^{tag} 10-15 GeV;p_{T}^{probe} / p_{T}^{tag};normalized", sim ? "sim" : "data"));
      hs.push_back(p);
      l->AddEntry(p, Form("%s (mean %.2f)", pcN[pc], p->GetMean()), "l");
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  // dphi by category
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.6, 0.5, 0.88);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH2 *) get(sim, "h12_tpDphi");
      for (int pc : {0, 3})
      {
        auto *p = P(h, {pc});
        norm(p);
        style(p, pcC[pc], sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("tag-probe pairs;|#Delta#phi|;normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", pcN[pc]), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  // probe pT / tag pT 2D for neither-Si, data
  gC->cd(6);
  {
    auto *h = (TH3 *) getD("h12_tpPair");
    auto *m = P2(h, {0});
    m->SetTitle("data, neither Si;raw p_{T}^{tag} [GeV];raw p_{T}^{probe} [GeV]");
    K(m)->Draw("colz");
    gPad->SetLogz();
  }
  flush();

  // per-role QA: no-Si fraction by role (done on the jet page); charged fraction and OHCal fraction by role x Si
  page(3, 2);
  const char *hn[2] = {"h12_chFrac", "h12_ohFrac"};
  for (int v = 0; v < 2; v++)
    for (int k = 1; k < 3; k++)
    {
      gC->cd(k + 3 * v);
      std::vector<TH1 *> hs;
      auto *l = leg(0.5, 0.6, 0.89, 0.89);
      for (int sim = 0; sim < 2; sim++)
        for (int r = 1; r < 4; r++)
        {
          auto *h = (TH3 *) get(sim, hn[v]);
          auto *p = P(h, cls(k, r), 'x', 1, 2);
          if (v == 0) p->Rebin(2);
          norm(p);
          style(p, r == 1 ? kRed + 1 : (r == 2 ? kAzure + 2 : kGreen + 2), sim ? 24 : 20, sim ? 2 : 1);
          p->SetTitle(Form("%s, raw jets 10-15 GeV;%s;normalized", kClsName[k], v ? "OHCal fraction" : "#Sigma p_{T}^{trk} / p_{T}^{jet}"));
          hs.push_back(p);
          l->AddEntry(p, Form("%s %s (%.2f)", sim ? "sim" : "data", kRoleName[r], p->GetMean()), "l");
          printf("[role] %s %s %s %s mean %.3f N %.0f\n", hn[v], kClsName[k], sim ? "sim" : "data", kRoleName[r], p->GetMean(), I3(h, cls(k, r), 0, -1, 1, 2));
        }
      drawAll(hs, "hist", 0, maxOf(hs) * 1.35);
      l->Draw();
    }
  // tracks per jet in cone (pT>0.5) vs role
  for (int v = 0; v < 2; v++)
  {
    gC->cd(3 + 3 * v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.6, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_trkPt");
      auto *cf = (TH3 *) get(sim, "h12_chFrac");
      auto *out = new TH1D(Form("nrole_%d", uid++), Form("tracks p_{T}>0.5 in cone / jet, raw jets 10-15, %s;role;tracks / jet", v ? "no Si" : "Si"), 4, -0.5, 3.5);
      out->SetDirectory(nullptr);
      for (int r = 0; r < 4; r++)
      {
        const int k = v ? 2 : 1;
        double n = 0;
        for (int q = 0; q < 2; q++) n += I3(h, zcq(cls(k, r), q, 0), bin(h->GetXaxis(), 0.51), -1, 1, 2);
        const double nj = nJets(cf, cls(k, r), 1, 2);
        out->SetBinContent(r + 1, nj > 0 ? n / nj : 0);
        out->GetXaxis()->SetBinLabel(r + 1, kRoleName[r]);
      }
      style(out, sim ? kGray + 2 : kBlack, sim ? 24 : 20);
      hs.push_back(out);
      l->AddEntry(out, sim ? "sim" : "data", "lp");
    }
    drawAll(hs, "p", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  flush();
}

// ---- section 3: positive-track excess
TH1D *qRatio(TH3 *h, int zNeg, int zPos, char ax, int lo = 0, int hi = -1, int rb = 1)
{
  auto *p = P(h, {zPos}, ax, lo, hi), *n = P(h, {zNeg}, ax, lo, hi);
  p->Rebin(rb);
  n->Rebin(rb);
  auto *r = hRatio(p, n, "N_{+} / N_{-}");
  delete p;
  delete n;
  return r;
}
void secCharge()
{
  // vs pT: event, cone, transverse; sim truth
  page(3, 2);
  gC->cd(1);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.62, 0.6, 0.89);
    const char *gN[3] = {"event", "jet cone", "transverse"};
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_qPtEta");
      for (int g = 0; g < 3; g++)
      {
        auto *r = qRatio(h, g, 3 + g, 'x');
        r->SetTitle("tracks all cuts;p_{T} [GeV];N_{+} / N_{-}");
        style(r, g == 0 ? kBlack : (g == 1 ? kRed + 1 : kAzure + 2), sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        l->AddEntry(r, Form("%s %s", sim ? "sim" : "data", gN[g]), "lp");
        for (int i = 2; i <= 9; i++) printf("[q] %s %s pT %.2f +/- %.3f\n", sim ? "sim" : "data", gN[g], r->GetBinCenter(i), r->GetBinContent(i));
      }
    }
    auto *t = (TH3 *) getS("h12_tQ");
    for (int j = 0; j < 2; j++)
    {
      auto *r = j ? qRatio(t, 1, 3, 'x') : hRatio(P(t, {2, 3}, 'x'), P(t, {0, 1}, 'x'));
      style(r, kMagenta + 1, 25 + j, 3);
      r->SetTitle(";p_{T} [GeV];N_{+} / N_{-}");
      hs.push_back(r);
      l->AddEntry(r, j ? "sim truth in jet" : "sim truth all", "lp");
    }
    gPad->SetLogx();
    drawAll(hs, "e", 0.7, 1.7);
    hline(1, 0.2, 20);
    l->Draw();
  }
  // vs eta, pT bins
  const double ptE[5] = {0.2, 0.5, 1, 2, 5};
  gC->cd(2);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_qPtEta");
      for (int pb = 0; pb < 4; pb++)
      {
        auto *r = qRatio(h, 0, 3, 'y', bin(h->GetXaxis(), ptE[pb] + 1e-3), bin(h->GetXaxis(), ptE[pb + 1] - 1e-3));
        r->SetTitle("tracks all cuts, event;#eta;N_{+} / N_{-}");
        style(r, kBlack + pb + (pb ? 1 : 0), sim ? 24 : 20, sim ? 2 : 1);
        r->SetLineColor(std::vector<int>{kBlack, kRed + 1, kAzure + 2, kGreen + 2}[pb]);
        r->SetMarkerColor(r->GetLineColor());
        hs.push_back(r);
        if (!sim) l->AddEntry(r, Form("p_{T} %.1f-%.0f (open: sim)", ptE[pb], ptE[pb + 1]), "lp");
      }
    }
    drawAll(hs, "e", 0.7, 1.9);
    hline(1, -1.1, 1.1);
    l->Draw();
  }
  // vs phi (pT bins of ptC: 0.2,0.5,1,2,5,20)
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_qPhi");
      for (int pb = 0; pb < 3; pb++)
      {
        auto *r = qRatio(h, 0, 3, 'x', pb + 1, pb + 1, 2);
        r->SetTitle("tracks all cuts, event;#phi;N_{+} / N_{-}");
        const int col = std::vector<int>{kBlack, kRed + 1, kAzure + 2}[pb];
        style(r, col, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        if (!sim) l->AddEntry(r, Form("p_{T} %.1f-%.0f (open: sim)", ptE[pb], ptE[pb + 1]), "lp");
      }
    }
    drawAll(hs, "e", 0.6, 2.0);
    hline(1, -M_PI, M_PI);
    l->Draw();
  }
  // vs vz, vs GEM
  const char *vn[2] = {"h12_qVz", "h12_qGem"};
  for (int v = 0; v < 2; v++)
  {
    gC->cd(4 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < (v ? 1 : 2); sim++)
    {
      auto *h = (TH3 *) get(sim, vn[v]);
      for (int pb = 0; pb < 3; pb++)
      {
        auto *r = qRatio(h, 0, 1, 'x', pb + 1, pb + 1);
        r->SetTitle(Form("tracks all cuts;%s;N_{+} / N_{-}", v ? "GEM load current" : "vertex z [cm]"));
        const int col = std::vector<int>{kBlack, kRed + 1, kAzure + 2}[pb];
        style(r, col, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        if (!sim) l->AddEntry(r, Form("p_{T} %.1f-%.0f", ptE[pb], ptE[pb + 1]), "lp");
      }
    }
    drawAll(hs, "e", 0.7, 1.9);
    l->Draw();
  }
  // vs run (data)
  gC->cd(6);
  {
    auto *h = (TH3 *) getD("h12_qRun");
    auto *g = K(new TGraphErrors());
    auto *g2 = K(new TGraphErrors());
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      for (int pb = 0; pb < 2; pb++)
      {
        const double n = h->Integral(i, i, pb + 2, pb + 2, 1, 1), p = h->Integral(i, i, pb + 2, pb + 2, 2, 2);
        if (n < 2000) continue;
        auto *gg = pb ? g2 : g;
        const int k = gg->GetN();
        gg->SetPoint(k, h->GetXaxis()->GetBinCenter(i), p / n);
        gg->SetPointError(k, 0, p / n * std::sqrt(1 / p + 1 / n));
      }
    }
    g->SetTitle("data, tracks all cuts;run;N_{+} / N_{-}");
    g->SetMarkerStyle(20);
    g->SetMarkerSize(0.4);
    g2->SetMarkerStyle(20);
    g2->SetMarkerSize(0.4);
    g2->SetMarkerColor(kAzure + 2);
    g2->SetLineColor(kAzure + 2);
    g->SetMinimum(0.9);
    g->SetMaximum(1.8);
    g->Draw("ap");
    g2->Draw("p");
    auto *l = leg(0.15, 0.75, 0.6, 0.89);
    l->AddEntry(g, "p_{T} 0.5-1", "p");
    l->AddEntry(g2, "p_{T} 1-2", "p");
    l->Draw();
  }
  flush();

  // cut tracing: +/- at every level
  page(3, 1);
  const double ptL[4] = {0.2, 0.5, 1, 2};
  for (int pb = 0; pb < 3; pb++)
  {
    gC->cd(1 + pb);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_qLvl");
      const int y1 = bin(h->GetYaxis(), ptL[pb] + 1e-3), y2 = bin(h->GetYaxis(), (pb == 2 ? 5.0 : ptL[pb + 1]) - 1e-3);
      for (int c = 0; c < 2; c++)
      {
        auto *r = hRatio(P(h, {2 + c}, 'x', y1, y2), P(h, {c}, 'x', y1, y2));
        r->SetTitle(Form("cut tracing, p_{T} %.1f-%.0f;;N_{+} / N_{-}", ptL[pb], pb == 2 ? 5.0 : ptL[pb + 1]));
        style(r, c ? kRed + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        l->AddEntry(r, Form("%s %s", sim ? "sim" : "data", c ? "in jet cone" : "outside cones"), "lp");
        for (int i = 1; i <= r->GetNbinsX(); i++) printf("[lvl] %s pT%d %s %s %.3f\n", sim ? "sim" : "data", pb, c ? "cone" : "out", h->GetXaxis()->GetBinLabel(i), r->GetBinContent(i));
      }
    }
    drawAll(hs, "e", 0.8, 1.8);
    l->Draw();
  }
  flush();

  // seed type
  page(3, 2);
  const char *sN[3] = {"TPC+Si", "TPC only", "Si only"};
  for (int s = 0; s < 3; s++)
  {
    gC->cd(1 + s);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_qSeed");
      for (int c = 0; c < 2; c++)
      {
        auto *r = hRatio(P(h, {2 + c}, 'x', s + 1, s + 1), P(h, {c}, 'x', s + 1, s + 1));
        r->SetTitle(Form("all tracks (no cuts), %s;p_{T} [GeV];N_{+} / N_{-}", sN[s]));
        style(r, c ? kRed + 1 : kBlack, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        l->AddEntry(r, Form("%s %s", sim ? "sim" : "data", c ? "in cone" : "outside"), "lp");
      }
      printf("[seed] %s %s fraction %.3f +/- %.3f\n", sim ? "sim" : "data", sN[s], I3(h, {0, 1, 2, 3}, 0, -1, s + 1, s + 1) / I3(h, {0, 1, 2, 3}),
             I3(h, {2, 3}, 0, -1, s + 1, s + 1) / I3(h, {0, 1}, 0, -1, s + 1, s + 1));
    }
    gPad->SetLogx();
    drawAll(hs, "e", 0.5, 2.5);
    hline(1, 0.2, 20);
    l->Draw();
  }
  // track/seed pT ratio and q/pT shift
  const char *rn[2] = {"h12_ratTpc", "h12_ratSi"};
  for (int v = 0; v < 2; v++)
  {
    gC->cd(4 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.55, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, rn[v]);
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {2 * q, 2 * q + 1}, 'x', bin(h->GetYaxis(), 0.76), bin(h->GetYaxis(), 1.99));
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("tracks all cuts, p_{T} 0.75-2;p_{T}^{track} / p_{T}^{%s seed};normalized", v ? "Si" : "TPC"));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.3f)", sim ? "sim" : "data", q ? "+" : "-", p->GetMean()), "l");
      }
    }
    if (v) gPad->SetLogy();
    drawAll(hs, "hist", v ? 1e-4 : 0, maxOf(hs) * (v ? 5 : 1.3), v);
    l->Draw();
  }
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_dqpt");
      for (int q = 0; q < 2; q++)
        for (int s = 0; s < 2; s++)
        {
          auto *m = meanVsY(h, {q * 2 + s});
          m->SetTitle("tracks all cuts;p_{T} [GeV];#LT q/p_{T}^{track} - q/p_{T}^{seed} #GT [1/GeV]");
          style(m, q ? kRed + 1 : kAzure + 2, sim ? 24 : (s ? 21 : 20), s ? 2 : 1);
          hs.push_back(m);
          l->AddEntry(m, Form("%s %s %s seed", sim ? "sim" : "data", q ? "+" : "-", s ? "Si" : "TPC"), "lp");
        }
    }
    gPad->SetLogx();
    drawAll(hs, "e", -0.05, 0.05);
    hline(0, 0.2, 20);
    l->Draw();
  }
  flush();

  // Si-TPC matching dphi by charge
  page(2, 1);
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(1 + sim);
    auto *h = (TH3 *) get(sim, "h12_candDPhi");
    std::vector<TH1 *> hs;
    auto *l = leg(0.55, 0.65, 0.89, 0.89);
    for (int q = 0; q < 2; q++)
      for (int pb = 0; pb < 2; pb++)
      {
        auto *p = P(h, {q}, 'y', bin(h->GetXaxis(), pb ? 1.01 : 0.51), bin(h->GetXaxis(), pb ? 2.99 : 0.99));
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, pb ? 24 : 20, pb ? 2 : 1);
        p->SetTitle(Form("%s Si candidates of TPC seeds;#phi_{TPC} - #phi_{Si};normalized", sim ? "sim" : "data"));
        hs.push_back(p);
        l->AddEntry(p, Form("%s p_{T} %s (%.4f)", q ? "+" : "-", pb ? "1-3" : "0.5-1", p->GetMean()), "l");
      }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  flush();
}

// ---- section 4: bending variable dphi x pT
void secBend()
{
  const double ptB[8] = {0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5};
  page(4, 2);
  for (int pb = 0; pb < 7; pb++)
  {
    gC->cd(1 + pb);
    std::vector<TH1 *> hs;
    auto *l = leg(0.12, 0.68, 0.5, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_bend");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {q * 17 + 0, q * 17 + 1, q * 17 + 2, q * 17 + 3}, 'x', pb + 1, pb + 1);
        if (!q)  // mirror negatives: x -> -x
        {
          auto *m = (TH1D *) p->Clone(Form("mir_%d", uid++));
          m->SetDirectory(nullptr);
          const int n = p->GetNbinsX();
          for (int i = 1; i <= n; i++)
          {
            m->SetBinContent(i, p->GetBinContent(n + 1 - i));
            m->SetBinError(i, p->GetBinError(n + 1 - i));
          }
          delete p;
          p = m;
        }
        p->Rebin(2);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("raw jets 10-22, p_{T} %.2f-%.2f;q #Delta#phi #times p_{T} [GeV];normalized", ptB[pb], ptB[pb + 1]));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "- (mirrored)"), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
    auto *ln = K(new TLine(0.47, 0, 0.47, maxOf(hs) * 1.3));
    ln->SetLineStyle(3);
    ln->Draw();
  }
  gC->cd(8);
  label("x = q #Delta#phi p_{T}; OHCal bending expects x #approx +0.47 GeV", 0.05, 0.6, 0.05);
  label("for both charges after mirroring", 0.05, 0.52, 0.05);
  flush();

  // window fraction vs split: f = N(q x in 0.3-0.65) / N(|x|<1.2), pT 0.75-2, for +, - ; data vs sim
  page(3, 1);
  const char *spN[3] = {"jet #eta bin (-0.7..0.7 / 0.35)", "jet #phi octant", "jet OHCal fraction bin (/0.2)"};
  const int sp0[3] = {0, 4, 12}, spN_[3] = {4, 8, 5};
  for (int s = 0; s < 3; s++)
  {
    gC->cd(1 + s);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.68, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_bend");
      const int y1 = 2, y2 = 5;  // pT 0.75-2
      for (int q = 0; q < 2; q++)
      {
        auto *g = new TH1D(Form("w_%d", uid++), Form(";%s;fraction of tracks with q#Delta#phi p_{T} in 0.3-0.65", spN[s]), spN_[s], -0.5, spN_[s] - 0.5);
        g->SetDirectory(nullptr);
        for (int i = 0; i < spN_[s]; i++)
        {
          const int z = q * 17 + sp0[s] + i;
          const double all = I3(h, {z}, 0, -1, y1, y2);
          const double w = q ? I3(h, {z}, bin(h->GetXaxis(), 0.301), bin(h->GetXaxis(), 0.649), y1, y2) : I3(h, {z}, bin(h->GetXaxis(), -0.649), bin(h->GetXaxis(), -0.301), y1, y2);
          if (all > 0)
          {
            g->SetBinContent(i + 1, w / all);
            g->SetBinError(i + 1, std::sqrt(w * (1 - w / all)) / all);
          }
          printf("[bendw] %s split%d bin%d q%d frac %.4f N %.0f\n", sim ? "sim" : "data", s, i, q, all > 0 ? w / all : 0, all);
        }
        style(g, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(g);
        l->AddEntry(g, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
      }
    }
    drawAll(hs, "e", 0, maxOf(hs) * 1.5);
    l->Draw();
  }
  flush();
}

// ---- section 5: axis offset and two-track separation
void secAxis()
{
  page(3, 2);
  // mean phi offset vs net charge
  for (int a = 0; a < 2; a++)
  {
    gC->cd(1 + a);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, a ? "h12_axisOffEta" : "h12_axisOff");
      for (int si = 0; si < 2; si++)
      {
        auto *m = meanVsY(h, {si, si + 2});
        m->SetTitle(Form("jets #geq 2 tracks p_{T}>0.5;net track charge in cone;#LT %s_{calo} - %s_{charged} #GT", a ? "#eta" : "#phi", a ? "#eta" : "#phi"));
        style(m, si ? kAzure + 2 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(m);
        l->AddEntry(m, Form("%s %s", sim ? "sim" : "data", si ? "Si" : "no Si"), "lp");
        if (!a)
          for (int i = 4; i <= 10; i++) printf("[axis] %s si%d netQ %+.0f <dphi> %.4f\n", sim ? "sim" : "data", si, m->GetBinCenter(i), m->GetBinContent(i));
      }
    }
    drawAll(hs, "e", -0.06, 0.06);
    hline(0, -6.5, 6.5);
    l->Draw();
  }
  // offset distributions for netQ = 0
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.55, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_axisOff");
      for (int nq : {-2, 2})
      {
        auto *p = P(h, {1, 3}, 'x', bin(h->GetYaxis(), nq), bin(h->GetYaxis(), nq));
        norm(p);
        style(p, nq > 0 ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("Si jets;#phi_{calo} - #phi_{charged};normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s net q %+d", sim ? "sim" : "data", nq), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  // sim: truth radial profile around truth axis vs reco calo axis
  gC->cd(4);
  {
    auto *t = (TH2 *) getS("h_t_dR_pt"), *tc = (TH2 *) getS("h_tc_dR_pt");
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.65, 0.89, 0.89);
    for (int j = 0; j < 2; j++)
    {
      auto *h = j ? tc : t;
      auto *p = h->ProjectionX(Form("tdr_%d", uid++), h->GetYaxis()->FindFixBin(0.51), h->GetNbinsY() + 1, "e");
      p->SetDirectory(nullptr);
      norm(p);
      for (int i = 1; i <= p->GetNbinsX(); i++)
      {
        const double ar = M_PI * (std::pow(p->GetXaxis()->GetBinUpEdge(i), 2) - std::pow(p->GetXaxis()->GetBinLowEdge(i), 2));
        p->SetBinContent(i, p->GetBinContent(i) / ar);
        p->SetBinError(i, p->GetBinError(i) / ar);
      }
      style(p, j ? kRed + 1 : kBlack, 20 + j * 4);
      p->SetTitle("sim truth charged p_{T}>0.5;#DeltaR;normalized dN / dA");
      hs.push_back(p);
      l->AddEntry(p, j ? "around reco calo axis" : "around truth jet axis", "lp");
    }
    drawAll(hs, "e", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  // efficiency vs nearest-neighbour distance
  gC->cd(5);
  {
    auto *h = (TH3 *) getS("h12_effNN");
    std::vector<TH1 *> hs;
    auto *l = leg(0.35, 0.15, 0.89, 0.4);
    const double ptE[4] = {0.2, 0.5, 1, 3};
    for (int pb = 0; pb < 3; pb++)
      for (int j = 0; j < 2; j++)
      {
        const int y1 = bin(h->GetYaxis(), ptE[pb] + 1e-3), y2 = bin(h->GetYaxis(), ptE[pb + 1] - 1e-3);
        auto *n = P(h, {2 + j}, 'x', y1, y2), *d = P(h, {j}, 'x', y1, y2);
        n->Rebin(2);
        d->Rebin(2);
        auto *e = hRatio(n, d);
        e->SetTitle("sim truth charged primaries;#DeltaR to the nearest other charged (p_{T}>0.2);efficiency (all cuts)");
        style(e, std::vector<int>{kBlack, kRed + 1, kAzure + 2}[pb], j ? 24 : 20, j ? 2 : 1);
        hs.push_back(e);
        l->AddEntry(e, Form("p_{T} %.1f-%.0f %s", ptE[pb], ptE[pb + 1], j ? "in jet" : "outside jets"), "lp");
        printf("[effNN] pT%d %s eff dR<0.01 %.3f, 0.01-0.02 %.3f, >0.1 %.3f\n", pb, j ? "jet" : "out", e->GetBinContent(1), e->GetBinContent(2), e->GetBinContent(12));
      }
    drawAll(hs, "e", 0, 1.05);
    l->Draw();
  }
  // data vs sim deta profile (no Si vs Si) at pT>0.5 for the deficit
  gC->cd(6);
  label("Deficit near the axis: see the dR and charged-axis page;", 0.05, 0.6, 0.045);
  label("this page: axis offset vs net charge and sim efficiency", 0.05, 0.53, 0.045);
  flush();
}

// ---- A / G: isolated-track calorimeter response
void secIso()
{
  const double ptB[8] = {0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5};
  page(3, 2);
  const char *cN[4] = {"EMCal", "IHCal", "OHCal", "sum"};
  for (int c = 0; c < 4; c++)
  {
    gC->cd(1 + c);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.68, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_isoE");
      for (int q = 0; q < 2; q++)
      {
        auto *m = meanVsY(h, {c * 2 + q});
        m->SetTitle(Form("isolated tracks;p_{T} [GeV];#LT E_{3#times3}^{%s} / p #GT", cN[c]));
        style(m, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(m);
        l->AddEntry(m, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        for (int i = 1; i <= 7; i++) printf("[iso] %s %s q%d pT %.2f <E/p> %.3f\n", sim ? "sim" : "data", cN[c], q, m->GetBinCenter(i), m->GetBinContent(i));
      }
    }
    drawAll(hs, "e", 0, c == 3 ? 1.2 : 0.7);
    l->Draw();
  }
  // OHCal E/p distribution at pT 1-1.25
  gC->cd(5);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_isoE");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {2 * 2 + q}, 'x', 3, 4);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("isolated tracks p_{T} 1-1.5;OHCal E_{3#times3} / p;normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "l");
      }
    }
    drawAll(hs, "hist", 1e-4, maxOf(hs) * 5, true);
    l->Draw();
  }
  // sum E/p distribution
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_isoE");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {3 * 2 + q}, 'x', 3, 4);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("isolated tracks p_{T} 1-1.5;(EM+IH+OH) E_{3#times3} / p;normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "l");
      }
    }
    drawAll(hs, "hist", 1e-4, maxOf(hs) * 5, true);
    l->Draw();
  }
  flush();

  // vs tile angle, eta, position in tower: mean OHCal E/p and fraction with E/p > 0.3
  page(3, 2);
  const char *vn[3] = {"h12_isoAng", "h12_isoEta", "h12_isoPos"};
  const char *vt[3] = {"angle between track and tile plane [deg]", "track #eta", "impact position in OHCal tower #phi"};
  const char *pbN[4] = {"0.5-0.8", "0.8-1.1", "1.1-1.5", "1.5-3"};
  for (int v = 0; v < 3; v++)
    for (int st = 0; st < 2; st++)
    {
      gC->cd(1 + v + 3 * st);
      std::vector<TH1 *> hs;
      auto *l = leg(0.15, 0.62, 0.6, 0.89);
      for (int sim = 0; sim < 2; sim++)
      {
        auto *h = (TH3 *) get(sim, vn[v]);
        for (int q = 0; q < 2; q++)
          for (int pb : {1, 2})
          {
            TH1D *m;
            if (st == 0)
            {
              m = meanVsY(h, {q * 4 + pb});
              m->SetTitle(Form("isolated tracks;%s;#LT OHCal E_{3#times3} / p #GT", vt[v]));
            }
            else
            {
              auto *mm = P2(h, {q * 4 + pb}, "xy");
              auto *all = mm->ProjectionX(Form("a_%d", uid++), 0, -1, "e");
              auto *hi = mm->ProjectionX(Form("b_%d", uid++), mm->GetYaxis()->FindFixBin(0.301), mm->GetNbinsY() + 1, "e");
              m = hRatio(hi, all);
              m->SetTitle(Form("isolated tracks;%s;fraction with OHCal E/p > 0.3", vt[v]));
              delete all;
              delete hi;
              delete mm;
            }
            if (v == 0) m->Rebin(1);
            style(m, q ? (pb == 1 ? kRed + 1 : kOrange + 1) : (pb == 1 ? kAzure + 2 : kCyan + 2), sim ? 24 : 20, sim ? 2 : 1);
            hs.push_back(m);
            l->AddEntry(m, Form("%s %s p_{T} %s", sim ? "sim" : "data", q ? "+" : "-", pbN[pb]), "lp");
          }
      }
      drawAll(hs, "e", 0, st ? 0.6 : 0.5);
      if (v == 0)
      {
        auto *ln = K(new TLine(0, 0, 0, st ? 0.6 : 0.5));
        ln->SetLineStyle(3);
        ln->Draw();
      }
      l->Draw();
    }
  flush();
}

// ---- B: jets dominated by one particle
void secSingle()
{
  page(3, 1);
  const char *yN[4] = {"lead not OHCal", "no track", "- track", "+ track"};
  for (int k = 1; k < 3; k++)
  {
    gC->cd(k);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_spFrac");
      auto *all = P(h, cls(k), 'x');
      for (int y : {2, 3})
      {
        auto *p = P(h, cls(k), 'x', y + 1, y + 1);
        auto *f = hRatio(p, all);
        f->SetTitle(Form("%s;raw p_{T}^{jet} [GeV];fraction: track at the OHCal lead tower", kClsName[k]));
        style(f, y == 3 ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", yN[y]), "lp");
        printf("[sp] %s %s %s frac10-12 %.3f\n", sim ? "sim" : "data", kClsName[k], yN[y], f->GetBinContent(1));
      }
      printf("[sp] %s %s lead-OHCal frac10-12 %.3f\n", sim ? "sim" : "data", kClsName[k], 1 - P(h, cls(k), 'x', 1, 1)->GetBinContent(1) / all->GetBinContent(1));
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_spEp");
      for (int si = 0; si < 2; si++)
        for (int q = 0; q < 2; q++)
        {
          auto *p = P(h, {si * 2 + q}, 'x', 2, 3);
          norm(p);
          style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, si ? 1 : 2);
          p->SetTitle("track p_{T} 0.75-1.5 at the OHCal lead tower;lead tower E / p;normalized");
          hs.push_back(p);
          l->AddEntry(p, Form("%s %s %s", sim ? "sim" : "data", si ? "Si" : "no Si", q ? "+" : "-"), "l");
        }
    }
    drawAll(hs, "hist", 1e-4, maxOf(hs) * 5, true);
    l->Draw();
  }
  flush();
}

// ---- D: charged-only jets
void secChJet()
{
  page(2, 1);
  gC->cd(1);
  std::vector<TH1 *> hs;
  TH1D *s[2][3];
  auto *l = leg(0.5, 0.6, 0.89, 0.89);
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(sim, "h12_chJet");
    for (int z = 0; z < (sim ? 3 : 2); z++)
    {
      auto *p = P(h, {z}, 'x');
      p->Rebin(2);
      norm(p, sim ? gNevS : gNevD);
      binw(p);
      style(p, z == 0 ? kBlack : (z == 1 ? kRed + 1 : kMagenta + 1), sim ? 24 : 20, sim ? 2 : 1);
      p->SetTitle("anti-k_{T} R=0.4 charged jets |#eta|<0.7;p_{T}^{ch jet} [GeV];jets / selected event / GeV");
      hs.push_back(p);
      s[sim][z] = p;
      l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", z == 0 ? "xing-0 tracks" : (z == 1 ? "all-cuts tracks" : "truth charged")), "lp");
    }
  }
  drawAll(hs, "e", 1e-7, maxOf(hs) * 3, true);
  l->Draw();
  gC->cd(2);
  for (int z = 0; z < 2; z++)
  {
    auto *r = hRatio(s[0][z], s[1][z]);
    r->SetTitle(";p_{T}^{ch jet} [GeV];data / sim (per selected event)");
    style(r, z ? kRed + 1 : kBlack, 20);
    K(r);
    r->SetMinimum(0);
    r->SetMaximum(3);
    r->Draw(z ? "e same" : "e");
    for (int i = 3; i <= 15; i += 2) printf("[chjet] z%d pT %.0f data/sim %.3f\n", z, r->GetBinCenter(i), r->GetBinContent(i));
  }
  {
    auto *r = hRatio(s[1][1], s[1][2]);
    style(r, kMagenta + 1, 24, 2);
    K(r)->Draw("e same");
  }
  auto *l2 = leg(0.15, 0.7, 0.6, 0.89);
  l2->AddEntry((TObject *) nullptr, "black xing-0, red all cuts", "");
  l2->AddEntry((TObject *) nullptr, "magenta: sim reco (all cuts) / sim truth", "");
  l2->Draw();
  hline(1, 0, 60);
  flush();
}

// ---- E: raw jet pT
void secRaw()
{
  page(3, 1);
  gC->cd(1);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_rawSi");
      for (int ob = 0; ob < 3; ob++)
      {
        const int y1 = ob == 0 ? 1 : (ob == 1 ? 5 : 8), y2 = ob == 0 ? 4 : (ob == 1 ? 7 : 10);
        auto *a = P(h, {0}, 'x', y1, y2), *b = P(h, {0, 1}, 'x', y1, y2);
        a->Rebin(2);
        b->Rebin(2);
        auto *f = hRatio(a, b);
        f->SetTitle(";raw jet p_{T} [GeV];fraction without a xing-0 Si seed");
        style(f, std::vector<int>{kAzure + 2, kGreen + 2, kRed + 1}[ob], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s OHCal frac %s", sim ? "sim" : "data", ob == 0 ? "<0.4" : (ob == 1 ? "0.4-0.7" : ">0.7")), "lp");
      }
    }
    drawAll(hs, "e", 0, 1.0);
    l->Draw();
  }
  gC->cd(2);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_rawQ");
      for (int q = 0; q < 2; q++)
      {
        auto *w = P(h, {q}, 'x', 1, 1), *m = P(h, {q}, 'x', 2, 2);
        w->Rebin(2);
        m->Rebin(2);
        auto *r = hRatio(w, m);
        r->SetTitle("tracks 0.75-2 GeV;raw jet p_{T} [GeV];N(bent window) / N(mirrored window)");
        style(r, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        l->AddEntry(r, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        for (int i = 4; i <= 14; i++) printf("[rawQ] %s q%d raw %.0f bent/mirror %.3f +- %.3f\n", sim ? "sim" : "data", q, r->GetBinCenter(i), r->GetBinContent(i), r->GetBinError(i));
      }
    }
    drawAll(hs, "e", 0.5, 6);
    hline(1, 0, 40);
    l->Draw();
  }
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_rawNTrk");
      for (int si = 0; si < 2; si++)
      {
        auto *mm = P2(h, {si}, "yx");
        auto *pf = mm->ProfileX(Form("pfr_%d", uid++));
        auto *o = pf->ProjectionX(Form("pro_%d", uid++), "e");
        o->SetDirectory(nullptr);
        delete pf;
        delete mm;
        o->SetTitle(";raw jet p_{T} [GeV];#LT tracks p_{T}>0.5 in cone #GT");
        style(o, si ? kAzure + 2 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(o);
        l->AddEntry(o, Form("%s %s", sim ? "sim" : "data", si ? "Si" : "no Si"), "lp");
      }
    }
    drawAll(hs, "e", 0, 8);
    l->Draw();
  }
  flush();
}

// ---- F: dE/dx
double mipPeak(TH3 *h, int zNeg)
{
  auto *p = P(h, {zNeg}, 'y', h->GetXaxis()->FindFixBin(0.41), h->GetXaxis()->FindFixBin(0.59));
  const double pk = p->GetBinCenter(p->GetMaximumBin());
  TF1 f("g", "gaus", pk * 0.8, pk * 1.2);
  p->Fit(&f, "QRN0");
  delete p;
  return f.GetParameter(1);
}
void secDedx()
{
  page(4, 2);
  double mip[2];
  for (int sim = 0; sim < 2; sim++)
  {
    auto *h = (TH3 *) get(sim, "h12_dedx");
    mip[sim] = mipPeak(h, 0);
    printf("[dedx] %s MIP %.1f\n", sim ? "sim" : "data", mip[sim]);
    for (int q = 0; q < 2; q++)
    {
      gC->cd(1 + q + 2 * sim);
      auto *m = P2(h, {q * 4 + 0});
      m->SetTitle(Form("%s %s, event, all cuts;p [GeV];dE/dx [ADC/cm]", sim ? "sim" : "data", q ? "+" : "-"));
      m->GetYaxis()->SetRangeUser(0, 2000);
      K(m)->Draw("colz");
      gPad->SetLogz();
    }
  }
  // proton-band fraction vs p: dE/dx/MIP above a band cut, for regions
  const char *rN[4] = {"event", "jet cone", "bent window", "|DCA_{xy}|>0.1"};
  for (int rg = 0; rg < 4; rg++)
  {
    gC->cd(5 + rg);
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h12_dedx");
      for (int q = 0; q < 2; q++)
      {
        auto *m = P2(h, {q * 4 + rg});
        auto *g = new TH1D(Form("pf_%d", uid++), Form("%s;p [GeV];fraction above the proton cut", rN[rg]), 12, 0.1, 1.3);
        g->SetDirectory(nullptr);
        for (int i = 1; i <= 12; i++)
        {
          const double p = g->GetBinCenter(i);
          // proton cut: dE/dx/MIP > max(2.0, 0.6 * BB_p(p)) with BB_p ~ (1/beta^2 normalized at minimum ~ p/m 3.5)
          const double mp = 0.938, b2 = p * p / (p * p + mp * mp);
          const double bbp = 1.0 / b2 / (1.0 / (3.5 * 3.5 / (1 + 3.5 * 3.5)));
          const double cut = std::max(1.8, 0.55 * bbp) * mip[sim];
          const int x1 = m->GetXaxis()->FindFixBin(p - 0.049), x2 = m->GetXaxis()->FindFixBin(p + 0.049);
          const double all = m->Integral(x1, x2, 0, -1), hi = m->Integral(x1, x2, m->GetYaxis()->FindFixBin(cut), m->GetNbinsY() + 1);
          if (all > 20)
          {
            g->SetBinContent(i, hi / all);
            g->SetBinError(i, std::sqrt(hi + 1) / all);
          }
          if (rg < 4 && (i == 5 || i == 8)) printf("[dedx] %s %s q%d p %.2f frac %.4f N %.0f\n", sim ? "sim" : "data", rN[rg], q, p, all > 0 ? hi / all : 0, all);
        }
        delete m;
        style(g, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(g);
        l->AddEntry(g, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
      }
    }
    drawAll(hs, "e", 0, std::min(1.0, maxOf(hs) * 1.4));
    l->Draw();
  }
  flush();

  // MIP vs run
  page(1, 1);
  gC->cd(1);
  {
    auto *h = (TH2 *) getD("h12_dedxRun");
    auto *g = K(new TGraphErrors());
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      auto *p = h->ProjectionY(Form("dr_%d", uid++), i, i);
      if (p->GetEntries() > 500)
      {
        const int k = g->GetN();
        g->SetPoint(k, h->GetXaxis()->GetBinCenter(i), p->GetMean());
        g->SetPointError(k, 0, p->GetMeanError());
      }
      delete p;
    }
    g->SetTitle("data negative tracks p 0.4-0.6;run;#LT dE/dx #GT [ADC/cm]");
    g->SetMarkerStyle(20);
    g->SetMarkerSize(0.5);
    g->Draw("ap");
  }
  flush();
}

// ---- I: vertex association and busiest vs MBD-closest
void secVtx()
{
  page(3, 2);
  gC->cd(1);
  {
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH2 *) get(sim, "h12_assoc");
      const double in = h->GetBinContent(2, 1), out = h->GetBinContent(1, 1);
      printf("[assoc] %s in-list fraction %.4f\n", sim ? "sim" : "data", in / (in + out));
      label(Form("%s: all-cut tracks in the vertex list: %.2f%%", sim ? "sim" : "data", 100 * in / (in + out)), 0.05, 0.8 - 0.1 * sim, 0.05);
    }
    auto *h = (TH1 *) getD("h_xVtx_dz");
    auto *h2 = (TH2 *) h;
    const double n0 = h2->Integral(0, -1, 1, 1), n1 = h2->Integral(0, -1, 2, 2);
    auto *cf = getD("h_evtCutflow");
    const double nev = cf->GetBinContent(4);
    label(Form("data events with #geq2 xing-0 vertices: %.1f%% of vtx-selected", 100 * (n0 + n1) / nev), 0.05, 0.55, 0.045);
    label(Form("  MBD-closest is not the busiest: %.1f%% of vtx-selected", 100 * n1 / nev), 0.05, 0.47, 0.045);
    printf("[xvtx] multi %.4f busiest-other %.4f of %.0f\n", (n0 + n1) / nev, n1 / nev, nev);
  }
  gC->cd(2);
  {
    auto *h = (TH2 *) getD("h12_assocMiss");
    K((TH2 *) h->Clone("am"))->Draw("colz text");
    h->SetTitle("data: all-cut tracks not in the vertex list;MVTX clusters;INTT clusters");
  }
  gC->cd(3);
  {
    auto *h = (TH2 *) getD("h_xVtx_dz");
    std::vector<TH1 *> hs;
    for (int c = 0; c < 2; c++)
    {
      auto *p = P(h, {c});
      style(p, c ? kRed + 1 : kBlack, 20);
      p->SetTitle("data events with #geq 2 xing-0 vertices;z_{B} - z_{A} [cm];events");
      hs.push_back(p);
    }
    drawAll(hs, "hist", 0.5, maxOf(hs) * 3, true);
    auto *l = leg(0.12, 0.75, 0.6, 0.89);
    l->AddEntry(hs[0], "A (MBD-closest) is the busiest", "l");
    l->AddEntry(hs[1], "B (other) is the busiest", "l");
    l->Draw();
  }
  gC->cd(4);
  {
    auto *h = (TH3 *) getD("h_xVtx_mbdDz");
    auto *m = P2(h, {1});
    m->SetTitle("data, B busiest;|z_{A} - z_{MBD}| [cm];|z_{B} - z_{MBD}| [cm]");
    K(m)->Draw("colz");
    gPad->SetLogz();
  }
  gC->cd(5);
  {
    auto *h = (TH3 *) getD("h_xVtx_ntrk");
    auto *m = P2(h, {1});
    m->SetTitle("data, B busiest;tracks in A's list;tracks in B's list");
    K(m)->Draw("colz");
    gPad->SetLogz();
  }
  gC->cd(6);
  {
    auto *h = (TH1 *) getD("h12_vtxNearDz");
    auto *c = K((TH1 *) h->Clone("vnd"));
    c->SetTitle("data events with #geq 2 xing-0 vertices;z_{lead} - z_{nearest other} [cm];events");
    c->Draw("hist");
  }
  flush();

  // choice A vs B in those events
  page(3, 2);
  gC->cd(1);
  {
    auto *h = (TH3 *) getD("h_xVtx_nCone");
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.65, 0.89, 0.89);
    for (int si = 0; si < 2; si++)
      for (int v = 0; v < 2; v++)
      {
        auto *p = P(h, {si * 2 + v}, 'y', 1, 5);  // raw jets 10-15
        auto *cone = new TH1D(Form("nc_%d", uid++), "B-busiest events, raw jets 10-15;tracks p_{T}>0.5 in cone;normalized", 20, -0.5, 19.5);
        cone->SetDirectory(nullptr);
        for (int i = 1; i <= 20; i++) cone->SetBinContent(i, p->GetBinContent(i));
        delete p;
        norm(cone);
        style(cone, v ? kRed + 1 : kBlack, 20, si ? 1 : 2);
        hs.push_back(cone);
        l->AddEntry(cone, Form("%s, vertex %s (mean %.2f)", si ? "Si" : "no Si", v ? "B busiest" : "A MBD", cone->GetMean()), "l");
      }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  gC->cd(2);
  {
    auto *h = (TH3 *) getD("h_xVtx_chFrac");
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.65, 0.89, 0.89);
    for (int si = 0; si < 2; si++)
      for (int v = 0; v < 2; v++)
      {
        auto *p = P(h, {si * 2 + v}, 'y', 1, 5);
        norm(p);
        style(p, v ? kRed + 1 : kBlack, 20, si ? 1 : 2);
        p->SetTitle("B-busiest events, raw jets 10-15;#Sigma p_{T}^{trk} / p_{T}^{jet};normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s, %s (mean %.2f)", si ? "Si" : "no Si", v ? "B" : "A", p->GetMean()), "l");
      }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  for (int v = 0; v < 2; v++)
  {
    gC->cd(3 + v);
    auto *h = (TH3 *) getD("h_xVtx_dEtaDPhi");
    auto *m = P2(h, {v});
    m->SetTitle(Form("B-busiest events, tracks of vertex %s;#Delta#phi;#Delta#eta", v ? "B" : "A"));
    K(m)->Draw("colz");
  }
  gC->cd(5);
  {
    auto *h = (TH3 *) getD("h_xVtx_dPhi");
    std::vector<TH1 *> hs;
    auto *l = leg(0.6, 0.65, 0.89, 0.89);
    for (int q = 0; q < 2; q++)
      for (int v = 0; v < 2; v++)
      {
        auto *p = P(h, {q * 2 + v}, 'x', bin(h->GetYaxis(), 1.01), bin(h->GetYaxis(), 1.99));
        p->Rebin(4);
        style(p, q ? kRed + 1 : kAzure + 2, v ? 24 : 20, v ? 2 : 1);
        p->SetTitle("B-busiest events, p_{T} 1-2, |#Delta#eta|<R;#Delta#phi;tracks");
        hs.push_back(p);
        l->AddEntry(p, Form("%s vertex %s", q ? "+" : "-", v ? "B" : "A"), "l");
      }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  gC->cd(6);
  {
    auto *h = (TH3 *) getD("h_xVtx_dca");
    std::vector<TH1 *> hs;
    auto *l = leg(0.6, 0.7, 0.89, 0.89);
    for (int v = 0; v < 2; v++)
    {
      auto *p = P(h, {v}, 'y');
      style(p, v ? kRed + 1 : kBlack, 20);
      p->SetTitle("B-busiest events, listed xing-0 tracks;DCA_{z} [cm];tracks");
      hs.push_back(p);
      l->AddEntry(p, Form("vertex %s", v ? "B" : "A"), "l");
    }
    drawAll(hs, "hist", 1, maxOf(hs) * 3, true);
    l->Draw();
  }
  flush();
}

// ================================================================================================================
// v13 sections (h13_*)
// fraction of class z0 in (z0 + z1) projected on axis ax of a TH3 (other axis bins [lo, hi])
TH1D *frac3(TH3 *h, int z0, int z1, char ax, int lo = 0, int hi = -1, int rb = 1)
{
  auto *a = P(h, {z0}, ax, lo, hi), *b = P(h, {z0, z1}, ax, lo, hi);
  a->Rebin(rb);
  b->Rebin(rb);
  auto *f = hRatio(a, b);
  delete a;
  delete b;
  return f;
}

// raw vs calibrated jet pT; raw spectrum shape data / sim
void secCal()
{
  page(3, 1);
  gC->cd(1);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
      for (int si = 0; si < 2; si++)
      {
        auto *h = (TH3 *) get(sim, "h13_calRaw");
        auto *m = P2(h, {si}, "yx");
        auto *pf = m->ProfileX(Form("cr_%d", uid++));
        auto *o = pf->ProjectionX(Form("cro_%d", uid++), "e");
        o->SetDirectory(nullptr);
        for (int i = 1; i <= o->GetNbinsX(); i++)
        {
          const double x = o->GetBinCenter(i);
          o->SetBinContent(i, pf->GetBinEntries(i) > 20 ? o->GetBinContent(i) / x : 0);
          o->SetBinError(i, pf->GetBinEntries(i) > 20 ? o->GetBinError(i) / x : 0);
        }
        delete pf;
        delete m;
        o->SetTitle(";raw p_{T}^{jet} [GeV];#LT calibrated p_{T} #GT / raw p_{T}");
        style(o, si ? kAzure + 2 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(o);
        l->AddEntry(o, Form("%s %s%s", sim ? "sim (data JES)" : "data", si ? "Si" : "no Si", ""), "lp");
        for (int i : {1, 3, 6, 11, 21}) printf("[cal] %s si%d raw %.1f cal/raw %.3f\n", sim ? "sim" : "data", si, o->GetBinCenter(i), o->GetBinContent(i));
      }
    drawAll(hs, "e", 1.0, 2.0);
    l->Draw();
  }
  gC->cd(2);
  {
    std::vector<TH1 *> hs;
    TH1D *sp[2];
    for (int sim = 0; sim < 2; sim++)
    {
      auto *p = P(get(sim, "h12_jetPt"), cls(0));
      norm(p, p->Integral(p->FindFixBin(15.01), p->FindFixBin(29.99)));
      sp[sim] = p;
    }
    auto *r = hRatio(sp[0], sp[1]);
    r->SetTitle("inclusive jets, shapes normalized at raw 15-30;raw p_{T}^{jet} [GeV];data / sim");
    style(r, kBlack, 20);
    r->GetXaxis()->SetRangeUser(10, 50);
    drawAll({r}, "e", 0, 2);
    hline(1, 10, 50);
    for (int i = 1; i <= 12; i++) printf("[rawshape] raw %.1f data/sim %.3f\n", r->GetBinCenter(i), r->GetBinContent(i));
  }
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_calRaw");
      for (int rb = 0; rb < 2; rb++)
      {
        auto *p = P(h, {0, 1}, 'y', rb ? 6 : 1, rb ? 10 : 2);
        norm(p);
        style(p, rb ? kAzure + 2 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(";calibrated p_{T}^{jet} [GeV];normalized");
        p->GetXaxis()->SetRangeUser(5, 40);
        hs.push_back(p);
        l->AddEntry(p, Form("%s raw %s (%.1f)", sim ? "sim" : "data", rb ? "15-20" : "10-12", p->GetMean()), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  flush();
}

// three Si-seed definitions; event Si class
void secSiDef()
{
  const char *dN[3] = {"R 0.4 calo axis", "R 0.6 calo axis", "R 0.4 bend+offset corr."};
  const int dC[3] = {kBlack, kGreen + 2, kMagenta + 1};
  page(3, 2);
  gC->cd(1);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.62, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_siDef");
      for (int d = 0; d < 3; d++)
      {
        auto *f = frac3(h, d * 2, d * 2 + 1, 'x', 0, -1, 3);
        f->SetTitle(";raw p_{T}^{jet} [GeV];fraction without a xing-0 Si seed");
        style(f, dC[d], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", dN[d]), "lp");
        auto *a = P(h, {d * 2}, 'x'), *b = P(h, {d * 2, d * 2 + 1}, 'x');
        printf("[siDef] %s def%d noSi raw10-15 %.4f raw15-20 %.4f raw20+ %.4f\n", sim ? "sim" : "data", d, a->Integral(1, 5) / b->Integral(1, 5), a->Integral(6, 10) / b->Integral(6, 10),
               a->Integral(11, 46) / b->Integral(11, 46));
        delete a;
        delete b;
      }
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  gC->cd(2);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.62, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_siDef");
      for (int d = 0; d < 3; d++)
      {
        auto *f = frac3(h, d * 2, d * 2 + 1, 'y', 1, 5);
        f->SetTitle("raw jets 10-15;OHCal fraction;fraction without a xing-0 Si seed");
        style(f, dC[d], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", dN[d]), "lp");
      }
    }
    drawAll(hs, "e", 0, 1.0);
    l->Draw();
  }
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
      for (int d : {0, 2})
      {
        auto *h = (TH2 *) get(sim, "h13_noSiPhi");
        auto *a = P(h, {d * 2}), *b = P(h, {d * 2, d * 2 + 1});
        a->Rebin(4);
        b->Rebin(4);
        auto *f = hRatio(a, b);
        f->SetTitle("all selected jets;jet #phi;fraction without a xing-0 Si seed");
        style(f, dC[d], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", dN[d]), "lp");
      }
    drawAll(hs, "e", 0, 0.6);
    l->Draw();
  }
  // charged fraction per definition, raw 10-15, no-Si and Si
  for (int si = 0; si < 2; si++)
  {
    gC->cd(4 + si);
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.6, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_siDefCh");
      for (int d = 0; d < 3; d++)
      {
        auto *p = P(h, {d * 2 + si}, 'x', 1, 2);
        p->Rebin(2);
        norm(p);
        style(p, dC[d], sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("%s, raw jets 10-15;#Sigma p_{T}^{trk} / p_{T}^{jet};normalized", si ? "with xing-0 Si seed" : "no xing-0 Si seed"));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f)", sim ? "sim" : "data", dN[d], p->GetMean()), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.35);
    l->Draw();
  }
  // event Si class
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.7, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_jetEvSi");
      for (int si = 0; si < 2; si++)
      {
        // fraction of jets of class si whose event has no xing-0 Si seed at all
        auto *a = P(h, {0}, 'x', si + 1, si + 1), *b = P(h, {0, 1}, 'x', si + 1, si + 1);
        a->Rebin(3);
        b->Rebin(3);
        auto *f = hRatio(a, b);
        f->SetTitle(";raw p_{T}^{jet} [GeV];fraction of jets in events without any xing-0 Si seed");
        style(f, si ? kAzure + 2 : kRed + 1, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s jets", sim ? "sim" : "data", si ? "Si" : "no-Si"), "lp");
        printf("[evSi] %s si%d jets in no-Si events: %.4f (all raw), raw10-15 %.4f\n", sim ? "sim" : "data", si, a->Integral() / b->Integral(), a->Integral(1, 2) / b->Integral(1, 2));
        delete a;
        delete b;
      }
      const double nNo = I3(h, {0}, 0, -1, 1, 1), nAll = I3(h, {0, 1});
      printf("[evSi] %s fraction of all jets that are no-Si AND in a no-Si event %.4f; no-Si jets total %.4f\n", sim ? "sim" : "data", nNo / nAll, I3(h, {0, 1}, 0, -1, 1, 1) / nAll);
      auto *t = (TH3 *) get(sim, "h13_tpPairEv");
      for (int pc = 0; pc < 4; pc++) printf("[tpEv] %s pair cat %d: frac of all pairs %.4f, of which event no-Si %.4f\n", sim ? "sim" : "data", pc, I3(t, {0, 1}, 0, -1, pc + 1, pc + 1) / I3(t, {0, 1}), I3(t, {0}, 0, -1, pc + 1, pc + 1) / I3(t, {0, 1}, 0, -1, pc + 1, pc + 1));
    }
    drawAll(hs, "e", 0, 1.05);
    l->Draw();
  }
  flush();
}

// isolated-track 5x5 centroid offsets (phi, eta) per calorimeter
void secIsoCen()
{
  const char *cN[3] = {"EMCal (retowered)", "IHCal", "OHCal"};
  page(3, 2);
  for (int c = 0; c < 3; c++)
  {
    gC->cd(1 + c);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    TH1D *mm[2][2];
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_isoCen");
      for (int q = 0; q < 2; q++)
      {
        auto *m = meanVsY(h, {c * 2 + q});
        m->SetTitle(Form("isolated tracks, %s;p_{T} [GeV];#LT #phi_{centroid} - #phi_{proj} #GT [rad]", cN[c]));
        style(m, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(m);
        mm[sim][q] = m;
        l->AddEntry(m, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
      }
      for (int i = 1; i <= mm[sim][0]->GetNbinsX(); i++)
        printf("[isoCen] %s %s pT %.2f  -: %+.4f  +: %+.4f  avg %+.4f  half-diff %+.4f\n", sim ? "sim" : "data", cN[c], mm[sim][0]->GetBinCenter(i), mm[sim][0]->GetBinContent(i), mm[sim][1]->GetBinContent(i),
               0.5 * (mm[sim][0]->GetBinContent(i) + mm[sim][1]->GetBinContent(i)), 0.5 * (mm[sim][1]->GetBinContent(i) - mm[sim][0]->GetBinContent(i)));
    }
    drawAll(hs, "e", -0.06, 0.08);
    hline(0, 1, 8);
    l->Draw();
  }
  // OHCal distribution at pT 2-3
  gC->cd(4);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.6, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_isoCen");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {2 * 2 + q}, 'x', 3, 4);
        p->Rebin(2);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("isolated tracks p_{T} 2-5, OHCal;#phi_{centroid} - #phi_{proj} [rad];normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  // charge-averaged offset vs tower iphi (OHCal, EMCal) and vs eta
  for (int v = 0; v < 2; v++)
  {
    gC->cd(5 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.72, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, v ? "h13_isoCenEta" : "h13_isoCenPhi");
      for (int c : {0, 2})
      {
        auto *m = meanVsY(h, {c * 2, c * 2 + 1}, 10);
        if (!v)
        {
          // rebin to 16 groups of 4 towers (mean of non-empty)
          auto *g = new TH1D(Form("ip_%d", uid++), "", 16, -0.5, 63.5);
          g->SetDirectory(nullptr);
          for (int k = 0; k < 16; k++)
          {
            double s = 0, w = 0;
            for (int j = 1; j <= 4; j++)
            {
              const int b = 4 * k + j;
              const double e = m->GetBinError(b);
              if (m->GetBinContent(b) == 0 && e == 0) continue;
              s += m->GetBinContent(b) / (e * e + 1e-12);
              w += 1 / (e * e + 1e-12);
            }
            if (w > 0)
            {
              g->SetBinContent(k + 1, s / w);
              g->SetBinError(k + 1, 1 / std::sqrt(w));
            }
          }
          delete m;
          m = g;
        }
        m->SetTitle(Form("isolated tracks p_{T} > 2, charge-averaged;%s;#LT #phi_{centroid} - #phi_{proj} #GT [rad]", v ? "track #eta" : "projected tower i#phi"));
        style(m, c == 2 ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(m);
        l->AddEntry(m, Form("%s %s", sim ? "sim" : "data", c == 2 ? "OHCal" : "EMCal"), "lp");
      }
    }
    drawAll(hs, "e", -0.04, 0.08);
    hline(0, v ? -1.1 : -0.5, v ? 1.1 : 63.5);
    l->Draw();
  }
  flush();

  // eta centroid
  page(3, 1);
  for (int c = 0; c < 3; c++)
  {
    gC->cd(1 + c);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.65, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_isoCenDEta");
      for (int q = 0; q < 2; q++)
      {
        auto *m = meanVsY(h, {c * 2 + q});
        m->SetTitle(Form("isolated tracks, %s;p_{T} [GeV];#LT #eta_{centroid} - #eta_{proj, det} #GT", cN[c]));
        style(m, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(m);
        l->AddEntry(m, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        printf("[isoCenEta] %s %s q%d pT1-1.5 %+.4f pT2-3 %+.4f\n", sim ? "sim" : "data", cN[c], q, m->GetBinContent(1), m->GetBinContent(3));
      }
    }
    drawAll(hs, "e", -0.05, 0.05);
    hline(0, 1, 8);
    l->Draw();
  }
  flush();
}

// bending variable around the corrected axis, per OHCal fraction (data corrected; sim offsets are 0)
void secBendC()
{
  page(3, 2);
  TH1D *win[2][2][2];  // [sim][q][0 window, 1 mirror] vs OHCal bin
  for (int sim = 0; sim < 2; sim++)
    for (int q = 0; q < 2; q++)
      for (int w = 0; w < 2; w++)
      {
        win[sim][q][w] = new TH1D(Form("bw_%d", uid++), "", 5, 0, 1);
        win[sim][q][w]->SetDirectory(nullptr);
      }
  for (int ob = 0; ob < 5; ob++)
  {
    gC->cd(1 + ob);
    std::vector<TH1 *> hs;
    auto *l = leg(0.12, 0.68, 0.5, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h13_bendC");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {q * 5 + ob}, 'x', 2, 5);  // pT 0.75-1.5
        const double inW = p->Integral(p->FindFixBin(q ? 0.301 : -0.649), p->FindFixBin(q ? 0.649 : -0.301));
        const double inM = p->Integral(p->FindFixBin(q ? -0.649 : 0.301), p->FindFixBin(q ? -0.301 : 0.649));
        win[sim][q][0]->SetBinContent(ob + 1, inW);
        win[sim][q][0]->SetBinError(ob + 1, std::sqrt(inW));
        win[sim][q][1]->SetBinContent(ob + 1, inM);
        win[sim][q][1]->SetBinError(ob + 1, std::sqrt(inM));
        if (!q)
        {
          auto *m = (TH1D *) p->Clone(Form("mir_%d", uid++));
          m->SetDirectory(nullptr);
          const int n = p->GetNbinsX();
          for (int i = 1; i <= n; i++)
          {
            m->SetBinContent(i, p->GetBinContent(n + 1 - i));
            m->SetBinError(i, p->GetBinError(n + 1 - i));
          }
          delete p;
          p = m;
        }
        p->Rebin(2);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("corrected axis, raw jets 10-22, OHCal frac %.1f-%.1f, p_{T} 0.75-1.5;q #Delta#phi_{corr} #times p_{T} [GeV];normalized", 0.2 * ob, 0.2 * ob + 0.2));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s", sim ? "sim" : "data", q ? "+" : "- (mirrored)"), "l");
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.3);
    l->Draw();
  }
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.68, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
      for (int q = 0; q < 2; q++)
      {
        auto *r = hRatio(win[sim][q][0], win[sim][q][1]);
        r->SetTitle("corrected axis, p_{T} 0.75-1.5;jet OHCal fraction;N(bent window) / N(mirrored)");
        style(r, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(r);
        l->AddEntry(r, Form("%s %s", sim ? "sim" : "data", q ? "+" : "-"), "lp");
        for (int i = 1; i <= 5; i++) printf("[bendC] %s q%d ohBin %d bent/mirror %.3f\n", sim ? "sim" : "data", q, i - 1, r->GetBinContent(i));
      }
    drawAll(hs, "e", 0, 6);
    hline(1, 0, 1);
    l->Draw();
  }
  flush();
}

// ================================================================================================================
// v14: jets (raw < 22) with an OHCal lead tower, by m = 1 no track, 2 negative, 3 positive all-cut track (0.5-3 GeV) at the lead tower
const char *kMN[4] = {"lead not OHCal", "OH lead, no track", "OH lead, - track", "OH lead, + track"};
const int kMC[4] = {kGray + 1, kBlack, kAzure + 2, kRed + 1};
std::vector<int> zm(int m) { return {(m - 1) * 2, (m - 1) * 2 + 1}; }  // both Si classes

void secLeadMap()
{
  page(3, 2);
  for (int sim = 0; sim < 2; sim++)
  {
    gC->cd(1 + sim);
    auto *h = (TH3 *) get(sim, "h14_leadMap");
    auto *a = P2(h, zm(3), "yx"), *b = P2(h, {0, 1, 2, 3, 4, 5}, "yx");
    a->Rebin2D(2, 2);
    b->Rebin2D(2, 2);
    a->Divide(b);
    a->SetTitle(Form("%s raw jets 10-15: fraction of OHCal-lead jets with a + track at the lead;lead i#eta;lead i#phi", sim ? "sim" : "data"));
    K(a)->SetMinimum(0);
    a->SetMaximum(sim ? 0.2 : 0.5);
    a->Draw("colz");
    delete b;
  }
  for (int ax = 0; ax < 2; ax++)
  {
    gC->cd(3 + ax);
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h14_leadMap");
      for (int m : {2, 3})
      {
        auto *a = P(h, zm(m), ax ? 'y' : 'x'), *b = P(h, {0, 1, 2, 3, 4, 5}, ax ? 'y' : 'x');
        if (ax)
        {
          a->Rebin(2);
          b->Rebin(2);
        }
        auto *f = hRatio(a, b);
        f->SetTitle(Form("raw jets 10-15, OHCal lead;lead tower %s;fraction with a track at the lead", ax ? "i#phi" : "i#eta"));
        style(f, kMC[m], sim ? 24 : 20, sim ? 2 : 1);
        hs.push_back(f);
        l->AddEntry(f, Form("%s %s", sim ? "sim" : "data", m == 3 ? "+ track" : "- track"), "lp");
        delete a;
        delete b;
      }
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  // time and chi2, lead E 2-8 GeV
  const char *hn[2] = {"h14_leadTime", "h14_leadChi2"};
  for (int v = 0; v < 2; v++)
  {
    gC->cd(5 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.55, 0.62, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, hn[v]);
      for (int m = 1; m <= 3; m++)
      {
        auto *p = P(h, zm(m), 'x', 3, 6);
        if (!v) p->Rebin(2);
        norm(p);
        style(p, kMC[m], sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("raw jets < 22, OHCal lead tower E 2-8 GeV;%s;normalized", v ? "log_{10} lead tower #chi^{2}" : "lead tower time [samples]"));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f, rms %.2f)", sim ? "sim" : "data", kMN[m], p->GetMean(), p->GetRMS()), "l");
        printf("[lead%s] %s m%d mean %.3f rms %.3f N %.0f\n", v ? "Chi2" : "Time", sim ? "sim" : "data", m, p->GetMean(), p->GetRMS(), I3(h, zm(m), 0, -1, 3, 6));
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  flush();
}

void secLeadShape()
{
  page(3, 2);
  struct V
  {
    const char *h;
    char ax;
    const char *t;
    bool logy;
  };
  const V vs[4] = {{"h14_leadShape", 'x', "E_{lead} / E_{OH 3#times3}", false}, {"h14_leadShape", 'y', "E_{EM+IH 3#times3} / E_{lead}", true}, {"h14_leadFrac", 'x', "E_{lead} / E_{raw jet}", false}, {"h14_leadFrac", 'y', "OHCal towers > 0.3 GeV in the jet", false}};
  for (int v = 0; v < 4; v++)
  {
    gC->cd(1 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.62, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, vs[v].h);
      for (int m = 1; m <= 3; m++)
      {
        auto *p = P(h, zm(m), vs[v].ax);
        norm(p);
        style(p, kMC[m], sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle(Form("raw jets < 22, OHCal lead;%s;normalized", vs[v].t));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f)", sim ? "sim" : "data", kMN[m], p->GetMean()), "l");
        printf("[leadShape] %s %s %s m%d mean %.3f\n", vs[v].h, vs[v].ax == 'x' ? "x" : "y", sim ? "sim" : "data", m, p->GetMean());
      }
    }
    drawAll(hs, "hist", vs[v].logy ? 1e-4 : 0, maxOf(hs) * (vs[v].logy ? 5 : 1.4), vs[v].logy);
    l->Draw();
  }
  gC->cd(5);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.62, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h14_leadE");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {q * 2, q * 2 + 1}, 'x', 2, 3);  // track p 0.75-1.5
        p->Rebin(2);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("track p 0.75-1.5 at the OHCal lead tower;lead tower E [GeV];normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f)", sim ? "sim" : "data", q ? "+" : "-", p->GetMean()), "l");
      }
    }
    drawAll(hs, "hist", 1e-4, maxOf(hs) * 5, true);
    l->Draw();
  }
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.6, 0.65, 0.89, 0.89);
    for (int sim = 0; sim < 2; sim++)
    {
      auto *h = (TH3 *) get(sim, "h14_mPos");
      for (int q = 0; q < 2; q++)
      {
        auto *p = P(h, {q * 2, q * 2 + 1}, 'x');
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, sim ? 24 : 20, sim ? 2 : 1);
        p->SetTitle("track at the OHCal lead tower;q (#phi_{proj} - #phi_{lead}) / tower width;normalized");
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f)", sim ? "sim" : "data", q ? "+" : "-", p->GetMean()), "l");
        printf("[mPos] %s q%d <qdphi/w> %.3f rms %.3f <deta/w> %.3f\n", sim ? "sim" : "data", q, p->GetMean(), p->GetRMS(), P(h, {q * 2, q * 2 + 1}, 'y')->GetMean());
      }
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  flush();
}

// matched vs other track properties, one page per sample
void secLeadTrk(bool sim)
{
  page(3, 2);
  struct V
  {
    const char *h;
    char ax;
    const char *t;
    int lo, hi;
  };
  const V vs[6] = {{"h14_mCl", 'x', "TPC clusters", 0, -1}, {"h14_mCl", 'y', "MVTX * 5 + INTT clusters", 0, -1}, {"h14_mDca", 'x', "DCA_{xy} [cm]", 0, -1},
                   {"h14_mQual", 'x', "track quality", 0, -1}, {"h14_mDedx", 'y', "dE/dx [ADC/cm], p 0.75-1.25", 6, 15}, {"h14_mAng", 'x', "track angle to the OHCal tile plane [deg]", 0, -1}};
  for (int v = 0; v < 6; v++)
  {
    gC->cd(1 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.65, 0.89, 0.89);
    auto *h = (TH3 *) get(sim, vs[v].h);
    for (int q = 0; q < 2; q++)
      for (int mt = 1; mt >= 0; mt--)
      {
        auto *p = P(h, {q * 2 + mt}, vs[v].ax, vs[v].lo, vs[v].hi);
        if (v == 2 || v == 4) p->Rebin(2);
        norm(p);
        style(p, q ? kRed + 1 : kAzure + 2, mt ? 20 : 24, mt ? 1 : 2);
        p->SetTitle(Form("%s, raw jets < 22 with an OHCal lead;%s;normalized", sim ? "sim" : "data", vs[v].t));
        hs.push_back(p);
        l->AddEntry(p, Form("%s %s (%.2f)", q ? "+" : "-", mt ? "at lead tower" : "other in cone", p->GetMean()), "l");
        printf("[mTrk] %s %s %c q%d %s mean %.3f rms %.3f\n", sim ? "sim" : "data", vs[v].h, vs[v].ax, q, mt ? "matched" : "other", p->GetMean(), p->GetRMS());
      }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  flush();
}

void secLeadRun()
{
  page(2, 1);
  auto *h = (TH3 *) getD("h14_run");
  for (int v = 0; v < 2; v++)
  {
    gC->cd(1 + v);
    auto *g = K(new TGraphErrors());
    auto *g2 = K(new TGraphErrors());
    // group consecutive runs to >= 400 jets
    double n = 0, k3 = 0, k2 = 0, rs = 0;
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
      const double all = h->Integral(i, i, 1, 4, 1, 2);
      if (all <= 0) continue;
      const double a = v ? h->Integral(i, i, 1, 4, 1, 1) : h->Integral(i, i, 4, 4, 1, 2);
      const double b = v ? 0 : h->Integral(i, i, 3, 3, 1, 2);
      n += all;
      k3 += a;
      k2 += b;
      rs += all * h->GetXaxis()->GetBinCenter(i);
      if (n >= 400)
      {
        const int j = g->GetN();
        g->SetPoint(j, rs / n, k3 / n);
        g->SetPointError(j, 0, std::sqrt(k3) / n);
        if (!v)
        {
          g2->SetPoint(j, rs / n, k2 / n);
          g2->SetPointError(j, 0, std::sqrt(k2) / n);
        }
        n = k3 = k2 = rs = 0;
      }
    }
    g->SetTitle(v ? "data raw jets 10-15;run;fraction without a xing-0 Si seed" : "data raw jets 10-15;run;fraction with a track at the OHCal lead tower");
    g->SetMarkerStyle(20);
    g->SetMarkerSize(0.6);
    g->SetMarkerColor(v ? kBlack : kRed + 1);
    g->SetLineColor(v ? kBlack : kRed + 1);
    g->SetMinimum(0);
    g->SetMaximum(v ? 0.5 : 0.3);
    g->Draw("ap");
    if (!v)
    {
      g2->SetMarkerStyle(20);
      g2->SetMarkerSize(0.6);
      g2->SetMarkerColor(kAzure + 2);
      g2->SetLineColor(kAzure + 2);
      g2->Draw("p");
      auto *l = leg(0.15, 0.75, 0.6, 0.89);
      l->AddEntry(g, "+ track", "p");
      l->AddEntry(g2, "- track", "p");
      l->Draw();
    }
    if (g->GetN() > 1)
    {
      TF1 f0("f0", "pol0");
      g->Fit(&f0, "QN0");
      printf("[run] %s: %d groups, pol0 %.4f chi2/ndf %.1f/%d\n", v ? "noSi" : "+match", g->GetN(), f0.GetParameter(0), f0.GetChisquare(), f0.GetNDF());
    }
  }
  flush();
}

// ------------------------------------------------------------------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------------
// v15: OHCal single-tower cut (E_lead / E_OH 3x3 >= 0.95 fails) and the MB sample. Pass and fail sets come from two
// trackCaloQA instances; h15_* are filled identically in both (taken from the pass files).
namespace
{
  struct V15Set
  {
    TFile *d{nullptr};
    std::vector<std::pair<TFile *, double>> s;  // jet samples
    std::pair<TFile *, double> mb{nullptr, 0};
  };
  V15Set gV15[2];  // 0 pass, 1 fail
  const char *kSetN[2] = {"pass", "fail"};
  V15Set openV15(const std::string &dir)
  {
    V15Set S;
    S.d = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir.c_str()));
    for (int pt : {10, 12, 20, 30, 40, 50})
    {
      auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir.c_str(), pt));
      S.s.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
    }
    const std::string mb = dir + "/simPoly_mb_nopileup.root";
    if (!gSystem->AccessPathName(mb.c_str()))
    {
      auto *f = TFile::Open(mb.c_str());
      S.mb = {f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)};
    }
    return S;
  }
  // which: 0 data, 1 sim jet samples, 2 sim jet samples + MB, 3 MB only
  TH1 *v15get(int set, int which, const char *n)
  {
    V15Set &S = gV15[set];
    if (which == 0)
    {
      auto *h = (TH1 *) S.d->Get(n)->Clone(Form("v15d_%d", uid++));
      h->SetDirectory(nullptr);
      return h;
    }
    std::vector<std::pair<TFile *, double>> fs;
    if (which <= 2) fs = S.s;
    if (which >= 2 && S.mb.first) fs.push_back(S.mb);
    TH1 *sum = nullptr;
    for (auto &[f, w] : fs)
    {
      auto *h = (TH1 *) f->Get(n);
      if (!sum)
      {
        sum = (TH1 *) h->Clone(Form("v15s_%d", uid++));
        sum->SetDirectory(nullptr);
        sum->Reset();
      }
      sum->Add(h, w);
    }
    return sum;
  }
  const char *kWN[4] = {"data", "sim jets", "sim jets+MB", "MB only"};
  const int kWC[4] = {kBlack, kAzure + 2, kRed + 1, kGreen + 2};
  const int kWM[4] = {20, 24, 25, 26};
  // y bins of the v15 lead class axis: bin 1 = lead not OHCal; bins 2..9 = E_lead/E_3x3 [0,0.5,...,0.95,0.98,1]
  int v15yBin(double thr) { return thr >= 0.98 ? 9 : (thr >= 0.95 ? 8 : (thr >= 0.9 ? 7 : 6)); }
}

// page 1: what the cut removes, and whether it removes the data excess
void secV15Cut()
{
  page(3, 2);
  // (1) failing fraction of the selected jets vs raw pT, three thresholds
  gC->cd(1);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.55, 0.88, 0.88);
    for (int w : {0, 2})
    {
      auto *h = (TH3 *) v15get(0, w, "h15_selFrac");
      for (double thr : {0.9, 0.95, 0.98})
      {
        auto *all = P(h, {0, 1}, 'x');
        auto *f = P(h, {0, 1}, 'x', v15yBin(thr), 9);
        all->Rebin(2);
        f->Rebin(2);
        auto *r = hRatio(f, all);
        style(r, thr > 0.97 ? kGreen + 2 : (thr > 0.94 ? kRed + 1 : kAzure + 2), kWM[w], w ? 2 : 1);
        r->SetTitle("jets passing the other cuts;raw p_{T} [GeV];fraction with OHCal lead E_{lead}/E_{3#times3} #geq thr");
        hs.push_back(r);
        l->AddEntry(r, Form("%s, thr %.2f", kWN[w], thr), "lp");
        if (thr > 0.94 && thr < 0.96)
          for (int b : {1, 2, 3, 6, 11}) printf("[v15fail] %s raw %.0f-%.0f fail(0.95) %.3f\n", kWN[w], r->GetBinLowEdge(b), r->GetBinLowEdge(b) + r->GetBinWidth(b), r->GetBinContent(b));
      }
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  // (2) raw spectrum shape data / sim, normalized at raw 15-30: all, pass
  gC->cd(2);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.6, 0.88, 0.88);
    for (int sel = 0; sel < 2; sel++)
      for (int w : {1, 2})
      {
        auto *hd = (TH3 *) v15get(0, 0, "h15_selFrac");
        auto *hs3 = (TH3 *) v15get(0, w, "h15_selFrac");
        const int yhi = sel ? 7 : 9;  // pass = lead not OH or frac < 0.95
        auto *d = P(hd, {0, 1}, 'x', 1, yhi), *s = P(hs3, {0, 1}, 'x', 1, yhi);
        const int b1 = d->FindBin(15.01), b2 = d->FindBin(29.99);
        d->Scale(1.0 / d->Integral(b1, b2));
        s->Scale(1.0 / s->Integral(b1, b2));
        auto *r = hRatio(d, s);
        style(r, sel ? kRed + 1 : kBlack, w == 2 ? 25 : 20, w == 2 ? 2 : 1);
        r->SetTitle("data / sim raw spectrum, shapes normalized at raw 15-30;raw p_{T} [GeV];data / sim");
        r->GetXaxis()->SetRangeUser(10, 40);
        hs.push_back(r);
        l->AddEntry(r, Form("%s jets, data / %s", sel ? "passing" : "all", kWN[w]), "lp");
        for (int b : {1, 2, 3, 5, 8}) printf("[v15shape] %s / %s raw %.1f %.3f +- %.3f\n", sel ? "pass" : "all", kWN[w], r->GetBinCenter(b), r->GetBinContent(b), r->GetBinError(b));
      }
    drawAll(hs, "e", 0, 2.5);
    hline(1, 10, 40);
    l->Draw();
  }
  // (3) + / - track at the OHCal lead, pass and fail sets (h12_spFrac, role 0, both Si classes)
  // (4) no-Si fraction, pass and fail sets
  for (int v = 0; v < 2; v++)
  {
    gC->cd(3 + v);
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.62, 0.88, 0.88);
    for (int set = 0; set < 2; set++)
      for (int w : {0, 2})
      {
        auto *h = (TH3 *) v15get(set, w, "h12_spFrac");
        TH1D *num, *den;
        if (!v)
        {
          num = P(h, {0, 1}, 'x', 4, 4);
          den = P(h, {0, 1}, 'x');
        }
        else
        {
          num = P(h, {0}, 'x');
          den = P(h, {0, 1}, 'x');
        }
        auto *r = hRatio(num, den);
        style(r, set ? kRed + 1 : kBlack, kWM[w], w ? 2 : 1);
        r->SetTitle(v ? "selected jets;raw p_{T} [GeV];fraction without a crossing-0 Si seed" : "selected jets;raw p_{T} [GeV];fraction with a + track at the OHCal lead");
        hs.push_back(r);
        l->AddEntry(r, Form("%s jets, %s", kSetN[set], kWN[w]), "lp");
        for (int b = 1; b <= 4; b++) printf("[v15%s] %s %s raw %.0f-%.0f %.3f\n", v ? "noSi" : "plus", kSetN[set], kWN[w], r->GetBinLowEdge(b), r->GetBinLowEdge(b) + r->GetBinWidth(b), r->GetBinContent(b));
      }
    drawAll(hs, "e", 0, v ? 0.6 : 0.5);
    gPad->SetLogx();
    l->Draw();
  }
  // (5) raw jets > 4 GeV: OHCal lead with frac >= 0.95, vs raw pT (data, sim jets, MB)
  gC->cd(5);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.45, 0.65, 0.88, 0.88);
    for (int w : {0, 1, 3})
    {
      auto *h = (TH3 *) v15get(0, w, "h15_lowJet");
      if (!h) continue;
      auto *f = P(h, {0, 1, 2, 3, 4, 5}, 'x', 8, 9), *a = P(h, {0, 1, 2, 3, 4, 5}, 'x');
      f->Rebin(4);
      a->Rebin(4);
      auto *r = hRatio(f, a);
      style(r, kWC[w], kWM[w]);
      r->SetTitle("all raw jets (before selection);raw p_{T} [GeV];fraction OHCal lead, E_{lead}/E_{3#times3} #geq 0.95");
      hs.push_back(r);
      l->AddEntry(r, kWN[w], "lp");
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  // (6) bad tower in the 3x3 vs E_lead / E_3x3 (raw jets 10-15, OHCal lead)
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.15, 0.7, 0.6, 0.88);
    for (int w : {0, 1})
    {
      auto *h = (TH3 *) v15get(0, w, "h15_lowJet");
      const int x1 = h->GetXaxis()->FindBin(10.01), x2 = h->GetXaxis()->FindBin(14.99);
      auto *dd = P(h, {1, 3, 5}, 'y', x1, x2), *aa = P(h, {0, 1, 2, 3, 4, 5}, 'y', x1, x2);
      auto *r = hRatio(dd, aa);
      r->SetBinContent(1, 0);
      r->SetBinError(1, 0);
      style(r, kWC[w], kWM[w]);
      r->SetTitle("raw jets 10-15, OHCal lead;E_{lead} / E_{OH 3#times3};fraction with a bad tower in the 3#times3");
      hs.push_back(r);
      l->AddEntry(r, kWN[w], "lp");
      for (int b = 2; b <= 9; b++) printf("[v15dead] %s frac %.2f-%.2f dead %.3f N %.0f\n", kWN[w], r->GetBinLowEdge(b), r->GetBinLowEdge(b) + r->GetBinWidth(b), r->GetBinContent(b), aa->GetBinContent(b));
    }
    drawAll(hs, "e", 0, 0.6);
    l->Draw();
  }
  flush();
}

// page 2: sim truth - are the failing jets lifted low-truth jets? and the MB sample
void secV15Resp()
{
  page(3, 2);
  // classes on z / 3: 0 lead not OHCal; 1-6 OHCal lead frac < 0.95; 7-8 frac >= 0.95
  auto cz = [](int c, int trkSel = -1)
  {
    std::vector<int> z;
    std::vector<int> fb = c == 0 ? std::vector<int>{0} : (c == 1 ? std::vector<int>{1, 2, 3, 4, 5, 6} : std::vector<int>{7, 8});
    for (int f : fb)
      for (int t = 0; t < 3; t++)
        if (trkSel < 0 || t == trkSel) z.push_back(f * 3 + t);
    return z;
  };
  const char *cN[3] = {"lead not OHCal", "OH lead, pass", "OH lead, fail"};
  const int cC[3] = {kGray + 2, kAzure + 2, kRed + 1};
  // (1) matched truth pT of raw 10-12 jets, by class (sim jets+MB)
  for (int w : {1, 2})
  {
    gC->cd(w);
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.65, 0.88, 0.88);
    auto *h = (TH3 *) v15get(0, w, "h15_resp");
    const int y1 = h->GetYaxis()->FindBin(10.01), y2 = h->GetYaxis()->FindBin(11.99);
    for (int c = 0; c < 3; c++)
    {
      auto *p = P(h, cz(c), 'x', y1, y2);
      const double n = p->Integral(0, -1);
      const double lo = p->Integral(1, p->FindBin(9.99)) / n;  // unmatched or truth < 10
      norm(p);
      style(p, cC[c], 20);
      p->SetTitle(Form("%s, raw jets 10-12;matched truth jet p_{T} [GeV] (< 0: none);fraction", kWN[w]));
      hs.push_back(p);
      l->AddEntry(p, Form("%s (truth<10: %.2f)", cN[c], lo), "l");
      printf("[v15resp] %s raw 10-12 %s: truth<10 or none %.3f, none %.3f, <truth> %.2f\n", kWN[w], cN[c], lo, p->GetBinContent(1), p->GetMean());
    }
    drawAll(hs, "hist", 0, maxOf(hs) * 1.4);
    l->Draw();
  }
  // (3) fraction of the raw-pT bin made of failing jets, sim jets vs sim jets+MB vs data (raw jets, all)
  gC->cd(3);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.65, 0.88, 0.88);
    for (int w : {1, 2, 3})
    {
      auto *h = (TH3 *) v15get(0, w, "h15_resp");
      if (!h || (w == 3 && !gV15[0].mb.first)) continue;
      std::vector<int> all;
      for (int z = 0; z < 27; z++) all.push_back(z);
      auto *f = P(h, cz(2), 'y'), *a = P(h, all, 'y');
      f->Rebin(4);
      a->Rebin(4);
      auto *r = hRatio(f, a);
      style(r, kWC[w], kWM[w]);
      r->SetTitle("raw jets (before selection), sim;raw p_{T} [GeV];fraction failing (OH lead, frac #geq 0.95)");
      hs.push_back(r);
      l->AddEntry(r, kWN[w], "lp");
    }
    drawAll(hs, "e", 0, 0.5);
    l->Draw();
  }
  // (4) raw / truth for matched jets with truth 5-10 and 10-15, by class (sim jets+MB)
  gC->cd(4);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.5, 0.6, 0.88, 0.88);
    auto *h = (TH3 *) v15get(0, 2, "h15_resp");
    for (int c = 1; c < 3; c++)
      for (int tb = 0; tb < 2; tb++)
      {
        const int x1 = h->GetXaxis()->FindBin(tb ? 10.01 : 5.01), x2 = h->GetXaxis()->FindBin(tb ? 14.99 : 9.99);
        auto *p = P(h, cz(c), 'y', x1, x2);
        norm(p);
        style(p, cC[c], 20, tb ? 2 : 1);
        p->SetTitle("sim jets+MB, matched jets;raw p_{T} [GeV];fraction");
        hs.push_back(p);
        l->AddEntry(p, Form("%s, truth %s (<raw> %.1f)", cN[c], tb ? "10-15" : "5-10", p->GetMean()), "l");
        printf("[v15lift] %s truth %s <raw> %.2f, raw>=10 %.3f\n", cN[c], tb ? "10-15" : "5-10", p->GetMean(), p->Integral(p->FindBin(10.01), p->GetNbinsX() + 1));
      }
    drawAll(hs, "hist", 1e-4, maxOf(hs) * 5, true);
    l->Draw();
  }
  // (5) + track at the lead among failing / passing OHCal-lead raw jets vs raw pT
  gC->cd(5);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.65, 0.88, 0.88);
    for (int w : {0, 2})
      for (int c = 1; c < 3; c++)
      {
        auto *h = (TH3 *) v15get(0, w, "h15_lowJet");
        const int y1 = c == 1 ? 2 : 8, y2 = c == 1 ? 7 : 9;
        auto *f = P(h, {4, 5}, 'x', y1, y2), *a = P(h, {0, 1, 2, 3, 4, 5}, 'x', y1, y2);
        f->Rebin(4);
        a->Rebin(4);
        auto *r = hRatio(f, a);
        style(r, cC[c], kWM[w], w ? 2 : 1);
        r->SetTitle("raw jets with an OHCal lead;raw p_{T} [GeV];fraction with a + track at the lead");
        hs.push_back(r);
        l->AddEntry(r, Form("%s, %s", kWN[w], cN[c]), "lp");
      }
    drawAll(hs, "e", 0, 0.6);
    l->Draw();
  }
  // (6) MB contribution to the selected raw spectrum (sim jets+MB / sim jets), all and passing
  gC->cd(6);
  {
    std::vector<TH1 *> hs;
    auto *l = leg(0.4, 0.7, 0.88, 0.88);
    if (gV15[0].mb.first)
      for (int sel = 0; sel < 2; sel++)
      {
        auto *a = (TH3 *) v15get(0, 2, "h15_selFrac"), *b = (TH3 *) v15get(0, 1, "h15_selFrac");
        const int yhi = sel ? 7 : 9;
        auto *pa = P(a, {0, 1}, 'x', 1, yhi), *pb = P(b, {0, 1}, 'x', 1, yhi);
        auto *r = hRatio(pa, pb);
        style(r, sel ? kRed + 1 : kBlack, 20);
        r->SetTitle("selected jets;raw p_{T} [GeV];(sim jets + MB) / sim jets");
        r->GetXaxis()->SetRangeUser(10, 30);
        hs.push_back(r);
        l->AddEntry(r, sel ? "passing jets" : "all jets", "lp");
        for (int b : {1, 2, 3, 5}) printf("[v15mb] %s raw %.1f (jets+MB)/jets %.3f +- %.3f\n", sel ? "pass" : "all", r->GetBinCenter(b), r->GetBinContent(b), r->GetBinError(b));
      }
    drawAll(hs, "e", 0.5, 2.5);
    hline(1, 10, 30);
    l->Draw();
  }
  flush();
}

// dir: merged pass (or fail) directory; otherDir (pass run only): the sibling fail directory -> v15 summary pages
void plotV15(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v15/pass/merged", const char *pdf = "v15_pass_plots.pdf", const char *pngDir = "", const char *otherDir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v15/fail/merged", const char *setName = "jets PASSING the OHCal single-tower cut")
{
  gPng = pngDir;
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadRightMargin(0.12);
  gStyle->SetPadLeftMargin(0.13);
  gStyle->SetTitleFontSize(0.05);
  TH1::AddDirectory(false);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  for (int pt : {10, 12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir, pt));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }
  // v15: the MB (Detroit) sample, events with a truth jet >= 10 GeV removed, when merged
  if (!gSystem->AccessPathName(Form("%s/simPoly_mb_nopileup.root", dir)))
  {
    auto *f = TFile::Open(Form("%s/simPoly_mb_nopileup.root", dir));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
    printf("[v15] MB sample included in sim\n");
  }
  gNevD = getD("h_evtCutflow")->GetBinContent(5);
  gNevS = getS("h_evtCutflow")->GetBinContent(5);
  printf("[evt] data selected %.0f, sim selected (weighted) %.4g\n", gNevD, gNevS);

  gPdf = pdf;
  gC = new TCanvas("c", "", 1500, 800);
  gC->Print(Form("%s[", pdf));
  pageText({Form("trackCaloQA v15, %s (cut: lead tower in the OHCal with E_{lead}/E_{OH 3#times3} #geq 0.95): data vs sim (PYTHIA jet10-50 + MB, no pile-up)", setName),
            "Jets selected on RAW p_{T} #geq 10 GeV in data and sim; every jet-p_{T} axis is raw p_{T}. Calibrated p_{T} on the calibration page",
            "  (sim: data JES payload applied in a second node, cross-check only).",
            "Jet classes: inclusive, with a crossing-0 Si seed (p_{T}>0.5) within R 0.4 of the calo axis, without one. Roles: all, tag, probe, untagged.",
            "Tracks: all cuts (xing 0, track-list vertex association, |DCA_{xy}|<0.5, |DCA_{z}|<0.2, INTT#geq1, MVTX#geq2, TPC>24, quality<10).",
            "Exception: the cut-tracing page shows every level. Marker convention: full = data, open/dashed = sim.",
            "Corrected axis (data only): jet #phi + E-fraction-weighted offsets 0.020 (EM) / 0.020 (IH) / 0.041 (OH) rad; sim offsets 0.",
            "Pages: jet QA | calibration | Si definitions | track spectra | #Delta#phi, corrected #Delta#phi, #Delta#eta | radial profiles |",
            "  tag & probe | charge ratio | cut tracing | seed type | bending, corrected bending | axis offset | isolated tracks |",
            "  isolated-track centroids | single-particle jets | v14 OHCal-lead jets (map, time, shape, tracks, run) | charged jets | raw jet p_{T} | dE/dx | vertex choice"});
  secJets();
  secCal();
  secSiDef();
  secTrkPt();
  secDPhi("h12_dPhi", "#Delta#phi (track - jet)");
  secDPhi("h13_dPhiC", "#Delta#phi (track - corrected jet; sim uncorrected)");
  secDPhi("h12_dEta", "#Delta#eta (track - jet)");
  secDR();
  secDR("h12_dR", "calo", "h13_dRC", "corrected calo (data)");
  secTagProbe();
  secCharge();
  secBend();
  secBendC();
  secAxis();
  secIso();
  secIsoCen();
  secSingle();
  secLeadMap();
  secLeadShape();
  secLeadTrk(false);
  secLeadTrk(true);
  secLeadRun();
  if (otherDir && otherDir[0])
  {
    gV15[0] = openV15(gSystem->DirName(gD->GetName()));
    gV15[1] = openV15(otherDir);
    secV15Cut();
    secV15Resp();
  }
  secChJet();
  secRaw();
  secDedx();
  secVtx();
  gC->Print(Form("%s]", pdf));
}
