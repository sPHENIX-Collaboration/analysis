// plotNoSiQA.C: QA of calo jets without a crossing-0 Si seed (h_ns_* from trackCaloQA, v10_noSiQA; v11_halo adds the beam-halo pages).
// Shapes of data no-Si / data Si / sim Si (/ sim no-Si) jets for every h_ns_ quantity, the lead-tower maps,
// MBD charge vs Si seeds, per-run no-Si fraction, and a one-variable cut scan: for each quantity, the cut that removes
// the most data no-Si jets while keeping >= 95% of data and sim jets that have a Si seed.
// root -l -b -q 'plotNoSiQA.C+("<merged dir>", "noSiQA_v10.pdf")'
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TGraphErrors.h>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <cstdio>

namespace
{
  TFile *gD = nullptr;
  std::vector<std::pair<TFile *, double>> gS;  // sim file, 1 / N

  TH1 *getD(const char *n) { return (TH1 *) gD->Get(n); }
  TH1 *getS(const char *n)
  {
    TH1 *sum = nullptr;
    for (auto &[f, w] : gS)
    {
      auto *h = (TH1 *) f->Get(n);
      if (!h) return nullptr;
      if (!sum)
      {
        sum = (TH1 *) h->Clone(Form("%s_sim", n));
        sum->SetDirectory(nullptr);
        sum->Reset();
      }
      sum->Add(h, w);
    }
    return sum;
  }

  int uid = 0;
  // Project3D with a plain axis option, returned as a uniquely named detached copy
  TH1 *P3(TH3 *h, const char *opt)
  {
    auto *p = (TH1 *) h->Project3D(opt)->Clone(Form("p3_%s_%d", opt, uid++));
    p->SetDirectory(nullptr);
    return p;
  }
  // 1D distribution of class cls (or class range c1..c2) along axis ax ('x' or 'y') of a TH2 (y = class) or TH3 (z = class)
  TH1D *proj(TH1 *h, char ax, int c1, int c2)
  {
    TH1D *p = nullptr;
    if (auto *h3 = dynamic_cast<TH3 *>(h))
    {
      h3->GetZaxis()->SetRange(c1 + 1, c2 + 1);
      p = (TH1D *) P3(h3, ax == 'x' ? "x" : "y");
      h3->GetZaxis()->SetRange(0, 0);
    }
    else
    {
      auto *h2 = (TH2 *) h;
      p = h2->ProjectionX(Form("px_%d", uid++), c1 + 1, c2 + 1, "e");
    }
    p->SetDirectory(nullptr);
    return p;
  }

  void style(TH1 *h, int col, int ls = 1, int ms = 20)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetLineStyle(ls);
    h->SetLineWidth(2);
    h->SetMarkerStyle(ms);
    h->SetMarkerSize(0.6);
  }

  void norm(TH1 *h)
  {
    const double s = h->Integral(0, h->GetNbinsX() + 1);
    if (s > 0) h->Scale(1.0 / s);
  }

  struct ScanRes
  {
    std::string var;
    std::string cut;
    double rejNoSi{0}, effSiD{0}, effSiS{0}, fracAfter{0}, fracBefore{0};
  };
  std::vector<ScanRes> gScan;

  // best single cut x > c or x < c (bin edges): max fraction of data no-Si removed with data and sim Si efficiency >= effMin
  void scan(const std::string &var, TH1 *dN, TH1 *dS, TH1 *sS, double effMin = 0.95)
  {
    const int nb = dN->GetNbinsX();
    const double tN = dN->Integral(0, nb + 1), tS = dS->Integral(0, nb + 1), tSim = sS->Integral(0, nb + 1);
    if (tN <= 0 || tS <= 0 || tSim <= 0) return;
    ScanRes best;
    best.var = var;
    best.fracBefore = tN / (tN + tS);
    best.fracAfter = best.fracBefore;
    best.effSiD = best.effSiS = 1;
    best.cut = "none";
    for (int b = 1; b <= nb + 1; b++)
    {
      // keep x >= lowEdge(b)  (cut away bins < b) and keep x < lowEdge(b)
      for (int dir = 0; dir < 2; dir++)
      {
        const double kN = dir == 0 ? dN->Integral(b, nb + 1) : dN->Integral(0, b - 1);
        const double kS = dir == 0 ? dS->Integral(b, nb + 1) : dS->Integral(0, b - 1);
        const double kSim = dir == 0 ? sS->Integral(b, nb + 1) : sS->Integral(0, b - 1);
        const double eD = kS / tS, eS = kSim / tSim, rej = 1 - kN / tN;
        if (eD < effMin || eS < effMin) continue;
        if (rej > best.rejNoSi)
        {
          best.rejNoSi = rej;
          best.effSiD = eD;
          best.effSiS = eS;
          best.fracAfter = kN / (kN + kS);
          best.cut = Form("%s %s %.3g", var.c_str(), dir == 0 ? ">=" : "<", dN->GetXaxis()->GetBinLowEdge(b));
        }
      }
    }
    gScan.push_back(best);
  }

  void label(const char *t, double x = 0.15, double y = 0.92, double sz = 0.045)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(sz);
    l.DrawLatex(x, y, t);
  }
}  // namespace

// one page: the quantity for 15-20 GeV (left) and >= 20 GeV (right), data no-Si / data Si / sim Si / sim no-Si
void drawVar(TCanvas &c, const char *pdf, const char *hname, char ax, const char *xt, bool logy = false, int rebin = 1, double xlo = 0, double xhi = 0)
{
  TH1 *hd = getD(hname), *hs = getS(hname);
  if (!hd || !hs)
  {
    printf("missing %s\n", hname);
    return;
  }
  c.Clear();
  c.Divide(2, 1);
  for (int k = 0; k < 2; k++)
  {
    c.cd(k + 1);
    gPad->SetLogy(logy);
    TH1D *dN = proj(hd, ax, 2 * k, 2 * k), *dS = proj(hd, ax, 2 * k + 1, 2 * k + 1);
    TH1D *sN = proj(hs, ax, 2 * k, 2 * k), *sS = proj(hs, ax, 2 * k + 1, 2 * k + 1);
    if (k == 0) scan(std::string(hname) + (ax == 'y' ? "[y]" : ""), dN, dS, sS);
    for (auto *h : {dN, dS, sN, sS})
    {
      if (rebin > 1) h->Rebin(rebin);
      norm(h);
    }
    style(dN, kRed + 1);
    style(dS, kBlack);
    style(sS, kBlue + 1, 1);
    style(sN, kMagenta + 1, 2);
    dN->SetTitle(Form(";%s;normalized", xt));
    double mx = 0;
    for (auto *h : {dN, dS, sS}) mx = std::max(mx, h->GetMaximum());
    dN->SetMaximum(logy ? mx * 5 : mx * 1.35);
    if (logy) dN->SetMinimum(1e-5);
    else dN->SetMinimum(0);
    if (xhi > xlo) dN->GetXaxis()->SetRangeUser(xlo, xhi);
    dN->Draw("e");
    dS->Draw("e same");
    sS->Draw("hist same");
    sN->Draw("hist same");
    TLegend l(0.5, 0.7, 0.89, 0.89);
    l.SetBorderSize(0);
    l.SetFillStyle(0);
    l.AddEntry(dN, Form("data, no Si seed (%.0f)", proj(hd, ax, 2 * k, 2 * k)->Integral(0, -1)), "pe");
    l.AddEntry(dS, "data, with Si seed", "pe");
    l.AddEntry(sS, "sim, with Si seed", "l");
    l.AddEntry(sN, "sim, no Si seed", "l");
    l.DrawClone();
    label(k ? "jets p_{T} #geq 20 GeV" : "jets 15-20 GeV");
  }
  c.Print(pdf);
}

// distribution of x - y of a TH3 (x = jet strip, y = control strip) for class cls
TH1D *diffXY(TH3 *h, int cls, int nb, double lo, double hi)
{
  auto *d = new TH1D(Form("dxy_%d", uid++), "", nb, lo, hi);
  d->SetDirectory(nullptr);
  d->Sumw2();
  for (int i = 0; i <= h->GetNbinsX() + 1; i++)
    for (int j = 0; j <= h->GetNbinsY() + 1; j++)
    {
      const double w = h->GetBinContent(i, j, cls + 1);
      if (w == 0) continue;
      d->Fill(h->GetXaxis()->GetBinCenter(i) - h->GetYaxis()->GetBinCenter(j), w);
    }
  return d;
}

// slope distribution of one class for one jet-eta sign (h_ns_tGrad: x slope, y sign, z class)
TH1D *tgSign(TH3 *h, int sign, int cls)
{
  auto *p = h->ProjectionX(Form("tg_%d", uid++), sign + 1, sign + 1, cls + 1, cls + 1, "e");
  p->SetDirectory(nullptr);
  return p;
}

void drawHalo(TCanvas &c, const char *pdf)
{
  auto *dN3 = (TH3 *) getD("h_ns_stripN"), *sN3 = (TH3 *) getS("h_ns_stripN");
  auto *dE3 = (TH3 *) getD("h_ns_stripE"), *sE3 = (TH3 *) getS("h_ns_stripE");
  auto *dI3 = (TH3 *) getD("h_ns_stripIH"), *sI3 = (TH3 *) getS("h_ns_stripIH");
  auto *dT3 = (TH3 *) getD("h_ns_tGrad"), *sT3 = (TH3 *) getS("h_ns_tGrad");
  auto *dSh = (TH3 *) getD("h_ns_shape"), *sSh = (TH3 *) getS("h_ns_shape");
  auto *dCf = (TH2 *) getD("h_ns_colFrac"), *sCf = (TH2 *) getS("h_ns_colFrac");

  // page: jet strip - control strip, 15-20 GeV (left) and >= 20 GeV (right), for the three strip quantities
  struct Q { TH3 *d, *s; const char *t; int nb; double lo, hi; };
  for (const Q &q : {Q{dN3, sN3, "OHCal towers: lead i#phi strip - control strip", 41, -20.5, 20.5},
                     Q{dE3, sE3, "OHCal E: lead i#phi strip - control strip [GeV]", 80, -8, 8},
                     Q{dI3, sI3, "IHCal towers: lead i#phi strip - control strip", 41, -20.5, 20.5}})
  {
    c.Clear();
    c.Divide(2, 1);
    for (int k = 0; k < 2; k++)
    {
      c.cd(k + 1);
      gPad->SetLogy();
      TH1D *a = diffXY(q.d, 2 * k, q.nb, q.lo, q.hi), *b = diffXY(q.d, 2 * k + 1, q.nb, q.lo, q.hi), *s = diffXY(q.s, 2 * k + 1, q.nb, q.lo, q.hi);
      for (auto *h : {a, b, s}) norm(h);
      style(a, kRed + 1);
      style(b, kBlack);
      style(s, kBlue + 1);
      a->SetTitle(Form(";%s;normalized", q.t));
      a->SetMinimum(1e-5);
      a->SetMaximum(5 * std::max({a->GetMaximum(), b->GetMaximum(), s->GetMaximum()}));
      a->Draw("e");
      b->Draw("e same");
      s->Draw("hist same");
      TLegend l(0.55, 0.72, 0.89, 0.89);
      l.SetBorderSize(0);
      l.SetFillStyle(0);
      l.AddEntry(a, Form("data, no Si (mean %.2f)", a->GetMean()), "pe");
      l.AddEntry(b, Form("data, Si (mean %.2f)", b->GetMean()), "pe");
      l.AddEntry(s, Form("sim, Si (mean %.2f)", s->GetMean()), "l");
      l.DrawClone();
      label(k ? "jets p_{T} #geq 20 GeV" : "jets 15-20 GeV");
    }
    c.Print(pdf);
  }

  // page: 2D jet strip vs control strip (OHCal towers), data no-Si and data Si, 15-20 GeV
  c.Clear();
  c.Divide(2, 1);
  for (int k = 0; k < 2; k++)
  {
    c.cd(k + 1);
    gPad->SetLogz();
    dN3->GetZaxis()->SetRange(k + 1, k + 1);
    auto *p = (TH2 *) P3(dN3, "yx");
    dN3->GetZaxis()->SetRange(0, 0);
    p->GetXaxis()->SetRangeUser(-0.5, 15.5);
    p->GetYaxis()->SetRangeUser(-0.5, 15.5);
    p->SetTitle(";OHCal towers in lead i#phi strip, outside the jet;same, control strip");
    p->Draw("colz");
    label(k ? "data, with Si seed, 15-20 GeV" : "data, no Si seed, 15-20 GeV");
  }
  c.Print(pdf);

  // page: OHCal time slope by jet eta sign, 15-20 GeV: data no-Si, data Si, sim Si
  c.Clear();
  c.Divide(2, 1);
  for (int sgn = 0; sgn < 2; sgn++)
  {
    c.cd(sgn + 1);
    TH1D *a = tgSign(dT3, sgn, 0), *b = tgSign(dT3, sgn, 1), *s = tgSign(sT3, sgn, 1);
    for (auto *h : {a, b, s})
    {
      h->Rebin(2);
      norm(h);
    }
    style(a, kRed + 1);
    style(b, kBlack);
    style(s, kBlue + 1);
    a->SetTitle(";OHCal tower time slope vs i#eta [samples / tower];normalized");
    a->SetMaximum(1.35 * std::max({a->GetMaximum(), b->GetMaximum(), s->GetMaximum()}));
    a->SetMinimum(0);
    a->Draw("e");
    b->Draw("e same");
    s->Draw("hist same");
    TLegend l(0.55, 0.72, 0.89, 0.89);
    l.SetBorderSize(0);
    l.SetFillStyle(0);
    l.AddEntry(a, Form("data, no Si (mean %.4f)", a->GetMean()), "pe");
    l.AddEntry(b, Form("data, Si (mean %.4f)", b->GetMean()), "pe");
    l.AddEntry(s, Form("sim, Si (mean %.4f)", s->GetMean()), "l");
    l.DrawClone();
    label(sgn ? "jet #eta #geq 0, 15-20 GeV" : "jet #eta < 0, 15-20 GeV");
  }
  c.Print(pdf);

  // summary table
  printf("\nHALO SUMMARY (class: 0 noSi 15-20, 1 Si 15-20, 2 noSi >=20, 3 Si >=20)\n");
  printf("%-5s %3s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n", "", "cls", "stripN", "ctrlN", "excessN", "fEx>=3", "excE", "excIH", "tG eta<0", "tG eta>0", "rmsEta", "rmsPhi", "colFrac");
  for (int ds = 0; ds < 2; ds++)
    for (int cls = 0; cls < 4; cls++)
    {
      TH3 *n3 = ds ? sN3 : dN3, *e3 = ds ? sE3 : dE3, *i3 = ds ? sI3 : dI3, *t3 = ds ? sT3 : dT3, *sh = ds ? sSh : dSh;
      TH2 *cf = ds ? sCf : dCf;
      n3->GetZaxis()->SetRange(cls + 1, cls + 1);
      auto *px = P3(n3, "x"), *py = P3(n3, "y");
      n3->GetZaxis()->SetRange(0, 0);
      TH1D *dn = diffXY(n3, cls, 41, -20.5, 20.5), *de = diffXY(e3, cls, 80, -8, 8), *di = diffXY(i3, cls, 41, -20.5, 20.5);
      const double fEx = dn->Integral(dn->FindBin(3), dn->GetNbinsX() + 1) / dn->Integral(0, dn->GetNbinsX() + 1);
      sh->GetZaxis()->SetRange(cls + 1, cls + 1);
      auto *rx = P3(sh, "x"), *ry = P3(sh, "y");
      sh->GetZaxis()->SetRange(0, 0);
      auto *cp = cf->ProjectionX(Form("cf_%d", uid++), cls + 1, cls + 1);
      printf("%-5s %3d %8.2f %8.2f %8.2f %8.3f %8.3f %8.2f %8.4f %8.4f %8.2f %8.2f %8.3f\n", ds ? "sim" : "data", cls, px->GetMean(), py->GetMean(), dn->GetMean(), fEx,
             de->GetMean(), di->GetMean(), tgSign(t3, 0, cls)->GetMean(), tgSign(t3, 1, cls)->GetMean(), rx->GetMean(), ry->GetMean(), cp->GetMean());
    }
}

void plotNoSiQA(const char *dir = "/sphenix/tg/tg01/jets/bkimelman/track_EEC/trackCaloQA_v10_noSiQA/merged", const char *pdf = "noSiQA_v10.pdf")
{
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);
  gStyle->SetPadRightMargin(0.12);
  gStyle->SetPadLeftMargin(0.12);
  gD = TFile::Open(Form("%s/data_Jet10MBD_ana581.root", dir));
  for (int pt : {12, 20, 30, 40, 50})
  {
    auto *f = TFile::Open(Form("%s/simPoly_jet%d_nopileup.root", dir, pt));
    gS.push_back({f, 1.0 / ((TH1 *) f->Get("h_sampleNorm"))->GetBinContent(1)});
  }

  TCanvas c("c", "", 1400, 650);
  c.Print(Form("%s[", pdf));

  // ---- tower structure
  drawVar(c, pdf, "h_ns_leadFrac", 'x', "lead tower E / raw jet E");
  drawVar(c, pdf, "h_ns_leadFrac", 'y', "lead tower calo (0 EMCal, 1 IHCal, 2 OHCal)");
  drawVar(c, pdf, "h_ns_lead2", 'y', "2nd tower E / lead tower E");
  drawVar(c, pdf, "h_ns_nTwr", 'x', "constituent towers E > 0.1 GeV", false, 2, 0, 80);
  drawVar(c, pdf, "h_ns_width", 'x', "E-weighted #LT#DeltaR#GT of towers");
  drawVar(c, pdf, "h_ns_frac", 'x', "OHCal energy fraction");
  drawVar(c, pdf, "h_ns_frac", 'y', "EMCal energy fraction");
  drawVar(c, pdf, "h_ns_leadTime", 'x', "lead tower time [samples]", true, 2, -3, 3);
  drawVar(c, pdf, "h_ns_leadChi2", 'x', "log_{10} lead tower #chi^{2}", true);
  // ---- MBD
  drawVar(c, pdf, "h_ns_mbdQNS", 'x', "MBD charge S", true, 2);
  drawVar(c, pdf, "h_ns_mbdQNS", 'y', "MBD charge N", true, 2);
  drawVar(c, pdf, "h_ns_mbdNpmt", 'x', "MBD PMTs hit S");
  drawVar(c, pdf, "h_ns_mbdNpmt", 'y', "MBD PMTs hit N");
  // ---- silicon / tracks / vertex
  drawVar(c, pdf, "h_ns_nSiAnyX", 'x', "Si seeds p_{T} > 0.5 in cone, any crossing", true);
  drawVar(c, pdf, "h_ns_nTrkEvt", 'x', "tracks p_{T} > 0.5 (all cuts) outside the cone", true);
  drawVar(c, pdf, "h_ns_vtxNtrk", 'x', "tracks in the lead vertex", true);
  drawVar(c, pdf, "h_ns_nVtx0", 'x', "crossing-0 track vertices");
  drawVar(c, pdf, "h_ns_vtxMbdDz", 'x', "z_{vtx} - z_{MBD} [cm]", true, 2);
  drawVar(c, pdf, "h_ns_vtxZ", 'x', "lead vertex z [cm]");
  drawVar(c, pdf, "h_ns_siXing", 'x', "crossing of Si seeds in cone (last bin unset)", true, 5);
  // ---- topology
  drawVar(c, pdf, "h_ns_lead", 'x', "0 = leading selected jet, 1 = not");
  drawVar(c, pdf, "h_ns_lead", 'y', "selected jets in the event");
  drawVar(c, pdf, "h_ns_dijet", 'x', "|#Delta#phi| to highest other jet (< 0 = none)");
  drawVar(c, pdf, "h_ns_dijet", 'y', "p_{T}^{other} / p_{T}");

  // ---- beam-halo tests (v11): shape, single-phi column, OHCal time gradient along eta, phi-strip activity vs control
  if (getD("h_ns_shape"))
  {
    drawVar(c, pdf, "h_ns_shape", 'x', "E-weighted RMS of tower i#eta");
    drawVar(c, pdf, "h_ns_shape", 'y', "E-weighted RMS of tower i#phi");
    drawVar(c, pdf, "h_ns_colFrac", 'x', "largest single-i#phi column E / jet E");
    drawVar(c, pdf, "h_ns_tGrad", 'x', "OHCal tower time slope vs i#eta [samples / tower]", true, 2);
    drawVar(c, pdf, "h_ns_stripN", 'x', "OHCal towers > 0.2 GeV in the lead i#phi strip, outside the jet", true);
    drawVar(c, pdf, "h_ns_stripN", 'y', "same, control strip 16 i#phi away", true);
    drawVar(c, pdf, "h_ns_stripE", 'x', "OHCal E in the lead i#phi strip, outside the jet [GeV]", true);
    drawVar(c, pdf, "h_ns_stripIH", 'x', "IHCal towers > 0.1 GeV in the lead i#phi strip, outside the jet", true);
    drawHalo(c, pdf);
  }

  // ---- status flags of the lead tower (fraction of jets with each flag)
  {
    auto *hd = (TH2 *) getD("h_ns_leadStatus"), *hs = (TH2 *) getS("h_ns_leadStatus");
    c.Clear();
    c.Divide(2, 1);
    for (int k = 0; k < 2; k++)
    {
      c.cd(k + 1);
      gPad->SetLogy();
      TH1D *h[4] = {proj(hd, 'x', 2 * k, 2 * k), proj(hd, 'x', 2 * k + 1, 2 * k + 1), proj(hs, 'x', 2 * k + 1, 2 * k + 1), proj(hs, 'x', 2 * k, 2 * k)};
      int col[4] = {kRed + 1, kBlack, kBlue + 1, kMagenta + 1};
      for (int i = 0; i < 4; i++)
      {
        const double all = h[i]->GetBinContent(1);
        if (all > 0) h[i]->Scale(1.0 / all);
        style(h[i], col[i], i == 3 ? 2 : 1);
      }
      h[0]->SetTitle(";lead tower status;fraction of jets");
      h[0]->SetMinimum(1e-5);
      h[0]->SetMaximum(5);
      h[0]->Draw("e");
      for (int i = 1; i < 4; i++) h[i]->Draw(i >= 2 ? "hist same" : "e same");
      label(k ? "jets p_{T} #geq 20 GeV: red data no-Si, black data Si, blue sim Si" : "jets 15-20 GeV: red data no-Si, black data Si, blue sim Si", 0.12, 0.92, 0.035);
    }
    c.Print(pdf);
  }

  // ---- lead-tower maps: no-Si jets, and no-Si / Si per tower, per calo (15-20 GeV)
  std::vector<std::string> hotLines;
  {
    auto *hm = (TH3 *) getD("h_ns_leadMap");
    const char *cn[3] = {"EMCal", "IHCal", "OHCal"};
    c.Clear();
    c.Divide(3, 2);
    for (int cal = 0; cal < 3; cal++)
    {
      hm->GetZaxis()->SetRange(0 * 3 + cal + 1, 0 * 3 + cal + 1);
      auto *mN = (TH2D *) P3(hm, "yx");
      hm->GetZaxis()->SetRange(1 * 3 + cal + 1, 1 * 3 + cal + 1);
      auto *mS = (TH2D *) P3(hm, "yx");
      hm->GetZaxis()->SetRange(0, 0);
      mN->SetTitle(Form("no-Si jets 15-20 GeV, lead tower in %s;i#eta;i#phi", cn[cal]));
      c.cd(cal + 1);
      mN->Draw("colz");
      auto *r = (TH2D *) mN->Clone(Form("r%d", cal));
      auto *tot = (TH2D *) mN->Clone(Form("t%d", cal));
      tot->Add(mS);
      r->Divide(mN, tot, 1, 1, "B");
      r->SetTitle(Form("no-Si fraction by lead tower (%s, #geq 10 jets);i#eta;i#phi", cn[cal]));
      for (int i = 1; i <= r->GetNbinsX(); i++)
        for (int j = 1; j <= r->GetNbinsY(); j++)
          if (tot->GetBinContent(i, j) < 10) r->SetBinContent(i, j, 0);
      r->SetMinimum(0);
      r->SetMaximum(1);
      c.cd(cal + 4);
      r->Draw("colz");
      // towers with the most no-Si lead-tower jets, and the share of all no-Si jets they hold
      struct T { int ie, ip; double n, s; };
      std::vector<T> tv;
      for (int i = 1; i <= mN->GetNbinsX(); i++)
        for (int j = 1; j <= mN->GetNbinsY(); j++) tv.push_back({i - 1, j - 1, mN->GetBinContent(i, j), mS->GetBinContent(i, j)});
      std::sort(tv.begin(), tv.end(), [](const T &a, const T &b) { return a.n > b.n; });
      const double totN = mN->Integral(), totS = mS->Integral();
      const double meanN = totN / tv.size();
      hotLines.push_back(Form("%s lead tower: no-Si jets %.0f, Si jets %.0f (mean %.2f no-Si per tower). Top towers:", cn[cal], totN, totS, meanN));
      double cum = 0;
      for (size_t i = 0; i < std::min<size_t>(8, tv.size()); i++)
      {
        cum += tv[i].n;
        hotLines.push_back(Form("   ieta %2d iphi %2d  no-Si %4.0f  Si %4.0f  no-Si frac %.2f  (cum %.1f%% of %s no-Si)", tv[i].ie, tv[i].ip, tv[i].n, tv[i].s,
                                tv[i].n / std::max(1.0, tv[i].n + tv[i].s), 100 * cum / std::max(1.0, totN), cn[cal]));
      }
    }
    c.Print(pdf);
  }

  // ---- MBD charge sum vs crossing-0 Si seeds in the cone, data and sim; no-Si fraction vs MBD charge
  {
    auto *hd = (TH3 *) getD("h_ns_mbdQ_nSi"), *hs = (TH3 *) getS("h_ns_mbdQ_nSi");
    c.Clear();
    c.Divide(3, 1);
    hd->GetZaxis()->SetRange(1, 1);
    auto *d2 = (TH2D *) P3(hd, "yx");
    hs->GetZaxis()->SetRange(1, 1);
    auto *s2 = (TH2D *) P3(hs, "yx");
    for (auto *h : {d2, s2})
    {
      h->GetXaxis()->SetRangeUser(0, 150);
      h->GetYaxis()->SetRangeUser(-0.5, 20.5);
    }
    d2->SetTitle("data, jets 15-20 GeV;MBD charge sum N+S;crossing-0 Si seeds p_{T} > 0.5 in cone");
    s2->SetTitle("sim, jets 15-20 GeV;MBD charge sum N+S;crossing-0 Si seeds p_{T} > 0.5 in cone");
    c.cd(1);
    gPad->SetLogz();
    d2->Draw("colz");
    c.cd(2);
    gPad->SetLogz();
    s2->Draw("colz");
    c.cd(3);
    TH1D *f[2][2];
    for (int ds = 0; ds < 2; ds++)
      for (int k = 0; k < 2; k++)
      {
        auto *h = ds ? hs : hd;
        h->GetZaxis()->SetRange(k + 1, k + 1);
        auto *m = (TH2D *) P3(h, "yx");
        auto *a = m->ProjectionX(Form("q0_%d%d", ds, k), 1, 1);
        auto *b = m->ProjectionX(Form("qa_%d%d", ds, k));
        a->Rebin(5);
        b->Rebin(5);
        f[ds][k] = (TH1D *) a->Clone(Form("fq_%d%d", ds, k));
        f[ds][k]->Divide(a, b, 1, 1, "B");
        style(f[ds][k], ds ? (k ? kCyan + 2 : kBlue + 1) : (k ? kOrange + 1 : kRed + 1), ds ? 2 : 1);
      }
    f[0][0]->SetTitle(";MBD charge sum N+S;fraction of jets with no Si seed");
    f[0][0]->GetXaxis()->SetRangeUser(0, 150);
    f[0][0]->SetMinimum(0);
    f[0][0]->SetMaximum(0.6);
    f[0][0]->Draw("e");
    f[0][1]->Draw("e same");
    f[1][0]->Draw("hist same");
    f[1][1]->Draw("hist same");
    TLegend l(0.45, 0.7, 0.89, 0.89);
    l.SetBorderSize(0);
    l.AddEntry(f[0][0], "data 15-20 GeV", "pe");
    l.AddEntry(f[0][1], "data #geq 20 GeV", "pe");
    l.AddEntry(f[1][0], "sim 15-20 GeV", "l");
    l.AddEntry(f[1][1], "sim #geq 20 GeV", "l");
    l.DrawClone();
    c.Print(pdf);
    // MBD sum cut scan (15-20 GeV): class from nSi == 0 vs > 0
    hd->GetZaxis()->SetRange(1, 1);
    auto *m = (TH2D *) P3(hd, "yx");
    auto *dN = m->ProjectionX("dNq", 1, 1);
    auto *dS = m->ProjectionX("dSq", 2, m->GetNbinsY() + 1);
    hs->GetZaxis()->SetRange(1, 1);
    auto *ms = (TH2D *) P3(hs, "yx");
    auto *sS = ms->ProjectionX("sSq", 2, ms->GetNbinsY() + 1);
    scan("MBD charge sum", dN, dS, sS);
  }

  // ---- crossing-0 Si seeds outside the cone vs inside
  {
    auto *hd = (TH3 *) getD("h_ns_nSiEvt"), *hs = (TH3 *) getS("h_ns_nSiEvt");
    c.Clear();
    c.Divide(3, 1);
    hd->GetZaxis()->SetRange(1, 1);
    auto *d2 = (TH2D *) P3(hd, "yx");
    hs->GetZaxis()->SetRange(1, 1);
    auto *s2 = (TH2D *) P3(hs, "yx");
    for (auto *h : {d2, s2})
    {
      h->GetXaxis()->SetRangeUser(-0.5, 60.5);
      h->GetYaxis()->SetRangeUser(-0.5, 20.5);
    }
    d2->SetTitle("data, jets 15-20 GeV;crossing-0 Si seeds p_{T} > 0.5 outside the cone;in the cone");
    s2->SetTitle("sim, jets 15-20 GeV;crossing-0 Si seeds p_{T} > 0.5 outside the cone;in the cone");
    c.cd(1);
    gPad->SetLogz();
    d2->Draw("colz");
    c.cd(2);
    gPad->SetLogz();
    s2->Draw("colz");
    c.cd(3);
    auto *a = d2->ProjectionX("e0", 1, 1), *b = d2->ProjectionX("ea");
    auto *as = s2->ProjectionX("e0s", 1, 1), *bs = s2->ProjectionX("eas");
    for (auto *h : {a, b, as, bs}) h->Rebin(2);
    auto *f = (TH1D *) a->Clone("fe");
    f->Divide(a, b, 1, 1, "B");
    auto *fs = (TH1D *) as->Clone("fes");
    fs->Divide(as, bs, 1, 1, "B");
    style(f, kRed + 1);
    style(fs, kBlue + 1, 2);
    f->SetTitle(";crossing-0 Si seeds p_{T} > 0.5 outside the cone;fraction of 15-20 GeV jets with no Si seed");
    f->GetXaxis()->SetRangeUser(-0.5, 60.5);
    f->SetMinimum(0);
    f->SetMaximum(1);
    f->Draw("e");
    fs->Draw("hist same");
    label("red data, blue sim");
    c.Print(pdf);
    auto *dN = d2->ProjectionX("dNe", 1, 1), *dS = d2->ProjectionX("dSe", 2, d2->GetNbinsY() + 1), *sS = s2->ProjectionX("sSe", 2, s2->GetNbinsY() + 1);
    scan("Si seeds outside cone", dN, dS, sS);
  }

  // ---- no-Si fraction per run
  {
    auto *hr = (TH2 *) getD("h_ns_run");
    std::vector<double> x, y, ey, xr;
    int idx = 0;
    printf("\nper-run no-Si fraction, 15-20 GeV:\n");
    for (int b = 1; b <= hr->GetNbinsX(); b++)
    {
      const double n0 = hr->GetBinContent(b, 1), n1 = hr->GetBinContent(b, 2);
      if (n0 + n1 < 20) continue;
      const double f = n0 / (n0 + n1);
      x.push_back(idx++);
      y.push_back(f);
      ey.push_back(std::sqrt(f * (1 - f) / (n0 + n1)));
      xr.push_back(hr->GetXaxis()->GetBinCenter(b));
      printf("  run %.0f  jets %5.0f  no-Si %.3f\n", hr->GetXaxis()->GetBinCenter(b), n0 + n1, f);
    }
    c.Clear();
    c.cd();
    auto *fr = new TH1D("frRun", ";run;fraction of 15-20 GeV jets with no Si seed", x.size(), -0.5, x.size() - 0.5);
    for (size_t i = 0; i < x.size(); i++)
    {
      fr->SetBinContent(i + 1, y[i]);
      fr->SetBinError(i + 1, ey[i]);
      fr->GetXaxis()->SetBinLabel(i + 1, Form("%.0f", xr[i]));
    }
    style(fr, kRed + 1);
    fr->SetMinimum(0);
    fr->SetMaximum(0.5);
    fr->Draw("e");
    c.Print(pdf);
  }

  c.Print(Form("%s]", pdf));

  // ---- summary
  printf("\n%s\n", "lead-tower hot spots (15-20 GeV):");
  for (auto &l : hotLines) printf("%s\n", l.c_str());
  printf("\nsingle-variable cut scan, 15-20 GeV (keep >= 95%% of data and sim Si-seed jets):\n");
  std::sort(gScan.begin(), gScan.end(), [](const ScanRes &a, const ScanRes &b) { return a.rejNoSi > b.rejNoSi; });
  printf("%-38s %-40s %8s %8s %8s %12s\n", "variable", "best cut", "noSi rej", "SiEff D", "SiEff S", "noSi frac");
  for (auto &r : gScan)
    printf("%-38s %-40s %8.3f %8.3f %8.3f %5.3f->%5.3f\n", r.var.c_str(), r.cut.c_str(), r.rejNoSi, r.effSiD, r.effSiS, r.fracBefore, r.fracAfter);
}
