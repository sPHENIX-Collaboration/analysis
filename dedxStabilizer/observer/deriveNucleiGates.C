// deriveNucleiGates.C: dE/dx gates for deuterons and tritons, added to a gates file made by deriveGates.C.
//
// Centre of a nucleus with mass m at momentum p:
//   mu(p) = S * ALEPH(bg) (1 - d exp(-p/p0)),   bg = p / m,   S = 1 - a max(bg, 0.13)^-B
// ALEPH curve, low-momentum factor and widths are those of the pi/K/p gates in the input file. S is the sag of the nuclei below
// that curve: a and B are fitted to the measured peaks (q > 0), separately for d and t. A peak is the middle of the fits with two
// descriptions of the background (exponential; scaled q < 0 spectrum), half their difference is its uncertainty.
// p should be the momentum of the TPC seed: the full-track momentum is wrong for many nuclei knocked out of material.
// Gates: upper edge +3 sigma. Lower edges of d and t: -n(p) sigma, with n(p) fitted to the momentum-dependent point where the
// species equals the background from the lighter one (d: q < 0 spectrum scaled to the proton peak; t: data - t peak).
// Gates are valid above <species>_pmin (bg = 0.13, end of the data; the ALEPH form turns over at bg ~ 0.1).
//
// Input: gateHists.C output summed over runs (hStabPos, hStabNeg) and the gates file of deriveGates.C.
// Output: <out>.root = all objects of the gates file, unchanged, + {d,t}_{band,lo,hi}, d_pmin, t_pmin,
// measured points, settings_nuclei; <out>.pdf = check pages, after the pages of gatesPdf if one is given.
//   root -b -q -l 'deriveNucleiGates.C+("gh_sum_pp.root","dedxGates_pp.root","out_pp","p+p","dedxGates_pp.pdf")'
// Figures for p+p | O+O side by side, from two output files:
//   root -b -q -l -e '.L deriveNucleiGates.C+' -e 'nucleiFigures("gh_sum_pp.root","out_pp.root","gh_sum_oo.root","out_oo.root","plots/")'
// and nucleiSlices(...) with the same arguments.
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2F.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace nuc
{
  const int N = 5;  // species
  const char *kSp[N] = {"pi", "K", "p", "d", "t"};
  const char *kTex[N] = {"#pi", "K", "p", "d", "t"};
  const double kM[N] = {0.13957, 0.49368, 0.93827, 1.87561, 2.80892};
  const int kCol[N] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};
  const double kBgMin = 0.13;
  double kA[N] = {0}, kB[N] = {0};         // sag, 0 for pi, K, p
  double q[5], lpD, lpP0, w[2][2], muMip;  // curve and widths of the gates file

  double aleph(double bg)
  {
    const double b = bg / std::sqrt(1 + bg * bg);
    return q[0] / std::pow(b, q[3]) * (q[1] - std::pow(b, q[3]) - std::log(q[2] + std::pow(1 / bg, q[4])));
  }
  double curve(int s, double p) { return aleph(p / kM[s]) * (1 - lpD * std::exp(-p / lpP0)); }
  double sag(int s, double p) { return s < 3 ? 1 : 1 - kA[s] * std::pow(std::max(kBgMin, p / kM[s]), -kB[s]); }
  double cen(int s, double p) { return sag(s, p) * curve(s, p); }
  double rel(int side, double m) { return w[side][0] * std::pow(m / muMip, w[side][1]); }  // sigma/mu, side 0 low, 1 high
  double sig(int side, int s, double p) { return cen(s, p) * rel(side, cen(s, p)); }
  double pMin(int s) { return s < 3 ? 0.1 : kBgMin * kM[s]; }
  std::string bandStr(int s)
  {
    const std::string bg = Form("(x/%.6f)", kM[s]), b = Form("(%s/sqrt(1+%s*%s))", bg.c_str(), bg.c_str(), bg.c_str());
    return Form("(1-(%.8g)*pow(TMath::Max(%.3f,%s),%.8g))*(1-%.8g*exp(-x/%.8g))*%.8g/pow(%s,%.8g)*(%.8g-pow(%s,%.8g)-log(%.8g+pow(1/%s,%.8g)))", kA[s], kBgMin,
                bg.c_str(), -kB[s], lpD, lpP0, q[0], b.c_str(), q[3], q[1], b.c_str(), q[3], q[2], bg.c_str(), q[4]);
  }
  std::string relStr(int side, const std::string &c) { return Form("%.6g*pow((%s)/%.6g,%.6g)", w[side][0], c.c_str(), muMip, w[side][1]); }
  double bif(double x, double m, double sl, double sh) { return std::exp(-0.5 * std::pow((x - m) / (x < m ? sl : sh), 2)); }
  double sum(TH1 &h, double a, double b) { return h.Integral(h.FindBin(a), h.FindBin(b)); }

  bool readSettings(TFile &f)
  {
    auto *o = f.Get("settings");
    if (!o) return false;
    const char *s = o->GetTitle(), *c = std::strstr(s, "exp(-p/p0)): "), *r = std::strstr(s, "sigma_lo/mu = ");
    double cK, cP, mm;
    return c && r && std::sscanf(c + 13, "%lf %lf %lf %lf %lf, c_K %lf, c_p %lf, d %lf, p0 %lf", q, q + 1, q + 2, q + 3, q + 4, &cK, &cP, &lpD, &lpP0) == 9 &&
           std::sscanf(r, "sigma_lo/mu = %lf*(centre/%lf)^%lf, sigma_hi/mu = %lf*(centre/%lf)^%lf", &w[0][0], &muMip, &w[0][1], &w[1][0], &mm, &w[1][1]) == 6;
  }
  void readSag(TFile &f)
  {
    std::sscanf(std::strstr(f.Get("settings_nuclei")->GetTitle(), "^-B, d: a ") + 10, "%lf, B %lf, t: a %lf, B %lf", &kA[3], &kB[3], &kA[4], &kB[4]);
  }
  void style(TGraph *g, int mk, int col)
  {
    g->SetMarkerStyle(mk);
    g->SetMarkerColor(col);
    g->SetLineColor(col);
  }
  TGraph *sample(const std::function<double(double)> &f, double p0, double p1, int col, int wid, int sty)
  {
    auto *g = new TGraph();
    for (double p = p0; p < p1; p *= 1.005) g->SetPoint(g->GetN(), p, f(p));
    g->SetLineColor(col);
    g->SetLineWidth(wid);
    g->SetLineStyle(sty);
    return g;
  }
}  // namespace nuc

void deriveNucleiGates(const char *in, const char *gates, const char *out, const char *sys, const char *gatesPdf = "", double nHi = 3)
{
  using namespace nuc;
  gErrorIgnoreLevel = kError;
  gStyle->SetOptStat(0);
  gStyle->SetNumberContours(100);
  TFile fg(gates), fi(in);
  TH2F *h[2] = {(TH2F *) fi.Get("hStabPos"), (TH2F *) fi.Get("hStabNeg")};
  if (!h[0] || !h[1] || !readSettings(fg))
  {
    std::printf("deriveNucleiGates: no hStabPos/hStabNeg in %s, or no readable settings in %s\n", in, gates);
    return;
  }
  for (double p : {0.3, 0.6, 1.0})
    if (std::abs(((TF1 *) fg.Get("p_band"))->Eval(p) / curve(2, p) - 1) > 1e-3)
    {
      std::printf("deriveNucleiGates: the curve in the settings does not reproduce p_band\n");
      return;
    }
  const TAxis *ax = h[0]->GetXaxis();
  std::vector<TObject *> keep;
  std::vector<std::string> pages;
  auto page = [&](TCanvas &c)
  {
    pages.push_back(Form("%s_p%zu.eps", out, pages.size() + 1));
    c.Print(pages.back().c_str());
  };
  auto slice = [&](int charge, int ib, const char *name)
  {
    auto *p = h[charge]->ProjectionY(name, ib, ib + 2);
    p->SetDirectory(nullptr);
    return p;
  };

  // ---- 1. d and t peaks, q > 0, 3 momentum bins per slice. Background: proton tail as an exponential + constant (d free, t with
  // model widths), or the q < 0 spectrum, scaled in the fit, in two ranges (t with the relative widths of d)
  const double bgMax[2] = {0.63, 0.30}, sysPt = 0.005;  // beyond bgMax the peak depends on the background model
  TGraphErrors gR[2];
  TCanvas cFit("cFit", "", 1700, 1000);
  cFit.Divide(4, 3);
  int pad = 0;
  for (int ib = 1; ib + 2 <= ax->GetNbins(); ib += 3)
  {
    const double p = std::sqrt(ax->GetBinLowEdge(ib) * ax->GetBinUpEdge(ib + 2));
    if (p < 0.35 || p > 1.35) continue;
    const double m = curve(3, p), mt = curve(4, p), x0 = 0.62 * m, x1 = std::min(h[0]->GetYaxis()->GetXmax() - 1000, 1.35 * mt);
    auto *pr = slice(0, ib, Form("fit%d", ib));
    keep.push_back(pr);
    pr->Rebin(std::max(1, int(0.025 * m / 10)));
    if (sum(*pr, 0.8 * m, 1.2 * m) < 60) continue;
    auto *f = new TF1(Form("ff%d", ib), [=](double *x, double *a) {
      return a[0] * bif(x[0], a[1] * m, a[2] * a[1] * m, a[3] * a[1] * m) + a[4] * std::exp(-a[5] * (x[0] / m - 0.7)) + a[6] +
             a[7] * bif(x[0], a[8] * mt, rel(0, mt) * a[8] * mt, rel(1, mt) * a[8] * mt); }, x0, x1, 9);
    keep.push_back(f);
    const double nd = pr->GetBinContent(pr->FindBin(0.95 * m));
    const double ini[9] = {nd, 0.95, 0.13, 0.16, pr->GetBinContent(pr->FindBin(0.65 * m)) + 1, 6, 0.1, 0.1 * nd + 0.5, 0.85};
    const double lim[9][2] = {{0, 1e9}, {0.8, 1.2}, {0.06, 0.3}, {0.06, 0.3}, {0, 1e9}, {0.5, 60}, {0, 1e6}, {0, 1e9}, {0.6, 1.15}};
    for (int k = 0; k < 9; ++k)
    {
      f->SetParameter(k, ini[k]);
      f->SetParLimits(k, lim[k][0], lim[k][1]);
    }
    pr->Fit(f, "QN0L", "", x0, x1);
    const int st = pr->Fit(f, "QN0L", "", x0, x1);
    std::vector<double> val[2];
    double err[2] = {0, 0};
    for (int k = 0; k < 2; ++k)
    {
      const int ia = 7 * k, ic = 1 + 7 * k;
      const double c = f->GetParameter(ic), e = f->GetParError(ic);
      if (st || e <= 0 || e > 0.03 || f->GetParameter(ia) < 5 * f->GetParError(ia) || c < lim[ic][0] + 0.01 || c > lim[ic][1] - 0.01) continue;
      val[k].push_back(c);
      err[k] = e;
    }
    {
      std::unique_ptr<TH1D> b(slice(1, ib, "bk"));
      b->Rebin(std::max(1, int(0.025 * m / 10)));
      const double mp = curve(2, p), sp = rel(1, mp) * mp, sc = sum(*pr, mp + sp, mp + 2 * sp) / std::max(1., sum(*b, mp + sp, mp + 2 * sp));
      for (double xl : {0.68, 0.80})
      {
        TF1 ft("ft", [&](double *x, double *a) {
          return a[0] * b->Interpolate(x[0]) + a[1] * bif(x[0], a[2] * m, a[3] * a[2] * m, a[4] * a[2] * m) + a[5] * bif(x[0], a[6] * mt, a[3] * a[6] * mt, a[4] * a[6] * mt) + a[7] * std::exp(-x[0] / m); }, xl * m, x1, 8);
        const double in2[8] = {sc, nd, 0.94, 0.13, 0.15, 0.08 * nd, 0.88, 0.01 * nd};
        const double lm2[8][2] = {{0.3 * sc, 3 * sc}, {0, 1e9}, {0.75, 1.15}, {0.05, 0.3}, {0.05, 0.3}, {0, 1e9}, {0.6, 1.15}, {0, 1e9}};
        for (int k = 0; k < 8; ++k)
        {
          ft.SetParameter(k, in2[k]);
          ft.SetParLimits(k, lm2[k][0], lm2[k][1]);
        }
        pr->Fit(&ft, "QN0L", "", xl * m, x1);
        pr->Fit(&ft, "QN0L", "", xl * m, x1);
        for (int k = 0; k < 2; ++k)
          if (const double c = ft.GetParameter(2 + 4 * k); c > lm2[2 + 4 * k][0] + 0.01 && c < lm2[2 + 4 * k][1] - 0.01) val[k].push_back(c);
      }
    }
    for (int k = 0; k < 2; ++k)
    {
      std::printf("%s p %.3f bg %.2f peak/curve", kSp[3 + k], p, p / kM[3 + k]);
      for (double c : val[k]) std::printf(" %.3f", c);
      const bool ok = val[k].size() == 3 && err[k] > 0 && p / kM[3 + k] < bgMax[k];
      if (ok)
      {
        const auto mm = std::minmax_element(val[k].begin(), val[k].end());
        const double c = 0.5 * (*mm.first + *mm.second), e = std::sqrt(std::pow(0.5 * (*mm.second - *mm.first), 2) + err[k] * err[k] + sysPt * sysPt);
        gR[k].SetPoint(gR[k].GetN(), p, c);
        gR[k].SetPointError(gR[k].GetN() - 1, 0, e);
        std::printf(" -> %.3f +- %.3f", c, e);
      }
      std::printf("%s", k ? "\n" : "   ");
    }
    if (pad == 12) continue;
    cFit.cd(++pad);
    gPad->SetLogy();
    pr->SetTitle(Form("%s, q > 0, p = %.2f GeV/c;dE/dx;seeds", sys, p));
    pr->GetXaxis()->SetRangeUser(0.5 * m, 1.6 * mt);
    pr->SetMinimum(0.3);
    pr->Draw("hist");
    f->SetNpx(500);
    f->SetLineColor(kRed);
    f->Draw("same");
    for (int s = 3; s < N; ++s)
    {
      auto *l = new TLine(curve(s, p), 0.3, curve(s, p), pr->GetMaximum());
      l->SetLineColor(kCol[s]);
      l->SetLineStyle(2);
      l->Draw();
    }
  }

  // ---- 2. sag: d and t separately
  double sagChi[2] = {0, 0};
  {
    for (int k = 0; k < 2; ++k)
    {
      TGraphErrors g;
      for (int j = 0; j < gR[k].GetN(); ++j)
      {
        const double bg = gR[k].GetX()[j] / kM[3 + k];
        g.SetPoint(j, bg, gR[k].GetY()[j]);
        g.SetPointError(j, 0, gR[k].GetEY()[j]);
      }
      TF1 f1("f1", "1-[0]*pow(x,-[1])", 0.1, 1);
      f1.SetParameters(0.02, 1.2);
      g.Fit(&f1, "QN");
      kA[3 + k] = f1.GetParameter(0);
      kB[3 + k] = f1.GetParameter(1);
      sagChi[k] = f1.GetChisquare() / std::max(1, f1.GetNDF());
      std::printf("SAG %s a %.5f +- %.5f B %.4f +- %.4f chi2/ndf %.1f/%d\n", kSp[3 + k], kA[3 + k], f1.GetParError(0), kB[3 + k], f1.GetParError(1), f1.GetChisquare(), f1.GetNDF());
    }
  }

  // ---- 3. lower edges: n where the density of the species is half of the data. The functions level off smoothly at -1 (d) and 0 (t)
  TGraphErrors gN[2];
  TF1 fN[2] = {TF1("d_nlo", "-1+log(1+exp(4*([0]-[1]*pow(x,[2])+1)))/4", 0.4, 1.62), TF1("t_nlo", "log(1+exp(4*([0]-[1]*x-[2]*exp(-x/[3]))))/4", 0.34, 1.95)};
  for (int ib = 1; ib + 2 <= ax->GetNbins(); ib += 3)
  {
    const double p = std::sqrt(ax->GetBinLowEdge(ib) * ax->GetBinUpEdge(ib + 2));
    if (p < 0.33 || p > 1.98) continue;
    std::unique_ptr<TH1D> a(slice(0, ib, "ea")), b(slice(1, ib, "eb"));
    const double mp = cen(2, p), sp = sig(1, 2, p);
    const double sc = sum(*a, mp + sp, mp + 2 * sp) / std::max(1., sum(*b, mp + sp, mp + 2 * sp));  // proton tail / q < 0
    for (int k = 0; k < 2; ++k)
    {
      const double m = cen(3 + k, p), sl = sig(0, 3 + k, p), sh = sig(1, 3 + k, p);
      double tot = sum(*a, m, m + 3 * sh);  // upper half, background-subtracted for d
      if (k == 0) tot -= sc * sum(*b, m, m + 3 * sh);
      tot *= (sl + sh) / sh / 0.9973;
      if (tot < 200) continue;
      for (double n = 3.5; n >= -1; n -= 0.1)
      {
        const double dw = std::max(k ? 20. : 10., (k ? 0.4 : 0.3) * sl), x = m - n * sl;
        const int i0 = a->FindBin(x - dw / 2), i1 = a->FindBin(x + dw / 2);
        const double s = tot * 2 / std::sqrt(2 * M_PI) / (sl + sh) * std::exp(-0.5 * n * n) * (i1 - i0 + 1) * a->GetBinWidth(1);
        if (s <= 0.5 * a->Integral(i0, i1)) continue;
        gN[k].SetPoint(gN[k].GetN(), p, n);
        gN[k].SetPointError(gN[k].GetN() - 1, 0, 0.1 + (k ? 3 / std::sqrt(tot) : 0));
        break;
      }
    }
  }
  fN[0].SetParameters(2.35, 0.58, 3);
  fN[1].SetParameters(2, 0.7, 5, 0.2);
  fN[1].SetParLimits(3, 0.05, 0.5);
  for (int k = 0; k < 2; ++k)
  {
    gN[k].Fit(&fN[k], "QRN");
    std::printf("LOWER EDGE %s: chi2/ndf %.1f/%d, n at 0.4 0.5 0.8 1.05 1.4 1.6 = %.2f %.2f %.2f %.2f %.2f %.2f, par", kSp[3 + k], fN[k].GetChisquare(), fN[k].GetNDF(), fN[k].Eval(0.4), fN[k].Eval(0.5),
                fN[k].Eval(0.8), fN[k].Eval(1.05), fN[k].Eval(1.4), fN[k].Eval(1.6));
    for (int j = 0; j < fN[k].GetNpar(); ++j) std::printf(" %.5f", fN[k].GetParameter(j));
    std::printf("\n");
  }
  const std::string nStr[2] = {Form("(-1+log(1+exp(4*(%.5f-%.5f*pow(x,%.5f)+1)))/4)", fN[0].GetParameter(0), fN[0].GetParameter(1), fN[0].GetParameter(2)),
                               Form("(log(1+exp(4*(%.5f-(%.5f)*x-%.5f*exp(-x/%.5f))))/4)", fN[1].GetParameter(0), fN[1].GetParameter(1), fN[1].GetParameter(2), fN[1].GetParameter(3))};

  // ---- 4. gates
  TF1 *G[N][3];
  const char *suf[3] = {"_band", "_lo", "_hi"};
  for (int s = 0; s < N; ++s)
    for (int k = 0; k < 3; ++k)
    {
      const std::string name = std::string(kSp[s]) + suf[k];
      if (s < 3)
      {
        G[s][k] = (TF1 *) fg.Get(name.c_str());
        continue;
      }
      const std::string c = bandStr(s), n = k == 2 ? Form("%.3f", nHi) : nStr[s - 3];
      G[s][k] = new TF1(name.c_str(), (k == 0 ? c : "(" + c + ")*(1" + (k == 1 ? "-" : "+") + n + "*" + relStr(k - 1, c) + ")").c_str(), pMin(s), 10);
      G[s][k]->SetNpx(1000);
    }

  // purity (data-driven background) and efficiency (model shape) of the d and t gates
  for (int k = 0; k < 2; ++k)
    for (auto r : {std::pair<double, double>{0.4, 0.85}, {0.85, 1.2}, {1.2, 1.5}})
    {
      double nS = 0, nT = 0, nD = 0;
      for (int ib = 1; ib + 2 <= ax->GetNbins(); ib += 3)
      {
        const double p = std::sqrt(ax->GetBinLowEdge(ib) * ax->GetBinUpEdge(ib + 2));
        if (p < r.first || p > r.second) continue;
        std::unique_ptr<TH1D> a(slice(0, ib, "ua")), b(slice(1, ib, "ub"));
        const double mp = cen(2, p), sp = sig(1, 2, p), sc = sum(*a, mp + sp, mp + 2 * sp) / std::max(1., sum(*b, mp + sp, mp + 2 * sp));
        const double m = cen(3 + k, p), sl = sig(0, 3 + k, p), su = sig(1, 3 + k, p), n = std::max(k ? 0. : -1., fN[k].Eval(p));
        const double tot = (sum(*a, m, m + 3 * su) - (k ? 0 : sc) * sum(*b, m, m + 3 * su)) * (sl + su) / su / 0.9973;
        nT += tot;
        nS += tot / (sl + su) * (sl * std::erf(n / std::sqrt(2.)) + su * 0.9973);
        nD += sum(*a, G[3 + k][1]->Eval(p), G[3 + k][2]->Eval(p));
      }
      std::printf("GATE %s %.2f < p < %.2f: signal/data %.2f efficiency %.2f signal %.0f\n", kSp[3 + k], r.first, r.second, nS / nD, nS / nT, nS);
    }

  // ---- 5. check pages
  auto drawGates = [&](double p1, const std::function<double(double, double)> &tr)
  {
    for (int s = 0; s < N; ++s)
      for (int k = 0; k < 3; ++k) sample([&](double p) { return tr(p, G[s][k]->Eval(p)); }, pMin(s), p1, kCol[s], k ? 2 : 1, k ? 1 : 2)->Draw("L same");
  };
  const char *qn[2] = {"q > 0", "q < 0"};
  for (int pg = 0; pg < 2; ++pg)
  {
    TCanvas c(Form("cw%d", pg), "", 1700, 800);
    c.Divide(2, 1);
    for (int i = 0; i < 2; ++i)
    {
      c.cd(i + 1);
      gPad->SetLogz();
      gPad->SetLeftMargin(0.12);
      if (pg == 0)
      {
        gPad->SetLogy();
        auto *fr = (TH2F *) h[i]->Clone(Form("w%d", i));
        keep.push_back(fr);
        fr->SetTitle(Form("%s, %s: stabilized dE/dx;p (GeV/c);dE/dx", sys, qn[i]));
        fr->GetXaxis()->SetRangeUser(0.1, 1.99);
        fr->GetYaxis()->SetRangeUser(60, 19999);
        fr->GetYaxis()->SetTitleOffset(1.4);
        fr->Draw("colz");
        drawGates(2, [](double, double y) { return y; });
      }
      else
      {
        auto *r = new TH2F(Form("r%d", i), Form("%s, %s: dE/dx relative to the d centre;p (GeV/c);dE/dx / #mu_{d}", sys, qn[i]), ax->GetNbins(), ax->GetXbins()->GetArray(), 120, 0.3, 3.3);
        keep.push_back(r);
        for (int ib = 1; ib <= ax->GetNbins(); ++ib)
          for (int jb = 1; jb <= h[i]->GetNbinsY(); ++jb)
            if (const double n = h[i]->GetBinContent(ib, jb)) r->Fill(ax->GetBinCenter(ib), h[i]->GetYaxis()->GetBinCenter(jb) / cen(3, ax->GetBinCenter(ib)), n);
        r->GetXaxis()->SetRangeUser(0.3, 1.99);
        r->Draw("colz");
        for (int s = 2; s < N; ++s)
          for (int k = 0; k < 3; ++k) sample([&](double p) { return G[s][k]->Eval(p) / cen(3, p); }, std::max(0.3, pMin(s)), 2, kCol[s], k ? 2 : 1, k ? 1 : 2)->Draw("L same");
      }
      auto *lg = new TLegend(0.72, 0.64, 0.86, 0.88);
      lg->SetFillStyle(0);
      for (int s = pg ? 2 : 0; s < N; ++s)
      {
        auto *l = new TLine();
        l->SetLineColor(kCol[s]);
        l->SetLineWidth(2);
        lg->AddEntry(l, kTex[s], "l");
      }
      lg->Draw();
    }
    page(c);
  }
  const double ps[12] = {0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.05, 1.2, 1.35, 1.5, 1.7, 1.9};
  for (int pg = 0; pg < 2; ++pg)
  {
    TCanvas c(Form("cs%d", pg), "", 1700, 1000);
    c.Divide(3, 2);
    for (int i = 0; i < 6; ++i)
    {
      c.cd(i + 1);
      gPad->SetLogy();
      const double p = ps[6 * pg + i];
      const int ib = ax->FindBin(p);
      double top = 0;
      for (int k = 0; k < 2; ++k)
      {
        auto *pr = h[k]->ProjectionY(Form("s%d_%d", 6 * pg + i, k), ib, ib + 1);
        pr->Rebin(p < 0.8 ? 10 : p < 1.3 ? 5 : 2);
        pr->SetTitle(Form("%s, p %.2f-%.2f GeV/c, black q > 0, red q < 0;dE/dx;seeds", sys, ax->GetBinLowEdge(ib), ax->GetBinUpEdge(ib + 1)));
        pr->GetXaxis()->SetRangeUser(0, 1.6 * cen(4, p));
        pr->SetMinimum(0.5);
        pr->SetLineColor(k ? kRed : kBlack);
        pr->Draw(k ? "hist same" : "hist");
        top = std::max(top, pr->GetMaximum());
      }
      for (int s = 2; s < N; ++s)
        for (int k = 0; k < 3; ++k)
        {
          if (s == 2 && k) continue;
          const double x = G[s][k]->Eval(p), y = k ? 0.3 * top : top;
          auto *l = new TLine(x, 0.5, x, y);
          l->SetLineColor(kCol[s]);
          l->SetLineStyle(k ? 2 : 1);
          l->SetLineWidth(k ? 2 : 1);
          l->Draw();
          if (k) continue;
          auto *t = new TLatex(x, 0.4 * top, kTex[s]);
          t->SetTextColor(kCol[s]);
          t->Draw();
        }
    }
    page(c);
  }
  {
    TCanvas c("ce", "", 1700, 700);
    c.Divide(2, 1);
    for (int k = 0; k < 2; ++k)
    {
      c.cd(k + 1);
      auto *fr = new TH1D(Form("fre%d", k), Form("%s: lower edge of the %s gate, points: %s = background;p (GeV/c);n (#sigma_{lo} below the centre)", sys, kTex[3 + k], kTex[3 + k]), 100, 0.3, 2);
      keep.push_back(fr);
      fr->SetMinimum(-1.5);
      fr->SetMaximum(3.5);
      fr->Draw();
      auto *l0 = new TLine(0.3, 0, 2, 0);
      l0->SetLineColor(kGray + 1);
      l0->Draw();
      style(&gN[k], 20, kBlack);
      gN[k].Draw("P same");
      sample([&](double p) { return std::max(k ? 0. : -1., fN[k].Eval(p)); }, 0.34, 2, kCol[3 + k], 2, 1)->Draw("L same");
    }
    page(c);
  }
  page(cFit);

  // ---- 6. output
  {
    TFile fo(Form("%s.root", out), "RECREATE");
    for (auto *k : *fg.GetListOfKeys())
    {
      auto *o = ((TKey *) k)->ReadObj();
      fo.cd();
      o->Write(k->GetName());
    }
    for (int s = 3; s < N; ++s)
    {
      for (int k = 0; k < 3; ++k) G[s][k]->Write();
      TParameter<double>(Form("%s_pmin", kSp[s]), pMin(s)).Write();
    }
    gR[0].Write("meas_mu_over_curve_d");
    gR[1].Write("meas_mu_over_curve_t");
    gN[0].Write("meas_nlo_d");
    gN[1].Write("meas_nlo_t");
    TNamed("settings_nuclei",
           Form("d and t vs p (%s); centre = S*ALEPH(p/m)*(1-d*exp(-p/p0)), curve and widths as in settings; S = 1-a*max(p/m,%.2f)^-B, d: a %.6f, B %.5f, t: a %.6f, B %.5f "
                "from the measured peaks, q > 0 (chi2/ndf %.2f, %.2f); n_hi %.2f; n_lo: d %s, t %s; valid above d_pmin, t_pmin",
                sys, kBgMin, kA[3], kB[3], kA[4], kB[4], sagChi[0], sagChi[1], nHi, nStr[0].c_str(), nStr[1].c_str()))
        .Write();
  }
  std::string cmd = std::string("gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=") + out + ".pdf " + gatesPdf, rm = "rm -f";
  for (auto &e : pages)
  {
    cmd += " " + e;
    rm += " " + e;
  }
  gSystem->Exec((cmd + " && " + rm).c_str());
  std::printf("deriveNucleiGates: wrote %s.root and %s.pdf (%zu nuclei pages)\n", out, out, pages.size());
}

// p+p (left) and O+O (right): dedx_nuclei_gates.png (data q > 0 with gates, log p axis), dedx_nuclei_gates_linx.png (linear) and dedx_nuclei_sag.png (peaks / pi-K-p curve)
void nucleiFigures(const char *hpp, const char *gpp, const char *hoo, const char *goo, const char *dir)
{
  using namespace nuc;
  gErrorIgnoreLevel = kError;
  gStyle->SetOptStat(0);
  gStyle->SetNumberContours(100);
  TCanvas c1("cf1", "", 1700, 800), c1l("cf1l", "", 1700, 800), c2("cf2", "", 1700, 700);
  c1.Divide(2, 1);
  c1l.Divide(2, 1);
  c2.Divide(2, 1);
  const char *sys[2] = {"p+p", "O+O"};
  for (int i = 0; i < 2; ++i)
  {
    TFile fh(i ? hoo : hpp), fg(i ? goo : gpp);
    if (!readSettings(fg)) return;
    readSag(fg);
    for (int lin = 0; lin < 2; ++lin)
    {
      (lin ? c1l : c1).cd(i + 1);
      gPad->SetLogx(!lin);
      gPad->SetLogz();
      gPad->SetLogy();
      gPad->SetLeftMargin(0.088);
      gPad->SetRightMargin(0.11);
      gPad->SetTopMargin(0.06);
      gPad->SetBottomMargin(0.08);
      auto *h = (TH2F *) fh.Get("hStabPos")->Clone(Form("hfig%d%d", i, lin));
      h->SetDirectory(nullptr);
      h->SetTitle(";p (GeV/c);stabilized dE/dx");
      h->GetXaxis()->SetRangeUser(0.1, 2.95);
      h->GetYaxis()->SetRangeUser(60, 9999);
      h->GetYaxis()->SetTitleOffset(1.2);
      if (!lin)
      {
        h->GetXaxis()->SetMoreLogLabels();
        h->GetXaxis()->SetNoExponent();
      }
      h->Draw("colz");
      const double tx = 0.0363, row = 1.1 * tx;  // paragraph-like line spacing
      const double lx = 0.79, lr = 0.88, ly = 0.928;
      TLatex tl;  // data set, above the frame
      tl.SetNDC();
      tl.SetTextFont(42);
      tl.SetTextSize(1.2 * tx);
      tl.SetTextAlign(21);
      tl.DrawLatex(0.489, 0.955, Form("%s, ana591, q > 0", sys[i]));
      auto *lg = new TLegend(lx, ly - (N + 0.3) * row, lr, ly);
      lg->SetTextFont(42);
      lg->SetTextSize(tx);
      lg->SetMargin(0.5);
      lg->SetFillStyle(1001);
      lg->SetFillColor(kWhite);
      lg->SetBorderSize(1);
      auto add = [&](const char *n, int col, int sty, double p0, double p1)
      {
        auto *f = (TF1 *) fg.Get(n);
        auto *g = sample([&](double p) { return f->Eval(p); }, p0, p1, col, 2, sty);
        g->Draw("L same");
        return g;
      };
      for (int s = 0; s < N; ++s)
      {
        const double p1 = s == 3 ? 1.62 : s == 4 ? 1.95 : 2.95;  // d and t: end of the measured lower edges, dashed = extrapolated
        add(Form("%s_lo", kSp[s]), kCol[s], 1, pMin(s), p1);
        if (p1 < 2.95)
          for (const char *e : {"lo", "hi"}) add(Form("%s_%s", kSp[s], e), kCol[s], 2, p1, 2.95);
        lg->AddEntry(add(Form("%s_hi", kSp[s]), kCol[s], 1, pMin(s), p1), kTex[s], "l");
      }
      lg->Draw();
    }

    c2.cd(i + 1);
    gPad->SetLeftMargin(0.096);
    gPad->SetRightMargin(0.033);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.1);
    auto *fr = new TH1D(Form("frs%d", i), ";#beta#gamma;measured peak / #pi-K-p curve", 100, 0.12, 0.8);
    fr->SetDirectory(nullptr);
    fr->SetMinimum(0.68);
    fr->SetMaximum(1.05);
    fr->GetXaxis()->SetTitleSize(0.045);
    fr->GetYaxis()->SetTitleSize(0.045);
    fr->GetYaxis()->SetTitleOffset(1.02);
    fr->Draw();
    auto *one = new TLine(0.12, 1, 0.8, 1);
    one->SetLineColor(kGray + 1);
    one->Draw();
    auto *l2 = new TLegend(0.60, 0.18, 0.94, 0.44);
    l2->SetFillStyle(0);
    l2->SetBorderSize(1);
    l2->SetHeader(Form("%s, ana591", sys[i]));
    for (int s : {2, 3, 4})
    {
      auto *g = (TGraphErrors *) fg.Get(s == 2 ? "meas_mu_p" : Form("meas_mu_over_curve_%s", kSp[s]))->Clone();
      for (int j = 0; j < g->GetN(); ++j)
      {
        const double p = g->GetX()[j], r = s == 2 ? curve(2, p) : 1;
        g->SetPoint(j, p / kM[s], g->GetY()[j] / r);
        g->SetPointError(j, 0, g->GetEY()[j] / r);
      }
      style(g, 20, kCol[s]);
      g->Draw("P same");
      l2->AddEntry(g, s == 2 ? "protons" : s == 3 ? "deuterons" : "tritons", "p");
      if (s > 2) sample([&](double x) { return sag(s, x * kM[s]); }, 0.13, 0.8, kCol[s], 2, 1)->Draw("L same");
    }
    l2->Draw();
  }
  c1.Print(Form("%s/dedx_nuclei_gates.eps", dir));
  c1l.Print(Form("%s/dedx_nuclei_gates_linx.eps", dir));
  c2.Print(Form("%s/dedx_nuclei_sag.eps", dir));
  for (const char *n : {"dedx_nuclei_gates", "dedx_nuclei_gates_linx", "dedx_nuclei_sag"})
    gSystem->Exec(Form("gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=png16m -r150 -dTextAlphaBits=4 -dGraphicsAlphaBits=4 -sOutputFile=%s/%s.png %s/%s.eps && rm -f %s/%s.eps", dir, n, dir, n, dir, n));
}

// p+p (top) and O+O (bottom): dedx_nuclei_slices.png, dE/dx in four momentum slices for q > 0 and q < 0, with the d and t gates
void nucleiSlices(const char *hpp, const char *gpp, const char *hoo, const char *goo, const char *dir)
{
  using namespace nuc;
  gErrorIgnoreLevel = kError;
  gStyle->SetOptStat(0);
  TCanvas c("csl", "", 2000, 1000);
  c.Divide(4, 2, 0.002, 0.002);
  const int nb = 110;  // logarithmic dE/dx bins
  const double pSl[4] = {0.45, 0.60, 0.80, 1.05}, x0 = 70;
  for (int i = 0; i < 2; ++i)
  {
    TFile fh(i ? hoo : hpp), fg(i ? goo : gpp);
    if (!readSettings(fg)) return;
    readSag(fg);
    TH2F *h[2] = {(TH2F *) fh.Get("hStabPos"), (TH2F *) fh.Get("hStabNeg")};
    const TAxis *ax = h[0]->GetXaxis();
    for (int j = 0; j < 4; ++j)
    {
      c.cd(4 * i + j + 1);
      gPad->SetLogx();
      gPad->SetLogy();
      gPad->SetLeftMargin(0.12);
      gPad->SetRightMargin(0.02);
      gPad->SetTopMargin(0.08);
      gPad->SetBottomMargin(0.11);
      const int ib = ax->FindBin(pSl[j]);
      const double p = std::sqrt(ax->GetBinLowEdge(ib) * ax->GetBinUpEdge(ib + 1)), x1 = 2.2 * curve(4, p);
      double e[nb + 1];
      for (int k = 0; k <= nb; ++k) e[k] = x0 * std::pow(x1 / x0, double(k) / nb);
      TH1D *o[2];
      for (int q0 = 0; q0 < 2; ++q0)
      {
        std::unique_ptr<TH1D> r(h[q0]->ProjectionY("sl", ib, ib + 1));
        o[q0] = new TH1D(Form("sl%d%d%d", i, j, q0), ";stabilized dE/dx;tracks / bin", nb, e);
        o[q0]->SetDirectory(nullptr);
        for (int k = 1; k <= r->GetNbinsX(); ++k)
          for (int m = 0; m < 20; ++m) o[q0]->Fill(r->GetBinLowEdge(k) + r->GetBinWidth(k) * (m + 0.5) / 20, r->GetBinContent(k) / 20);
        o[q0]->SetLineWidth(1);
        o[q0]->SetLineColor(q0 ? kAzure + 1 : kBlack);
      }
      const double top = 6 * o[0]->GetMaximum(), y0 = std::max(1., 2e-7 * top);
      o[0]->SetMaximum(top);
      o[0]->SetMinimum(y0);
      for (auto *a : {o[0]->GetXaxis(), o[0]->GetYaxis()})
      {
        a->SetTitleSize(0.05);
        a->SetLabelSize(0.045);
      }
      o[0]->GetYaxis()->SetTitleOffset(1.15);
      o[0]->Draw("hist");
      o[1]->Draw("hist same");
      TLatex t;
      t.SetTextFont(42);
      t.SetTextSize(0.06);
      t.SetTextAlign(21);
      for (int s = 0; s < N; ++s)
      {
        const double x = cen(s, p);
        if (s > 2)
          for (const char *u : {"lo", "hi"})
          {
            const double xg = ((TF1 *) fg.Get(Form("%s_%s", kSp[s], u)))->Eval(p);
            auto *l = new TLine(xg, y0, xg, 0.02 * top);
            l->SetLineColor(kCol[s]);
            l->SetLineWidth(1);
            l->Draw();
          }
        if (s == 1 && p > 0.7) continue;  // no separate K peak
        t.SetTextColor(kCol[s]);
        t.DrawLatex(x, 1.8 * std::max(y0, o[0]->GetBinContent(o[0]->FindBin(x))), kTex[s]);
      }
      t.SetNDC();
      t.SetTextColor(kBlack);
      t.SetTextSize(0.055);
      t.DrawLatex(0.55, 0.94, Form("%s, %.2f < p < %.2f GeV/c", i ? "O+O" : "p+p", ax->GetBinLowEdge(ib), ax->GetBinUpEdge(ib + 1)));
      if (j) continue;
      auto *lg = new TLegend(0.72, 0.76, 0.96, 0.90);
      lg->SetFillStyle(0);
      lg->SetBorderSize(1);
      lg->SetTextSize(0.05);
      lg->AddEntry(o[0], "q > 0", "l");
      lg->AddEntry(o[1], "q < 0", "l");
      lg->Draw();
    }
  }
  c.Print(Form("%s/dedx_nuclei_slices.eps", dir));
  gSystem->Exec(Form("gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=png16m -r170 -dTextAlphaBits=4 -dGraphicsAlphaBits=4 -sOutputFile=%s/dedx_nuclei_slices.png %s/dedx_nuclei_slices.eps && rm -f %s/dedx_nuclei_slices.eps", dir, dir, dir));
}
