// buildCorrMap.C: per-cluster dE/dx correction map of one run from observer output (THnSparse hMapRaw:
// species x side x region x |z_c| x |tan lambda| x cluster value; clean seeds, pion-like and proton-like).
//
// Factor per (side, region, |z_c| bin, |tan lambda| bin) = M_ref / median(pion-like cluster values in the cell), M_ref =
// median of all pion-like clusters of the input (the overall scale is absorbed by the gain + offset table later).
// Cells with fewer than nMin clusters are filled from a separable model per side and region, log F = a(|z|) + b(|tanl|),
// fitted to the measured cells; z (tanl) bins without any measured cell take the nearest measured bin's a (b).
// Proton-like clusters give the same factors as a check of dE/dx-level dependence (not used in the map).
// Output (dedxcorr::ClusterCorrMap format): TH3F <key>_south / <key>_north (x |z_c|, y |tan lambda|, z region), plus
// <key>_n_<side> (pion clusters per cell), <key>_filled_<side> (1 = model-filled), <key>_corrP_<side> (proton factors,
// 0 = not measured), TNamed <key>_settings; QA PDF next to it. Key corr_<run> for the Stabilizer (per-run files hadd-able).
//   root -b -q -l 'buildCorrMap.C+("<map pass>/81585/obs_*.root","corrmap_81585.root",2000,"corr_81585")'
// (ana591 used nMin = 2000: cluster-weighted factor error <= 0.5% per run)
#include <TCanvas.h>
#include <TChain.h>
#include <TError.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH3F.h>
#include <THnSparse.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TRegexp.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace cmap
{
  // median and its statistical error 1/(2 f(m) sqrt(N)), f = density at the median from the bins within +-10% of it
  double median(TH1D &h, double &n, double *err = nullptr)
  {
    n = h.Integral(1, h.GetNbinsX());  // overflow (values > axis max) excluded from n, counted below
    const double all = h.Integral(0, h.GetNbinsX() + 1);
    if (all <= 0) return 0;
    // median including under/overflow in the count (a cell's high tail may pass the axis end)
    double c = h.GetBinContent(0);
    for (int i = 1; i <= h.GetNbinsX(); ++i)
    {
      const double b = h.GetBinContent(i);
      if (c + b >= 0.5 * all)
      {
        const double m = h.GetBinLowEdge(i) + h.GetBinWidth(i) * (0.5 * all - c) / std::max(b, 1e-9);
        if (err)
        {
          const int b0 = h.FindBin(0.9 * m), b1 = h.FindBin(1.1 * m);
          const double dens = h.Integral(b0, b1) / (all * (h.GetBinLowEdge(b1 + 1) - h.GetBinLowEdge(b0)));
          *err = dens > 0 ? 1. / (2 * dens * std::sqrt(all)) : 0;
        }
        return m;
      }
      c += b;
    }
    return 0;
  }
}  // namespace cmap

void buildCorrMap(const char *pattern, const char *out, double nMin = 300, const char *key = "corr")
{
  using namespace cmap;
  gErrorIgnoreLevel = kError;
  gSystem->mkdir(gSystem->GetDirName(out), true);
  // sum hMapRaw over the input files
  std::unique_ptr<THnSparse> sum;
  int nFiles = 0;
  {
    void *dir = gSystem->OpenDirectory(gSystem->GetDirName(pattern));
    const std::string base = gSystem->BaseName(pattern);
    TString re = base.c_str();
    re.ReplaceAll(".", "\\.").ReplaceAll("*", ".*");
    std::vector<std::string> files;
    while (const char *e = gSystem->GetDirEntry(dir))
      if (TString(e).Contains(TRegexp(re))) files.push_back(std::string(gSystem->GetDirName(pattern)) + "/" + e);
    gSystem->FreeDirectory(dir);
    for (auto &f : files)
    {
      std::unique_ptr<TFile> fi(TFile::Open(f.c_str()));
      if (!fi || fi->IsZombie()) continue;
      auto *h = dynamic_cast<THnSparse *>(fi->Get("hMapRaw"));
      if (!h) continue;
      if (!sum) sum.reset(static_cast<THnSparse *>(h->Clone("sumMap")));
      else sum->Add(h);
      ++nFiles;
    }
  }
  if (!sum)
  {
    std::printf("buildCorrMap: no hMapRaw in %s\n", pattern);
    return;
  }
  const int nz = sum->GetAxis(3)->GetNbins(), nt = sum->GetAxis(4)->GetNbins();
  const double zlo = sum->GetAxis(3)->GetXmin(), zhi = sum->GetAxis(3)->GetXmax(), tlo = sum->GetAxis(4)->GetXmin(), thi = sum->GetAxis(4)->GetXmax();
  auto cellHist = [&](int sp, int sd, int reg, int iz, int it)
  {
    sum->GetAxis(0)->SetRange(sp + 1, sp + 1);
    sum->GetAxis(1)->SetRange(sd < 0 ? 1 : sd + 1, sd < 0 ? 2 : sd + 1);
    sum->GetAxis(2)->SetRange(reg < 0 ? 1 : reg + 1, reg < 0 ? 3 : reg + 1);
    sum->GetAxis(3)->SetRange(iz < 0 ? 1 : iz, iz < 0 ? nz : iz);
    sum->GetAxis(4)->SetRange(it < 0 ? 1 : it, it < 0 ? nt : it);
    auto *p = sum->Projection(5, "E");
    p->SetDirectory(nullptr);
    return std::unique_ptr<TH1D>(p);
  };
  double nAll;
  const double Mref = median(*cellHist(0, -1, -1, -1, -1), nAll);
  double nAllP;
  const double MrefP = median(*cellHist(1, -1, -1, -1, -1), nAllP);
  std::printf("buildCorrMap: %d files, pion-like clusters %.0f (median %.1f), proton-like %.0f (median %.1f)\n", nFiles, nAll, Mref, nAllP, MrefP);

  TFile fo(out, "RECREATE");
  const char *sideName[2] = {"south", "north"};
  std::array<TH3F *, 2> corr{}, nH{}, fillH{}, corrP{}, errH{};
  double wErr = 0, wN = 0;                     // cluster-weighted mean relative error of measured cells
  std::vector<double> errFrac = {0, 0, 0, 0};  // cluster fraction in cells with rel. error < 0.5%, 1%, 2%, >= 2%
  int nMeasured = 0, nFilled = 0;
  for (int sd = 0; sd < 2; ++sd)
  {
    corr[sd] = new TH3F(Form("%s_%s", key, sideName[sd]), Form("cluster dE/dx factor, %s;|z_{c}| (cm);|tan#lambda|;region", sideName[sd]), nz, zlo, zhi, nt, tlo, thi, 3, 0, 3);
    nH[sd] = (TH3F *) corr[sd]->Clone(Form("%s_n_%s", key, sideName[sd]));
    fillH[sd] = (TH3F *) corr[sd]->Clone(Form("%s_filled_%s", key, sideName[sd]));
    corrP[sd] = (TH3F *) corr[sd]->Clone(Form("%s_corrP_%s", key, sideName[sd]));
    errH[sd] = (TH3F *) corr[sd]->Clone(Form("%s_relerr_%s", key, sideName[sd]));  // relative stat. error of the factor (measured cells)
    for (int reg = 0; reg < 3; ++reg)
    {
      // measured log factors
      std::vector<std::vector<double>> L(nz + 1, std::vector<double>(nt + 1, NAN));
      for (int iz = 1; iz <= nz; ++iz)
        for (int it = 1; it <= nt; ++it)
        {
          double n, e = 0;
          const double m = median(*cellHist(0, sd, reg, iz, it), n, &e);
          nH[sd]->SetBinContent(iz, it, reg + 1, n);
          if (n >= nMin && m > 0)
          {
            L[iz][it] = std::log(Mref / m);
            errH[sd]->SetBinContent(iz, it, reg + 1, e / m);
            wErr += n * e / m;
            wN += n;
            errFrac[e / m < 0.005 ? 0 : e / m < 0.01 ? 1 : e / m < 0.02 ? 2 : 3] += n;
          }
          double nP;
          const double mP = median(*cellHist(1, sd, reg, iz, it), nP);
          if (nP >= nMin / 3 && mP > 0) corrP[sd]->SetBinContent(iz, it, reg + 1, MrefP / mP);
        }
      // separable model log F = a(z) + b(t), alternating least squares over measured cells
      std::vector<double> a(nz + 1, 0), b(nt + 1, 0);
      std::vector<int> na(nz + 1, 0), nb(nt + 1, 0);
      for (int iter = 0; iter < 50; ++iter)
      {
        for (int iz = 1; iz <= nz; ++iz)
        {
          double s = 0;
          na[iz] = 0;
          for (int it = 1; it <= nt; ++it)
            if (!std::isnan(L[iz][it]))
            {
              s += L[iz][it] - b[it];
              ++na[iz];
            }
          if (na[iz]) a[iz] = s / na[iz];
        }
        for (int it = 1; it <= nt; ++it)
        {
          double s = 0;
          nb[it] = 0;
          for (int iz = 1; iz <= nz; ++iz)
            if (!std::isnan(L[iz][it]))
            {
              s += L[iz][it] - a[iz];
              ++nb[it];
            }
          if (nb[it]) b[it] = s / nb[it];
        }
      }
      // bins without any measured cell: nearest measured bin
      auto nearest = [](std::vector<double> &v, const std::vector<int> &n)
      {
        const int N = (int) v.size() - 1;
        for (int i = 1; i <= N; ++i)
          if (!n[i])
            for (int d = 1; d < N; ++d)
            {
              if (i - d >= 1 && n[i - d]) { v[i] = v[i - d]; break; }
              if (i + d <= N && n[i + d]) { v[i] = v[i + d]; break; }
            }
      };
      nearest(a, na);
      nearest(b, nb);
      for (int iz = 1; iz <= nz; ++iz)
        for (int it = 1; it <= nt; ++it)
        {
          const bool meas = !std::isnan(L[iz][it]);
          corr[sd]->SetBinContent(iz, it, reg + 1, std::exp(meas ? L[iz][it] : a[iz] + b[it]));
          fillH[sd]->SetBinContent(iz, it, reg + 1, meas ? 0 : 1);
          (meas ? nMeasured : nFilled)++;
        }
    }
    for (auto *h : {corr[sd], nH[sd], fillH[sd], corrP[sd], errH[sd]}) h->Write();
  }
  TNamed(Form("%s_settings", key), Form("buildCorrMap: %d observer files (%s); factor = M_ref/median(pion-like cluster value), M_ref %.2f; nMin %.0f; "
                          "cells measured %d, model-filled %d (separable log F = a(|z|)+b(|tanl|) per side, region)",
                          nFiles, pattern, Mref, nMin, nMeasured, nFilled))
      .Write();
  std::printf("buildCorrMap: cells measured %d, model-filled %d -> %s\n", nMeasured, nFilled, out);
  std::printf("buildCorrMap: factor stat. error (measured cells, cluster-weighted): mean %.2f%%; clusters in cells <0.5%% %.3f, 0.5-1%% %.3f, 1-2%% %.3f, >=2%% %.3f\n",
              100 * wErr / std::max(wN, 1.), errFrac[0] / std::max(wN, 1.), errFrac[1] / std::max(wN, 1.), errFrac[2] / std::max(wN, 1.), errFrac[3] / std::max(wN, 1.));

  // ---- QA PDF: per side x region factor vs |z| per |tan lambda| (full measured, open filled); proton/pion factor ratio
  gStyle->SetOptStat(0);
  const std::string pdf = std::string(out).substr(0, std::string(out).size() - 5) + ".pdf";
  std::vector<std::string> pages;
  std::vector<TObject *> keep;
  const int tcol[12] = {kBlack, kGray + 2, kBlue + 2, kBlue, kAzure + 7, kCyan + 2, kGreen + 2, kSpring - 6, kOrange + 1, kOrange + 7, kRed, kMagenta + 1};
  for (int pg = 0; pg < 2; ++pg)
  {
    TCanvas c(Form("c%d", pg), "", 1800, 1100);
    c.Divide(3, 2);
    for (int sd = 0; sd < 2; ++sd)
      for (int reg = 0; reg < 3; ++reg)
      {
        c.cd(3 * sd + reg + 1);
        auto *fr = new TH1D(Form("fr%d%d%d", pg, sd, reg),
                            Form("%s region %d: %s;|z_{c}| (cm);%s", sideName[sd], reg, pg == 0 ? "pion factor (full: measured, open: model)" : "proton factor / pion factor",
                                 pg == 0 ? "factor" : "ratio"),
                            nz, zlo, zhi);
        fr->SetMinimum(pg == 0 ? 0.6 : 0.85);
        fr->SetMaximum(pg == 0 ? 1.6 : 1.15);
        fr->Draw();
        keep.push_back(fr);
        auto *lg = new TLegend(0.12, 0.6, 0.35, 0.89);
        lg->SetBorderSize(0);
        lg->SetTextSize(0.03);
        keep.push_back(lg);
        for (int it = 1; it <= nt; ++it)
        {
          auto *gm = new TGraph(), *gf = new TGraph();
          for (int iz = 1; iz <= nz; ++iz)
          {
            const double f = corr[sd]->GetBinContent(iz, it, reg + 1), x = corr[sd]->GetXaxis()->GetBinCenter(iz);
            const bool filled = fillH[sd]->GetBinContent(iz, it, reg + 1) > 0;
            if (pg == 0) (filled ? gf : gm)->SetPoint((filled ? gf : gm)->GetN(), x, f);
            else if (!filled && corrP[sd]->GetBinContent(iz, it, reg + 1) > 0) gm->SetPoint(gm->GetN(), x, corrP[sd]->GetBinContent(iz, it, reg + 1) / f);
          }
          for (auto *g : {gm, gf})
          {
            g->SetMarkerColor(tcol[it - 1]);
            g->SetLineColor(tcol[it - 1]);
            g->SetMarkerSize(0.6);
            keep.push_back(g);
          }
          gm->SetMarkerStyle(20);
          gf->SetMarkerStyle(24);
          if (gm->GetN()) gm->Draw("PL same");
          if (gf->GetN()) gf->Draw("P same");
          if (gm->GetN() || gf->GetN())
            lg->AddEntry(gm, Form("|tan#lambda| %.1f-%.1f", corr[sd]->GetYaxis()->GetBinLowEdge(it), corr[sd]->GetYaxis()->GetBinUpEdge(it)), "p");
        }
        if (sd == 0 && reg == 0) lg->Draw();
      }
    const std::string e = Form("%s_p%d.eps", pdf.substr(0, pdf.size() - 4).c_str(), pg);
    c.Print(e.c_str());
    pages.push_back(e);
  }
  std::string cmd = "gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=" + pdf;
  for (auto &e : pages) cmd += " " + e;
  for (auto &e : pages) cmd += " && rm -f " + e;
  gSystem->Exec(cmd.c_str());
  fo.Close();
  std::printf("buildCorrMap: QA %s\n", pdf.c_str());
}
