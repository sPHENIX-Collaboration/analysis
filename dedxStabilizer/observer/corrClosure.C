// corrClosure.C: closure test of the z/angle correction on observer output with the map applied (observer run with
// corrMap, without corrWithTrack), on segments NOT used to build the map or the track factor.
//  (1) cluster level: pion-like cluster median per (side, region, |z_c|, |tan lambda|) cell, raw (hMapRaw) and corrected
//      (hMapCorr), relative to the overall median: corrected should be flat at 1. Spread (cluster-weighted rms) raw vs
//      corrected, and the rms expected from statistics alone.
//  (2) track level, same seeds (corrst == 2, clean, ntpc >= 30, |eta| < 1): pion peak and width (two-sided Gaussian) of raw
//      dedx vs corrected dedxc in p slices; peak vs |eta| (should line up after correction); protons 0.45-0.55 GeV/c
//      as an independent check (the map is built from pions).
//  (3) with resid = the map file (key corr_<run>): the track-level factor R(|eta|) applied on top (dedxc * R), i.e. the
//      value the Stabilizer computes before gain and offset; the peak-vs-|eta| graphs also alone on one page.
//  (4) species: pions, kaons, protons in one p slice each, before (raw dedx) and after (dedxc * R), widths sigma_lo/mu,
//      sigma_hi/mu of two-sided Gaussian fits (log and linear y; then one species per page, linear y).
//   root -b -q -l 'corrClosure.C+("closure/obs_81585.root","closure_81585.pdf","p+p run 81585, ana591","<gates file>",
//                  "<map file>","corr_81585")'
// gates: a dE/dx gates file (pi_band, K_band, p_band; species selection only).
#include <TCanvas.h>
#include <TChain.h>
#include <TError.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH1F.h>
#include <THnSparse.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace clo
{
  double median(TH1D &h, double &err)
  {
    const double all = h.Integral(0, h.GetNbinsX() + 1);
    err = 0;
    if (all <= 0) return 0;
    double c = h.GetBinContent(0);
    for (int i = 1; i <= h.GetNbinsX(); ++i)
    {
      const double b = h.GetBinContent(i);
      if (c + b >= 0.5 * all)
      {
        const double m = h.GetBinLowEdge(i) + h.GetBinWidth(i) * (0.5 * all - c) / std::max(b, 1e-9);
        const int b0 = h.FindBin(0.9 * m), b1 = h.FindBin(1.1 * m);
        const double dens = h.Integral(b0, b1) / (all * (h.GetBinLowEdge(b1 + 1) - h.GetBinLowEdge(b0)));
        err = dens > 0 ? 1. / (2 * dens * std::sqrt(all)) : 0;
        return m;
      }
      c += b;
    }
    return 0;
  }
  double bifur(double *x, double *a)
  {
    const double s = x[0] < a[1] ? a[2] : a[3];
    return a[0] * std::exp(-0.5 * std::pow((x[0] - a[1]) / s, 2));
  }
  // peak, sigma_lo, sigma_hi of the main peak (iterative two-sided Gaussian, window -1.5 sl .. +1.5 sh)
  bool peak(TH1D &h, double &mu, double &emu, double &sl, double &sh, double minN = 200)
  {
    mu = h.GetBinCenter(h.GetMaximumBin());
    sl = sh = 0.17 * mu;
    TF1 f("fbc", bifur, 0, h.GetXaxis()->GetXmax(), 4);
    for (int i = 0; i < 10; ++i)
    {
      f.SetParameters(h.GetMaximum(), mu, sl, sh);
      f.SetParLimits(2, 0.03 * mu, 0.6 * mu);  // keep both widths physical on small samples
      f.SetParLimits(3, 0.03 * mu, 0.6 * mu);
      if (h.Integral(h.FindBin(mu - 1.5 * sl), h.FindBin(mu + 1.5 * sh)) < minN) return false;
      if (h.Fit(&f, "QN0L", "", mu - 1.5 * sl, mu + 1.5 * sh) != 0) return false;
      mu = f.GetParameter(1);
      emu = f.GetParError(1);
      sl = std::abs(f.GetParameter(2));
      sh = std::abs(f.GetParameter(3));
    }
    return true;
  }
  // windowed mean (as trackResid.C): iterative mean within +-w (relative) of the estimate, error rms/sqrt(N)
  bool wmean(const std::vector<double> &v, double start, double w, double &mu, double &emu)
  {
    mu = start;
    for (int it = 0; it < 50; ++it)
    {
      double s = 0, s2 = 0, n = 0;
      for (double x : v)
        if (std::abs(x - mu) < w * mu)
        {
          s += x;
          s2 += x * x;
          ++n;
        }
      if (n < 100) return false;
      const double m = s / n;
      emu = std::sqrt(std::max(0., s2 / n - m * m) / n);
      const bool conv = std::abs(m - mu) < 1e-5 * mu;
      mu = m;
      if (conv) break;
    }
    return true;
  }
}  // namespace clo

// optional track-level residual stage (trackResid.C): dedxc * R(|eta|), linear between bin centres
TH1F *g_cloResid = nullptr;
double clo_resid(double aeta)
{
  if (!g_cloResid) return 1;
  const int nb = g_cloResid->GetNbinsX();
  const double x = std::min(std::max(aeta, g_cloResid->GetBinCenter(1)), g_cloResid->GetBinCenter(nb));
  int i = g_cloResid->FindBin(x);
  if (x < g_cloResid->GetBinCenter(i)) --i;
  i = std::min(std::max(i, 1), nb - 1);
  const double x0 = g_cloResid->GetBinCenter(i), x1 = g_cloResid->GetBinCenter(i + 1);
  return g_cloResid->GetBinContent(i) + (g_cloResid->GetBinContent(i + 1) - g_cloResid->GetBinContent(i)) * (x - x0) / (x1 - x0);
}

void corrClosure(const char *pattern, const char *pdf, const char *label = "",
                 const char *gates = "",
                 const char *resid = "", const char *residKey = "corr")
{
  std::unique_ptr<TFile> fres;
  if (resid && *resid)
  {
    fres.reset(TFile::Open(resid));
    if (fres) g_cloResid = (TH1F *) fres->Get(Form("%s_trk", residKey));
    if (!g_cloResid)
    {
      std::printf("corrClosure: no %s_trk in %s\n", residKey, resid);
      return;
    }
  }
  const int nK = g_cloResid ? 3 : 2;  // raw, cluster-corrected [, + track-level stage]
  auto var = [](int k) { return k == 0 ? "dedx" : k == 1 ? "dedxc" : "dedxc*clo_resid(abs(eta))"; };
  using namespace clo;
  gErrorIgnoreLevel = kError;
  gStyle->SetOptStat(0);
  gSystem->mkdir(gSystem->GetDirName(pdf), true);
  TChain ch("seeds");
  ch.Add(pattern);
  std::unique_ptr<THnSparse> raw, cor;
  {
    TString dir = gSystem->GetDirName(pattern), base = gSystem->BaseName(pattern);
    TString cmd = Form("ls %s 2>/dev/null", pattern);
    TString list = gSystem->GetFromPipe(cmd);
    std::unique_ptr<TObjArray> arr(list.Tokenize("\n"));
    for (auto *o : *arr)
    {
      std::unique_ptr<TFile> f(TFile::Open(((TObjString *) o)->GetString()));
      if (!f || f->IsZombie()) continue;
      auto *r = dynamic_cast<THnSparse *>(f->Get("hMapRaw"));
      auto *c = dynamic_cast<THnSparse *>(f->Get("hMapCorr"));
      if (!r || !c) continue;
      if (!raw)
      {
        raw.reset((THnSparse *) r->Clone("cRaw"));
        cor.reset((THnSparse *) c->Clone("cCor"));
      }
      else
      {
        raw->Add(r);
        cor->Add(c);
      }
    }
  }
  if (!raw)
  {
    std::printf("corrClosure: no hMapRaw/hMapCorr (apply mode) in %s\n", pattern);
    return;
  }
  std::vector<std::string> pages;
  auto page = [&](TCanvas &c)
  {
    const std::string e = Form("%s_p%zu.eps", std::string(pdf).substr(0, std::string(pdf).size() - 4).c_str(), pages.size());
    c.Print(e.c_str());
    pages.push_back(e);
  };
  std::vector<TObject *> keep;
  TLatex tl;
  tl.SetNDC();
  tl.SetTextSize(0.035);

  // ---- (1) cluster level
  auto cell = [&](THnSparse *h, int sp, int sd, int reg, int iz, int it)
  {
    h->GetAxis(0)->SetRange(sp + 1, sp + 1);
    h->GetAxis(1)->SetRange(sd < 0 ? 1 : sd + 1, sd < 0 ? 2 : sd + 1);
    h->GetAxis(2)->SetRange(reg < 0 ? 1 : reg + 1, reg < 0 ? 3 : reg + 1);
    h->GetAxis(3)->SetRange(iz < 0 ? 1 : iz, iz < 0 ? h->GetAxis(3)->GetNbins() : iz);
    h->GetAxis(4)->SetRange(it < 0 ? 1 : it, it < 0 ? h->GetAxis(4)->GetNbins() : it);
    std::unique_ptr<TH1D> p(h->Projection(5));
    p->SetDirectory(nullptr);
    return p;
  };
  double e0;
  const double refR = median(*cell(raw.get(), 0, -1, -1, -1, -1), e0), refC = median(*cell(cor.get(), 0, -1, -1, -1, -1), e0);
  const int nz = raw->GetAxis(3)->GetNbins(), nt = raw->GetAxis(4)->GetNbins();
  double sR = 0, sC = 0, sE = 0, sW = 0;
  {
    TCanvas c("c1", "", 1800, 1100);
    c.Divide(3, 2);
    const int tcol[12] = {kBlack, kGray + 2, kBlue + 2, kBlue, kAzure + 7, kCyan + 2, kGreen + 2, kSpring - 6, kOrange + 1, kOrange + 7, kRed, kMagenta + 1};
    for (int sd = 0; sd < 2; ++sd)
      for (int reg = 0; reg < 3; ++reg)
      {
        c.cd(3 * sd + reg + 1);
        auto *fr = new TH1D(Form("f1%d%d", sd, reg), Form("%s %s region %d: corrected cluster median / overall (open: raw);|z_{c}| (cm);ratio", label, sd ? "north" : "south", reg), nz, 0, 110);
        fr->SetMinimum(0.7);
        fr->SetMaximum(1.3);
        fr->Draw();
        keep.push_back(fr);
        for (int it = 1; it <= nt; ++it)
        {
          auto *gc = new TGraphErrors(), *gr = new TGraphErrors();
          for (int iz = 1; iz <= nz; ++iz)
          {
            auto hr = cell(raw.get(), 0, sd, reg, iz, it);
            const double n = hr->Integral(0, hr->GetNbinsX() + 1);
            if (n < 300) continue;
            double er, ec;
            const double mr = median(*hr, er), mc = median(*cell(cor.get(), 0, sd, reg, iz, it), ec);
            const double x = raw->GetAxis(3)->GetBinCenter(iz);
            gr->SetPoint(gr->GetN(), x, mr / refR);
            gc->SetPoint(gc->GetN(), x, mc / refC);
            gc->SetPointError(gc->GetN() - 1, 0, ec / refC);
            sR += n * std::pow(mr / refR - 1, 2);
            sC += n * std::pow(mc / refC - 1, 2);
            sE += n * std::pow(ec / refC, 2);
            sW += n;
          }
          for (auto *g : {gc, gr})
          {
            g->SetMarkerColor(tcol[it - 1]);
            g->SetLineColor(tcol[it - 1]);
            g->SetMarkerSize(0.6);
            keep.push_back(g);
          }
          gr->SetMarkerStyle(24);
          gc->SetMarkerStyle(20);
          if (gr->GetN()) gr->Draw("P same");
          if (gc->GetN()) gc->Draw("P same");
        }
        auto *l = new TLine(0, 1, 110, 1);
        l->SetLineStyle(2);
        l->Draw();
        keep.push_back(l);
      }
    page(c);
  }
  std::printf("corrClosure %s: cluster medians per cell vs overall, cluster-weighted rms: raw %.2f%%, corrected %.2f%%, from statistics alone %.2f%%\n", label,
              100 * std::sqrt(sR / sW), 100 * std::sqrt(sC / sW), 100 * std::sqrt(sE / sW));

  // ---- (2) track level. Style: before (raw) black, after (corrected) red; legends thin black box, transparent.
  const std::string base = "clean==1&&corrst==2&&ntpc>=30&&abs(eta)<1";
  auto mkLeg = [&](double x0, double y0, double x1, double y1)
  {
    auto *lg = new TLegend(x0, y0, x1, y1);
    lg->SetBorderSize(1);
    lg->SetLineColor(kBlack);
    lg->SetLineWidth(1);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.035);
    keep.push_back(lg);
    return lg;
  };
  const int colB = kBlack, colA = kRed + 1;
  // track-level pages (README style): fixed title size for every pad, title centred over the frame just above it;
  // left margin 0.12, right margin 0.01
  const double padL = 0.12, padR = 0.01, padT = 0.08;
  gStyle->SetTitleFontSize(0.042);
  gStyle->SetTitleBorderSize(0);
  gStyle->SetTitleFillColor(0);
  gStyle->SetTitleStyle(0);
  gStyle->SetTitleAlign(21);
  gStyle->SetTitleX(padL + 0.5 * (1 - padL - padR));
  gStyle->SetTitleY(1 - padT + 0.01);
  auto styleCanvas = [&](TCanvas &cv, int n)
  {
    for (int i = 1; i <= n; ++i)
    {
      auto *pd = cv.cd(i);
      pd->SetLeftMargin(padL);
      pd->SetRightMargin(padR);
      pd->SetTopMargin(padT);
    }
  };
  std::vector<TGraphErrors *> etaGraphs;  // peak vs |eta|, also drawn alone after the page
  {
    TCanvas c("c2", "", 1300, 650);
    c.Divide(2, 1);
    styleCanvas(c, 2);
    const double pb[6] = {0.3, 0.35, 0.4, 0.45, 0.5, 0.6};
    auto *gR = new TGraphErrors(), *gC = new TGraphErrors(), *gRl = new TGraphErrors(), *gCl = new TGraphErrors();
    std::printf("corrClosure %s: pions, two-sided Gaussian (sigma_lo/mu, sigma_hi/mu) raw -> corrected:\n", label);
    for (int i = 0; i < 5; ++i)
    {
      for (int k = 0; k < nK; ++k)
      {
        TH1D h(Form("hp%d%d", i, k), "", 400, 0, 800);
        ch.Draw(Form("%s>>hp%d%d", var(k), i, k), Form("%s&&p>%g&&p<%g", base.c_str(), pb[i], pb[i + 1]), "goff");
        double mu, emu, sl, sh;
        if (!peak(h, mu, emu, sl, sh)) continue;
        const double pm = 0.5 * (pb[i] + pb[i + 1]);
        if (k < 2)
        {
          (k ? gC : gR)->SetPoint((k ? gC : gR)->GetN(), pm, sh / mu);
          (k ? gCl : gRl)->SetPoint((k ? gCl : gRl)->GetN(), pm, sl / mu);
        }
        std::printf("   p %.2f-%.2f: %s %.3f / %.3f (N %.0f)\n", pb[i], pb[i + 1], k == 0 ? "raw         " : k == 1 ? "cluster map " : "+ track-lvl ", sl / mu, sh / mu, h.GetEntries());
      }
    }
    c.cd(1);
    auto *fr = new TH1D("f2", Form("%s pions: width / peak;p (GeV/c);#sigma/#mu", label), 10, 0.28, 0.62);
    fr->SetMinimum(0.1);
    fr->SetMaximum(0.32);
    fr->Draw();
    keep.push_back(fr);
    int ii = 0;
    for (auto *g : {gR, gC, gRl, gCl})
    {
      g->SetMarkerStyle(ii < 2 ? 20 : 24);
      g->SetMarkerColor(ii % 2 ? colA : colB);
      g->SetLineColor(g->GetMarkerColor());
      g->Draw("PL same");
      keep.push_back(g);
      ++ii;
    }
    tl.DrawLatex(0.16, 0.15, "full: #sigma_{hi}/#mu,  open: #sigma_{lo}/#mu");
    // peak vs |eta| (pions 0.35-0.5), each relative to its own all-eta peak: the goal is a flat line at 1
    c.cd(2);
    std::vector<TGraphErrors *> ge;
    double ymax = 1, ymin = 1;
    for (int k = 0; k < nK; ++k)
    {
      TH1D ha(Form("ha%d", k), "", 400, 0, 800);
      ch.Draw(Form("%s>>ha%d", var(k), k), (base + "&&p>0.35&&p<0.5").c_str(), "goff");
      double m0, e, sl, sh;
      // values (dedx-like, p-window) and |eta| for the windowed-mean estimator
      std::vector<double> vv, ve;
      {
        const Long64_t nv = ch.Draw(Form("%s:abs(eta)", var(k)), (base + "&&p>0.35&&p<0.5").c_str(), "goff");
        vv.assign(ch.GetV1(), ch.GetV1() + nv);
        ve.assign(ch.GetV2(), ch.GetV2() + nv);
      }
      auto *g = new TGraphErrors();
      ge.push_back(g);
      keep.push_back(g);
      if (!peak(ha, m0, e, sl, sh) || !wmean(vv, m0, 0.15, m0, e)) continue;
      for (int ie = 0; ie < 5; ++ie)
      {
        std::vector<double> vb;
        for (size_t j = 0; j < vv.size(); ++j)
          if (ve[j] > 0.2 * ie && ve[j] < 0.2 * ie + 0.2) vb.push_back(vv[j]);
        double m, em;
        if (!wmean(vb, m0, 0.15, m, em)) continue;
        g->SetPoint(g->GetN(), 0.2 * ie + 0.1, m / m0);
        g->SetPointError(g->GetN() - 1, 0, em / m0);
        std::printf("corrClosure %s: eta-panel %s |eta| %.1f-%.1f peak/all %.4f +- %.4f\n", label, var(k), 0.2 * ie, 0.2 * ie + 0.2, m / m0, em / m0);
        ymax = std::max(ymax, m / m0 + em / m0);
        ymin = std::min(ymin, m / m0 - em / m0);
      }
      g->SetMarkerStyle(20);
      g->SetMarkerColor(k == 0 ? colB : k == 1 ? colA : kAzure + 2);
      g->SetLineColor(g->GetMarkerColor());
    }
    auto *fe = new TH1D("fe", Form("%s pions 0.35-0.5 GeV/c: peak vs |#eta|;|#eta|;peak / peak(all |#eta|)", label), 10, 0, 1);  // peak = windowed mean (+-15%)
    fe->SetMaximum(1.05 * ymax);
    fe->SetMinimum(ymin - 0.05 * ymax);
    fe->Draw();
    keep.push_back(fe);
    auto *l1 = new TLine(0, 1, 1, 1);
    l1->SetLineColor(kGray + 1);
    l1->SetLineWidth(2);
    l1->Draw();
    keep.push_back(l1);
    for (auto *g : ge)
      if (g->GetN()) g->Draw("PL same");
    etaGraphs = ge;
    auto *lg = mkLeg(0.15, 0.76, 0.45, 0.88);
    lg->AddEntry(ge[0], "before (raw)", "lp");
    lg->AddEntry(ge[1], "after (corrected)", "lp");
    if (nK > 2)
    {
      lg->SetY1NDC(0.71);
      lg->AddEntry(ge[2], "after + track-level stage", "lp");
      lg->SetX2NDC(0.55);
    }
    lg->Draw();
    page(c);
  }
  // the same peak-vs-|eta| graphs alone, for the README: one frame, large points, provenance label
  if (!etaGraphs.empty())
  {
    TCanvas c("c2b", "", 900, 750);
    c.SetLeftMargin(0.15);
    c.SetRightMargin(0.03);
    c.SetTopMargin(0.04);
    c.SetBottomMargin(0.13);
    double ymax = 1, ymin = 1;
    for (auto *g : etaGraphs)
      for (int i = 0; i < g->GetN(); ++i)
      {
        ymax = std::max(ymax, g->GetY()[i] + g->GetEY()[i]);
        ymin = std::min(ymin, g->GetY()[i] - g->GetEY()[i]);
      }
    auto *fr = new TH1D("fe2", ";|#eta|;pion peak / peak at all |#eta|", 10, 0, 1);
    keep.push_back(fr);
    fr->SetMaximum(std::max(1.25, ymax + 0.02));
    fr->SetMinimum(ymin - 0.08 * (ymax - ymin));
    for (auto *ax : {fr->GetXaxis(), fr->GetYaxis()})
    {
      ax->SetTitleSize(0.055);
      ax->SetLabelSize(0.048);
    }
    fr->GetYaxis()->SetTitleOffset(1.3);
    fr->GetXaxis()->SetTitleOffset(1.0);
    fr->Draw();
    auto *l1 = new TLine(0, 1, 1, 1);
    l1->SetLineColor(kGray + 1);
    l1->SetLineWidth(2);
    l1->Draw();
    keep.push_back(l1);
    const char *names[3] = {"before correction", "cluster map", "cluster map and R(|#eta|)"};
    auto *lg2 = new TLegend(0.19, 0.70, 0.658, 0.83);
    lg2->SetBorderSize(1);
    lg2->SetFillStyle(0);
    lg2->SetTextFont(42);
    lg2->SetTextSize(0.045);
    for (size_t k = 0; k < etaGraphs.size(); ++k)
    {
      auto *g = etaGraphs[k];
      if (!g->GetN()) continue;
      g->SetMarkerSize(1.8);
      g->SetLineWidth(2);
      g->Draw("PL same");
      lg2->AddEntry(g, names[k], "lp");
    }
    lg2->SetY1NDC(0.83 - 0.06 * lg2->GetNRows());
    lg2->SetY2NDC(0.83);
    lg2->Draw();
    TLatex pv;
    pv.SetNDC();
    pv.SetTextFont(42);
    pv.SetTextSize(0.042);
    pv.SetTextAlign(13);
    pv.DrawLatex(0.19, 0.935, label);
    pv.DrawLatex(0.19, 0.885, "pions, 0.35 < p < 0.50 GeV/c");
    page(c);
  }
  {
    // before / after dE/dx projections per species: dE/dx divided by the species band centre mu_s(p) (gates file:
    // allows wide p windows), then each histogram scaled to its own peak position
    TFile fg(gates);
    TCanvas c("c3", "", 1800, 650);
    c.Divide(3, 1);
    styleCanvas(c, 3);
    std::vector<std::pair<TH1D *, TLine *>> linY(3, {nullptr, nullptr});  // for the linear-y copy of this page
    struct SpOut
    {
      TH1D *h[2] = {nullptr, nullptr};
      double w[2][2] = {{0, 0}, {0, 0}};
      size_t n = 0;
    };
    SpOut spOut[3];  // for the one-species-per-page versions
    struct Sp
    {
      const char *name, *band, *pcut;
      double lo, hi;  // window in dedx / mu_s (raw) selecting the species
    };
    // windows keep the neighbouring species out (kaons ~10% of pions, so the pion window is p < 0.45 GeV/c)
    const Sp sp[3] = {{"#pi^{#pm}, 0.30-0.45 GeV/c", "pi_band", "p>0.30&&p<0.45", 0.4, 1.7},
                      {"K^{#pm}, 0.20-0.40 GeV/c", "K_band", "p>0.20&&p<0.40", 0.8, 1.6},
                      {"p, #bar{p}, 0.40-0.80 GeV/c", "p_band", "p>0.40&&p<0.80", 0.65, 1.8}};
    for (int s = 0; s < 3; ++s)
    {
      c.cd(s + 1);
      gPad->SetLogy();
      auto *band = (TF1 *) fg.Get(sp[s].band);
      if (!band) continue;
      // per-seed ratio r = dedx / mu_s(p), raw and corrected. A seed is taken if raw OR corrected is inside the window
      // (selecting on one of them only would give that one a hard edge and the other smeared tails); the plot is
      // restricted to the window.
      std::vector<double> r[2];
      const Long64_t n = ch.Draw("dedx:dedxc:p", (base + "&&" + sp[s].pcut).c_str(), "goff");
      for (Long64_t i = 0; i < n; ++i)
      {
        const double mu = band->Eval(ch.GetV3()[i]);
        const double rr = ch.GetV1()[i] / mu, rc = ch.GetV2()[i] / mu;
        const bool inR = rr > sp[s].lo && rr < sp[s].hi, inC = rc > sp[s].lo && rc < sp[s].hi;
        if (!inR && !inC) continue;
        r[0].push_back(rr);
        r[1].push_back(rc);
      }
      double w[2][2] = {{0, 0}, {0, 0}};
      TH1D *hh[2] = {nullptr, nullptr};
      for (int k = 0; k < 2; ++k)
      {
        TH1D tmp(Form("tp%d%d", s, k), "", s == 1 ? 60 : 150, 0, 3);
        for (double v : r[k]) tmp.Fill(v);
        double m, em, sl, sh;
        const bool fitted = peak(tmp, m, em, sl, sh, 30) && sl < 0.4 * m && sh < 0.4 * m;
        if (!fitted && s == 1)
        {
          m = 1;  // kaons: show the projection even without a usable peak fit
          sl = sh = 0;
        }
        else if (!fitted)
        {
          std::printf("corrClosure %s: %s %s: peak fit failed (%zu tracks)\n", label, sp[s].name, k ? "after" : "before", r[k].size());
          continue;
        }
        auto *h = new TH1D(Form("hs%d%d", s, k), Form("%s %s;dE/dx / peak;tracks", label, sp[s].name), s == 1 ? 50 : 100, 0.3, 2.3);
        for (double v : r[k]) h->Fill(v / m);
        h->SetLineColor(k ? colA : colB);
        h->SetLineWidth(2);
        hh[k] = h;
        keep.push_back(h);
        w[k][0] = sl / m;
        w[k][1] = sh / m;
      }
      if (!hh[0] || !hh[1]) continue;
      spOut[s].h[0] = hh[0];
      spOut[s].h[1] = hh[1];
      std::copy(&w[0][0], &w[0][0] + 4, &spOut[s].w[0][0]);
      spOut[s].n = r[0].size();
      hh[0]->SetMaximum(30 * std::max(hh[0]->GetMaximum(), hh[1]->GetMaximum()));  // room for the legend above the peak
      hh[0]->SetMinimum(0.5);
      hh[0]->GetXaxis()->SetRangeUser(sp[s].lo, sp[s].hi);
      hh[0]->Draw("hist");
      auto *lx = new TLine(1, hh[0]->GetMinimum(), 1, hh[0]->GetMaximum());
      lx->SetLineColor(kGray + 1);
      lx->SetLineWidth(2);
      lx->Draw();
      keep.push_back(lx);
      linY[s] = {hh[0], lx};
      hh[0]->Draw("hist same");
      hh[1]->Draw("hist same");
      auto *lg = mkLeg(0.46, 0.74, 0.89, 0.89);
      if (w[0][0] > 0 && w[1][0] > 0)
      {
        lg->SetHeader("#sigma_{lo}/#mu, #sigma_{hi}/#mu");
        lg->AddEntry(hh[0], Form("before  %.3f, %.3f", w[0][0], w[0][1]), "l");
        lg->AddEntry(hh[1], Form("after    %.3f, %.3f", w[1][0], w[1][1]), "l");
      }
      else
      {
        lg->SetY1NDC(0.79);
        lg->AddEntry(hh[0], "before", "l");
        lg->AddEntry(hh[1], "after", "l");
        tl.DrawLatex(0.15, 0.30, Form("%zu candidates: too few for a width fit", r[0].size()));
        tl.DrawLatex(0.15, 0.25, "(pion tail dominates; needs a full run)");
      }
      lg->Draw();
      std::printf("corrClosure %s: %s (%zu tracks) sigma_lo/mu, sigma_hi/mu before %.3f, %.3f -> after %.3f, %.3f\n", label, sp[s].name, r[0].size(), w[0][0], w[0][1],
                  w[1][0], w[1][1]);
    }
    page(c);
    // same page, linear y (headroom for the legend above the peak)
    for (int s = 0; s < 3; ++s)
    {
      if (!linY[s].first) continue;
      auto *pad = c.cd(s + 1);
      pad->SetLogy(0);
      const double top = linY[s].first->GetMaximum() / 30.;  // the peak height (log page used 30 x peak)
      linY[s].first->SetMaximum(1.45 * top);
      linY[s].first->SetMinimum(0);
      linY[s].second->SetY1(0);
      linY[s].second->SetY2(1.45 * top);
      pad->Modified();
    }
    c.Update();
    page(c);
    // one species per page, linear y, in the style of the |eta| page (same canvas size and text sizes)
    const char *spSym[3] = {"#pi", "K", "p"};
    const std::string lab(label);
    const std::string sysRun = lab.rfind("O+O", 0) == 0 ? "O+O Run3" : "p+p Run3";
    for (int s = 0; s < 3; ++s)
    {
      if (!spOut[s].h[0]) continue;
      TCanvas cs(Form("c4_%d", s), "", 900, 750);
      cs.SetMargin(0.15, 0.03, 0.13, 0.12);
      TH1D *h0 = (TH1D *) spOut[s].h[0]->Clone(Form("hs1p%d0", s)), *h1 = (TH1D *) spOut[s].h[1]->Clone(Form("hs1p%d1", s));
      keep.push_back(h0);
      keep.push_back(h1);
      const double top = std::max(h0->GetMaximum(), h1->GetMaximum());
      const double yTop = 0.60 * 1.6 * top;  // (top: the maximum the histogram carries from the pages above)
      h0->SetMaximum(yTop);
      h0->SetMinimum(0);
      h0->GetXaxis()->SetRangeUser(sp[s].lo, sp[s].hi);
      for (TAxis *a : {h0->GetXaxis(), h0->GetYaxis()})
      {
        a->SetTitleSize(0.05);
        a->SetLabelSize(0.045);
      }
      h0->GetXaxis()->SetTitleOffset(1.1);
      h0->GetYaxis()->SetTitleOffset(1.45);
      h0->GetYaxis()->SetMaxDigits(4);
      gStyle->SetTitleFontSize(0.045);
      gStyle->SetTitleX(0.56);
      gStyle->SetTitleY(0.895);  // bottom of the title just above the frame (top margin 0.12)
      gStyle->SetTitleAlign(21);
      gStyle->SetTitleH(0.045);
      // y: tracks of the closure sample (a few segments of one run) per bin
      h0->GetYaxis()->SetTitle(Form("tracks / %.2f", h0->GetXaxis()->GetBinWidth(1)));
      h0->Draw("hist");
      auto *lx = new TLine(1, 0, 1, yTop);
      lx->SetLineColor(kGray + 1);
      lx->SetLineWidth(2);
      lx->Draw();
      keep.push_back(lx);
      h0->Draw("hist same");
      h1->Draw("hist same");
      auto *lg = new TLegend(0.58, 0.67, 0.95, 0.86);
      lg->SetBorderSize(1);
      lg->SetLineColor(kBlack);
      lg->SetLineWidth(1);
      lg->SetFillStyle(0);
      lg->SetTextSize(0.042);
      lg->SetMargin(0.22);
      keep.push_back(lg);
      if (spOut[s].w[0][0] > 0 && spOut[s].w[1][0] > 0)
      {
        lg->SetHeader("#sigma_{lo}/#mu,  #sigma_{hi}/#mu");
        lg->AddEntry(h0, Form("before  %.3f, %.3f", spOut[s].w[0][0], spOut[s].w[0][1]), "l");
        lg->AddEntry(h1, Form("after    %.3f, %.3f", spOut[s].w[1][0], spOut[s].w[1][1]), "l");
      }
      else
      {
        lg->SetY1NDC(0.73);
        lg->AddEntry(h0, "before", "l");
        lg->AddEntry(h1, "after", "l");
      }
      lg->Draw();
      TLatex big;
      big.SetNDC();
      big.SetTextFont(42);
      big.SetTextAlign(13);
      big.SetTextSize(0.09);
      big.DrawLatex(0.19, 0.855, spSym[s]);
      big.SetTextSize(0.042);
      big.DrawLatex(0.19, 0.75, sysRun.c_str());
      if (!(spOut[s].w[0][0] > 0 && spOut[s].w[1][0] > 0))
      {
        big.SetTextSize(0.035);
        big.DrawLatex(0.19, 0.69, Form("%zu candidates: too few for a width fit", spOut[s].n));
      }
      page(cs);
    }
  }
  std::string cmd = "gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=" + std::string(pdf);
  for (auto &e : pages) cmd += " " + e;
  for (auto &e : pages) cmd += " && rm -f " + e;
  gSystem->Exec(cmd.c_str());
  std::printf("corrClosure: wrote %s\n", pdf);
}
