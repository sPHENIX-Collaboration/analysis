// deriveGates.C (2026-12-16): KFP dE/dx gates on stabilized dE/dx.
//
// Input: hStab (dE/dx vs p, stabilized; gateHists.C, summed). Per p bin and species (pi, K, p) an iterative Gaussian
// around the expected peak gives centre mu(p) and width sigma(p). The starting point is the reference-run peak: the
// stabilized dE/dx sits on the reference runs of the table, where peak = r x (KFP gate-centre curve); r per species is an
// argument (rPi, rK, rP): p+p (golden runs) 0.769 / 0.84 / 0.927 (default), O+O (reference run 82630) 0.6756 / 0.738 / 0.812.
// A bin is used when the fit converges near the start (+-15%) with enough entries and its fit window lies inside the
// histogram (peaks close to the dE/dx range end give truncated fits). mu and sigma/mu are smoothed over
// neighbouring bins; outside the measured range mu follows the shape of the gate-centre curve (scaled to the edge bins)
// and sigma/mu stays at its edge value.
// Gates: lo = mu - nSigma * sigma, hi = mu + nSigma * sigma (per species, vs |p|).
//
// Output (KFP local PID file, explicit gates): TF1 pi_band, K_band, p_band (centres), pi_lo, pi_hi, K_lo, K_hi, p_lo,
// p_hi; TGraphs of the measured mu, sigma; a species is measured only in p bins where its expected peak is at least
// minSep (relative) away from the other species' expected peaks; TNamed "settings". Plus a check PDF (gates over the stabilized and raw dE/dx).
//   root -b -q -l 'deriveGates.C+("gh_sum_pp.root","dedxGates_stabilized_ana591_pp.root",3.0)'
//   root -b -q -l 'deriveGates.C+("gh_sum_oo.root","dedxGates_stabilized_ana591_oo.root",3.0,0.5,"dedxReferenceCurves.root",0.6756,0.738,0.812)'
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TError.h>
#include <TStyle.h>
#include <TSystem.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace gates
{
  struct Pt
  {
    double p, mu, sig;
  };

  bool fitPeak(TH1D &h, double start, double &mu, double &sig)
  {
    mu = start;
    sig = 0.18 * start;
    TF1 f("f", "gaus", 0, 2000);
    for (int i = 0; i < 8; ++i)
    {
      const int b0 = h.FindBin(mu - 1.3 * sig), b1 = h.FindBin(mu + 1.3 * sig);
      if (h.Integral(b0, b1) < 300) return false;
      f.SetParameters(h.GetBinContent(h.FindBin(mu)), mu, sig);
      if (h.Fit(&f, "QN0", "", mu - 1.3 * sig, mu + 1.3 * sig) != 0) return false;
      mu = f.GetParameter(1);
      sig = std::abs(f.GetParameter(2));
      if (!(sig > 0) || std::abs(mu / start - 1) > 0.15) return false;
      if (mu + 1.3 * sig > h.GetXaxis()->GetXmax()) return false;  // fit window must lie inside the histogram
    }
    return true;
  }
}  // namespace gates

void deriveGates(const char *in, const char *out, double nSigma = 3.0, double minSep = 0.5, const char *refCurves = "dedxReferenceCurves.root",
                 double rPi = 0.769, double rK = 0.84, double rP = 0.927)
{
  using namespace gates;
  gErrorIgnoreLevel = kError;
  TFile fg(refCurves);  // expected dE/dx curves g_<sp>_center vs p
  const char *gname[3] = {"g_pi_center", "g_K_center", "g_p_center"};
  const char *sp[3] = {"pi", "K", "p"};
  const double rGold[3] = {rPi, rK, rP};  // start peaks = r x gate-centre curve
  std::array<TGraph *, 3> cen{};
  for (int s = 0; s < 3; ++s)
  {
    cen[s] = (TGraph *) fg.Get(gname[s]);
    if (!cen[s])
    {
      std::printf("deriveGates: no %s in dedxReferenceCurves.root\n", gname[s]);
      return;
    }
  }
  TFile fi(in);
  auto *h = (TH2F *) fi.Get("hStab");
  auto *hr = (TH2F *) fi.Get("hRaw");
  if (!h || !hr) return;

  std::array<std::vector<Pt>, 3> P;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib)
  {
    const double p = h->GetXaxis()->GetBinCenter(ib);
    std::unique_ptr<TH1D> pr(h->ProjectionY("pr", ib, ib));
    pr->SetDirectory(nullptr);
    for (int s = 0; s < 3; ++s)
    {
      // only where this species' expected peak is well separated from the others' (relative distance > minSep)
      const double es = rGold[s] * cen[s]->Eval(p);
      bool sep = true;
      for (int o = 0; o < 3; ++o)
        if (o != s && std::abs(rGold[o] * cen[o]->Eval(p) / es - 1) < minSep) sep = false;
      double mu, sig;
      if (sep && fitPeak(*pr, es, mu, sig)) P[s].push_back({p, mu, sig});
    }
  }

  // smoothing (3-bin running mean of mu and sigma/mu over the measured points) and extension
  std::array<std::vector<Pt>, 3> Q;
  for (int s = 0; s < 3; ++s)
  {
    auto &v = P[s];
    std::printf("deriveGates: %-2s %zu p bins measured", sp[s], v.size());
    if (v.size() < 5)
    {
      std::printf(" - too few, no gate\n");
      continue;
    }
    std::printf(", p %.2f-%.2f GeV/c\n", v.front().p, v.back().p);
    // few measured bins (kaons: separated from pions and protons only at low p): one constant ratio to the curve shape
    const long hw = v.size() < 15 ? (long) v.size() : 2;
    for (size_t i = 0; i < v.size(); ++i)
    {
      double sm = 0, sr = 0;
      int n = 0;
      for (long j = std::max<long>(0, (long) i - hw); j <= std::min<long>((long) v.size() - 1, (long) i + hw); ++j)
      {
        sm += v[j].mu / (rGold[s] * cen[s]->Eval(v[j].p));  // smooth the ratio to the curve (the curve carries the steep shape)
        sr += v[j].sig / v[j].mu;
        ++n;
      }
      Q[s].push_back({v[i].p, sm / n, sr / n});  // mu field = ratio to rGold*curve, sig field = sigma/mu
    }
  }

  auto ratioAt = [&](int s, double p, bool wantSig)
  {
    const auto &q = Q[s];
    if (p <= q.front().p) return wantSig ? q.front().sig : q.front().mu;
    if (p >= q.back().p) return wantSig ? q.back().sig : q.back().mu;
    for (size_t i = 0; i + 1 < q.size(); ++i)
      if (p < q[i + 1].p)
      {
        const double f = (p - q[i].p) / (q[i + 1].p - q[i].p);
        const double a = wantSig ? q[i].sig : q[i].mu, b = wantSig ? q[i + 1].sig : q[i + 1].mu;
        return a + f * (b - a);
      }
    return wantSig ? q.back().sig : q.back().mu;
  };

  TFile fo(out, "RECREATE");
  std::vector<TF1 *> keep;
  for (int s = 0; s < 3; ++s)
  {
    if (Q[s].empty()) continue;
    auto mu = [=](double p) { return ratioAt(s, p, false) * rGold[s] * cen[s]->Eval(p); };
    auto sg = [=](double p) { return ratioAt(s, p, true) * mu(p); };
    for (int k = 0; k < 3; ++k)
    {
      const std::string nm = std::string(sp[s]) + (k == 0 ? "_band" : k == 1 ? "_lo" : "_hi");
      auto *f = new TF1(
          nm.c_str(), [=](double *x, double *) { return k == 0 ? mu(x[0]) : k == 1 ? mu(x[0]) - nSigma * sg(x[0]) : mu(x[0]) + nSigma * sg(x[0]); }, 0.05, 10,
          0);
      f->SetNpx(4000);
      f->Write();
      keep.push_back(f);
    }
    TGraph gm, gs;
    for (auto &pt : P[s])
    {
      gm.SetPoint(gm.GetN(), pt.p, pt.mu);
      gs.SetPoint(gs.GetN(), pt.p, pt.sig / pt.mu);
    }
    gm.Write(Form("meas_mu_%s", sp[s]));
    gs.Write(Form("meas_sigma_over_mu_%s", sp[s]));
  }
  TNamed("settings", Form("stabilized dE/dx (%s); gates = mu +- %.2f sigma per species vs |p|; mu, sigma from Gaussian peak fits per p bin, "
                          "smoothed, extended along the gate-centre curve shape outside the measured range; start r pi/K/p %.4f/%.4f/%.4f",
                          in, nSigma, rPi, rK, rP))
      .Write();
  fo.Close();
  std::printf("deriveGates: wrote %s (n sigma %.2f)\n", out, nSigma);

  // ---- check PDF
  gStyle->SetOptStat(0);
  TCanvas c("c", "", 1400, 600);
  c.Divide(2, 1);
  const std::string pdf = std::string(out).substr(0, std::string(out).size() - 5) + ".pdf";
  TFile fr(out);
  for (int k = 0; k < 2; ++k)
  {
    c.cd(k + 1);
    gPad->SetLogx();
    gPad->SetLogz();
    gPad->SetRightMargin(0.12);
    auto *hh = (TH2F *) (k == 0 ? hr : h)->Clone(Form("hh%d", k));
    hh->SetTitle(k == 0 ? "raw dE/dx (calibrated segments);p (GeV/c);dE/dx" : Form("stabilized dE/dx, new gates (#mu #pm %.1f#sigma);p (GeV/c);dE/dx", nSigma));
    hh->GetYaxis()->SetRangeUser(0, 1500);
    hh->GetXaxis()->SetRangeUser(0.15, 3);
    hh->Draw("colz");
    if (k == 1)
    {
      const int col[3] = {kBlack, kBlue, kRed};
      for (int s = 0; s < 3; ++s)
        for (const char *suf : {"_lo", "_hi", "_band"})
          if (auto *f = (TF1 *) fr.Get(Form("%s%s", sp[s], suf)))
          {
            f->SetLineColor(col[s]);
            f->SetLineWidth(std::string(suf) == "_band" ? 1 : 2);
            f->SetLineStyle(std::string(suf) == "_band" ? 2 : 1);
            f->SetRange(0.15, 3);
            f->DrawCopy("same");
          }
    }
    else
    {
      // present KFP gates: CDB curve x 0.65 x (1 +- 0.4) (pion lower edge: floor 20) = gate-centre x (1 +- 0.4)
      const int col[3] = {kBlack, kBlue, kRed};
      for (int s = 0; s < 3; ++s)
        for (double fr2 : {0.6, 1.4})
        {
          auto *g = new TGraph();
          for (int i = 0; i < 200; ++i)
          {
            const double p = 0.15 * std::pow(20., i / 199.);
            g->SetPoint(i, p, (s == 0 && fr2 < 1) ? 20 : fr2 * cen[s]->Eval(p));
          }
          g->SetLineColor(col[s]);
          g->SetLineWidth(2);
          g->Draw("L same");
        }
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.035);
      t.DrawLatex(0.15, 0.85, "present gates: CDB #times 0.65 #times (1 #pm 0.4)");
    }
  }
  const std::string eps = pdf.substr(0, pdf.size() - 4) + ".eps", png = pdf.substr(0, pdf.size() - 4) + ".png";
  c.Print(eps.c_str());
  c.Print(png.c_str());
  gSystem->Exec(Form("gs -q -dSAFER -dBATCH -dNOPAUSE -dEPSCrop -sDEVICE=pdfwrite -sOutputFile=%s %s && rm -f %s", pdf.c_str(), eps.c_str(), eps.c_str()));
  std::printf("deriveGates: wrote %s\n", pdf.c_str());
}
