// summarizeObs.C - per-run summary of the observer output: dE/dx peaks per segment and per-cluster z-curves.
//
// Seeds (ntpc>=30, |eta|<1), expected curve = KFP gate centre (refCurves: dedxReferenceCurves.root), per segment:
//   r_pi  = peak of dedx/expected_pi, 0.3<p<0.6
//   r_p   = peak of dedx/expected_p,  0.4<p<0.8, 0.55<r<1.6
//   r_pi north (sidefrac>0.9) / south (sidefrac<0.1)
// Per-cluster TH3 (|zc| x cluster value x |tan lambda|, clean pion-like seeds) per side, per segment:
//   z-shape = <cluster value> in |zc|<20 (CM, longest drift) / <cluster value> in 80<|zc|<105 (readout)
//   and the run-summed z-curve per side and |tan lambda| bin, normalised to 80-105 cm.
//
// root -b -q -l 'summarizeObs.C+("/path/dedxobs/79513/obs_*.root","79513","out/")'  -> out/sum_79513.root, line "RUNSUM ..."

#include <TChain.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3F.h>
#include <TKey.h>
#include <TSystem.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace
{
  std::vector<double> fitPeak(TH1D *h, double s0)
  {
    if (h->GetEntries() < 100) return {NAN, NAN, NAN, h->GetEntries()};
    double m = h->GetBinCenter(h->GetMaximumBin());
    double s = s0;
    TF1 g("g", "gaus");
    for (int it = 0; it < 5; ++it)
    {
      g.SetRange(m - s, m + s);
      g.SetParameters(h->GetMaximum(), m, s);
      h->Fit(&g, "QRN0");
      m = g.GetParameter(1);
      s = std::abs(g.GetParameter(2));
      if (!(s > 0) || s > 5 * s0) return {NAN, NAN, NAN, h->GetEntries()};
    }
    return {m, g.GetParError(1), s, h->GetEntries()};
  }

  // mean cluster value (Y) of a TH3 in an x (|zc|) range, all tan lambda (or one z bin = tl)
  std::pair<double, double> meanY(TH3F *h, double zlo, double zhi, int tl = 0)
  {
    const int x1 = h->GetXaxis()->FindBin(zlo + 1e-3), x2 = h->GetXaxis()->FindBin(zhi - 1e-3);
    const int z1 = tl ? tl : 1, z2 = tl ? tl : h->GetNbinsZ();
    std::unique_ptr<TH1D> p(h->ProjectionY("_py", x1, x2, z1, z2));
    p->SetDirectory(nullptr);
    if (p->GetEntries() < 50) return {NAN, NAN};
    return {p->GetMean(), p->GetMeanError()};
  }

  struct Series
  {
    TGraphErrors g;
    void add(double x, double y, double e)
    {
      if (!std::isfinite(y)) return;
      g.SetPoint(g.GetN(), x, y);
      g.SetPointError(g.GetN() - 1, 0, e);
    }
    // weighted mean, RMS of points (in % of mean), and largest step between neighbours
    void stats(double &wm, double &rmsPct) const
    {
      double sw = 0, swx = 0, sx = 0, sxx = 0;
      int n = 0;
      for (int i = 0; i < g.GetN(); ++i)
      {
        const double x = g.GetY()[i], e = g.GetEY()[i];
        if (!(e > 0)) continue;
        sw += 1 / (e * e);
        swx += x / (e * e);
        sx += x;
        sxx += x * x;
        ++n;
      }
      wm = n ? swx / sw : NAN;
      const double m = n ? sx / n : NAN;
      rmsPct = n > 1 ? 100 * std::sqrt(std::max(0., sxx / n - m * m)) / m : NAN;
    }
  };
}  // namespace

void summarizeObs(const char *pattern, const char *tag, const char *outdir, const char *refCurves = "dedxReferenceCurves.root")
{
  TFile fg(refCurves);  // expected dE/dx curves g_<sp>_center vs p
  auto *gPi = (TGraph *) fg.Get("g_pi_center");
  auto *gP = (TGraph *) fg.Get("g_p_center");

  TChain ch("seeds");
  ch.Add(pattern);
  ch.SetBranchStatus("*", false);
  int seg;
  float p, eta, dedx, sidefrac;
  short ntpc;
  for (const char *b : {"seg", "p", "eta", "ntpc", "dedx", "sidefrac"}) ch.SetBranchStatus(b, true);
  ch.SetBranchAddress("seg", &seg);
  ch.SetBranchAddress("p", &p);
  ch.SetBranchAddress("eta", &eta);
  ch.SetBranchAddress("ntpc", &ntpc);
  ch.SetBranchAddress("dedx", &dedx);
  ch.SetBranchAddress("sidefrac", &sidefrac);

  std::map<int, std::map<std::string, std::unique_ptr<TH1D>>> H;
  auto get = [&](int s, const char *nm, int nb, double lo, double hi)
  {
    auto &u = H[s][nm];
    if (!u)
    {
      u = std::make_unique<TH1D>(Form("h_%d_%s", s, nm), "", nb, lo, hi);
      u->SetDirectory(nullptr);
    }
    return u.get();
  };
  const long n = ch.GetEntries();
  for (long i = 0; i < n; ++i)
  {
    ch.GetEntry(i);
    if (ntpc < 30 || std::abs(eta) > 1 || !(dedx > 0)) continue;
    if (p > 0.3 && p < 0.6)
    {
      const double r = dedx / gPi->Eval(p);
      get(seg, "pi", 250, 0, 2.5)->Fill(r);
      if (sidefrac > 0.9) get(seg, "piN", 250, 0, 2.5)->Fill(r);
      if (sidefrac < 0.1) get(seg, "piS", 250, 0, 2.5)->Fill(r);
    }
    if (p > 0.4 && p < 0.8)
    {
      const double r = dedx / gP->Eval(p);
      if (r > 0.55 && r < 1.6) get(seg, "p", 210, 0.55, 1.6)->Fill(r);
    }
  }

  Series sPi, sP, sQ, sN, sS, sZN, sZS;
  std::map<std::string, std::unique_ptr<TH3F>> sum3;  // run-summed TH3 per side
  for (auto &[s, hs] : H)
  {
    auto a = hs.count("pi") ? fitPeak(hs["pi"].get(), 0.15) : std::vector<double>{NAN, NAN};
    auto b = hs.count("p") ? fitPeak(hs["p"].get(), 0.15) : std::vector<double>{NAN, NAN};
    auto c = hs.count("piN") ? fitPeak(hs["piN"].get(), 0.15) : std::vector<double>{NAN, NAN};
    auto d = hs.count("piS") ? fitPeak(hs["piS"].get(), 0.15) : std::vector<double>{NAN, NAN};
    sPi.add(s, a[0], a[1]);
    sP.add(s, b[0], b[1]);
    sN.add(s, c[0], c[1]);
    sS.add(s, d[0], d[1]);
    sQ.add(s, b[0] / a[0], b[0] / a[0] * std::hypot(b[1] / b[0], a[1] / a[0]));
  }

  // per-cluster TH3s, from every file of the pattern
  {
    std::unique_ptr<TChain> files(new TChain("segs"));
    files->Add(pattern);
    for (auto *el : *files->GetListOfFiles())
    {
      std::unique_ptr<TFile> f(TFile::Open(el->GetTitle()));
      if (!f || f->IsZombie()) continue;
      for (auto *k : *f->GetListOfKeys())
      {
        std::string dn = k->GetName();
        if (dn.rfind("seg", 0) != 0 || std::string(((TKey *) k)->GetClassName()) != "TDirectoryFile") continue;
        const int s = std::stoi(dn.substr(3));
        for (const char *side : {"north", "south"})
        {
          auto *h = (TH3F *) f->Get(Form("%s/hPion_%s_seg%d", dn.c_str(), side, s));
          if (!h) continue;
          auto top = meanY(h, 80, 105), cm = meanY(h, 0, 20);
          const double r = cm.first / top.first;
          (std::string(side) == "north" ? sZN : sZS).add(s, r, r * std::hypot(cm.second / cm.first, top.second / top.first));
          auto &u = sum3[side];
          if (!u)
          {
            u.reset((TH3F *) h->Clone(Form("hPionSum_%s", side)));
            u->SetDirectory(nullptr);
          }
          else
            u->Add(h);
        }
      }
    }
  }

  gSystem->mkdir(outdir, true);
  TFile fo(Form("%s/sum_%s.root", outdir, tag), "RECREATE");
  sPi.g.Write("g_rpi");
  sP.g.Write("g_rp");
  sQ.g.Write("g_rp_over_rpi");
  sN.g.Write("g_rpi_north");
  sS.g.Write("g_rpi_south");
  sZN.g.Write("g_zshape_north");
  sZS.g.Write("g_zshape_south");
  // run z-curves: per side, all tan lambda (tl=0) and each tan lambda bin, normalised to 80-105 cm
  for (auto &[side, h] : sum3)
  {
    h->Write();
    const int ntl = h->GetNbinsZ();
    for (int tl = 0; tl <= ntl; ++tl)
    {
      const double ref = meanY(h.get(), 80, 105, tl).first;
      TGraphErrors gz;
      for (int x = 1; x <= h->GetNbinsX(); ++x)
      {
        const double lo = h->GetXaxis()->GetBinLowEdge(x), hi = h->GetXaxis()->GetBinUpEdge(x);
        auto m = meanY(h.get(), lo, hi, tl);
        if (!std::isfinite(m.first)) continue;
        gz.SetPoint(gz.GetN(), 0.5 * (lo + hi), m.first / ref);
        gz.SetPointError(gz.GetN() - 1, 0, m.second / ref);
      }
      gz.Write(Form("g_zcurve_%s_tl%d", side.c_str(), tl));
    }
  }
  fo.Close();

  double m[7], r[7];
  Series *all[7] = {&sPi, &sP, &sQ, &sN, &sS, &sZN, &sZS};
  for (int i = 0; i < 7; ++i) all[i]->stats(m[i], r[i]);
  // RUNSUM run nseg seeds | r_pi rms% | r_p rms% | rp/rpi rms% | north south | zshape N rms% | zshape S rms%
  std::printf("RUNSUM %s %d %ld | %.4f %.2f | %.4f %.2f | %.4f %.2f | %.4f %.4f | %.4f %.2f | %.4f %.2f\n", tag, sPi.g.GetN(), n, m[0], r[0],
              m[1], r[1], m[2], r[2], m[3], m[4], m[5], r[5], m[6], r[6]);
}
