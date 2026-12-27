// [hf-p007] ksfit3.C (2026-12-26; user "yes" to K0S data ratios with free widths): ksfit.C plus a second fit of every run with free mean and width.
// Reason: the K0S peak is wider in the high-rate runs than the all-run width, so a per-run fit with the all-run width loses part of their yield.
// Input: KSR histogram lines of ksrate2.C (100 bins of 2 MeV, 0.40-0.60). Fit: Gaussian + quadratic, 0.42-0.58, chi2, errors sqrt(max(n, 1)).
// Output file 1 (same lines as ksfit.C, for an identity check against ksfit2.txt): KSFIT <class>_<cut> all N .. mu .. s .. | KSFIT <class>_<cut> <run> N <N> <err>
// Output file 2: KSFREE <class>_<cut> <run> N <N> <err> mu <mu> <err> s <s> <err> chi2 <chi2> <ndf> ok <0|1> fixedN <N> <err>
//   free fit: start from the fixed fit, mean within +-3 MeV of the all-run mean, width within 0.5-2 x the all-run width;
//   ok = fit converged, mean and width off these limits, N / error >= 3.5.  KSFREEALL <class>_<cut> N .. mu .. s .. chi2 .. ndf (all-run fit)
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <fstream>
#include <sstream>
#include <map>
#include <string>
#include <cmath>
void ksfit3(const char* in, const char* outfixed, const char* outfree) {
  std::map<std::string, std::map<int, TH1D*>> H; std::map<std::string, TH1D*> A; std::ifstream f(in); std::string l;
  while (std::getline(f, l)) { std::istringstream ss(l); std::string t, e, c, bar; int r; ss >> t >> r >> e >> c >> bar; const std::string k = e + "_" + c;
    TH1D* h = new TH1D(Form("h%s%d", k.c_str(), r), "", 100, 0.40, 0.60); h->SetDirectory(nullptr); double x; for (int b = 1; b <= 100; b++) { ss >> x; h->SetBinContent(b, x); h->SetBinError(b, sqrt(std::max(x, 1.0))); }
    H[k][r] = h; if (!A.count(k)) { A[k] = (TH1D*) h->Clone(("A" + k).c_str()); A[k]->SetDirectory(nullptr); } else A[k]->Add(h); }
  FILE* fo = fopen(outfixed, "w"); FILE* ff = fopen(outfree, "w"); const char* FM = "[0]*0.002/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-0.5)+[5]*(x-0.5)^2";
  for (auto& [k, a] : A) { TF1 g("g", FM, 0.42, 0.58); g.SetParameters(a->Integral() * 0.3, 0.497, 0.006, a->GetBinContent(5), 0, 0); g.SetParLimits(2, 0.002, 0.02); a->Fit(&g, "QRN0"); a->Fit(&g, "QRN0");
    const double mu = g.GetParameter(1), s = g.GetParameter(2); fprintf(fo, "KSFIT %s all N %.0f %.0f mu %.4f s %.4f\n", k.c_str(), g.GetParameter(0), g.GetParError(0), mu, s);
    fprintf(ff, "KSFREEALL %s N %.0f %.0f mu %.4f s %.4f chi2 %.1f %d\n", k.c_str(), g.GetParameter(0), g.GetParError(0), mu, s, g.GetChisquare(), g.GetNDF());
    for (auto& [r, h] : H[k]) { TF1 q("q", FM, 0.42, 0.58); q.SetParameters(h->Integral() * 0.3, mu, s, h->GetBinContent(5), 0, 0); q.FixParameter(1, mu); q.FixParameter(2, s);
      h->Fit(&q, "QRN0"); h->Fit(&q, "QRN0"); fprintf(fo, "KSFIT %s %d N %.1f %.1f\n", k.c_str(), r, q.GetParameter(0), q.GetParError(0));
      TF1 w("w", FM, 0.42, 0.58); w.SetParameters(std::max(q.GetParameter(0), 1.), mu, s, q.GetParameter(3), q.GetParameter(4), q.GetParameter(5)); w.SetParLimits(1, mu - 0.003, mu + 0.003); w.SetParLimits(2, 0.5 * s, 2 * s);
      h->Fit(&w, "QRN0"); TFitResultPtr fr = h->Fit(&w, "QRN0S");
      const bool ok = (int) fr == 0 && fabs(w.GetParameter(1) - mu) < 0.00297 && w.GetParameter(2) > 0.505 * s && w.GetParameter(2) < 1.98 * s && w.GetParError(0) > 0 && w.GetParameter(0) / w.GetParError(0) >= 3.5;
      fprintf(ff, "KSFREE %s %d N %.1f %.1f mu %.4f %.4f s %.4f %.4f chi2 %.1f %d ok %d fixedN %.1f %.1f\n", k.c_str(), r, w.GetParameter(0), w.GetParError(0), w.GetParameter(1) * 1e3, w.GetParError(1) * 1e3, w.GetParameter(2) * 1e3, w.GetParError(2) * 1e3,
              w.GetChisquare(), w.GetNDF(), (int) ok, q.GetParameter(0), q.GetParError(0)); } }
  fclose(fo); fclose(ff); }
