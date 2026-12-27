// [hf-p007] ksfit.C: fit the KSR histograms (Gaussian + quadratic, 0.40-0.60), mu/sigma fixed per (class, cut) to the all-run sum.
#include <TH1D.h>
#include <TF1.h>
#include <fstream>
#include <sstream>
#include <map>
void ksfit(const char* in, const char* out) {
  std::map<std::string, std::map<int, TH1D*>> H; std::map<std::string, TH1D*> A; std::ifstream f(in); std::string l;
  while (std::getline(f, l)) { std::istringstream ss(l); std::string t, e, c, bar; int r; ss >> t >> r >> e >> c >> bar; const std::string k = e + "_" + c;
    TH1D* h = new TH1D(Form("h%s%d", k.c_str(), r), "", 100, 0.40, 0.60); h->SetDirectory(nullptr); double x; for (int b = 1; b <= 100; b++) { ss >> x; h->SetBinContent(b, x); h->SetBinError(b, sqrt(std::max(x, 1.0))); }
    H[k][r] = h; if (!A.count(k)) { A[k] = (TH1D*) h->Clone(("A" + k).c_str()); A[k]->SetDirectory(nullptr); } else A[k]->Add(h); }
  FILE* fo = fopen(out, "w");
  for (auto& [k, a] : A) { TF1 g("g", "[0]*0.002/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-0.5)+[5]*(x-0.5)^2", 0.42, 0.58); g.SetParameters(a->Integral() * 0.3, 0.497, 0.006, a->GetBinContent(5), 0, 0); g.SetParLimits(2, 0.002, 0.02); a->Fit(&g, "QRN0"); a->Fit(&g, "QRN0");
    const double mu = g.GetParameter(1), s = g.GetParameter(2); fprintf(fo, "KSFIT %s all N %.0f %.0f mu %.4f s %.4f\n", k.c_str(), g.GetParameter(0), g.GetParError(0), mu, s);
    for (auto& [r, h] : H[k]) { TF1 q("q", "[0]*0.002/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-0.5)+[5]*(x-0.5)^2", 0.42, 0.58); q.SetParameters(h->Integral() * 0.3, mu, s, h->GetBinContent(5), 0, 0); q.FixParameter(1, mu); q.FixParameter(2, s);
      h->Fit(&q, "QRN0"); h->Fit(&q, "QRN0"); fprintf(fo, "KSFIT %s %d N %.1f %.1f\n", k.c_str(), r, q.GetParameter(0), q.GetParError(0)); } }
  fclose(fo); }
