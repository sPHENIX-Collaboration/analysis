// fig_nosi_rate.C: no-Si fraction (v16) (a) vs the instantaneous MBD N&S rate (GL1 scaler, data only; sim jet-sample
// values as reference lines) for selected jets; (b) vs z_MBD for raw jets >= 10 GeV in every triggered event, i.e.
// before the vertex selection, data vs sim.
// h16_rate: x rate [kHz], y c16 = (role * 4 + pT bin) * 2 + si. h16_preMbdZ: x z_MBD (-249 = no MBD vertex), y raw pT
// bin, z si. h16_preSel: x raw pT, y event status (1 = |z_MBD| > cut), z si.
// root -l -b -q 'fig_nosi_rate.C+'
#include "fig_mbnosi_common.h"

#include <TBox.h>

using namespace mbns;

void fig_nosi_rate()
{
  note::setStyle();
  Set S = open(kV16);

  // ---- (a) rate
  auto *hr = (TH2 *) get(S, 0, "h16_rate");
  auto *hev = get(S, 0, "h16_evRate");
  printf("[rate] selected events: mean MBD N&S rate %.0f kHz, rms %.0f\n", hev->GetMean(), hev->GetRMS());
  const std::vector<std::vector<int>> pbs = {{0}, {1, 2, 3}};
  TH1D *fr[2];
  for (int k = 0; k < 2; k++)
  {
    std::vector<int> a, b;
    for (int p : pbs[k]) a.push_back(p * 2), b.push_back(p * 2), b.push_back(p * 2 + 1);
    auto *na = P(hr, a), *nb = P(hr, b);
    na->Rebin(10);
    nb->Rebin(10);  // 40 kHz
    fr[k] = frac(na, nb);
    for (int i = 1; i <= fr[k]->GetNbinsX(); i++)
      if (nb->GetBinContent(i) < 200)
        fr[k]->SetBinContent(i, 0), fr[k]->SetBinError(i, 0);
      else
        printf("[rate] %s rate %3.0f-%3.0f kHz: jets %5.0f noSi %.3f +- %.3f\n", k ? "raw>=15" : "raw10-15", nb->GetBinLowEdge(i), nb->GetBinLowEdge(i + 1), nb->GetBinContent(i), fr[k]->GetBinContent(i), fr[k]->GetBinError(i));
  }
  // sim jet-sample reference (selected jets, from h16_tpcN: one fill per jet, cone status all = y bin 4)
  double simRef[2], dataRef[2];
  for (int sim = 0; sim < 2; sim++)
  {
    auto *t = (TH3 *) get(S, sim, "h16_tpcN");
    for (int k = 0; k < 2; k++)
    {
      std::vector<int> a, b;
      for (int p : pbs[k]) a.push_back(p * 2), b.push_back(p * 2), b.push_back(p * 2 + 1);
      const double r = I3(t, a, 0, -1, 4, 4) / I3(t, b, 0, -1, 4, 4);
      (sim ? simRef : dataRef)[k] = r;
      printf("[ref] %s %s: noSi %.3f\n", sim ? "sim jets" : "data", k ? "raw>=15" : "raw10-15", r);
    }
  }
  // bunch flatness (all raw pT)
  {
    auto *hb = (TH2 *) get(S, 0, "h16_bunch");
    std::vector<int> a, b;
    for (int p = 0; p < 4; p++) a.push_back(p * 2), b.push_back(p * 2), b.push_back(p * 2 + 1);
    auto *f = frac(P(hb, a), P(hb, b));
    auto *nb = P(hb, b);
    double s = 0, s2 = 0, n = 0, e2 = 0;
    for (int i = 1; i <= f->GetNbinsX(); i++)
      if (nb->GetBinContent(i) >= 100) s += f->GetBinContent(i), s2 += f->GetBinContent(i) * f->GetBinContent(i), e2 += f->GetBinError(i) * f->GetBinError(i), n++;
    printf("[bunch] %0.f bunches: mean %.3f rms %.3f, mean stat err %.3f\n", n, s / n, std::sqrt(s2 / n - s * s / n / n), std::sqrt(e2 / n));
  }

  // ---- (b) z_MBD before the vertex selection
  TH1D *fz[3];
  for (int w = 0; w < 3; w++)
  {
    auto *h = (TH3 *) get(S, w, "h16_preMbdZ");
    auto *a = P(h, {0}, 'x', 1, 4), *b = P(h, {0, 1}, 'x', 1, 4);
    a->Rebin(2);
    b->Rebin(2);  // 10 cm
    fz[w] = frac(a, b);
    for (int i = 1; i <= fz[w]->GetNbinsX(); i++)
      if (b->GetBinContent(i) < 1e-3 * b->Integral() || neff(b, i) < 10) fz[w]->SetBinContent(i, 0), fz[w]->SetBinError(i, 0);
    printf("[zmbd] %-12s:", w == 0 ? "data" : (w == 1 ? "sim jets" : "sim jets+MB"));
    for (double zc : {-249., -100., -50., -25., -15., -5., 5., 15., 25., 50., 100.})
    {
      const int i = fz[w]->FindFixBin(zc);
      printf(" [%.0f,%.0f) %.2f+-%.2f", fz[w]->GetBinLowEdge(i), fz[w]->GetBinLowEdge(i + 1), fz[w]->GetBinContent(i), fz[w]->GetBinError(i));
    }
    printf("\n");
    auto *ps = (TH3 *) get(S, w, "h16_preSel");
    const char *stN[6] = {"no MBD vtx", "|zMBD|>cut", "no trk vtx", "vtx-MBD mismatch", "|zvtx|>cut", "selected"};
    const double tot = I3(ps, {0, 1});
    for (int s = 0; s < 6; s++)
    {
      const double na = I3(ps, {0}, 0, -1, s + 1, s + 1), nb = I3(ps, {0, 1}, 0, -1, s + 1, s + 1);
      printf("   [preSel] %-18s share %.3f noSi %.3f\n", stN[s], nb / tot, nb > 0 ? na / nb : 0);
    }
  }

  auto *c = note::canvas("c", 2, 1);
  c->cd(1);
  auto *fa = frame(";MBD N&S rate [kHz];Fraction of jets without a crossing-0 Si seed", 150, 600, 0, 0.55);
  fa->GetXaxis()->SetNdivisions(505);
  fa->Draw("axis");
  const int rA[2] = {note::kData, note::kAlt1};
  TGraphErrors *ga[2];
  for (int k = 0; k < 2; k++)
  {
    ga[k] = note::style(graph(fr[k], k ? 3 : -3, false, 0, 150, 600), rA[k]);
    ga[k]->Draw("p same");
  }
  TLine ln;
  ln.SetLineWidth(3);
  ln.SetLineColor(note::colour(note::kSim));
  ln.SetLineStyle(2);
  ln.DrawLine(150, simRef[0], 600, simRef[0]);
  auto *lref = new TLine();  // legend stand-ins
  lref->SetLineWidth(3);
  lref->SetLineColor(note::colour(note::kSim));
  lref->SetLineStyle(2);
  auto *lref2 = (TLine *) lref->Clone();
  lref2->SetLineStyle(3);
    ln.SetLineStyle(3);
    ln.DrawLine(150, simRef[1], 600, simRef[1]);
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "selected jets, |#it{z}_{vtx}| < 10 cm");
  auto *la = note::legend(0.20, 0.555, 0.90, 0.735);
  la->AddEntry(ga[0], "Data, #it{p}_{T}^{raw} = 10-15 GeV", "p");
  la->AddEntry(ga[1], "Data, #it{p}_{T}^{raw} #geq 15 GeV", "p");
  la->AddEntry(lref, "Sim (PYTHIA8 jets), 10-15 GeV", "l");
  la->AddEntry(lref2, "Sim (PYTHIA8 jets), #geq 15 GeV", "l");
  la->SetTextSize(0.038);
  la->Draw();
  text(0.92, 0.88, "(a)", 0.05, 31);

  c->cd(2);
  auto *fb = frame(";#it{z}_{MBD} [cm];Fraction of jets without a crossing-0 Si seed", -150, 150, 0, 1.25);
  fb->GetXaxis()->SetNdivisions(506);
  fb->Draw("axis");
  auto *bx = new TBox(-10, 0, 10, 1.0);
  bx->SetFillColorAlpha(kGray, 0.5);
  bx->SetLineWidth(0);
  bx->Draw();
  const int rB[3] = {note::kData, note::kSim, note::kSimMB};
  TGraphErrors *gz[3];
  for (int w = 0; w < 2; w++)  // sim jets + MB: printed only (few heavily weighted MB jets)
  {
    gz[w] = note::style(graph(fz[w], w ? 1.2 : -1.2, false, 0, -150, 150), rB[w]);
    gz[w]->Draw("p same");
  }
  fb->Draw("axis same");
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "#it{p}_{T}^{raw} #geq 10 GeV, before vertex selection");
  auto *lb = note::legend(0.20, 0.22, 0.48, 0.40);
  lb->AddEntry(gz[0], "Data", "p");
  lb->AddEntry(gz[1], "Sim (PYTHIA8 jets)", "p");
  lb->AddEntry(bx, "|#it{z}_{MBD}| < 10 cm (selection)", "f");
  lb->Draw();
  text(0.92, 0.88, "(b)", 0.05, 31);
  note::save(c, "fig_nosi_rate");
}
