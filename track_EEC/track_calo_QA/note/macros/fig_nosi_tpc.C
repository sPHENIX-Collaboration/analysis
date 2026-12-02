// fig_nosi_tpc.C: TPC seeds (pT > 0.5) in the cone minus the perpendicular cone per no-Si jet (v16).
// (a) distribution in z0 - z_vtx, raw 10-20 GeV, data vs sim jet samples;
// (b) per no-Si jet at |z0 - z_vtx| < 10 cm vs raw pT: all seeds and those paired with a crossing-0 Si candidate (status 2).
// Sim = PYTHIA8 jet samples only (no MB). Classes c16 = (role * 4 + pT bin) * 2 + si (role 0 = all jets).
// h16_tpcDz: x z0 - z_vtx, y region * 3 + status (region 0 cone, 1 perp); h16_tpcN: x n seeds, y region * 4 + status.
// root -l -b -q 'fig_nosi_tpc.C+'
#include "fig_mbnosi_common.h"

using namespace mbns;

namespace
{
int c16(int pb, int si) { return pb * 2 + si; }
std::vector<int> C(int si, std::vector<int> pbs)
{
  std::vector<int> o;
  for (int p : pbs) o.push_back(c16(p, si));
  return o;
}
const char *kPb[4] = {"10-15", "15-20", "20-30", ">=30"};
}  // namespace

void fig_nosi_tpc()
{
  note::setStyle();
  Set S = open(kV16);
  TH3 *tN[2] = {(TH3 *) get(S, 0, "h16_tpcN"), (TH3 *) get(S, 1, "h16_tpcN")};
  TH3 *tDz[2] = {(TH3 *) get(S, 0, "h16_tpcDz"), (TH3 *) get(S, 1, "h16_tpcDz")};
  auto nJ = [&](int sim, std::vector<int> zs) { return I3(tN[sim], zs, 0, -1, 4, 4); };

  // ---- numbers
  // b: per-jet cone - perp at |dz| < 10 and > 10, all statuses and status 2
  TH1D *hb[2][2];  // [sim][all, status 2], 3 pT bins
  for (int sim = 0; sim < 2; sim++)
    for (int k = 0; k < 2; k++)
    {
      hb[sim][k] = new TH1D(Form("hb%d%d", sim, k), "", 3, 0, 3);
      hb[sim][k]->SetDirectory(nullptr);
    }
  for (int sim = 0; sim < 2; sim++)
    for (int si = 0; si < 2; si++)
      for (int pb = 0; pb < 3; pb++)
      {
        auto zs = C(si, {pb});
        const double nj = nJ(sim, zs);
        auto *h = tDz[sim];
        const int b1 = h->GetXaxis()->FindFixBin(-10 + 1e-3), b2 = h->GetXaxis()->FindFixBin(10 - 1e-3);
        const int nx = h->GetNbinsX();
        double in[4], out[4];  // [status 0,1,2, all] cone - perp
        for (int st = 0; st < 3; st++)
        {
          in[st] = (I3(h, zs, b1, b2, st + 1, st + 1) - I3(h, zs, b1, b2, 4 + st, 4 + st)) / nj;
          out[st] = (I3(h, zs, 0, nx + 1, st + 1, st + 1) - I3(h, zs, 0, nx + 1, 4 + st, 4 + st)) / nj - in[st];
        }
        in[3] = in[0] + in[1] + in[2];
        out[3] = out[0] + out[1] + out[2];
        // jets with >= 1 status-2 seed in the cone / perp cone (h16_tpcN y = region * 4 + status)
        auto *pc = P(tN[sim], zs, 'x', 3, 3), *pp = P(tN[sim], zs, 'x', 7, 7);
        const double f2c = pc->Integral(2, pc->GetNbinsX() + 1) / pc->Integral(0, -1), f2p = pp->Integral(2, pp->GetNbinsX() + 1) / pp->Integral(0, -1);
        // mean counts cone - perp from h16_tpcN (status all) as cross-check of plotV16 page
        auto *ac = P(tN[sim], zs, 'x', 4, 4), *ap = P(tN[sim], zs, 'x', 8, 8);
        auto *sc = P(tN[sim], zs, 'x', 3, 3), *sp = P(tN[sim], zs, 'x', 7, 7);
        printf("[tpc] %s %-5s raw %-5s: jets %.4g | cone-perp |dz|<10: all %.2f (st0 %.2f st1 %.2f st2 %.2f) | |dz|>10: all %.2f st2 %.2f | tpcN all %.2f st2 %.2f | >=1 st2 seed cone %.2f perp %.2f\n", sim ? "sim " : "data", si ? "Si" : "noSi",
               kPb[pb], nj, in[3], in[0], in[1], in[2], out[3], out[2], ac->GetMean() - ap->GetMean(), sc->GetMean() - sp->GetMean(), f2c, f2p);
        if (si == 0)
        {
          hb[sim][0]->SetBinContent(pb + 1, in[3]);
          hb[sim][1]->SetBinContent(pb + 1, in[2]);
          // statistical error: per-jet counts ~ Poisson; var(sum cone) + var(sum perp), from bin errors of tDz
          double e2a = 0, e2s = 0;
          for (int y = 1; y <= 6; y++)
            for (int z : zs)
              for (int x = b1; x <= b2; x++)
              {
                const double e = h->GetBinError(x, y, z + 1);
                e2a += e * e;
                if (y == 3 || y == 6) e2s += e * e;
              }
          // jet-count normalisation: for weighted sim the per-jet error scales with 1 / nj
          hb[sim][0]->SetBinError(pb + 1, std::sqrt(e2a) / nj);
          hb[sim][1]->SetBinError(pb + 1, std::sqrt(e2s) / nj);
        }
      }

  // ---- (a) dz distributions, cone - perp per no-Si jet, raw 10-20
  const std::vector<int> pbA = {0, 1};
  TH1D *ha[2], *ha2[2];
  double outA[2];
  for (int sim = 0; sim < 2; sim++)
  {
    auto zs = C(0, pbA);
    const double nj = nJ(sim, zs);
    auto *cone = P(tDz[sim], zs, 'x', 1, 3), *perp = P(tDz[sim], zs, 'x', 4, 6);
    auto *c2 = P(tDz[sim], zs, 'x', 3, 3), *p2 = P(tDz[sim], zs, 'x', 6, 6);
    cone->Add(perp, -1);
    c2->Add(p2, -1);
    for (auto *h : {cone, c2})
    {
      h->Scale(1.0 / nj / 2.0);  // per jet per cm (2 cm bins)
    }
    outA[sim] = (cone->Integral() - cone->Integral(cone->FindFixBin(-9.99), cone->FindFixBin(9.99))) * 2;
    ha[sim] = cone;
    ha2[sim] = c2;
    printf("[dz] %s noSi raw 10-20: cone-perp per jet total %.3f, |dz|<10 %.3f, status 2 total %.3f\n", sim ? "sim " : "data", cone->Integral() * 2, cone->Integral(cone->FindFixBin(-9.99), cone->FindFixBin(9.99)) * 2, c2->Integral() * 2);
    printf("[dz] %s peak %.3f /cm at %.1f\n", sim ? "sim " : "data", cone->GetMaximum(), cone->GetBinCenter(cone->GetMaximumBin()));
  }

  auto *c = note::canvas("c", 2, 1);
  // panel a
  c->cd(1);
  auto *fa = frame(";#it{z}_{0}#minus#it{z}_{vtx} [cm];TPC seeds (cone#minusperp.) per jet per cm", -30, 30, -0.02, 0.45);
  fa->GetXaxis()->SetNdivisions(506);
  fa->Draw("axis");
  note::hline(-30, 30, 0.0);
  const int rA[4] = {note::kData, note::kSim, note::kAlt1, note::kAlt2};
  TGraphErrors *ga[4];
  TH1D *hsA[4] = {ha[0], ha[1], ha2[0], ha2[1]};
  const double dxa[4] = {-0.45, 0.15, -0.15, 0.45};
  for (int k = 0; k < 4; k++)
  {
    ga[k] = note::style(graph(hsA[k], dxa[k], false, -1e30, -30, 30), rA[k]);
    ga[k]->Draw("p same");
  }
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "jets without a crossing-0 Si seed", "#it{p}_{T}^{raw} = 10-20 GeV, seed #it{p}_{T} > 0.5 GeV");
  auto *la = note::legend(0.58, 0.44, 0.94, 0.66);
  la->AddEntry(ga[0], "Data, all seeds", "p");
  la->AddEntry(ga[2], "Data, xing-0 Si cand.", "p");
  la->AddEntry(ga[1], "Sim, all seeds", "p");
  la->AddEntry(ga[3], "Sim, xing-0 Si cand.", "p");
  // same series as panel (b): legend drawn there only
  text(0.92, 0.88, "(a)", 0.05, 31);
  text(0.93, 0.40, "|#it{z}_{0}#minus#it{z}_{vtx}| > 10 cm:", 0.040, 31);
  text(0.93, 0.35, Form("data %.2f, sim %.2f per jet", outA[0], outA[1]), 0.040, 31);
  // panel b
  c->cd(2);
  auto *fb = new TH1D("fb", ";#it{p}_{T}^{raw} [GeV];TPC seeds (cone#minusperp.) per jet", 3, 0, 3);
  fb->SetDirectory(nullptr);
  fb->SetMinimum(0);
  fb->SetMaximum(4.4);
  const char *bl[3] = {"10-15", "15-20", "20-30"};
  for (int i = 0; i < 3; i++) fb->GetXaxis()->SetBinLabel(i + 1, bl[i]);
  fb->GetXaxis()->LabelsOption("h");
  fb->GetXaxis()->SetLabelSize(0.055);
  fb->GetXaxis()->SetLabelOffset(0.012);
  fb->Draw("axis");
  TH1D *hsB[4] = {hb[0][0], hb[1][0], hb[0][1], hb[1][1]};
  TGraphErrors *gb[4];
  const double dxb[4] = {-0.15, 0.05, -0.05, 0.15};
  for (int k = 0; k < 4; k++)
  {
    gb[k] = note::style(graph(hsB[k], dxb[k], false, -1e30), rA[k]);
    gb[k]->Draw("p same");
  }
  note::label(0.20, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV", "jets without a crossing-0 Si seed", "|#it{z}_{0}#minus#it{z}_{vtx}| < 10 cm, seed #it{p}_{T} > 0.5 GeV");
  auto *lb = note::legend(0.20, 0.50, 0.60, 0.71);
  lb->AddEntry(gb[0], "Data, all seeds", "p");
  lb->AddEntry(gb[2], "Data, xing-0 Si cand.", "p");
  lb->AddEntry(gb[1], "Sim, all seeds", "p");
  lb->AddEntry(gb[3], "Sim, xing-0 Si cand.", "p");
  lb->Draw();
  text(0.92, 0.88, "(b)", 0.05, 31);
  note::save(c, "fig_nosi_tpc");
}
