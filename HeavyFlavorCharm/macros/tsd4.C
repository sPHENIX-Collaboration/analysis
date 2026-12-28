// [hf-p007] tsd4.C (2026-12-22): TPC-seed minus silicon-seed z0 and eta of embedded D+- daughters (trkdiag4 tree d), crossing-0 daughters,
// pT > 1, both seeds found; per TPC side. Shift check: |median dz0| <~ 0.2 cm; z-scale check: sign(eta)*(teta-seta) flat in |eta|.
void tsd4(const char* f, const char* tag) { TFile F(f); TTree* d = (TTree*) F.Get("d");
  auto med = [&](const char* v, const char* c, double& lo, double& hi, int& m) { d->Draw(v, c, "goff"); m = d->GetSelectedRows(); std::vector<double> a(d->GetV1(), d->GetV1() + m); std::sort(a.begin(), a.end()); lo = m ? a[int(.16 * m)] : 0; hi = m ? a[int(.84 * m)] : 0; return m ? a[m / 2] : 0.; };
  for (int s = 0; s < 2; s++) { TString c = Form("pt>1 && tpcs==1 && sis==1 && xc==0 && abs(tz-sz)<8 && %s", s ? "teta>0.05" : "teta<-0.05"); double lo, hi; int m; const double x = med("tz-sz", c, lo, hi, m);
    printf("TSD4 %-8s dz0 %s N %4d median %+.3f [%+.3f,%+.3f] cm\n", tag, s ? "north(eta>0)" : "south(eta<0)", m, x, lo, hi); }
  const double e[5] = {0.05, 0.3, 0.6, 0.85, 1.1};
  for (int i = 0; i < 4; i++) { TString c = Form("pt>1 && tpcs==1 && sis==1 && abs(teta-seta)<0.1 && abs(seta)>=%g && abs(seta)<%g", e[i], e[i + 1]); double lo, hi; int m; const double x = med("(teta-seta)*(seta>0)-(teta-seta)*(seta<0)", c, lo, hi, m);
    printf("TSD4 %-8s deta |eta| %.2f-%.2f N %4d median %+.4f [%+.4f,%+.4f]\n", tag, e[i], e[i + 1], m, x, lo, hi); } }
