// TPC - Si seed eta vs |eta| (x0, pT>1), sign-folded so that + = TPC z0 away from the central membrane
void tsdeta(const char* f, const char* tag)
{
  TFile F(f);
  TTree* d = (TTree*) F.Get("d");
  const double e[5] = {0.05, 0.3, 0.6, 0.85, 1.1};
  printf("TSDZETA %-10s", tag);
  for (int i = 0; i < 4; i++)
  {
    d->Draw("(teta-seta)*(teta>0?1:-1)",
            Form("pt>1&&tpcs==1&&sis==1&&xc==0&&abs(teta)>%f&&abs(teta)<%f&&abs(teta-seta)<0.2", e[i], e[i + 1]),
            "goff");
    int m = d->GetSelectedRows();
    std::vector<double> a(d->GetV1(), d->GetV1() + m);
    std::sort(a.begin(), a.end());
    printf(" | |eta| %.2f-%.2f N %3d %+.4f", e[i], e[i + 1], m, m ? a[m / 2] : 0.);
  }
  printf("\n");
}
