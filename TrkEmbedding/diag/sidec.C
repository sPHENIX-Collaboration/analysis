// generated pi (pT>1, |z|<10): TPC seed near truth, silicon seed near truth (and its MVTX/INTT content, use in a
//   combined seed)
void sidec(const char* f, const char* tag)
{
  TFile F(f);
  TTree* d = (TTree*) F.Get("d");
  for (int x = 0; x < 2; x++)
  {
    TString c = Form("pt>1 && %s", x ? "xc!=0" : "xc==0");
    double n = d->GetEntries(c);
    printf(
        "SIDEC %-12s %s N %4.0f | TPCseed %.3f | Si seed %.3f (MVTX>=2&INTT>=1 %.3f, MVTX only %.3f, INTT only %.3f) used %.3f | matched %.3f | Si seed & matched w/o Si %.3f\n",
        tag, x ? "x1-359" : "x0    ", n, d->GetEntries(c + "&&tpcs==1") / n, d->GetEntries(c + "&&sis==1") / n,
        d->GetEntries(c + "&&sis==1&&sism>=21") / n, d->GetEntries(c + "&&sis==1&&sism%10==0") / n,
        d->GetEntries(c + "&&sis==1&&sism<10") / n, d->GetEntries(c + "&&sis==1&&sisi==1") / n,
        d->GetEntries(c + "&&matched==1") / n, d->GetEntries(c + "&&sis==1&&matched==1&&nm<1") / n);
  }
}
