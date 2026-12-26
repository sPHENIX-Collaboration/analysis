void tsdz2(const char* f, const char* tag)
{
  TFile F(f);
  TTree* d = (TTree*) F.Get("d");
  for (int s = 0; s < 2; s++)
  {
    TString c = Form("pt>1 && tpcs==1 && sis==1 && xc==0 && %s", s ? "teta>0.05" : "teta<-0.05");
    d->Draw("tz-sz", c + "&& abs(tz-sz)<8", "goff");
    int m = d->GetSelectedRows();
    std::vector<double> a(d->GetV1(), d->GetV1() + m);
    std::sort(a.begin(), a.end());
    printf("TSDZ2 %-10s %s N %4d tz-sz median %+.3f [%+.3f,%+.3f] cm\n", tag, s ? "north(eta>0)" : "south(eta<0)", m,
           m ? a[m / 2] : 0., m ? a[int(.16 * m)] : 0., m ? a[int(.84 * m)] : 0.);
  }
}
