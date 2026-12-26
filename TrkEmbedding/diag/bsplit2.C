// charge-odd momentum bias split: pT_reco/pT_true - 1 of the nearest same-charge track (|dphi|,|deta|<0.03,
//   |rat-1|<0.3), pi+ and pi- files
void bsplit2(const char* fp, const char* fm, const char* tag)
{
  TTree* d[2] = {(TTree*) TFile::Open(fp)->Get("d"), (TTree*) TFile::Open(fm)->Get("d")};
  TH1D h("h", "", 600, -0.3, 0.3);
  const char* base = "abs(dphi)<0.03&&abs(deta)<0.03&&abs(rat-1)<0.3";
  auto one = [&](const char* lab, const char* c)
  {
    double m[2], e[2], n[2];
    for (int q = 0; q < 2; q++)
    {
      d[q]->Draw("rat-1>>h", Form("%s&&%s", base, c), "goff");
      m[q] = h.GetMean();
      e[q] = h.GetMeanError();
      n[q] = h.GetEntries();
    }
    printf("BSPLIT %-9s %-20s | pi+ N %4.0f %+.4f+-%.4f | pi- N %4.0f %+.4f+-%.4f | odd %+.4f+-%.4f even %+.4f\n", tag,
           lab, n[0], m[0], e[0], n[1], m[1], e[1], (m[0] - m[1]) / 2, std::hypot(e[0], e[1]) / 2, (m[0] + m[1]) / 2);
  };
  one("pT 0.5-1", "pt>=0.5&&pt<1");
  one("pT 1-2", "pt>=1&&pt<2");
  one("pT 2-3", "pt>=2&&pt<3");
  one("pT 3-4", "pt>=3&&pt<4");
  one("pT 4-6", "pt>=4&&pt<6");
  const char* P = "pt>=2&&";
  std::string s;
  for (auto [l, c] : std::vector<std::pair<const char*, const char*>>{{"pT>2 all", "1"},
                                                                      {"pT>2 x0", "xc==0"},
                                                                      {"pT>2 x1-359", "xc!=0"},
                                                                      {"pT>2 eta<-0.5", "eta<-0.5"},
                                                                      {"pT>2 |eta|<0.5", "abs(eta)<0.5"},
                                                                      {"pT>2 eta>0.5", "eta>0.5"},
                                                                      {"pT>2 z<-5", "z<-5"},
                                                                      {"pT>2 |z|<5", "abs(z)<5"},
                                                                      {"pT>2 z>5", "z>5"},
                                                                      {"pT>2 phi -pi..-pi/2", "phi<-1.5708"},
                                                                      {"pT>2 phi -pi/2..0", "phi>=-1.5708&&phi<0"},
                                                                      {"pT>2 phi 0..pi/2", "phi>=0&&phi<1.5708"},
                                                                      {"pT>2 phi pi/2..pi", "phi>=1.5708"},
                                                                      {"pT>2 MVTX>=3&INTT>=1", "nm>=3&&ni>=1"},
                                                                      {"pT>2 MVTX<3|INTT=0", "(nm<3||ni==0)&&nm+ni>0"},
                                                                      {"pT>2 no silicon", "nm+ni==0"},
                                                                      {"pT>2 nTPC>=40", "nt>=40"},
                                                                      {"pT>2 nTPC<40", "nt<40"}})
  {
    s = std::string(P) + c;
    one(l, s.c_str());
  }
}
