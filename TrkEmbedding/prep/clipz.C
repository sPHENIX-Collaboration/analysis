// [emb-591] make a TPC static distortion map safe for PHG4TpcElectronDrift: in the z bins next to the readout plane
// (|z_center| >= zcut, default 90 cm, validated on 82702: clipping only |z|>=104 did not stop the crashes) set z
// distortions that point TOWARD the readout plane to 0. Otherwise electrons created within ~0.03-0.08 cm of the readout
// plane are pushed beyond it, get a negative arrival time, and PHG4TpcPadPlaneReadout::sampaTimeDistribution calls
// PHG4TpcGeomv2::get_zcenter(-1) -> exit(1) (run3oo maps).
// usage: root -b -q 'clipz.C("in.root","out.root")'
void clipz(const char* fin, const char* fout, double zcut = 90.)
{
  TFile* fi = TFile::Open(fin);
  TFile* fo = TFile::Open(fout, "RECREATE");
  int nclip = 0, nbins = 0;
  double maxclip = 0;
  for (auto* k : *fi->GetListOfKeys())
  {
    TObject* o = ((TKey*) k)->ReadObj();
    TString n = o->GetName();
    if (o->InheritsFrom("TH3") && n.BeginsWith("hIntDistortionZ"))
    {
      TH3* h = (TH3*) o;
      int sgn = n.Contains("posz") ? 1 : n.Contains("negz") ? -1 : 0;
      if (sgn)
        for (int kz = 1; kz <= h->GetNbinsZ(); kz++)
        {
          double zc = h->GetZaxis()->GetBinCenter(kz);
          if (sgn * zc < zcut) continue;
          for (int i = 0; i <= h->GetNbinsX() + 1; i++)
            for (int j = 0; j <= h->GetNbinsY() + 1; j++)
            {
              double c = h->GetBinContent(i, j, kz);
              nbins++;
              if (sgn * c > 0)
              {
                maxclip = std::max(maxclip, fabs(c));
                h->SetBinContent(i, j, kz, 0.);
                nclip++;
              }
            }
        }
      printf("CLIPZ %s side %+d\n", n.Data(), sgn);
    }
    fo->cd();
    o->Write(n);
  }
  printf("CLIPZ %s -> %s | |z|>=%.1f cm: bins %d, clipped (toward readout) %d, largest clipped %.4f cm\n", fin, fout,
         zcut, nbins, nclip, maxclip);
  fo->Close();
  fi->Close();
}
