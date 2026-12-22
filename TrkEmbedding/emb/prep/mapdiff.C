// bin-by-bin difference of two distortion maps: rms and max |diff| per hIntDistortion* histogram
void mapdiff(const char* a, const char* b, const char* tag) { TFile A(a), B(b);
  for (auto* k : *A.GetListOfKeys()) { TString n = k->GetName(); if (!n.BeginsWith("hIntDistortion")) continue; auto* ha = (TH1*) A.Get(n); auto* hb = (TH1*) B.Get(n); if (!ha || !hb) continue;
    double s = 0, mx = 0; long c = 0; for (int i = 0; i < ha->GetNcells(); i++) { double d = ha->GetBinContent(i) - hb->GetBinContent(i); if (ha->GetBinContent(i) == 0 && hb->GetBinContent(i) == 0) continue; s += d * d; c++; mx = std::max(mx, std::abs(d)); }
    printf("MAPDIFF %-32s %-26s rms %.4f max %.4f cm (%ld cells)\n", tag, n.Data(), c ? sqrt(s / c) : 0., mx, c); } }
