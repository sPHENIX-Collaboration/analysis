// analysis of clres.C ntuples: charge-even (geometry) part of the cluster - true-trajectory residuals of embedded
// pions. rigid-body fit per region: displacement d = T + Theta x r of the reconstructed cluster relative to the truth,
//   r*dphi = -Tx sin(phi) + Ty cos(phi) - ThetaY z sin(phi) - ThetaX z cos(phi) + ThetaZ r + kappa q r^2/pT   (kappa:
//     helix-model error, charge-odd)
//   dz     = Tz + (ThetaX sin(phi) - ThetaY cos(phi)) (r + tl z) - tl (Tx cos(phi) + Ty sin(phi)),  tl = pz/pT (radial
//     shifts move the point along the track)
struct K
{
  float q, pt, eta, phi0, z0, kx, xc, det, lay, side, sec, gx, gy, gz, dr1, dr2, dz1, dz2, seq, itr, lx, ly;
};
std::vector<K> V;
bool fit(std::function<bool(const K&)> sel, int grp, double wz, double* p, long& n)
{
  TMatrixDSym A(7);
  TVectorD b(7);
  A.Zero();
  b.Zero();
  n = 0;
  for (auto& c : V)
  {
    if (!sel(c) || (grp >= 0 && ((int) c.itr) % 8 != grp)) continue;
    const double r = std::hypot(c.gx, c.gy), ph = std::atan2(c.gy, c.gx), s = sin(ph), co = cos(ph), z = c.gz,
                 tl = sinh(c.eta);
    const double a1[7] = {-s, co, 0, -z * co, -z * s, r, c.q * r * r / c.pt * 1e-3},
                 a2[7] = {-tl * co, -tl * s, 1, s * (r + tl * z), -co * (r + tl * z), 0, 0};
    for (int i = 0; i < 7; i++)
    {
      b(i) += a1[i] * c.dr1 + wz * a2[i] * c.dz1;
      for (int j = i; j < 7; j++)
      {
        A(i, j) += a1[i] * a1[j] + wz * a2[i] * a2[j];
      }
    }
    n++;
  }
  if (n < 200) return false;
  for (int i = 0; i < 7; i++)
    for (int j = 0; j < i; j++) A(i, j) = A(j, i);
  TDecompChol ch(A);
  bool ok;
  TVectorD x = ch.Solve(b, ok);
  if (!ok) return false;
  for (int i = 0; i < 7; i++) p[i] = x(i);
  return true;
}
void rigid(const char* tag, const char* lab, std::function<bool(const K&)> sel, double wz)
{
  double p[7], e[7] = {0}, m[7] = {0};
  long n, nn;
  if (!fit(sel, -1, wz, p, n))
  {
    printf("CLFIT %s %-22s too few clusters\n", tag, lab);
    return;
  }
  int ng = 0;
  double q[8][7];
  for (int g = 0; g < 8; g++)
    if (fit(sel, g, wz, q[ng], nn)) ng++;
  for (int i = 0; i < 7; i++)
  {
    for (int g = 0; g < ng; g++) m[i] += q[g][i] / ng;
    for (int g = 0; g < ng; g++) e[i] += pow(q[g][i] - m[i], 2);
    e[i] = ng > 1 ? sqrt(e[i] / (ng - 1) / ng) : 0;
  }
  printf(
      "CLFIT %s %-22s clusters %6ld | T (um) x %+5.0f+-%3.0f y %+5.0f+-%3.0f z %+5.0f+-%3.0f | Theta (mrad) x %+.2f+-%.2f y %+.2f+-%.2f z %+.3f+-%.3f | kappa %+.2f+-%.2f\n",
      tag, lab, n, 1e4 * p[0], 1e4 * e[0], 1e4 * p[1], 1e4 * e[1], 1e4 * p[2], 1e4 * e[2], 1e3 * p[3], 1e3 * e[3],
      1e3 * p[4], 1e3 * e[4], 1e3 * p[5], 1e3 * e[5], p[6], e[6]);
}
// charge-even mean of f(cluster) with per-track averaging
void mom(std::function<bool(const K&)> sel, std::function<double(const K&)> f, double& v, double& e, long& nt)
{
  double m[2] = {0, 0}, er[2] = {0, 0};
  nt = 0;
  for (int iq = 0; iq < 2; iq++)
  {
    std::map<int, std::pair<double, int>> t;
    for (auto& c : V)
      if (sel(c) && (c.q > 0) == (iq == 0))
      {
        auto& x = t[(int) c.itr];
        x.first += f(c);
        x.second++;
      }
    double s = 0, s2 = 0;
    int n = t.size();
    for (auto& [k, x] : t)
    {
      double a = x.first / x.second;
      s += a;
      s2 += a * a;
    }
    if (n > 1)
    {
      m[iq] = s / n;
      er[iq] = sqrt((s2 / n - m[iq] * m[iq]) / (n - 1));
    }
    nt += n;
  }
  v = 0.5 * (m[0] + m[1]);
  e = 0.5 * std::hypot(er[0], er[1]);
}
void clresana(const char* fn, const char* tag, double ptmin = 2)
{
  TFile f(fn);
  TNtuple* c = (TNtuple*) f.Get("c");
  K k;
  c->SetBranchAddress("q", &k.q);
  const char* bn[22] = {"q",  "pt", "eta", "phi0", "z0",  "kx",  "xc",  "det", "lay", "side", "sec",
                        "gx", "gy", "gz",  "dr1",  "dr2", "dz1", "dz2", "seq", "itr", "lx",   "ly"};
  for (int i = 0; i < 22; i++) c->SetBranchAddress(bn[i], &k.q + i);
  for (Long64_t i = 0; i < c->GetEntries(); i++)
  {
    c->GetEntry(i);
    if (k.pt >= ptmin && fabs(k.dr1) < 1 && fabs(k.dz1) < 3) V.push_back(k);
  }
  std::set<int> tr[2];
  for (auto& x : V) tr[x.q > 0 ? 0 : 1].insert((int) x.itr);
  printf("CLANA %s clusters %zu (pT>%.0f, |r dphi|<1 cm, |dz|<3 cm), tracks pi+ %zu pi- %zu\n", tag, V.size(), ptmin,
         tr[0].size(), tr[1].size());
  auto reg = [](int det, int side, int l0, int l1)
  {
    return [=](const K& c)
    { return (int) c.det == det && (side < 0 || (int) c.side == side) && c.lay >= l0 && c.lay <= l1; };
  };
  struct R
  {
    const char* lab;
    std::function<bool(const K&)> sel;
    double wz;
  };
  std::vector<R> rs = {{"MVTX", reg(0, -1, 0, 2), 1},
                       {"INTT", reg(1, -1, 3, 6), 0.0005},
                       {"TPC south (z<0)", reg(2, 0, 7, 54), 0.04},
                       {"TPC north (z>0)", reg(2, 1, 7, 54), 0.04},
                       {"TPC south R1 (7-22)", reg(2, 0, 7, 22), 0.04},
                       {"TPC south R2 (23-38)", reg(2, 0, 23, 38), 0.04},
                       {"TPC south R3 (39-54)", reg(2, 0, 39, 54), 0.04},
                       {"TPC north R1 (7-22)", reg(2, 1, 7, 22), 0.04},
                       {"TPC north R2 (23-38)", reg(2, 1, 23, 38), 0.04},
                       {"TPC north R3 (39-54)", reg(2, 1, 39, 54), 0.04}};
  for (auto& r : rs)
  {
    double v, e, vz, ez;
    long nt;
    mom(r.sel, [](const K& c) { return (double) c.dr1; }, v, e, nt);
    mom(r.sel, [](const K& c) { return (double) c.dz1; }, vz, ez, nt);
    printf("CLMEAN %s %-22s tracks %5ld | charge-even mean r dphi %+5.0f+-%3.0f um, dz %+5.0f+-%3.0f um\n", tag, r.lab,
           nt, 1e4 * v, 1e4 * e, 1e4 * vz, 1e4 * ez);
  }
  for (auto& r : rs) rigid(tag, r.lab, r.sel, r.wz);
  // sin / cos moments of the charge-even r dphi residual of TPC clusters vs z:  S = -Tx - ThetaY z,  C = Ty - ThetaX z
  for (int b = 0; b < 10; b++)
  {
    double z0 = -100 + 20 * b, s, es, co, eco, dz, edz;
    long nt;
    auto sel = [=](const K& c) { return (int) c.det == 2 && c.gz >= z0 && c.gz < z0 + 20; };
    mom(sel, [](const K& c) { return 2 * c.dr1 * sin(atan2(c.gy, c.gx)); }, s, es, nt);
    mom(sel, [](const K& c) { return 2 * c.dr1 * cos(atan2(c.gy, c.gx)); }, co, eco, nt);
    mom(sel, [](const K& c) { return (double) c.dz1; }, dz, edz, nt);
    printf(
        "CLZ %s TPC z %+4.0f..%+4.0f tracks %5ld | sin(phi) moment of r dphi %+5.0f+-%3.0f um | cos(phi) moment %+5.0f+-%3.0f um | mean dz %+5.0f+-%3.0f um\n",
        tag, z0, z0 + 20, nt, 1e4 * s, 1e4 * es, 1e4 * co, 1e4 * eco, 1e4 * dz, 1e4 * edz);
  }
  for (int b = 0; b < 6; b++)
  {
    int l0 = 7 + 8 * b;
    double s[2], es[2];
    long nt;
    for (int sd = 0; sd < 2; sd++)
      mom(reg(2, sd, l0, l0 + 7), [](const K& c) { return 2 * c.dr1 * sin(atan2(c.gy, c.gx)); }, s[sd], es[sd], nt);
    printf("CLLAY %s TPC layers %2d-%2d | sin(phi) moment of r dphi: south %+5.0f+-%3.0f um, north %+5.0f+-%3.0f um\n",
           tag, l0, l0 + 7, 1e4 * s[0], 1e4 * es[0], 1e4 * s[1], 1e4 * es[1]);
  }
}
