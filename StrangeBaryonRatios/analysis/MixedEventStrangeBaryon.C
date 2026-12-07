
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLeaf.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <deque>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace msb
{
  // ---------------- constants ----------------
  constexpr double kPionMass = 0.13957039;
  constexpr double kKaonMass = 0.493677;
  constexpr double kLambdaMassPDG = 1.115683;
  constexpr double kK0sMass = 0.497611;
  constexpr double kXiMassMeasured = 1.3217;
  constexpr double kCurv = 0.299792458e-2;  // pT [GeV/c] = kCurv * B [T] * R [cm]


  constexpr double kLambdaMassMeasured = 1.1160;
  constexpr double kPeakHalf = 0.0045;
  constexpr double kSideLo = 0.0065;
  constexpr double kSideHi = 0.0100;


  struct CentClass
  {
    std::string tag;
    double lo, hi;
  };
  const std::vector<CentClass> kCentClasses = {
      {"cent0_100", 0., 100.}, {"cent0_10", 0., 10.}, {"cent10_30", 10., 30.}, {"cent30_50", 30., 50.}, {"cent50_80", 50., 80.}};
  constexpr int kCentMixBins = 10;  // mixing in centrality deciles

  bool validCent(double c) { return std::isfinite(c) && c >= 1. && c <= 100.; }
  std::vector<int> centClassesOf(double c)
  {
    std::vector<int> r;
    if (!validCent(c)) return r;
    for (std::size_t i = 0; i < kCentClasses.size(); ++i)
      if (c > kCentClasses[i].lo && c <= kCentClasses[i].hi) r.push_back(static_cast<int>(i));
    return r;
  }
  int centMixBin(double c)
  {
    if (!validCent(c)) return -1;
    return std::min(kCentMixBins - 1, static_cast<int>((c - 1.) / (100. / kCentMixBins)));
  }


  constexpr double kDupMaxDeta = 0.02;
  constexpr double kDupMaxAngleDeg = 5.;
  constexpr double kSelfMaxDeta = 0.02;
  constexpr double kSelfMaxRelDpt = 0.05;


  constexpr int kMixDepth = 10;
  constexpr int kMixPoolSize = kMixDepth + 6;
  constexpr double kMixZMin = -30., kMixZMax = 30.;
  constexpr int kMixZBins = 30;  // 2 cm

  const std::vector<int> kMixMultEdges = {0, 6, 9, 13, 20, 30, 50, 100, 200, 400, 800, 1000000};
  constexpr long long kFieldCheckMax = 200000;  
  constexpr int kMixMinEventGap = 2;
  constexpr unsigned long long kMixMinBcoGap = 400;
  constexpr bool kSkipMultiVertexCrossings = false;
  constexpr double kMaxLambdaRowDz = 0.5;  

  // pT axis of the output
  constexpr int kNPt = 25;
  constexpr double kPtMin = 0., kPtMax = 5.;

  struct Cfg
  {
    std::string key;
    std::string pool;  
    bool cascade = false;
    double bachMass = kPionMass;
    int nMass = 100;
    double mMin = 0., mMax = 1.;
    std::vector<std::string> cat, catTitle;

    // ---- Lambda (pair independent) ----
    double minProtonPt = -1., minLambdaPionPt = -1.;
    double maxLambdaPairDCA = -1.;           // track_1_track_2_DCA
    double minLambdaDaughterAbsDcaXY = -1.;  // track_X_PV_DCA_xy
    double minLambdaPt = -1.;
    double k0sVetoHalf = -1.;
    double qdphiLo = 1., qdphiHi = -1.;      // veto lo < q_p dphi(p,pi) < hi (off if hi <= lo)
    bool protonHigherPt = false;
    double minLambdaL_PV = -1e9, minLambdaDira_PV = -2.;  // Sigma*: w.r.t. the PV
    // ---- Lambda w.r.t. the mother vertex (cascades) ----
    double minLambdaL_mother = -1e9, minLambdaDira_mother = -2.;
    // ---- bachelor ----
    double minBachPt = 0.;
    double minBachAbsDcaXY = -1., maxBachAbsDcaXY = -1.;
    int minTPC = 20, minMVTX = 1, minINTT = 1;
    // ---- pair ----
    double maxPairDCA = -1.;        // with the helix
    double maxPairDCAapprox = -1.;  // straight-line fallback (Sigma* only)
    double maxAbsMotherL = -1.;     // Sigma*: |L| < 1 cm (production)
    double minMotherL = -1e9, minMotherDira = -2.;
    double altVetoHalf = -1., altVetoCenter = 0., altBachMass = 0.;  // Omega: Xi reflection veto
    double sMin = -5., sMax = 5., sStep = 0.25;  // helix search range [cm, transverse path]
    double checkCenter = 0., checkHalf = 0.;     // field-sign check window
    // ---- Lambda mass regions, histogram range of the pair DCA ----
    double lamMass = kLambdaMassMeasured, peakHalf = kPeakHalf, sideLo = kSideLo, sideHi = kSideHi;
    double dcaHistMax = 0.2;
    // ---- TPC-only: beam spot and V0-study Lambda cuts (off for silicon) ----
    bool useBeamSpot = false;            // positions relative to (beamX, beamY, z_PV) instead of the PV
    double beamX = 0., beamY = 0.;
    double minLambdaRxy = -1.;           // Lambda decay radius from the reference point [cm]
    bool dphiOpening = false;            // q_p (phi_p - phi_pi) >= dphiA - dphiB * min(pT, dphiPtMax)
    double dphiA = 0.8, dphiB = 0.4, dphiPtMax = 2.0;
    double maxAbsAlpha = -1.;            // |Armenteros alpha|
    double maxBachQuality = -1.;         // bachelor track chi2/ndf (Collect "quality")
  };

  bool makeCfg(const std::string& key, Cfg& c)
  {
    c.key = key;
    if (key == "sigma1385")
    {
      c.pool = "lambda_pool_si_reco";
      c.bachMass = kPionMass;
      c.nMass = 275;
      c.mMin = 1.25;
      c.mMax = 1.80;
      c.cat = {"Lambda_piminus", "AntiLambda_piplus", "Lambda_piplus", "AntiLambda_piminus", "SigmaMinus_cc", "SigmaPlus_cc"};
      c.catTitle = {"#Lambda#pi^{-}", "#bar{#Lambda}#pi^{+}", "#Lambda#pi^{+}", "#bar{#Lambda}#pi^{-}",
                    "#Sigma(1385)^{-} + c.c.", "#Sigma(1385)^{+} + c.c."};
      // StudyStrangeBaryonKFP "best" for sigma1385
      c.minProtonPt = 0.3;
      c.minLambdaPionPt = 0.15;
      c.maxLambdaPairDCA = 0.01;
      c.minLambdaL_PV = 0.5;
      c.minLambdaDira_PV = 0.9995;
      c.minLambdaPt = 0.5;
      c.k0sVetoHalf = 0.010;
      c.protonHigherPt = true;
      c.qdphiLo = 1.5;
      c.qdphiHi = 7.0;
      c.minBachPt = 0.1;
      c.maxBachAbsDcaXY = 0.05;
      c.minMVTX = 1;  // KFParticle floor (old Collect files have MVTX >= 2 anyway)
      c.maxPairDCA = 0.025;  // production
      c.maxPairDCAapprox = 0.075;
      c.maxAbsMotherL = 1.0;  // production
      c.sMin = -3.;
      c.sMax = 3.;
      c.sStep = 0.1;
      c.checkCenter = 1.385;
      c.checkHalf = 0.040;
      return true;
    }
    if (key == "xi" || key == "omega")
    {
      const bool xi = (key == "xi");
      c.pool = "lambda_cascade_pool_si_reco";
      c.cascade = true;
      c.bachMass = xi ? kPionMass : kKaonMass;
      c.nMass = 160;
      c.mMin = xi ? 1.26 : 1.60;
      c.mMax = xi ? 1.42 : 1.76;
      c.cat = {"Particle", "AntiParticle", "RS", "WS"};
      c.catTitle = xi ? std::vector<std::string>{"#Xi^{-} (#Lambda#pi^{-})", "#bar{#Xi}^{+} (#bar{#Lambda}#pi^{+})", "#Xi^{-} + #bar{#Xi}^{+}", "wrong sign"}
                      : std::vector<std::string>{"#Omega^{-} (#LambdaK^{-})", "#bar{#Omega}^{+} (#bar{#Lambda}K^{+})", "#Omega^{-} + #bar{#Omega}^{+}", "wrong sign"};
      // StudyStrangeBaryonKFP "best" for xi / omega, plus the production cuts the
      // offline levels do not repeat (track |DCA_xy| > 0.05, pair DCA < 0.025, DIRA > 0.99)
      c.minProtonPt = 0.15;
      c.minLambdaPionPt = 0.15;
      c.minLambdaDaughterAbsDcaXY = 0.05;  // production (offline 0.03, Omega strict 0.05)
      c.protonHigherPt = true;
      c.minLambdaL_mother = xi ? 0.2 : 0.5;
      c.minLambdaDira_mother = xi ? 0.995 : 0.999;
      if (!xi)
      {
        c.minLambdaPt = 0.5;
        c.k0sVetoHalf = 0.010;
        c.qdphiLo = 1.5;
        c.qdphiHi = 7.0;
        c.altVetoHalf = 0.008;
        c.altVetoCenter = kXiMassMeasured;
        c.altBachMass = kPionMass;
      }
      c.minBachPt = 0.15;
      c.minBachAbsDcaXY = 0.05;  // production (offline 0.03)
      c.minMVTX = 1;
      c.maxPairDCA = 0.025;  // production
      c.minMotherL = 0.2;
      c.minMotherDira = 0.999;
      c.sMin = -10.;
      c.sMax = 80.;
      c.sStep = 0.5;
      c.checkCenter = xi ? 1.3217 : 1.6725;
      c.checkHalf = 0.006;
      return true;
    }
    return false;
  }


  void applyTpcOnly(Cfg& c, double beamX, double beamY)
  {
    c.pool = c.cascade ? "lambda_cascade_pool_tpconly_reco" : "lambda_pool_tpconly_reco";
    // ---- beam spot instead of the TPC-only PV (x, y) ----
    c.useBeamSpot = true;
    c.beamX = beamX;
    c.beamY = beamY;
    // ---- tracks (V0 study: npoints > 30, quality < 20; KFParticle applies the same) ----
    c.minMVTX = 0;
    c.minINTT = 0;
    c.minTPC = 30;
    c.maxBachQuality = 20.;
    // ---- Lambda (V0 study baseline) ----
    c.minProtonPt = std::max(c.minProtonPt, 0.2);
    c.minLambdaPionPt = std::max(c.minLambdaPionPt, 0.2);
    c.maxLambdaPairDCA = 1.0;            // V0 study 1-2 cm, = KFParticle pair DCA
    c.minLambdaDaughterAbsDcaXY = -1.;   // off: PV resolution 2.5 mm; displacement by the radius
    c.minLambdaRxy = 2.0;                // V0 study: decay radius > 2 cm from the beam
    c.dphiOpening = true;
    c.maxAbsAlpha = 0.99;
    c.protonHigherPt = true;
    // Lambda mass: TPC-only resolution ~2x worse; the sigma1385 pool window is 1.100-1.132
    c.peakHalf = 0.0080;
    c.sideLo = 0.0110;
    c.sideHi = 0.0160;
    c.dcaHistMax = 2.0;
    if (!c.cascade)
    {
      c.minLambdaDira_PV = 0.95;  // w.r.t. the beam spot (Si: 0.9995 w.r.t. the PV)
      c.maxBachAbsDcaXY = 0.3;    // w.r.t. the beam spot (Si: 0.05), prompt bachelor
      c.maxPairDCA = 1.0;         // Si: 0.025; = KFParticle pair DCA
      c.maxPairDCAapprox = 1.0;   // Si: 0.075
      c.maxAbsMotherL = 2.0;      // Si: 1.0
    }
    else
    {
      const bool xi = (c.key == "xi");
      c.minLambdaDira_mother = xi ? 0.95 : 0.97;  // Si: 0.995 / 0.999 (KFParticle: 0.95)
      c.minBachAbsDcaXY = 0.1;                    // w.r.t. the beam spot (Si: 0.05; RETUNE)
      c.maxPairDCA = 1.0;                         // Si: 0.025; = KFParticle pair DCA
      c.minMotherL = 0.5;                         // Si: 0.2
      c.minMotherDira = 0.95;                     // w.r.t. the beam spot (Si: 0.999; KFParticle 0.95)
    }
  }

  // ---------------- geometry ----------------
  struct V3
  {
    double x = 0., y = 0., z = 0.;
  };
  inline V3 operator+(const V3& a, const V3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
  inline V3 operator-(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
  inline V3 operator*(double s, const V3& a) { return {s * a.x, s * a.y, s * a.z}; }
  inline double dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
  inline double norm(const V3& a) { return std::sqrt(dot(a, a)); }

  double angleDeg(const V3& a, const V3& b)
  {
    const double c = dot(a, b) / (norm(a) * norm(b));
    return std::acos(std::max(-1., std::min(1., c))) * 180. / TMath::Pi();
  }
  double dphiDeg(const V3& a, const V3& b)
  {
    double d = std::atan2(a.y, a.x) - std::atan2(b.y, b.x);
    while (d >= TMath::Pi()) d -= 2. * TMath::Pi();
    while (d < -TMath::Pi()) d += 2. * TMath::Pi();
    return d * 180. / TMath::Pi();
  }
  double mass2body(const V3& a, double ma, const V3& b, double mb)
  {
    const double ea = std::sqrt(dot(a, a) + ma * ma), eb = std::sqrt(dot(b, b) + mb * mb);
    const V3 s = a + b;
    const double m2 = (ea + eb) * (ea + eb) - dot(s, s);
    return m2 > 0. ? std::sqrt(m2) : 0.;
  }

  // helix: transverse path s from the reference point; kappa = signed curvature [1/cm]
  struct Helix
  {
    V3 r0;
    double pt = 0., phi0 = 0., pz = 0., kappa = 0.;
  };
  V3 hPos(const Helix& h, double s)
  {
    if (std::abs(h.kappa * s) < 1e-9) return {h.r0.x + s * std::cos(h.phi0), h.r0.y + s * std::sin(h.phi0), h.r0.z + s * h.pz / h.pt};
    const double ph = h.phi0 + h.kappa * s;
    return {h.r0.x + (std::sin(ph) - std::sin(h.phi0)) / h.kappa, h.r0.y - (std::cos(ph) - std::cos(h.phi0)) / h.kappa,
            h.r0.z + s * h.pz / h.pt};
  }
  V3 hMom(const Helix& h, double s)
  {
    const double ph = h.phi0 + h.kappa * s;
    return {h.pt * std::cos(ph), h.pt * std::sin(ph), h.pz};
  }
  // squared distance of point P to the line A + t u (u unit)
  double dist2Line(const V3& P, const V3& A, const V3& u)
  {
    const V3 w = P - A;
    const double t = dot(w, u);
    return dot(w, w) - t * t;
  }

  // ---------------- candidates ----------------
  struct Lam
  {
    V3 sv, p, u;  // decay vertex relative to its PV, momentum, unit momentum
    double pvz = 0.;
    double cent = std::numeric_limits<double>::quiet_NaN();  // centrality_MBD of the candidate
    int sign = 0, region = 0;
    int qP = 0, qPi = 0;
    V3 pP, pPi;
    double etaP = 0., etaPi = 0., ptP = 0., ptPi = 0.;
    bool used = false;
  };
  struct Bach
  {
    V3 p;    // momentum at the reference point
    V3 r0;   // reference point relative to its own PV (state) or (0,0,dcaz) (no state)
    double pt = 0., eta = 0., phi = 0., dcaz = 0.;
    int q = 0;
    bool state = false;
  };
  struct Ev
  {
    int evt = 0;
    unsigned long long bco = ~0ULL;
    std::vector<Bach> b;
  };

  struct PairOut
  {
    double m = 0., pt = 0., absEta = 0., dca = 1e9, motherL = 0., lambdaL = 0.;
  };

  // closest approach of the Lambda line and the bachelor helix (or straight line)
  void closest(const Cfg& cfg, const Lam& l, const Bach& b, double bz, double& dca, V3& vtx, V3& pb)
  {
    if (!b.state)
    {
      // straight line through r0 along p (Sigma* fallback)
      const V3 u2 = (1. / norm(b.p)) * b.p;
      const V3 w = l.sv - b.r0;
      const double bb = dot(l.u, u2), d = dot(l.u, w), e = dot(u2, w);
      const double den = 1. - bb * bb;
      double s = 0., t = 0.;
      if (den > 1e-12)
      {
        s = (bb * e - d) / den;
        t = (e - bb * d) / den;
      }
      else
        t = e;
      const V3 q1 = l.sv + s * l.u, q2 = b.r0 + t * u2;
      dca = norm(q1 - q2);
      vtx = 0.5 * (q1 + q2);
      pb = b.p;
      return;
    }
    Helix h;
    h.r0 = b.r0;
    h.pt = b.pt;
    h.phi0 = std::atan2(b.p.y, b.p.x);
    h.pz = b.p.z;
    h.kappa = -b.q * bz * kCurv / b.pt;
    double sMax = cfg.sMax;
    if (std::abs(h.kappa) > 0.) sMax = std::min(sMax, 0.9 * TMath::Pi() / std::abs(h.kappa));  // < half a turn
    double best = 1e30, sBest = 0.;
    for (double s = cfg.sMin; s <= sMax; s += cfg.sStep)
    {
      const double d2 = dist2Line(hPos(h, s), l.sv, l.u);
      if (d2 < best)
      {
        best = d2;
        sBest = s;
      }
    }
    // golden-section refinement in [sBest - step, sBest + step]
    double a = sBest - cfg.sStep, c = sBest + cfg.sStep;
    const double g = 0.5 * (std::sqrt(5.) - 1.);
    double x1 = c - g * (c - a), x2 = a + g * (c - a);
    double f1 = dist2Line(hPos(h, x1), l.sv, l.u), f2 = dist2Line(hPos(h, x2), l.sv, l.u);
    for (int it = 0; it < 40 && (c - a) > 1e-5; ++it)
    {
      if (f1 < f2)
      {
        c = x2;
        x2 = x1;
        f2 = f1;
        x1 = c - g * (c - a);
        f1 = dist2Line(hPos(h, x1), l.sv, l.u);
      }
      else
      {
        a = x1;
        x1 = x2;
        f1 = f2;
        x2 = a + g * (c - a);
        f2 = dist2Line(hPos(h, x2), l.sv, l.u);
      }
    }
    const double s = 0.5 * (a + c);
    const V3 P = hPos(h, s);
    const double t = dot(P - l.sv, l.u);
    const V3 Q = l.sv + t * l.u;
    dca = norm(P - Q);
    vtx = 0.5 * (P + Q);
    pb = hMom(h, s);
  }

  bool passDca(const Cfg& cfg, const Bach& b, const PairOut& o)
  {
    const double maxDca = b.state ? cfg.maxPairDCA : cfg.maxPairDCAapprox;
    return !(maxDca >= 0. && o.dca >= maxDca);
  }

  // all pair cuts; checkOnly: everything but the pair-DCA cut
  bool evalPair(const Cfg& cfg, const Lam& l, const Bach& b, double bz, PairOut& o, bool checkOnly = false)
  {
    // duplicate veto
    const double dEtaBP = b.eta - l.etaP, dEtaBPi = b.eta - l.etaPi;
    if (std::abs(dEtaBP) < kDupMaxDeta && angleDeg(b.p, l.pP) < kDupMaxAngleDeg) return false;
    if (std::abs(dEtaBPi) < kDupMaxDeta && angleDeg(b.p, l.pPi) < kDupMaxAngleDeg) return false;
    // self veto (the bachelor is a Lambda daughter)
    if (b.q == l.qP && std::abs(dEtaBP) < kSelfMaxDeta && std::abs(b.pt - l.ptP) < kSelfMaxRelDpt * l.ptP) return false;
    if (b.q == l.qPi && std::abs(dEtaBPi) < kSelfMaxDeta && std::abs(b.pt - l.ptPi) < kSelfMaxRelDpt * l.ptPi) return false;
    if (cfg.cascade && !b.state) return false;

    V3 vtx, pb;
    closest(cfg, l, b, bz, o.dca, vtx, pb);
    const V3 pm = l.p + pb;
    const double pmn = norm(pm);
    o.motherL = dot(vtx, pm) / pmn;
    o.m = mass2body(l.p, kLambdaMassPDG, pb, cfg.bachMass);
    o.pt = std::hypot(pm.x, pm.y);
    o.absEta = std::abs(std::asinh(pm.z / std::max(o.pt, 1e-9)));
    if (o.m < cfg.mMin || o.m >= cfg.mMax) return false;

    if (cfg.cascade)
    {
      const V3 dl = l.sv - vtx;
      o.lambdaL = dot(dl, l.u);
      const double dd = norm(dl);
      if (o.lambdaL <= cfg.minLambdaL_mother) return false;
      if ((dd > 0. ? o.lambdaL / dd : -2.) <= cfg.minLambdaDira_mother) return false;
      const double vn = norm(vtx);
      if (o.motherL <= cfg.minMotherL) return false;
      if ((vn > 0. ? o.motherL / vn : -2.) <= cfg.minMotherDira) return false;
      if (cfg.altVetoHalf > 0. && std::abs(mass2body(l.p, kLambdaMassPDG, pb, cfg.altBachMass) - cfg.altVetoCenter) < cfg.altVetoHalf) return false;
    }
    else
    {
      if (cfg.maxAbsMotherL >= 0. && std::abs(o.motherL) >= cfg.maxAbsMotherL) return false;
    }
    if (checkOnly) return true;
    return passDca(cfg, b, o);
  }

  int zBin(double z)
  {
    if (z < kMixZMin || z >= kMixZMax) return -1;
    return static_cast<int>((z - kMixZMin) / (kMixZMax - kMixZMin) * kMixZBins);
  }
  int multBin(int n)
  {
    for (std::size_t i = 0; i + 1 < kMixMultEdges.size(); ++i)
      if (n >= kMixMultEdges[i] && n < kMixMultEdges[i + 1]) return static_cast<int>(i);
    return -1;
  }

  // category indices to fill
  std::vector<int> catsOf(const Cfg& cfg, const Lam& l, const Bach& b)
  {
    if (!cfg.cascade)
    {
      if (l.sign > 0 && b.q < 0) return {0, 4};
      if (l.sign < 0 && b.q > 0) return {1, 4};
      if (l.sign > 0 && b.q > 0) return {2, 5};
      return {3, 5};
    }
    if (l.sign > 0 && b.q < 0) return {0, 2};
    if (l.sign < 0 && b.q > 0) return {1, 2};
    return {3};
  }
  bool rightSign(const Cfg& cfg, const Lam& l, const Bach& b)
  {
    return cfg.cascade ? (l.sign * b.q < 0) : true;
  }
}  // namespace msb

void MixedEventStrangeBaryon(const std::string channel = "xi",
                             const int run = 79513,
                             const std::string baseDir = ".",
                             const std::string outFile = "xi.root",
                             const long long maxRows = -1,
                             const int segFirst = 0,
                             const int segLast = 200,
                             const double bz = 1.4,
                             const bool tpcOnly = true,
                             const double beamX = 0.158,
                             const double beamY = 0.285)
{
  using namespace msb;
  Cfg cfg;
  if (!makeCfg(channel, cfg))
  {
    std::cout << "unknown channel " << channel << " (sigma1385, xi, omega)" << std::endl;
    return;
  }
  if (tpcOnly) applyTpcOnly(cfg, beamX, beamY);
  const int nCat = static_cast<int>(cfg.cat.size());

  const std::string runTag = run >= 0 ? TString::Format("%08d", run).Data() : std::string("*");
  const bool useSegments = run >= 0 && segFirst >= 0 && segLast >= segFirst;
  auto addFiles = [&](TChain& ch, const std::string& prefix) -> int
  {
    if (!useSegments) return ch.Add((prefix + runTag + "_*.root").c_str());
    int n = 0;
    for (int seg = segFirst; seg <= segLast; ++seg) n += ch.Add(TString::Format("%s%s_%05d_*.root", prefix.c_str(), runTag.c_str(), seg).Data());
    return n;
  };
  const std::string lamPrefix = baseDir + "/" + cfg.pool + "/outputKFParticle_" + cfg.pool + "_";
  const std::string colPrefix = baseDir + "/collect/collect_";
  const std::string out = !outFile.empty() ? outFile
                          : (run >= 0 ? TString::Format("mixed_event_%s_%08d.root", channel.c_str(), run).Data()
                                      : "mixed_event_" + channel + "_all.root");
  std::cout << "channel " << channel << ", Bz = " << bz << " T, Lambda pool " << cfg.pool << (tpcOnly ? " (TPC-only cuts)" : "") << std::endl;
  std::cout << "Lambda peak |m - " << cfg.lamMass << "| < " << 1000. * cfg.peakHalf << " MeV, sidebands " << 1000. * cfg.sideLo << "-"
            << 1000. * cfg.sideHi << " MeV; pair DCA < " << cfg.maxPairDCA << " cm; bachelor TPC >= " << cfg.minTPC << ", MVTX >= "
            << cfg.minMVTX << ", INTT >= " << cfg.minINTT << std::endl;
  if (cfg.useBeamSpot)
    std::cout << "reference point: beam spot (" << cfg.beamX << ", " << cfg.beamY << ") cm + z of the PV; Lambda radius > " << cfg.minLambdaRxy
              << " cm, Delta-phi opening " << (cfg.dphiOpening ? "on" : "off") << ", |alpha| < " << cfg.maxAbsAlpha << ", bachelor quality < "
              << cfg.maxBachQuality << std::endl;

  // ======================= 1) Lambda pool =======================
  TChain lc("DecayTree");
  const int nLamFiles = addFiles(lc, lamPrefix);
  std::cout << "Lambda pool: " << nLamFiles << " files (" << lamPrefix << runTag << "_*)" << std::endl;

  float mass, lx, ly, lz, lpx, lpy, lpz, lpt, pvx, pvy, pvz, pairDCA, dxy1 = 1.f, dxy2 = 1.f;
  float t1px, t1py, t1pz, t1pt, t1eta, t2px, t2py, t2pz, t2pt, t2eta;
  int t1pdg, t2pdg, runNumber, eventNumber, crossing;
  lc.SetBranchStatus("*", 0);
  auto bindL = [&](const char* n, void* a)
  {
    lc.SetBranchStatus(n, 1);
    lc.SetBranchAddress(n, a);
  };
  bindL("Lambda0_mass", &mass);
  bindL("Lambda0_x", &lx);
  bindL("Lambda0_y", &ly);
  bindL("Lambda0_z", &lz);
  bindL("Lambda0_px", &lpx);
  bindL("Lambda0_py", &lpy);
  bindL("Lambda0_pz", &lpz);
  bindL("Lambda0_pT", &lpt);
  bindL("primary_vertex_x", &pvx);
  bindL("primary_vertex_y", &pvy);
  bindL("primary_vertex_z", &pvz);
  bindL("track_1_track_2_DCA", &pairDCA);
  bindL("track_1_px", &t1px);
  bindL("track_1_py", &t1py);
  bindL("track_1_pz", &t1pz);
  bindL("track_1_pT", &t1pt);
  bindL("track_1_pseudorapidity", &t1eta);
  bindL("track_1_PDG_ID", &t1pdg);
  bindL("track_1_PV_DCA_xy", &dxy1);
  bindL("track_2_px", &t2px);
  bindL("track_2_py", &t2py);
  bindL("track_2_pz", &t2pz);
  bindL("track_2_pT", &t2pt);
  bindL("track_2_pseudorapidity", &t2eta);
  bindL("track_2_PDG_ID", &t2pdg);
  bindL("track_2_PV_DCA_xy", &dxy2);
  bindL("runNumber", &runNumber);
  bindL("eventNumber", &eventNumber);
  bindL("track_1_bunch_crossing", &crossing);

  // centrality_MBD (KFParticle_sPHENIX::useCentrality); the type is taken from the first file
  float centF = 0.f;
  double centD = 0.;
  int centI = 0;
  int centType = 0;  // 0 none, 1 float, 2 double, 3 int
  if (nLamFiles > 0 && lc.LoadTree(0) >= 0)
  {
    if (TLeaf* lf = lc.GetLeaf("centrality_MBD"))
    {
      const std::string tn = lf->GetTypeName();
      if (tn == "Float_t") { centType = 1; bindL("centrality_MBD", &centF); }
      else if (tn == "Double_t") { centType = 2; bindL("centrality_MBD", &centD); }
      else if (tn == "Int_t") { centType = 3; bindL("centrality_MBD", &centI); }
      else std::cout << "centrality_MBD has unsupported type " << tn << ", centrality classes off" << std::endl;
    }
  }
  const bool hasCent = centType > 0;
  auto centValue = [&]() -> double
  {
    if (centType == 1) return centF;
    if (centType == 2) return centD;
    if (centType == 3) return centI;
    return std::numeric_limits<double>::quiet_NaN();
  };
  std::cout << "centrality: " << (hasCent ? "centrality_MBD found, histograms per class" : "no centrality_MBD branch, all candidates only")
            << std::endl;

  // ---------------- histograms ----------------
  // class index 0 = all candidates (no suffix), 1 + i = kCentClasses[i] (suffix _<tag>)
  const int nCls = 1 + (hasCent ? static_cast<int>(kCentClasses.size()) : 0);
  auto sfx = [&](int cls) -> std::string { return cls == 0 ? std::string() : "_" + kCentClasses[cls - 1].tag; };
  auto clsTitle = [&](int cls) -> std::string
  {
    if (cls == 0) return std::string();
    const CentClass& cc0 = kCentClasses[cls - 1];
    return TString::Format(", %.0f-%.0f%%", cc0.lo, cc0.hi).Data();
  };
  TH1::AddDirectory(kFALSE);
  const char* typeName[2] = {"same", "mixed"};
  const char* regName[2] = {"peak", "side"};
  const char* regTitle[2] = {"#Lambda peak", "#Lambda sidebands"};
  const std::string bTitle = (cfg.bachMass == kKaonMass) ? "K" : "#pi";
  // h[type][region][class][category]
  // hEta[type][region][class][category]: m vs |eta| of the pair, all pT
  std::vector<std::vector<TH2F*>> h[2][2], hEta[2][2];
  for (int t = 0; t < 2; ++t)
    for (int r = 0; r < 2; ++r)
    {
      h[t][r].resize(nCls);
      hEta[t][r].resize(nCls);
      for (int k = 0; k < nCls; ++k)
        for (int c = 0; c < nCat; ++c)
        {
          h[t][r][k].push_back(new TH2F(TString::Format("h_%s_%s_%s%s", typeName[t], cfg.cat[c].c_str(), regName[r], sfx(k).c_str()),
                                        TString::Format("%s %s, %s%s;m(#Lambda%s) [GeV/c^{2}];p_{T} [GeV/c]", typeName[t], cfg.catTitle[c].c_str(),
                                                        regTitle[r], clsTitle(k).c_str(), bTitle.c_str()),
                                        cfg.nMass, cfg.mMin, cfg.mMax, kNPt, kPtMin, kPtMax));
          hEta[t][r][k].push_back(new TH2F(TString::Format("h_%s_%s_%s_abseta%s", typeName[t], cfg.cat[c].c_str(), regName[r], sfx(k).c_str()),
                                           TString::Format("%s %s, %s%s;m(#Lambda%s) [GeV/c^{2}];|#eta|", typeName[t], cfg.catTitle[c].c_str(),
                                                           regTitle[r], clsTitle(k).c_str(), bTitle.c_str()),
                                           cfg.nMass, cfg.mMin, cfg.mMax, 30, 0., 1.5));
        }
    }
  TH1F* hDca[2];
  TH1F* hMotherL[2];
  TH1F* hLambdaL[2];
  for (int t = 0; t < 2; ++t)
  {
    hDca[t] = new TH1F(TString::Format("h_pair_dca_%s", typeName[t]),
                       TString::Format("DCA(#Lambda, bachelor), %s, all other cuts passed;DCA [cm];pairs", typeName[t]), 200, 0., cfg.dcaHistMax);
    hMotherL[t] = new TH1F(TString::Format("h_mother_decay_length_%s", typeName[t]),
                           TString::Format("mother decay length, %s, accepted pairs;L [cm];pairs", typeName[t]), 300, -5., 25.);
    hLambdaL[t] = new TH1F(TString::Format("h_lambda_decay_length_from_mother_%s", typeName[t]),
                           TString::Format("#Lambda decay length from the mother vertex, %s, accepted pairs;L [cm];pairs", typeName[t]), 300, -5., 25.);
  }
  TH1F* hCheck[2] = {new TH1F("h_fieldcheck_dca_nominal", TString::Format("same event, right sign, |m - %.4f| < %.0f MeV, B_{z} = %+.2f T;DCA(#Lambda, bachelor) [cm];pairs", cfg.checkCenter, 1000. * cfg.checkHalf, bz), 200, 0., cfg.dcaHistMax),
                     new TH1F("h_fieldcheck_dca_flipped", TString::Format("same event, right sign, |m - %.4f| < %.0f MeV, B_{z} = %+.2f T;DCA(#Lambda, bachelor) [cm];pairs", cfg.checkCenter, 1000. * cfg.checkHalf, -bz), 200, 0., cfg.dcaHistMax)};
  TH1F* hNMix = new TH1F("h_n_mixed_events", "mixed events per #Lambda;events;#Lambda", kMixDepth + 2, -0.5, kMixDepth + 1.5);
  std::vector<TH1F*> hLamMass;
  for (int k = 0; k < nCls; ++k)
    hLamMass.push_back(new TH1F(TString::Format("h_lambda_mass%s", sfx(k).c_str()),
                                TString::Format("#Lambda pool after the pair-independent #Lambda cuts%s;m(p#pi) [GeV/c^{2}];#Lambda", clsTitle(k).c_str()),
                                100, 1.09, 1.14));
  TH1F* hBachPt = new TH1F("h_bachelor_pt", "accepted bachelors;p_{T} [GeV/c];tracks", 100, 0., 3.);
  TH1D* hCount = new TH1D("h_counters", "counters", 12, 0.5, 12.5);
  const char* cLab[12] = {"Lambda entries", "Lambda accepted", "Lambda matched to row", "Collect rows", "rows in pool", "same pairs",
                          "mixed pairs", "rows skipped (class)", "rows multi-vtx", "Lambda unmatched", "rows with track state",
                          "rows with centrality"};
  for (int i = 0; i < 12; ++i) hCount->GetXaxis()->SetBinLabel(i + 1, cLab[i]);
  TH1D* hScale = new TH1D("h_sideband_scale", "peak width / sideband width (bin1 / bin2 after hadd)", 2, 0.5, 2.5);
  hScale->SetBinContent(1, cfg.peakHalf / (cfg.sideHi - cfg.sideLo));
  hScale->SetBinContent(2, 1.);
  // reference-point diagnostics: PV x, y of accepted Lambdas (TPC-only: compare with beamX, beamY)
  TH2F* hRefXY = new TH2F("h_ref_xy", "primary vertex of accepted #Lambda;x_{PV} [cm];y_{PV} [cm]", 200, -1., 1., 200, -1., 1.);
  TH1F* hLamRxy = new TH1F("h_lambda_rxy", "#Lambda decay radius from the reference point (beam spot or PV);R_{xy} [cm];#Lambda", 300, 0., 30.);
  // centrality bookkeeping
  TH1F* hCentLam = new TH1F("h_centrality_lambda", "centrality_MBD of accepted #Lambda (NaN -> -1: other crossing);centrality bin;#Lambda",
                            102, -1.5, 100.5);
  TH1F* hCentRow = new TH1F("h_centrality_rows", "event centrality of Collect rows at crossing 0;centrality bin;vertices", 100, 0.5, 100.5);
  TH1D* hEvCls = new TH1D("h_events_cent", "Collect rows (vertices) at crossing 0 per centrality class;;vertices", static_cast<int>(kCentClasses.size()),
                          0.5, kCentClasses.size() + 0.5);
  for (std::size_t i = 0; i < kCentClasses.size(); ++i) hEvCls->GetXaxis()->SetBinLabel(i + 1, kCentClasses[i].tag.c_str());

  // ---------------- read the Lambda pool ----------------
  std::map<std::tuple<int, int, int>, std::vector<Lam>> lambdas;
  std::map<std::pair<int, int>, double> eventCent;  // (run, event) -> centrality bin of the triggered crossing
  const long long nL = lc.GetEntries();
  long long nAcc = 0;
  for (long long i = 0; i < nL; ++i)
  {
    lc.GetEntry(i);
    hCount->Fill(1);
    const double cent = centValue();
    if (hasCent && validCent(cent)) eventCent.emplace(std::make_pair(runNumber, eventNumber), cent);
    const double dm = std::abs(mass - cfg.lamMass);
    int region = -1;
    if (dm < cfg.peakHalf)
      region = 0;
    else if (dm > cfg.sideLo && dm < cfg.sideHi)
      region = 1;
    if (region < 0) continue;
    const bool t1p = std::abs(t1pdg) == 2212, t2p = std::abs(t2pdg) == 2212;
    if (t1p == t2p) continue;
    Lam l;
    const V3 p1 = {t1px, t1py, t1pz}, p2 = {t2px, t2py, t2pz};
    l.pP = t1p ? p1 : p2;
    l.pPi = t1p ? p2 : p1;
    l.ptP = t1p ? t1pt : t2pt;
    l.ptPi = t1p ? t2pt : t1pt;
    l.etaP = t1p ? t1eta : t2eta;
    l.etaPi = t1p ? t2eta : t1eta;
    l.qP = (t1p ? t1pdg : t2pdg) > 0 ? +1 : -1;
    l.qPi = (t1p ? t2pdg : t1pdg) > 0 ? +1 : -1;
    l.sign = l.qP;

    if (cfg.minProtonPt >= 0. && l.ptP <= cfg.minProtonPt) continue;
    if (cfg.minLambdaPionPt >= 0. && l.ptPi <= cfg.minLambdaPionPt) continue;
    if (cfg.maxLambdaPairDCA >= 0. && pairDCA >= cfg.maxLambdaPairDCA) continue;
    if (cfg.minLambdaDaughterAbsDcaXY >= 0. && std::min(std::abs(dxy1), std::abs(dxy2)) <= cfg.minLambdaDaughterAbsDcaXY) continue;
    l.p = {lpx, lpy, lpz};
    l.u = (1. / norm(l.p)) * l.p;
    // reference point: the PV, or (TPC-only) the beam spot in x, y and the PV in z
    const double refx = cfg.useBeamSpot ? cfg.beamX : pvx, refy = cfg.useBeamSpot ? cfg.beamY : pvy;
    l.sv = {lx - refx, ly - refy, lz - pvz};
    if (cfg.minLambdaRxy >= 0. && std::hypot(l.sv.x, l.sv.y) <= cfg.minLambdaRxy) continue;
    if (!cfg.cascade)
    {
      const double proj = dot(l.sv, l.u), dd = norm(l.sv);
      if (proj <= cfg.minLambdaL_PV) continue;
      if ((dd > 0. ? proj / dd : -2.) <= cfg.minLambdaDira_PV) continue;
    }
    if (cfg.minLambdaPt >= 0. && lpt <= cfg.minLambdaPt) continue;
    if (cfg.k0sVetoHalf >= 0. && std::abs(mass2body(l.pP, kPionMass, l.pPi, kPionMass) - kK0sMass) < cfg.k0sVetoHalf) continue;
    if (cfg.protonHigherPt && l.ptP <= l.ptPi) continue;
    if (cfg.qdphiHi > cfg.qdphiLo)
    {
      const double q = l.qP * dphiDeg(l.pP, l.pPi);
      if (q > cfg.qdphiLo && q < cfg.qdphiHi) continue;
    }
    if (cfg.dphiOpening)
    {
      // V0 study: phi(+) - phi(-) >= 0.8 - 0.4 min(pT, 2) [rad]; phi(+) - phi(-) = q_p (phi_p - phi_pi)
      const double opening = l.qP * dphiDeg(l.pP, l.pPi) * TMath::Pi() / 180.;
      if (opening < cfg.dphiA - cfg.dphiB * std::min(static_cast<double>(lpt), cfg.dphiPtMax)) continue;
    }
    if (cfg.maxAbsAlpha >= 0.)
    {
      // Armenteros alpha = (pL(+) - pL(-)) / (pL(+) + pL(-)) along the Lambda direction
      const double pLp = dot(l.pP, l.u), pLpi = dot(l.pPi, l.u);
      const double pLpos = l.qP > 0 ? pLp : pLpi, pLneg = l.qP > 0 ? pLpi : pLp;
      const double alpha = (pLpos + pLneg) != 0. ? (pLpos - pLneg) / (pLpos + pLneg) : 2.;
      if (std::abs(alpha) >= cfg.maxAbsAlpha) continue;
    }
    if (std::abs(l.etaP - l.etaPi) < kDupMaxDeta && angleDeg(l.pP, l.pPi) < kDupMaxAngleDeg) continue;
    l.region = region;
    l.pvz = pvz;
    l.cent = cent;
    lambdas[std::make_tuple(runNumber, eventNumber, crossing)].push_back(l);
    hLamMass[0]->Fill(mass);
    hRefXY->Fill(pvx, pvy);
    hLamRxy->Fill(std::hypot(l.sv.x, l.sv.y));
    for (int k : centClassesOf(cent)) hLamMass[1 + k]->Fill(mass);
    if (hasCent) hCentLam->Fill(std::isfinite(cent) ? cent : -1.);
    hCount->Fill(2);
    ++nAcc;
  }
  std::cout << "Lambdas: " << nL << " entries, " << nAcc << " accepted (peak + sidebands) in " << lambdas.size() << " vertices";
  if (hasCent) std::cout << ", " << eventCent.size() << " events with a valid centrality";
  std::cout << std::endl;

  // ======================= 2) Collect rows =======================
  TChain cc("outTree");
  const int nColFiles = addFiles(cc, colPrefix);
  std::cout << "Collect: " << nColFiles << " files" << std::endl;
  if (nColFiles == 0 || nLamFiles == 0)
  {
    std::cout << "Nothing to do." << std::endl;
    return;
  }
  constexpr int kMaxTr = 5000;  // Au+Au: up to a few thousand tracks per vertex
  int cRun, cEvt, cXing, cNvtxXing, cVtxNtr, ntr;
  double vtxx = 0., vtxy = 0., vtxz = 0.;
  ULong64_t bco = ~0ULL;
  std::vector<float> chg(kMaxTr), pt(kMaxTr), eta(kMaxTr), phi(kMaxTr), dcaxy(kMaxTr), dcaz(kMaxTr);
  std::vector<float> tx(kMaxTr), ty(kMaxTr), tz(kMaxTr), tpx(kMaxTr), tpy(kMaxTr), tpz(kMaxTr);
  std::vector<UChar_t> ntpc(kMaxTr), nmvtx(kMaxTr), nintt(kMaxTr);
  std::vector<float> quality(kMaxTr, 0.f);
  cc.SetBranchStatus("*", 0);
  auto bindC = [&](const char* n, void* a)
  {
    cc.SetBranchStatus(n, 1);
    cc.SetBranchAddress(n, a);
  };
  bindC("run", &cRun);
  bindC("evt", &cEvt);
  bindC("crossing", &cXing);
  bindC("nvtxXing", &cNvtxXing);
  bindC("vtxntr", &cVtxNtr);
  bindC("vtxx", &vtxx);
  bindC("vtxy", &vtxy);
  bindC("vtxz", &vtxz);
  const bool hasBco = cc.GetBranch("bco") != nullptr;
  if (hasBco) bindC("bco", &bco);
  bindC("ntr", &ntr);
  bindC("chg", chg.data());
  bindC("pt", pt.data());
  bindC("eta", eta.data());
  bindC("phi", phi.data());
  bindC("dcaxy", dcaxy.data());
  bindC("dcaz", dcaz.data());
  bindC("ntpc", ntpc.data());
  bindC("nmvtx", nmvtx.data());
  bindC("nintt", nintt.data());
  bool hasQuality = false;
  if (cc.LoadTree(0) >= 0)
    if (TLeaf* lq = cc.GetLeaf("quality")) hasQuality = std::string(lq->GetTypeName()) == "Float_t";  // Collect sec.12c: Float_t
  if (hasQuality && cfg.maxBachQuality > 0.) bindC("quality", quality.data());
  if (cfg.maxBachQuality > 0. && !hasQuality) std::cout << "WARNING: no Float_t quality branch in Collect, bachelor quality cut off" << std::endl;
  const bool hasState = cc.GetBranch("x") && cc.GetBranch("px");
  if (hasState)
  {
    bindC("x", tx.data());
    bindC("y", ty.data());
    bindC("z", tz.data());
    bindC("px", tpx.data());
    bindC("py", tpy.data());
    bindC("pz", tpz.data());
  }
  std::cout << "track state (x,y,z,px,py,pz): " << (hasState ? "yes, helix propagation" : "NO, straight-line approximation") << std::endl;
  if (cfg.cascade && !hasState)
  {
    std::cout << "ERROR: " << channel << " needs the track state in the Collect tree (setStoreTrackState(true))." << std::endl;
    return;
  }

  // mixing class: centrality decile (rows at crossing 0 with a centrality) or vtxntr class (others)
  const int nMult = static_cast<int>(kMixMultEdges.size()) - 1;
  const int nMixClass = kCentMixBins + nMult;
  std::vector<std::deque<Ev>> pools(kMixZBins * nMixClass);
  int currentRun = -1;
  const long long nRows = maxRows > 0 ? std::min(maxRows, cc.GetEntries()) : cc.GetEntries();
  std::vector<Bach> bach;
  std::vector<int> lamCls;
  PairOut o;
  long long nTruncated = 0;
  for (long long i = 0; i < nRows; ++i)
  {
    cc.GetEntry(i);
    if (i % 200000 == 0) std::cout << "row " << i << " / " << nRows << std::endl;
    hCount->Fill(4);
    if (hasState) hCount->Fill(11);
    if (cRun != currentRun)
    {
      for (auto& p : pools) p.clear();
      currentRun = cRun;
    }
    if (kSkipMultiVertexCrossings && cNvtxXing > 1)
    {
      hCount->Fill(9);
      continue;
    }
    if (ntr > kMaxTr) ++nTruncated;

    // event centrality of this row (only the triggered crossing has one)
    double rowCent = std::numeric_limits<double>::quiet_NaN();
    if (hasCent && cXing == 0)
    {
      const auto ec = eventCent.find(std::make_pair(cRun, cEvt));
      if (ec != eventCent.end()) rowCent = ec->second;
    }
    if (validCent(rowCent))
    {
      hCount->Fill(12);
      hCentRow->Fill(rowCent);
      for (int k : centClassesOf(rowCent)) hEvCls->Fill(k + 1);
    }

    bach.clear();
    const int n = std::min(ntr, kMaxTr);
    for (int k = 0; k < n; ++k)
    {
      if (pt[k] <= cfg.minBachPt) continue;
      if (ntpc[k] < cfg.minTPC || nmvtx[k] < cfg.minMVTX || nintt[k] < cfg.minINTT) continue;
      if (cfg.maxBachQuality > 0. && hasQuality && quality[k] >= cfg.maxBachQuality) continue;
      // DCA_xy to the PV (Collect) or, with the beam spot, of the straight line through the stored
      // state (the PCA to the vertex, < mm from the beam) to the beam spot
      double adxy = std::abs(dcaxy[k]);
      if (cfg.useBeamSpot && hasState)
      {
        const double rx = tx[k] - cfg.beamX, ry = ty[k] - cfg.beamY, ptk = std::hypot(tpx[k], tpy[k]);
        if (ptk > 0.) adxy = std::abs(rx * tpy[k] - ry * tpx[k]) / ptk;
      }
      if (cfg.minBachAbsDcaXY >= 0. && adxy <= cfg.minBachAbsDcaXY) continue;
      if (cfg.maxBachAbsDcaXY >= 0. && adxy >= cfg.maxBachAbsDcaXY) continue;
      Bach b;
      b.q = chg[k] > 0 ? +1 : -1;
      b.pt = pt[k];
      b.eta = eta[k];
      b.phi = phi[k];
      b.dcaz = dcaz[k];
      if (hasState)
      {
        b.state = true;
        b.p = {tpx[k], tpy[k], tpz[k]};
        b.pt = std::hypot(b.p.x, b.p.y);
        // same reference point as the Lambda: the PV, or the beam spot in x, y and the PV in z
        b.r0 = {tx[k] - (cfg.useBeamSpot ? cfg.beamX : vtxx), ty[k] - (cfg.useBeamSpot ? cfg.beamY : vtxy), tz[k] - vtxz};
      }
      else
      {
        b.p = {pt[k] * std::cos(phi[k]), pt[k] * std::sin(phi[k]), pt[k] * std::sinh(eta[k])};
        b.r0 = {0., 0., dcaz[k]};
      }
      bach.push_back(b);
      hBachPt->Fill(b.pt);
    }

    const int zb = zBin(vtxz);
    int mixClass = centMixBin(rowCent);
    if (mixClass < 0)
    {
      const int mb = multBin(cVtxNtr);
      mixClass = mb >= 0 ? kCentMixBins + mb : -1;
    }
    const bool classOK = zb >= 0 && mixClass >= 0;
    if (!classOK) hCount->Fill(8);

    auto it = lambdas.find(std::make_tuple(cRun, cEvt, cXing));
    if (it != lambdas.end())
    {
      for (Lam& l : it->second)
      {
        if (std::abs(l.pvz - vtxz) > kMaxLambdaRowDz) continue;
        l.used = true;
        hCount->Fill(3);
        // histogram classes of this Lambda: all + its centrality classes
        lamCls.assign(1, 0);
        for (int k : centClassesOf(l.cent)) lamCls.push_back(1 + k);
        // same event
        for (const Bach& b : bach)
        {
          // field-sign check (right sign, signal window, all cuts but the pair DCA)
          if (rightSign(cfg, l, b) && b.state && hCheck[1]->GetEntries() < kFieldCheckMax)
          {
            PairOut c2;
            if (evalPair(cfg, l, b, -bz, c2, true) && std::abs(c2.m - cfg.checkCenter) < cfg.checkHalf) hCheck[1]->Fill(c2.dca);
          }
          if (!evalPair(cfg, l, b, bz, o, true)) continue;
          hDca[0]->Fill(o.dca);
          if (rightSign(cfg, l, b) && b.state && std::abs(o.m - cfg.checkCenter) < cfg.checkHalf) hCheck[0]->Fill(o.dca);
          if (!passDca(cfg, b, o)) continue;
          for (int k : lamCls)
            for (int c : catsOf(cfg, l, b))
            {
              h[0][l.region][k][c]->Fill(o.m, o.pt);
              hEta[0][l.region][k][c]->Fill(o.m, o.absEta);
            }
          hMotherL[0]->Fill(o.motherL);
          if (cfg.cascade) hLambdaL[0]->Fill(o.lambdaL);
          hCount->Fill(6);
        }
        // mixed: partners from the pool of this row's class (same centrality decile)
        int nUsed = 0;
        if (classOK)
        {
          const auto& pool = pools[zb * nMixClass + mixClass];
          for (auto pe = pool.rbegin(); pe != pool.rend() && nUsed < kMixDepth; ++pe)
          {
            if (std::abs(pe->evt - cEvt) < kMixMinEventGap) continue;
            if (hasBco && bco != ~0ULL && pe->bco != ~0ULL)
            {
              const unsigned long long d = bco > pe->bco ? bco - pe->bco : pe->bco - bco;
              if (d < kMixMinBcoGap) continue;
            }
            ++nUsed;
            for (const Bach& b : pe->b)
            {
              if (!evalPair(cfg, l, b, bz, o, true)) continue;
              hDca[1]->Fill(o.dca);
              if (!passDca(cfg, b, o)) continue;
              for (int k : lamCls)
                for (int c : catsOf(cfg, l, b))
                {
                  h[1][l.region][k][c]->Fill(o.m, o.pt);
                  hEta[1][l.region][k][c]->Fill(o.m, o.absEta);
                }
              hMotherL[1]->Fill(o.motherL);
              if (cfg.cascade) hLambdaL[1]->Fill(o.lambdaL);
              hCount->Fill(7);
            }
          }
        }
        hNMix->Fill(nUsed);
      }
    }

    if (classOK && !bach.empty())
    {
      auto& pool = pools[zb * nMixClass + mixClass];
      Ev e;
      e.evt = cEvt;
      e.bco = hasBco ? static_cast<unsigned long long>(bco) : ~0ULL;
      e.b = bach;
      pool.push_back(std::move(e));
      if (static_cast<int>(pool.size()) > kMixPoolSize) pool.pop_front();
      hCount->Fill(5);
    }
  }
  if (nTruncated > 0) std::cout << "WARNING: " << nTruncated << " rows with more than " << kMaxTr << " tracks (truncated)" << std::endl;

  long long nUnmatched = 0;
  for (const auto& kv : lambdas)
    for (const Lam& l : kv.second)
      if (!l.used) ++nUnmatched;
  hCount->SetBinContent(10, nUnmatched);
  std::cout << "Lambdas not matched to a Collect row: " << nUnmatched << " of " << nAcc << std::endl;
  std::cout << "field check: mean DCA nominal " << hCheck[0]->GetMean() << " (" << hCheck[0]->GetEntries() << "), flipped "
            << hCheck[1]->GetMean() << " (" << hCheck[1]->GetEntries() << ") -- the correct Bz sign gives the smaller DCA" << std::endl;
  if (hasCent)
  {
    std::cout << "rows (vertices) at crossing 0 per class:";
    for (std::size_t k = 0; k < kCentClasses.size(); ++k) std::cout << " " << kCentClasses[k].tag << " " << hEvCls->GetBinContent(k + 1);
    std::cout << std::endl;
  }

  TFile f(out.c_str(), "RECREATE");
  for (int t = 0; t < 2; ++t)
    for (int r = 0; r < 2; ++r)
      for (int k = 0; k < nCls; ++k)
      {
        for (TH2F* hh : h[t][r][k]) hh->Write();
        for (TH2F* hh : hEta[t][r][k]) hh->Write();
      }
  for (int t = 0; t < 2; ++t)
  {
    hDca[t]->Write();
    hMotherL[t]->Write();
    if (cfg.cascade) hLambdaL[t]->Write();
  }
  hCheck[0]->Write();
  hCheck[1]->Write();
  hNMix->Write();
  for (TH1F* hh : hLamMass) hh->Write();
  hBachPt->Write();
  hRefXY->Write();
  hLamRxy->Write();
  hCount->Write();
  hScale->Write();
  if (hasCent)
  {
    hCentLam->Write();
    hCentRow->Write();
    hEvCls->Write();
  }
  f.Close();
  std::cout << "same pairs " << hCount->GetBinContent(6) << ", mixed pairs " << hCount->GetBinContent(7) << "  ->  " << out << std::endl;
}