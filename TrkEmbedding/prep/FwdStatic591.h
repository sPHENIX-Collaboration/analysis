// [emb-591] FwdStatic591.h: second-order static E field for the forward-transport map (prep/fwdmapr.C, ana.591 / CDB
//   2026p007).
// PHGarfieldForwardTransport (ana.591) disables second-order mode in InitRun ("The forward field has no static map
// yet") and its ForwardDrift uses GetForwardElectricFieldVcm, which has no static term, while the ana.591
// reconstruction (second order on) corrects for Tpc_PolySeeding_StaticEField3D (+ its kEff-proportional part). Without
// it the map misses ~0.09 cm RMS in r*dphi and the embedded pi+/pi- pT is biased by +-2%. Access to the private members
// uses the friend struct PHGarfieldForwardFieldTest.
//   loadStatic():   load the static maps after InitRun (FWDLOADSTATIC=1)
//   forwardDrift(): copy of PHGarfieldForwardTransport::ForwardDrift (coresoftware
//                   calibrations/tpc/TpcForwardTransport) with the static field added (FWDREPLICA=2); FWDREPLICA=1
//                   reproduces the library map bin by bin.
#include <phgarfield/PHGarfield.h>
#include <tpcforwardtransport/PHGarfieldForwardTransport.h>
#include <Garfield/MediumMagboltz.hh>
#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <string>
#include <cstdio>
struct PHGarfieldForwardFieldTest
{
  // [emb-591] PHGarfieldForwardTransport::InitRun does not load the second-order static field; load it after InitRun as
  //   the reco does
  static bool loadStatic(PHGarfield* g, const std::string& s0, const std::string& s1, double keffRef)
  {
    bool ok = g->LoadStaticElectricFieldCorrections3D(s0, 0) && g->LoadStaticElectricFieldCorrections3D(s1, 1);
    g->m_useSecondOrderCorrections = true;
    g->m_secondOrderActive = ok;
    if (keffRef > 0) g->m_staticKeffReference = keffRef;
    printf("FWDSTATIC loaded %d keffRef %.5f static3D %d %d keff3D %d %d\n", (int) ok, g->m_staticKeffReference,
           (int) (g->m_staticField3DCorrection[0][0] != nullptr), (int) (g->m_staticField3DCorrection[1][0] != nullptr),
           (int) (g->m_staticKeffField3DCorrection[0][0] != nullptr),
           (int) (g->m_staticKeffField3DCorrection[1][0] != nullptr));
    return ok;
  }
  // [emb-591] copy of PHGarfieldForwardTransport::ForwardDrift (coresoftware master) that adds the second-order static
  //   field
  // (PHGarfield::AddStaticElectricFieldCorrections, as PHGarfield::GetElectricFieldVcm in the reconstruction) to the
  //   forward field.
  // With addStatic = false it must reproduce the library ForwardDrift exactly (checked).
  static bool forwardDrift(const PHGarfieldForwardTransport* g, double x_cm, double y_cm, double z_cm,
                           const double readout_abs_z_cm, const double step_ns,
                           PHGarfieldForwardTransport::ForwardDriftResult& result, const bool addStatic)
  {
    using S = PHGarfieldForwardTransport::ForwardDriftStatus;
    result = PHGarfieldForwardTransport::ForwardDriftResult{};
    result.x_cm = x_cm;
    result.y_cm = y_cm;
    result.z_cm = z_cm;
    if (!g->m_forwardTransportMode || !g->IsReady())
    {
      result.status = S::NotInitialized;
      return false;
    }
    if (!std::isfinite(x_cm) || !std::isfinite(y_cm) || !std::isfinite(z_cm) ||
        readout_abs_z_cm <= g->m_centralMembraneHalfWidth || step_ns <= 0.0)
    {
      result.status = S::InvalidInput;
      return false;
    }
    constexpr double z_tol = 1.0e-9, r_tol = 1.0e-9;
    if (z_cm == 0.0 || std::abs(z_cm) < g->m_centralMembraneHalfWidth - z_tol)
    {
      result.status = S::OutsideDriftVolume;
      return false;
    }
    const double side_sign = z_cm > 0.0 ? 1.0 : -1.0, target_z_cm = side_sign * readout_abs_z_cm,
                 r0 = std::hypot(x_cm, y_cm);
    if (side_sign * (z_cm - target_z_cm) > z_tol || r0 < g->m_driftInnerRadius - r_tol ||
        r0 > g->m_driftOuterRadius + r_tol)
    {
      result.status = S::OutsideDriftVolume;
      return false;
    }
    if (!g->MagneticFieldDomainContains(x_cm, y_cm, z_cm))
    {
      result.status = S::LeftMagneticFieldMap;
      return false;
    }
    if (std::abs(target_z_cm - z_cm) <= z_tol)
    {
      result.z_cm = target_z_cm;
      result.status = S::ReachedReadout;
      result.reached_readout = true;
      return true;
    }
    double t_ns = 0.0;
    for (unsigned int step = 0; step < PHGarfieldForwardTransport::MaxForwardDriftSteps; ++step)
    {
      double ex = 0, ey = 0, ez = 0, bx = 0, by = 0, bz = 0, vx = 0, vy = 0, vz = 0;
      g->GetMagneticFieldTesla(x_cm, y_cm, z_cm, bx, by, bz);
      g->GetForwardElectricFieldVcm(x_cm, y_cm, z_cm, ex, ey, ez, 1.0);
      if (addStatic && g->m_secondOrderActive)
        g->AddStaticElectricFieldCorrections(std::hypot(x_cm, y_cm), std::atan2(y_cm, x_cm), z_cm, ex, ey, ez);
      const bool ok = g->m_gas->ElectronVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
      if (!ok || !std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz) ||
          (vx == 0.0 && vy == 0.0 && vz == 0.0))
      {
        result.status = S::InvalidVelocity;
        return false;
      }
      const double ttr = (target_z_cm - z_cm) / vz;
      if (!std::isfinite(ttr) || ttr <= 0.0)
      {
        result.status = S::WrongDirection;
        return false;
      }
      const bool reach = ttr <= step_ns;
      const double dt = reach ? ttr : step_ns;
      const double px = x_cm, py = y_cm;
      x_cm += vx * dt;
      y_cm += vy * dt;
      z_cm += vz * dt;
      t_ns += dt;
      if (reach) z_cm = target_z_cm;
      result.x_cm = x_cm;
      result.y_cm = y_cm;
      result.z_cm = z_cm;
      result.drift_time_ns = t_ns;
      result.steps = step + 1;
      const double rc = std::hypot(x_cm, y_cm);
      if (!std::isfinite(rc))
      {
        result.status = S::InvalidVelocity;
        return false;
      }
      if (!g->MagneticFieldDomainContains(x_cm, y_cm, z_cm))
      {
        result.status = S::LeftMagneticFieldMap;
        return false;
      }
      const double dx = x_cm - px, dy = y_cm - py, l2 = dx * dx + dy * dy;
      double f = 0.0;
      if (l2 > 0.0) f = std::clamp(-(px * dx + py * dy) / l2, 0.0, 1.0);
      const double rmin = std::hypot(px + f * dx, py + f * dy), rmax = std::max(std::hypot(px, py), rc);
      if (!std::isfinite(rmin) || !std::isfinite(rmax))
      {
        result.status = S::InvalidVelocity;
        return false;
      }
      if (rmin < g->m_driftInnerRadius - r_tol || rmax > g->m_driftOuterRadius + r_tol)
      {
        result.status = S::LeftDriftVolume;
        return false;
      }
      if (reach)
      {
        result.status = S::ReachedReadout;
        result.reached_readout = true;
        return true;
      }
    }
    result.status = S::MaxSteps;
    return false;
  }
};
