#include "FwdStatic591.h"
// [emb-prod] TPC static distortion map for pass-1 simulation, from PHGarfield forward transport with the run-79516
// data-mode configuration of ana581 PolySeeding (P/T-corrected CM field, kEff, frame charge, IFC south offset).
// Output: TPC_STATIC_DISTORTION format (PHG4TpcDistortion): dR [cm], dP [rad], dZ [cm] added to the ionisation point.
//   dZ is defined so that the PHG4 time (L - |z+dZ|)/v_sim equals the Garfield drift time, with L = readout |z|.
R__LOAD_LIBRARY(libPHGarfield.so)
R__LOAD_LIBRARY(libTpcForwardTransport.so)
#include <tpcforwardtransport/PHGarfieldForwardTransport.h>
#include <phool/recoConsts.h>
#include <ffamodules/CDBInterface.h>
// [emb-v2l] fwdmapr: fwdmap.C with the run-dependent inputs as arguments (run = CDB timestamp; CM field = P/T-corrected
// value; kEff side0/1 = final PolySeeding kEff; IFC South offset), all from the data-mode PolySeeding InitRun lines of
// that run (initrun.sh). tmpl "cdb" = CDB TPC_STATIC_DISTORTION of that run (binning template and comparison).
// [emb-591] CDB global tag (env FWDTAG, default 2026p005) and PHGarfield survey geometry (env FWDSURVEY=1; the run3oo
// ana591 production uses the survey geometry in Tpc_PolyClusterizer) as options.
void fwdmapr(int run, double cm, double k0, double k1, double ifcS, const char* tmpl, const char* out, int zstride = 1,
             double step_ns = 1.5625, double vsim = 0.007384)
{
  auto* rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", getenv("FWDTAG") ? getenv("FWDTAG") : "2026p005");
  rc->set_uint64Flag("TIMESTAMP", run);
  auto* cdb = CDBInterface::instance();
  std::string e0 = cdb->getUrl("Tpc_PolySeeding_EField3D_Side0"), e1 = cdb->getUrl("Tpc_PolySeeding_EField3D_Side1");
  std::string f0 = cdb->getUrl("Tpc_PolySeeding_ModuleFrames3D_Side0"),
              f1 = cdb->getUrl("Tpc_PolySeeding_ModuleFrames3D_Side1");
  const bool v2 =
      getenv("FWDV2") && atoi(getenv("FWDV2")) == 1;  // [emb-591] second-order maps of the ana.591 data reconstruction
  std::string s0 = cdb->getUrl("Tpc_PolySeeding_StaticEField3D_Side0"),
              s1 = cdb->getUrl("Tpc_PolySeeding_StaticEField3D_Side1");
  if (v2)
  {
    std::string a = cdb->getUrl("Tpc_PolySeeding_EField3D_v2_Side0"),
                b = cdb->getUrl("Tpc_PolySeeding_EField3D_v2_Side1");
    if (!a.empty() && !b.empty())
    {
      e0 = a;
      e1 = b;
    }
  }
  printf("FWDMAPR maps: EField3D %s | %s ; static %s | %s ; frames %s ; v2 %d\n", e0.c_str(), e1.c_str(), s0.c_str(),
         s1.c_str(), f0.c_str(), (int) v2);
  auto* g = new PHGarfieldForwardTransport(Form("FwdMap%d", run), "", k0, k1, e0, e1);
  g->SetForwardTransportMode(true);
  g->SetElectricFieldMap3D(e0, e1);
  g->SetFrameElectricFieldMap("");
  g->SetFrameElectricFieldMap3D(f0, f1);
  g->SetFrameChargeScale(-180);
  g->SetUseSurveyGeometry(getenv("FWDSURVEY") && atoi(getenv("FWDSURVEY")) == 1);
  g->SetUseBCOkEffs(false);
  g->SetUsePTCorrection(false);
  g->SetUseCDBDriftCorrections(false);
  g->SetCMFieldRunFactor(1.0, 1.0);
  g->SetDeltaT0Tbins(0.0, 0.0);
  // [emb-tilt] TPC survey position (default; env FWDTILT=0 switches it off, e.g. to reproduce the *_nosurvey maps). The
  // reconstruction PHGarfield (use_survey_geometry, default true) samples the magnetic field with the TPC at its survey
  // position, read from TPCGEOMCONTAINER in LoadCDBInputs; this standalone forward transport has no node tree, so
  // SetUseSurveyGeometry alone changes nothing. Values = G4_TrkrSimulation.C (tpc_survey_position): place (cm), rot_x,
  // rot_y (rad). Without it the map lacks the drift along the tilted B: a transverse shift proportional to the drift
  // length (~1.2 mm at the CM) -> charge-odd sin(phi) pT bias of embedded tracks.
  if (!getenv("FWDTILT") || atoi(getenv("FWDTILT")) != 0)
  {
    g->MoveTpc(-0.16775, -0.0336, -0.71365);
    g->RotateTpc(-0.00029817, 0.0014833, 0.0);
    printf("FWDMAPR survey: TPC survey position and tilt set by hand (G4_TrkrSimulation.C values)\n");
  }
  else
    printf("FWDMAPR survey: OFF (FWDTILT=0), map without the TPC survey position\n");
  if (getenv("FWDCMF0") && getenv("FWDCMF1"))
    g->SetCMFieldRunFactor(atof(getenv("FWDCMF0")), atof(getenv("FWDCMF1")));  // [emb-591] CM field factor of the reco
  if (getenv("FWDSKREF"))
    g->SetStaticKeffReference(atof(getenv("FWDSKREF")));  // [emb-591] base kEff of the static kEff-proportional field
  g->SetUseIFCVoltageDistortion(true);
  g->SetUseOFCVoltageDistortion(false);
  g->SetFieldCageVoltageOffsets(ifcS, 0.0, 0.0, 0.0);
  g->SetCMVoltageDefault(cm);
  g->SetLoadTpcFeeMap(false);
  g->SetCentralMembraneHalfWidth(0.28);
  g->SetDriftVolumeRadii(21.6, 76.4);
  g->SetMagneticFieldMap("", 1.0);
  if (v2 && !s0.empty() && !s1.empty()) g->SetStaticElectricFieldMap3D(s0, s1);  // [emb-591]
  if (getenv("FWDSECOND")) g->SetUseSecondOrderCorrections(atoi(getenv("FWDSECOND")) == 1);
  if (getenv("FWDSCOVR"))
  {
    g->SetSpaceChargeScaleSide0(k0);
    g->SetSpaceChargeScaleSide1(k1);
  }  // [emb-dchk] explicit space-charge scale override
  if (g->InitRun(nullptr) != 0 || !g->IsReady())
  {
    std::cout << "FWDMAP init failed" << std::endl;
    return;
  }
  printf("FWDMAPR loaded 3D maps: side0 %d side1 %d | frame %d %d | EField3D %s\n",
         (int) g->HasLoadedElectricFieldMap3D(0), (int) g->HasLoadedElectricFieldMap3D(1),
         (int) g->HasLoadedFrameElectricFieldMap3D(0), (int) g->HasLoadedFrameElectricFieldMap3D(1),
         g->GetElectricFieldMap3D(0).c_str());
  printf("FWDMAPR space-charge scale after InitRun: side0 %.4f side1 %.4f override %d | field corrections loaded %d\n",
         g->GetSpaceChargeScaleSide0(), g->GetSpaceChargeScaleSide1(), (int) g->GetSpaceChargeScaleOverride(),
         (int) g->HasElectricFieldCorrections());
  if (getenv("FWDLOADSTATIC") && atoi(getenv("FWDLOADSTATIC")) == 1 && v2 && !s0.empty() && !s1.empty())
    PHGarfieldForwardFieldTest::loadStatic(g, s0, s1, getenv("FWDSKREF") ? atof(getenv("FWDSKREF")) : -1);
  const double L = 102.605;
  std::string tm = tmpl;
  if (tm == "cdb") tm = cdb->getUrl("TPC_STATIC_DISTORTION");
  printf("FWDMAPR run %d CM %.3f kEff %.5f %.5f IFC-S %.0f template %s\n", run, cm, k0, k1, ifcS, tm.c_str());
  TFile* ft = TFile::Open(tm.c_str());
  TH3* tp = (TH3*) ft->Get("hIntDistortionR_posz");
  TH3* tn = (TH3*) ft->Get("hIntDistortionR_negz");
  TFile* fo = TFile::Open(out, "RECREATE");
  const char* nm[5] = {"hIntDistortionR", "hIntDistortionP", "hIntDistortionRPhi", "hIntDistortionZ",
                       "hReachesReadout"};
  TH3* H[2][5];
  for (int s = 0; s < 2; s++)
    for (int k = 0; k < 5; k++)
    {
      H[s][k] = (TH3*) (s ? tp : tn)->Clone(Form("%s_%s", nm[k], s ? "posz" : "negz"));
      H[s][k]->Reset();
      H[s][k]->SetDirectory(fo);
    }
  TH3* C[2][3] = {{(TH3*) ft->Get("hIntDistortionR_negz"), (TH3*) ft->Get("hIntDistortionRPhi_negz"),
                   (TH3*) ft->Get("hIntDistortionZ_negz")},
                  {(TH3*) ft->Get("hIntDistortionR_posz"), (TH3*) ft->Get("hIntDistortionRPhi_posz"),
                   (TH3*) ft->Get("hIntDistortionZ_posz")}};
  long n = 0, nreach = 0;
  double sum[2][3][2] = {{{0}}};
  long ns[2] = {0, 0};
  TStopwatch sw;
  sw.Start();
  for (int s = 0; s < 2; s++)
  {
    TH3* t = s ? tp : tn;
    for (int iz = 1; iz <= t->GetNbinsZ(); iz += zstride)
      for (int ir = 1; ir <= t->GetNbinsY(); ir++)
        for (int ip = 1; ip <= t->GetNbinsX(); ip++)
        {
          double phi = t->GetXaxis()->GetBinCenter(ip), r = t->GetYaxis()->GetBinCenter(ir),
                 z = t->GetZaxis()->GetBinCenter(iz);
          double rr = std::min(76.3, std::max(21.7, r));
          double az = std::min(L - 0.2, std::max(0.4, std::fabs(z)));
          double zz = s ? az : -az;
          PHGarfieldForwardTransport::ForwardDriftResult res;
          bool ok = (getenv("FWDREPLICA")
                         ? PHGarfieldForwardFieldTest::forwardDrift(g, rr * cos(phi), rr * sin(phi), zz, L, step_ns,
                                                                    res, atoi(getenv("FWDREPLICA")) == 2)
                         : g->ForwardDrift(rr * cos(phi), rr * sin(phi), zz, L, step_ns, res, true)) &&
                    res.reached_readout;
          n++;
          double dR = 0, dP = 0, dZ = 0;
          if (ok)
          {
            nreach++;
            double re = std::hypot(res.x_cm, res.y_cm);
            dR = re - rr;
            dP = TVector2::Phi_mpi_pi(atan2(res.y_cm, res.x_cm) - phi);
            dZ = (s ? 1 : -1) * ((L - az) - vsim * res.drift_time_ns);
          }
          H[s][0]->SetBinContent(ip, ir, iz, dR);
          H[s][1]->SetBinContent(ip, ir, iz, dP);
          H[s][2]->SetBinContent(ip, ir, iz, rr * dP);
          H[s][3]->SetBinContent(ip, ir, iz, dZ);
          H[s][4]->SetBinContent(ip, ir, iz, ok ? 1 : 0);
          if (ok && r > 22 && r < 76 && std::fabs(z) > 1 && std::fabs(z) < 100)
          {
            double mine[3] = {dR, rr * dP, dZ};
            for (int k = 0; k < 3; k++)
            {
              sum[s][k][0] += mine[k];
              sum[s][k][1] += C[s][k]->GetBinContent(ip, ir, iz);
            }
            ns[s]++;
          }
          if (zstride > 1)
            for (int jz = iz + 1; jz < std::min(iz + zstride, t->GetNbinsZ() + 1); jz++)
              for (int k = 0; k < 5; k++) H[s][k]->SetBinContent(ip, ir, jz, H[s][k]->GetBinContent(ip, ir, iz));
        }
  }
  printf("FWDMAP drifts %ld reached readout %ld, cpu %.0f s (%.2f ms/drift)\n", n, nreach, sw.CpuTime(),
         1000. * sw.CpuTime() / n);
  for (int s = 0; s < 2; s++)
    printf(
        "FWDMAP side %s: mean dR %.3f (CDB map %.3f) | mean r*dphi %.3f (%.3f) | mean dZ %.3f (%.3f) cm [%ld bins]\n",
        s ? "north" : "south", sum[s][0][0] / ns[s], sum[s][0][1] / ns[s], sum[s][1][0] / ns[s], sum[s][1][1] / ns[s],
        sum[s][2][0] / ns[s], sum[s][2][1] / ns[s], ns[s]);
  int ip = 8, iz = 21;
  for (int ir : {3, 8, 14, 20, 26})
    printf("FWDMAP north phi=%.2f z=%.1f r=%.1f: dR %.3f (%.3f) r*dphi %.3f (%.3f) dZ %.3f (%.3f)\n",
           tp->GetXaxis()->GetBinCenter(ip), tp->GetZaxis()->GetBinCenter(iz), tp->GetYaxis()->GetBinCenter(ir),
           H[1][0]->GetBinContent(ip, ir, iz), C[1][0]->GetBinContent(ip, ir, iz), H[1][2]->GetBinContent(ip, ir, iz),
           C[1][1]->GetBinContent(ip, ir, iz), H[1][3]->GetBinContent(ip, ir, iz), C[1][2]->GetBinContent(ip, ir, iz));
  fo->Write();
  fo->Close();
}
