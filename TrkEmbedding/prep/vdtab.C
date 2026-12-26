// CDB (2026p007) TPC drift velocity and time offset per run -> table "run v_d[cm/ns] t0[ns]"
#include <GlobalVariables.C>
#include <G4_TrkrVariables.C>
#include <Trkr_TpcReadoutInit.C>
#include <ffamodules/CDBInterface.h>
#include <phool/recoConsts.h>
#include <fstream>
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libtpc.so)
void vdtab(const char* runs, const char* out, const char* tag = "2026p007")
{
  auto* rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", tag);
  std::ifstream in(runs);
  std::ofstream o(out);
  o << "# run  tpc_drift_velocity_reco[cm/ns]  (CDB " << tag << ", TpcReadoutInit)\n";
  int r;
  while (in >> r)
  {
    rc->set_uint64Flag("TIMESTAMP", r);
    rc->set_IntFlag("RUNNUMBER", r);
    TpcReadoutInit(r);
    o << r << " " << Form("%.7f", G4TPC::tpc_drift_velocity_reco) << "\n";
    printf("VDTAB %d %.7f\n", r, G4TPC::tpc_drift_velocity_reco);
  }
}
