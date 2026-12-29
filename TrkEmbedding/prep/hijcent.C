// [emb-cent] MBD centrality of the events of the official O+O HIJING simulation, determined as for data (centrality note):
// MinimumBiasClassifier (species O+O, simulation calibration) and CentralityReco on the MbdOut and the vertex of the official
// DSTs. in, in2: DST_MBD_EPD and DST_GLOBAL files, or .list files of them; tag MDC2, run 35.
// One text line per event: event number, impact parameter, 0, 0, minimum-bias flag, centile (a fraction; -999 = none),
// MBD z, charge north, south, hit PMTs north, south. Read by sim/hijsel.py (HIJ_CENTBY=mbd); run by prep/hijcent.sh.
#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>
#include <centrality/CentralityReco.h>
#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>
#include <mbd/MbdOut.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>
R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libcentrality.so)
class CentDump : public SubsysReco
{
 public:
  explicit CentDump(const char* f)
    : SubsysReco("CentDump")
    , o(fopen(f, "w"))
  {
  }
  int process_event(PHCompositeNode* top) override
  {
    n++;
    auto* eh = findNode::getClass<EventHeader>(top, "EventHeader");
    auto* ci = findNode::getClass<CentralityInfo>(top, "CentralityInfo");
    auto* mi = findNode::getClass<MinimumBiasInfo>(top, "MinimumBiasInfo");
    auto* mo = findNode::getClass<MbdOut>(top, "MbdOut");
    const float cen =
        (ci && ci->has_centile(CentralityInfo::PROP::mbd_NS)) ? ci->get_centile(CentralityInfo::PROP::mbd_NS) : -999;
    const int mb = mi ? (mi->isAuAuMinimumBias() ? 1 : 0) : -1;
    if (!mo) nomo++;
    if (mb == 1) nmb++;
    if (cen > -900) ncen++;
    if (mb == 1 && cen > -900)
    {
      // class k = centiles 10 k + 1 ... 10 k + 10 percent (a centile c is the c-th percent, most central first)
      const int b = std::min(9, std::max(0, int(std::lround(cen * 100) - 1) / 10));
      h[b]++;
      if (cen > cmax) cmax = cen;
      if (cen < cmin) cmin = cen;
    }
    fprintf(o, "%d %.4f 0 0 %d %.4f %.2f %.2f %.2f %d %d\n", eh ? eh->get_EvtSequence() : -1,
            eh ? eh->get_ImpactParameter() : -1., mb, cen, mo ? mo->get_zvtx() : -999., mo ? mo->get_q(1) : -1.,
            mo ? mo->get_q(0) : -1., mo ? mo->get_npmt(1) : -1, mo ? mo->get_npmt(0) : -1);
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode* /*top*/) override
  {
    fclose(o);
    std::cout << "HIJCENT events " << n << " | no MbdOut " << nomo << " | min-bias " << nmb << " | with a centile "
              << ncen << " | centile range of min-bias events " << cmin << " .. " << cmax
              << " | min-bias events per 10% class:";
    for (long i : h) std::cout << " " << i;
    std::cout << std::endl;
    return 0;
  }

 private:
  FILE* o;
  long n = 0, nomo = 0, nmb = 0, ncen = 0, h[10] = {0};
  float cmin = 1e9, cmax = -1e9;
};
void hijcent(const char* in, const char* in2, const char* out, int nev = 0, const char* tag = "MDC2", int run = 35)
{
  auto* rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", tag);
  rc->set_uint64Flag("TIMESTAMP", run);
  auto* se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto* im = new Fun4AllDstInputManager("in");
  if (TString(in).EndsWith(".list"))
    im->AddListFile(in);
  else
    im->fileopen(in);
  se->registerInputManager(im);
  auto* im2 = new Fun4AllDstInputManager("in2");
  if (TString(in2).EndsWith(".list"))
    im2->AddListFile(in2);
  else
    im2->fileopen(in2);
  se->registerInputManager(im2);
  auto* mb = new MinimumBiasClassifier();
  mb->Verbosity(0);
  mb->setSpecies(MinimumBiasInfo::SPECIES::OO);
  mb->setIsSim(true);
  se->registerSubsystem(mb);
  auto* cr = new CentralityReco();
  cr->Verbosity(0);
  cr->set_sum_all_channels(true);
  se->registerSubsystem(cr);
  se->registerSubsystem(new CentDump(out));
  se->run(nev);
  se->End();
  std::cout << "HIJCENTDONE tag " << tag << " run " << run << std::endl;
  gSystem->Exit(0);
}
