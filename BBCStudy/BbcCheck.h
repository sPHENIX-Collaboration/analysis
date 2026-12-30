#ifndef __BBCCHECK_H__
#define __BBCCHECK_H__

#include <fun4all/SubsysReco.h>
#include <string>
#include <vector>
#include <map>
#include <TFile.h>

//Forward declarations
class PHCompositeNode;
class EventHeader;
class MbdOut;
class MbdOutV2;
class MbdPmtContainer;
class MbdPmtContainerV1;
class MbdRawContainer;
class MbdCalib;
class MbdEvent;
class MbdGeom;
class MbdSig;
class Gl1Packet;
class TowerInfoContainer;
class TFile;
class TTree;
class TDatabasePDG;
class TRandom3;
class TH1;
class TH2;
class TGraphErrors;
class TF1;
class TCanvas;
class OnnxInfer;


//Brief: basic TTree and histogram creation for sim evaluation
class BbcCheck: public SubsysReco
{
public: 

  //Default constructor
  BbcCheck(const std::string &name="BbcCheck");

  //Initialization, called for initialization
  int Init(PHCompositeNode *);

  //Initialization at start of every run
  int InitRun(PHCompositeNode *);

  //Process Event, called for each event
  int process_event(PHCompositeNode *);

  //End, write and close files
  int End(PHCompositeNode *);

  //Change output filename
  void set_savefile(const char *f) { _savefname = f; }
  void set_rawtree(const bool b) { _rawtree_flag = b; }
  void set_checkwaveforms(const bool b) { _check_waveforms = b; }

  void set_run(const int r) { f_run = r; }

private:

  //
  void CheckDST(PHCompositeNode *topNode);
  void CheckWaveforms(PHCompositeNode *topNode);

  int  Getpeaktime(TH1 *h);
  //void process_gl1( PHCompositeNode *topNode );
  void process_zdc( PHCompositeNode *topNode );
  void process_emcal( PHCompositeNode *topNode );
  void process_ohcal( PHCompositeNode *topNode );
  void process_ihcal( PHCompositeNode *topNode );
  double get_calo_esum( TowerInfoContainer *towerContainer );

  bool IsPileup();

  //output filename
  std::string _savefname;
  TFile* _savefile;
   
  int nprocessed{0};     // num events processed

  //Output
  TTree* _tree{ nullptr };
  TTree* _tree2{ nullptr };  // for event by event info
  Int_t    f_run;
  Int_t    f_evt;
  Short_t  f_cross;
  Int_t    f_ch;
  Float_t  f_qmean;
  Float_t  f_qmerr;

  ULong64_t f_rtrig{0};
  ULong64_t f_ltrig{0};
  ULong64_t f_strig{0};

  Float_t  f_bimp;    // impact parameter
  Int_t    f_ncoll;   // number n-n collisions
  Int_t    f_npart;   // number participants
  Float_t  f_vx;      // true x vertex of collision point
  Float_t  f_vy;      // true y vertex
  Float_t  f_vz;      // true z vertex
  Float_t  f_vt;       // true start time
  Short_t  f_bbcn[2];  // num hits for each arm (north and south)
  Float_t  f_bbcq[2];  // total charge (currently npe) in each arm
  Float_t  f_bbct[2];  // time in arm
  Float_t  f_bbcte[2]; // earliest hit time in arm
  Float_t  f_bz;       // z-vertex
  Float_t  f_bt0;      // start time
  Float_t  f_emcale;   // emcal total energy (sum of good calibrated towers) [GeV]

  TH1 *h_badc_all;      // adc for all MBD PMTs
  TH1 *h_badc[128];    // adc in each MBD PMT
  TH1 *h_bttdc[128];   // tdc in each MBD time channel

  TH1 *h_bbcq[128];   // q in each tube
  TGraphErrors *g_bbcq[128];   // q in each tube
  TH1 *h_bbcqtot[2];  // total q in bbc arms
  TH1 *h_bbcqsum;     // total q in bbc arms
  TH2 *h2_bbcqsum;    // north q vs south q

  TH1 *h2_bbcqtot_bz[2];  // total q in bbc arms, vs bz
  TH2 *h2_bbcqsum_bz;    // north q vs south q, vs bz

  TH1 *h_bbcn[2]{nullptr};     // multiplicity distribution
  TH1 *h_bbcnsum{nullptr};     // total npmt in both mbd arms
  TH1 *h2_bbcnsum{nullptr};     // mbd n vs s npmt 

  TH1 *h_emcale;
  TH2 *h2_emcale_bbcqsum{nullptr};  // emcal etot vs mbd qsum
  TH1 *h_ohcale;
  TH1 *h_ihcale;
  TH1 *h_zdce[52];
  TH1 *h_zdct[52];
  TH1 *h_zdcetot;
  TH1 *h_zdces{nullptr};
  TH1 *h_zdcen{nullptr};
  TH1 *h_zdctime;
  TH1 *h_zdcts;
  TH1 *h_zdctn;
  TH1 *h_bz;
  std::vector<TH1*> h_bztrig;   // bz for each MBD scaled trigger
  std::vector<TH1*> h_bzltrig;  // bz for each MBD live trigger
  TH1 *h_bt0;
  std::vector<TH1*> h_bt0trig;   // bz for each MBD scaled trigger
  TH1 *h_bts;
  TH1 *h_btn;
  TH2 *h2_tt;
  TH2 *h2_tq;
  TH2 *h2_slew[128];
  TH2 *h2_tqtt[128];  // tq vs tt
  TH2 *h2_tqttdiff[128];  // tq-tt vs tq
  TH1 *h_tqttdiff[128];   // tq - tt
  TH1 *h_cross;

  TH1 *h_chi2ndf[128];
  TH1 *h_fitinfo[128];

  int mbdwide{1};
  std::vector<uint64_t> mbdtrigbits;

  TCanvas *c_bbct{nullptr};    // Canvas to 
  TH1 *hevt_bbct[2];  // time in each bbc, per event
  TF1 *gaussian{nullptr};

  TH1 *h_bpmt_bad{nullptr};

  std::map<int,int> _pids;  // PIDs of tracks in the BBC

  TH1 *h_tratio[256];       // [feech], check of tratio (samp14/samp8)
  TH1 *h2_tratio[256];      // [feech], tratio vs samp8
  TF1 *fit_tratio[256];     // [feech], fit of tratio vs samp8

  //
  TRandom3*     _rndm{nullptr};
  Float_t       _tres{50.};    // time resolution of one channel

  OnnxInfer *onnx{ nullptr };

  MbdCalib*     _mbdcal{nullptr};
  MbdEvent*     _mbdevent{nullptr};
  MbdGeom*      _mbdgeom{nullptr};
  MbdSig*       _mbdsig[256]{nullptr};

  //Get all the nodes
  void GetNodes(PHCompositeNode *);
  
  //Node pointers
  EventHeader*      _evtheader{nullptr};
  MbdOut*           _mbdout{nullptr};
  MbdPmtContainer*  _mbdpmts{nullptr};
  MbdRawContainer*  _mbdraws{nullptr};
  Gl1Packet*        _gl1raw{nullptr};

  MbdPmtContainerV1*  f_mbdpmts{nullptr};

  bool _rawtree_flag{false};
  bool _check_waveforms{false};
  int  _runyear{3};

  double _nbadtdc{0};
  double _ntdc{0};
};

#endif /* __BBCCHECK_H__ */
