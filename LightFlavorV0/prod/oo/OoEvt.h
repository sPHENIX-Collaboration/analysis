// OoEvt.h -- event information of an O+O event for the seed-class stage (prod/oo/Fun4All_OoSeeds.C): GL1 words, MBD vertex and
// charge, minimum-bias flag, centrality centile (CentralityInfo, mbd_NS; stored as given, no shift), crossing-0 track vertex with
// the most tracks. One entry per event in tree "ev"; run / seg / evt are those of the NSiSeedTable trees (join key).
#ifndef OOEVT_H
#define OOEVT_H
#include <TFile.h>
#include <TTree.h>
#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>
#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <fun4all/SubsysReco.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <mbd/MbdOut.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <cmath>
#include <iostream>
#include <string>
class OoEvt : public SubsysReco
{
 public:
  OoEvt(const std::string &o, int run, int seg) : SubsysReco("OoEvt"), m_o(o) { b_run = run; b_seg = seg; }
  int Init(PHCompositeNode * /*top*/) override
  {
    m_f = TFile::Open(m_o.c_str(), "RECREATE"); m_t = new TTree("ev", "O+O event information");
    m_t->Branch("run", &b_run, "run/I"); m_t->Branch("seg", &b_seg, "seg/I"); m_t->Branch("evt", &b_evt, "evt/I"); m_t->Branch("cnt", &b_cnt, "cnt/I");
    m_t->Branch("bco", &b_bco, "bco/l"); m_t->Branch("bunch", &b_bunch, "bunch/I"); m_t->Branch("scaled", &b_scaled, "scaled/l"); m_t->Branch("live", &b_live, "live/l");
    m_t->Branch("zmbd", &b_zm, "zmbd/F"); m_t->Branch("nmbdvtx", &b_nmv, "nmbdvtx/I"); m_t->Branch("mbdqN", &b_qn, "mbdqN/F"); m_t->Branch("mbdqS", &b_qs, "mbdqS/F");
    m_t->Branch("mbdnN", &b_nn, "mbdnN/I"); m_t->Branch("mbdnS", &b_ns, "mbdnS/I"); m_t->Branch("mb", &b_mb, "mb/I"); m_t->Branch("centile", &b_cent, "centile/F");
    m_t->Branch("nvtx", &b_nv, "nvtx/I"); m_t->Branch("nvtx0", &b_nv0, "nvtx0/I"); m_t->Branch("vid0", &b_vid, "vid0/I"); m_t->Branch("ntrkvtx", &b_ntv, "ntrkvtx/I");
    m_t->Branch("zsv", &b_zs, "zsv/F"); m_t->Branch("ntrk", &b_nt, "ntrk/I"); m_t->Branch("ntrk0", &b_nt0, "ntrk0/I");
    return 0;
  }
  int process_event(PHCompositeNode *top) override
  {
    b_cnt = m_n[0]; m_n[0]++;
    b_evt = -1; auto *eh = findNode::getClass<EventHeader>(top, "EventHeader"); if (eh) { b_evt = eh->get_EvtSequence(); }
    auto *g = findNode::getClass<Gl1Packet>(top, "GL1RAWHIT"); if (!g) { g = findNode::getClass<Gl1Packet>(top, "GL1Packet"); } if (!g) { g = findNode::getClass<Gl1Packet>(top, "14001"); }
    b_bco = g ? g->getBCO() : 0; b_bunch = g ? (int) g->getBunchNumber() : -1; b_scaled = g ? g->getScaledVector() : 0; b_live = g ? g->getLiveVector() : 0;
    const bool b12 = (b_scaled >> 12) & 1U, b14 = (b_scaled >> 14) & 1U; if (!g) { m_n[7]++; } if (b12) { m_n[1]++; } if (b14) { m_n[2]++; } if (b12 || b14) { m_n[3]++; }
    b_zm = -999; b_nmv = 0; auto *vm = findNode::getClass<MbdVertexMap>(top, "MbdVertexMap"); if (vm) { b_nmv = vm->size(); if (!vm->empty() && vm->begin()->second) { b_zm = vm->begin()->second->get_z(); } }
    b_qn = b_qs = -1; b_nn = b_ns = -1; auto *mo = findNode::getClass<MbdOut>(top, "MbdOut"); if (mo) { b_qs = mo->get_q(0); b_qn = mo->get_q(1); b_ns = mo->get_npmt(0); b_nn = mo->get_npmt(1); }
    b_mb = -1; auto *mi = findNode::getClass<MinimumBiasInfo>(top, "MinimumBiasInfo"); if (mi) { b_mb = mi->isAuAuMinimumBias() ? 1 : 0; }
    b_cent = -1; auto *ci = findNode::getClass<CentralityInfo>(top, "CentralityInfo"); if (ci && ci->has_centile(CentralityInfo::PROP::mbd_NS)) { b_cent = ci->get_centile(CentralityInfo::PROP::mbd_NS); }
    b_nv = 0; b_nv0 = 0; b_ntv = 0; b_vid = -1; b_zs = -999; auto *sv = findNode::getClass<SvtxVertexMap>(top, "SvtxVertexMap");
    if (sv) { for (const auto &[id, v] : *sv) { if (!v) { continue; } b_nv++; if (v->get_beam_crossing() != 0) { continue; } b_nv0++; if ((int) v->size_tracks() > b_ntv) { b_ntv = v->size_tracks(); b_zs = v->get_z(); b_vid = id; } } }
    b_nt = 0; b_nt0 = 0; auto *tm = findNode::getClass<SvtxTrackMap>(top, "SvtxTrackMap");
    if (tm) { for (const auto &[id, t] : *tm) { if (!t) { continue; } b_nt++; if (t->get_crossing() == 0) { b_nt0++; } } }
    m_t->Fill();
    if ((b12 || b14) && std::isfinite(b_zm) && std::fabs(b_zm) < 10) { m_n[4]++; if (b_cent >= 0) { m_n[5]++; } if (b_ntv > 0) { m_n[6]++; } }
    return 0;
  }
  int End(PHCompositeNode * /*top*/) override
  {
    m_f->cd(); m_t->Write(); m_f->Close();
    std::cout << "OOEVT events " << m_n[0] << " bit12 " << m_n[1] << " bit14 " << m_n[2] << " bit12or14 " << m_n[3] << " | MB trigger and |z_MBD|<10: " << m_n[4] << ", with centile " << m_n[5] << ", with crossing-0 vertex " << m_n[6] << " | no GL1 " << m_n[7] << std::endl;
    std::cout << "OOEVT done" << std::endl; return 0;
  }
 private:
  std::string m_o; TFile *m_f = nullptr; TTree *m_t = nullptr; ULong64_t b_bco = 0, b_scaled = 0, b_live = 0; float b_zm = 0, b_cent = 0, b_zs = 0, b_qn = 0, b_qs = 0;
  int b_run = 0, b_seg = 0, b_evt = 0, b_cnt = 0, b_bunch = 0, b_nmv = 0, b_nn = 0, b_ns = 0, b_mb = 0, b_nv = 0, b_nv0 = 0, b_vid = 0, b_ntv = 0, b_nt = 0, b_nt0 = 0; long m_n[8] = {0, 0, 0, 0, 0, 0, 0, 0};
};
#endif
