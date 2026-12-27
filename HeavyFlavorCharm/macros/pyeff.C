// [hf-p007 pyD] pyeff.C (2026-12-25): vertex and track efficiency of embedded PYTHIA D+- events (job_emb9py*.sh chunks).
// usage: root -l -b -q 'pyeff.C+("chunk-dir list","tag","out.root")'; a chunk dir holds emb_, pairs_, vtxx_, truthx_ files.
// Event sample: data events with a target, a truth D (side-file D) and |z0| < 10 cm (z0 = position of the embedded collision).
// Vertex (SvtxVertexMap of the embedded reconstruction, vertices with >= 2 tracks):
//   found    = a vertex with beam crossing == embedded crossing xc and |z - z0| < 0.5 cm (tight: 0.1 cm)
//   control  = the same with z0 moved by 3 cm (towards 0): rate of accidental matches with data vertices
//   alone    = found and it is the only vertex (>= 2 tracks, |z| < 10 cm) of crossing xc  (the one-vertex class of the yield)
//   nxc      = vertices (>= 2 tracks, |z| < 10 cm) in crossing xc; nctl = the same in the control crossing (xc + 179) % 359 + 1 (data only;
//              7.5% of the control crossings are empty bunches)
//   other    = a vertex with another crossing number within |dz| < 0.1 cm (wrong crossing label), with its z-shifted control
// Tracks: truth charged particles with 0.2 < pT < 6 GeV/c, |eta| < 1.1 from truthx (prompt: production vertex within 0.01 cm of the collision;
//   D daughters: of the side-file D). Matched = a track of the same charge with |dphi| < 0.03, |deta| < 0.03, |pT/pT_true - 1| < 0.15 (windows
//   of effD2.C); control = the same with the truth phi rotated by pi/2. Of the matched: track crossing == xc, chi2/ndf < 5, attached to any
//   vertex, attached to the found vertex.
// D chain: side-file D with |y| < 1: three daughters in the track acceptance -> all matched -> all with crossing == xc -> vertex found.
// Trees: ev (one row per event), tp (one row per truth particle). No binning in multiplicity.
R__LOAD_LIBRARY(libg4dst.so)
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <ffaobjects/EventHeader.h>
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <TFile.h>
#include <TTree.h>
#include <TVector2.h>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
namespace pye {
struct TPar { int pid; double px, py, pz, r; int isd; };
struct TEv { int nd, sel; double x, y, z; int nprim, pidd; double ptd, yd; };
struct RTrk { double pt, eta, phi; int q, xing, q5, vtx; };
struct RVtx { double z; int xing, ntrk; unsigned id; };
double be(double k, double n) { return n > 0 ? sqrt(k * (n - k) / n) / n : 0.; }
int match(const std::vector<RTrk>& tr, int q, double pt, double eta, double phi) { int b = -1; double bd = 9;
  for (size_t i = 0; i < tr.size(); i++) { const RTrk& t = tr[i]; if (t.q != q) continue; const double dp = TVector2::Phi_mpi_pi(t.phi - phi), de = t.eta - eta;
    if (fabs(dp) > 0.03 || fabs(de) > 0.03 || fabs(t.pt / pt - 1) > 0.15) continue; const double d = std::hypot(dp, de); if (d < bd) { bd = d; b = i; } } return b; }
}
void pyeff(const char* lst, const char* tag, const char* fout) {
  using namespace pye;
  TFile* fo = TFile::Open(fout, "RECREATE");
  int chunk = 0, seq, xc, nprim, found, tight, ctl, alone, nxc, nctl, oth, othc, vntrk, nd, pidd, dacc, dmat, dxing; float z0, dz, ptd, yd;
  TTree* EV = new TTree("ev", "embedded PYTHIA events"); EV->Branch("chunk", &chunk); EV->Branch("seq", &seq); EV->Branch("xc", &xc); EV->Branch("z0", &z0); EV->Branch("nprim", &nprim); EV->Branch("found", &found); EV->Branch("tight", &tight);
  EV->Branch("ctl", &ctl); EV->Branch("alone", &alone); EV->Branch("nxc", &nxc); EV->Branch("nctl", &nctl); EV->Branch("oth", &oth); EV->Branch("othc", &othc); EV->Branch("dz", &dz); EV->Branch("vntrk", &vntrk);
  EV->Branch("nd", &nd); EV->Branch("pidd", &pidd); EV->Branch("ptd", &ptd); EV->Branch("yd", &yd); EV->Branch("dacc", &dacc); EV->Branch("dmat", &dmat); EV->Branch("dxing", &dxing);
  int pid, isd, m, mc, mx, mq5, mv, mve; float pt, eta, phi, rat;
  TTree* TP = new TTree("tp", "truth particles of the embedded events"); TP->Branch("chunk", &chunk); TP->Branch("seq", &seq); TP->Branch("pid", &pid); TP->Branch("isd", &isd); TP->Branch("pt", &pt); TP->Branch("eta", &eta); TP->Branch("phi", &phi);
  TP->Branch("m", &m); TP->Branch("mc", &mc); TP->Branch("mx", &mx); TP->Branch("mq5", &mq5); TP->Branch("mv", &mv); TP->Branch("mve", &mve); TP->Branch("rat", &rat); TP->Branch("found", &found); TP->Branch("xc", &xc);
  const int NC = 4, NB = 5; const char* CN[NC] = {"prompt pi", "prompt K", "prompt p", "D daughter"}; const double PB[NB + 1] = {0.2, 0.5, 1, 2, 6, 6}; const char* BN[NB] = {"0.2-0.5", "0.5-1", "1-2", "2-6", "0.2-6"};
  double c[NC][NB][7] = {{{0}}};  // n, matched, control, crossing, chi2, any vertex, found vertex
  const int ND = 6; const double DB[ND] = {1.5, 2, 3, 4, 6, 1e9}; const char* DN[ND] = {"1.5-2", "2-3", "3-4", "4-6", ">6", "all"}; double dch[ND][5] = {{0}};  // N, acc, matched, crossing, vertex
  double ne = 0, nnot = 0, nz = 0, sv[12] = {0}, nevt = 0, nmiss = 0, sdz = 0, sdz2 = 0, sprim = 0;
  std::ifstream L(lst); std::string dir;
  while (L >> dir) { chunk++; while (!dir.empty() && dir.back() == '/') dir.pop_back(); const std::string t2 = dir.substr(dir.rfind('/') + 1);
    std::map<int, int> pm; { TFile* pf = TFile::Open((dir + "/pairs_" + t2 + ".root").c_str()); if (!pf || pf->IsZombie()) { printf("PYEFF %s WARN no pairs file in %s\n", tag, dir.c_str()); continue; } TTree* P = (TTree*) pf->Get("pairs"); int sq, is; P->SetBranchAddress("seq", &sq); P->SetBranchAddress("isim", &is);
      for (Long64_t i = 0; i < P->GetEntries(); i++) { P->GetEntry(i); pm[sq] = is; } pf->Close(); }
    std::map<int, std::pair<double, int>> tgt; { std::ifstream in((dir + "/vtxx_" + t2 + ".txt").c_str()); int i, sq, c6, ok; double x, y, zz; while (in >> i >> sq >> x >> y >> zz >> c6 >> ok) if (ok == 1) tgt[sq] = {zz, c6}; }
    std::map<int, std::vector<TPar>> tr; std::map<int, TEv> te; { std::ifstream in((dir + "/truthx_" + t2 + ".txt").c_str()); std::string l; while (std::getline(in, l)) { std::istringstream ss(l); std::string k; int i; ss >> k >> i;
        if (k == "T") { TPar p; double vx, vy, vz; ss >> p.pid >> p.px >> p.py >> p.pz >> vx >> vy >> vz >> p.r >> p.isd; if (ss) tr[i].push_back(p); }
        else if (k == "E") { TEv e; ss >> e.nd >> e.sel >> e.x >> e.y >> e.z >> e.nprim >> e.pidd >> e.ptd >> e.yd; if (ss) te[i] = e; } } }
    TFile* f = TFile::Open((dir + "/emb_" + t2 + ".root").c_str()); if (!f || f->IsZombie()) { printf("PYEFF %s WARN no emb file in %s\n", tag, dir.c_str()); continue; } TTree* T = (TTree*) f->Get("T"); if (!T) continue;
    TObject *ot = nullptr, *oh = nullptr, *ov = nullptr; T->SetBranchStatus("*", 0); T->SetBranchStatus("DST#SVTX#SvtxTrackMap*", 1); T->SetBranchStatus("DST#EventHeader*", 1); T->SetBranchStatus("DST#SVTX#SvtxVertexMap*", 1);
    T->SetBranchAddress("DST#SVTX#SvtxTrackMap", &ot); T->SetBranchAddress("DST#EventHeader", &oh); T->SetBranchAddress("DST#SVTX#SvtxVertexMap", &ov);
    for (Long64_t ie = 0; ie < T->GetEntries(); ie++) { T->GetEntry(ie); if (!oh || !ot || !ov) continue; nevt++; seq = ((EventHeader*) oh)->get_EvtSequence();
      auto pit = pm.find(seq); auto tit = tgt.find(seq); if (pit == pm.end() || tit == tgt.end()) { nmiss++; continue; } auto eit = te.find(pit->second); if (eit == te.end()) { nmiss++; continue; }
      const TEv& e = eit->second; ne++; if (e.sel < 0) { nnot++; continue; } if (fabs(e.z) > 10) continue; nz++; z0 = e.z; xc = tit->second.second; nprim = e.nprim; nd = e.nd; pidd = e.pidd; ptd = e.ptd; yd = e.yd; sprim += nprim;
      if (fabs(e.z - tit->second.first) > 0.01) printf("PYEFF %s WARN z0 of truth %.4f and target %.4f differ, seq %d\n", tag, e.z, tit->second.first, seq);
      std::vector<RVtx> vs; std::map<unsigned, int> t2v; for (auto& [vk, vv] : *((SvtxVertexMap*) ov)) { if (!vv || vv->size_tracks() < 2) continue; const int iv = vs.size(); vs.push_back({vv->get_z(), (int) vv->get_beam_crossing(), (int) vv->size_tracks(), (unsigned) vk});
        for (auto it = vv->begin_tracks(); it != vv->end_tracks(); ++it) t2v[*it] = iv; }
      const double zc = z0 > 0 ? z0 - 3 : z0 + 3; const int xcc = (xc + 179) % 359 + 1; int ivf = -1; double bd = 9, bc = 9, bo = 9, boc = 9; nxc = nctl = 0;
      for (size_t i = 0; i < vs.size(); i++) { const RVtx& v = vs[i]; if (v.xing == xc) { if (fabs(v.z) < 10) nxc++; if (fabs(v.z - z0) < fabs(bd)) { bd = v.z - z0; ivf = i; } if (fabs(v.z - zc) < bc) bc = fabs(v.z - zc); }
        else { if (v.xing == xcc && fabs(v.z) < 10) nctl++; if (fabs(v.z - z0) < bo) bo = fabs(v.z - z0); if (fabs(v.z - zc) < boc) boc = fabs(v.z - zc); } }
      found = fabs(bd) < 0.5; tight = fabs(bd) < 0.1; ctl = bc < 0.5; alone = found && nxc == 1; oth = bo < 0.1; othc = boc < 0.1; dz = bd; vntrk = found ? vs[ivf].ntrk : 0; if (!found) ivf = -1;
      sv[0] += found; sv[1] += tight; sv[2] += ctl; sv[3] += alone; sv[4] += nxc; sv[5] += (nxc >= 2); sv[6] += nctl; sv[7] += (nctl >= 1); sv[8] += oth; sv[9] += othc; sv[10] += vntrk; sv[11] += (!found && oth); if (found) { sdz += bd; sdz2 += bd * bd; }
      std::vector<RTrk> rt; for (auto& [tk, t] : *((SvtxTrackMap*) ot)) { if (!t) continue; auto iv = t2v.find(tk); rt.push_back({t->get_pt(), t->get_eta(), t->get_phi(), t->get_charge(), (int) t->get_crossing(), t->get_ndf() > 0 && t->get_chisq() / t->get_ndf() < 5, iv == t2v.end() ? -1 : iv->second}); }
      dacc = dmat = dxing = 0;
      for (const TPar& p : tr[pit->second]) { const int a = abs(p.pid); pid = p.pid; isd = p.isd; pt = std::hypot(p.px, p.py); eta = std::asinh(p.pz / pt); phi = std::atan2(p.py, p.px); if (pt < 0.2 || pt > 6 || fabs(eta) > 1.1) continue;
        int cl = -1; if (isd == 1) cl = 3; else if (isd == 0 && p.r < 0.01) cl = a == 211 ? 0 : a == 321 ? 1 : a == 2212 ? 2 : -1; if (cl < 0) continue; const int q = p.pid > 0 ? 1 : -1;
        const int im = match(rt, q, pt, eta, phi); m = im >= 0; mc = match(rt, q, pt, eta, TVector2::Phi_mpi_pi(phi + M_PI / 2)) >= 0; mx = m && rt[im].xing == xc; mq5 = m && rt[im].q5; mv = m && rt[im].vtx >= 0; mve = m && ivf >= 0 && rt[im].vtx == ivf; rat = m ? rt[im].pt / pt : -9;
        int b = 0; while (b < 3 && pt >= PB[b + 1]) b++; for (int bb : {b, 4}) { c[cl][bb][0]++; c[cl][bb][1] += m; c[cl][bb][2] += mc; c[cl][bb][3] += mx; c[cl][bb][4] += mq5; c[cl][bb][5] += mv; c[cl][bb][6] += mve; }
        if (isd == 1) { dacc++; dmat += m; dxing += mx; } fo->cd(); TP->Fill(); }
      if (fabs(yd) < 1) { int b = 0; while (b < 4 && ptd >= DB[b + 1]) b++; for (int bb : {b, 5}) { dch[bb][0]++; dch[bb][1] += (dacc == 3); dch[bb][2] += (dmat == 3); dch[bb][3] += (dxing == 3); dch[bb][4] += (dxing == 3 && found); } }
      fo->cd(); EV->Fill(); }
    f->Close(); }
  printf("PYEFF %s chunks %d | DST events %.0f | without pair/target/truth %.0f | with truth %.0f, no side-file D %.0f, |z0| < 10 cm %.0f | mean truth primaries (pT > 0.2, |eta| < 1.1) %.2f\n", tag, chunk, nevt, nmiss, ne, nnot, nz, nz > 0 ? sprim / nz : 0.);
  if (nz > 0) { const double n = nz;
    printf("PYEFF %s VTX N %.0f | found %.4f +- %.4f | |dz| < 0.1 cm %.4f +- %.4f | control %.4f | alone in its crossing %.4f +- %.4f | vertices in the embedded crossing: mean %.3f, >= 2 %.4f +- %.4f | control crossing: mean %.3f, >= 1 %.4f\n",
           tag, n, sv[0] / n, be(sv[0], n), sv[1] / n, be(sv[1], n), sv[2] / n, sv[3] / n, be(sv[3], n), sv[4] / n, sv[5] / n, be(sv[5], n), sv[6] / n, sv[7] / n);
    printf("PYEFF %s VTX2 vertex with another crossing number within 0.1 cm %.4f (control %.4f); not found but such a vertex %.4f | found vertex: tracks %.2f, dz mean %.4f rms %.4f cm\n",
           tag, sv[8] / n, sv[9] / n, sv[11] / n, sv[0] > 0 ? sv[10] / sv[0] : 0., sv[0] > 0 ? sdz / sv[0] : 0., sv[0] > 0 ? sqrt(std::max(0., sdz2 / sv[0] - sdz * sdz / sv[0] / sv[0])) : 0.); }
  for (int cl = 0; cl < NC; cl++) for (int b = 0; b < NB; b++) { const double* x = c[cl][b]; const double n = x[0], mm = x[1]; if (n <= 0) continue;
    printf("PYEFF %s TRK %-10s pT %-7s N %6.0f | matched %.4f +- %.4f | control %.4f | of matched: crossing %.4f +- %.4f, chi2/ndf<5 %.4f +- %.4f, on a vertex %.4f +- %.4f, on the found vertex %.4f +- %.4f\n",
           tag, CN[cl], BN[b], n, mm / n, be(mm, n), x[2] / n, mm > 0 ? x[3] / mm : 0., be(x[3], mm), mm > 0 ? x[4] / mm : 0., be(x[4], mm), mm > 0 ? x[5] / mm : 0., be(x[5], mm), mm > 0 ? x[6] / mm : 0., be(x[6], mm)); }
  for (int b = 0; b < ND; b++) { const double* x = dch[b]; const double n = x[0]; if (n <= 0) continue;
    printf("PYEFF %s DCHAIN D pT %-5s |y|<1 N %5.0f | 3 daughters in acceptance %.4f +- %.4f | all matched %.4f +- %.4f | all with the crossing %.4f +- %.4f | and vertex found %.4f +- %.4f\n",
           tag, DN[b], n, x[1] / n, be(x[1], n), x[2] / n, be(x[2], n), x[3] / n, be(x[3], n), x[4] / n, be(x[4], n)); }
  fo->cd(); EV->Write(); TP->Write(); fo->Close(); printf("PYEFF %s DONE\n", tag);
}
