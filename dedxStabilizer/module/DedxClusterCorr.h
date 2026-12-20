// DedxClusterCorr.h: the one per-track dE/dx function shared by DedxObserver and DedxStabilizer.
//
// Per cluster, exactly as TrackAnalysisUtils::calc_dedx (same operations, same order): adc / thickness(layer region)
// * cos(alpha) (transverse crossing angle, alpha = r / 2R) * cos(lambda) (dip), then the 70% truncated mean.
// Optional: each cluster value is multiplied by a correction factor f(side, TPC region, |z_c|, |tan lambda|) from a
// ClusterCorrMap before the truncated mean (cluster z / dip-angle correction). z_c is the cluster z corrected for the
// track's bunch crossing (TpcClusterZCrossingCorrection); without a valid crossing no correction is applied and the
// caller is told (status), never a silent factor 1.
// With no map, trackDedx() reproduces calc_dedx bit for bit (checked by DedxObserver's verify mode).
#ifndef DEDXSTAB_DEDXCLUSTERCORR_H
#define DEDXSTAB_DEDXCLUSTERCORR_H

#include <tpc/TpcClusterZCrossingCorrection.h>
#include <trackbase/ActsGeometry.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/TrackSeed.h>

#include <TFile.h>
#include <TH1F.h>
#include <TH3F.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace dedxcorr
{
  // TPC radial region of a layer: 0 inner (layers 7-22), 1 middle (23-38), 2 outer (39-54)
  inline int region(unsigned int layer) { return layer < 23 ? 0 : (layer < 39 ? 1 : 2); }

  // thickness as calc_dedx: inner region alternates thickness[1] (even layers) / thickness[0] (odd)
  inline float thickness(unsigned int layer, const float *thick)
  {
    if (layer < 23) return (layer % 2 == 0) ? thick[1] : thick[0];
    if (layer < 39) return thick[2];
    return thick[3];
  }

  // 70% truncated mean as calc_dedx (sorts v)
  inline float truncatedMean(std::vector<float> &v)
  {
    if (v.empty()) return std::numeric_limits<float>::quiet_NaN();
    std::sort(v.begin(), v.end());
    const int truncMax = (int) v.size() * 0.7;
    float sum = 0;
    int n = 0;
    for (int j = 0; j <= truncMax; j++)
    {
      sum += v.at(j);
      n++;
    }
    return sum / n;
  }

  inline bool validCrossing(short xing) { return xing != SHRT_MAX && xing != SHRT_MIN; }

  // correction factors per side (0 south, 1 north): TH3F x = |z_c| (cm), y = |tan lambda|, z = region (3 bins 0-3).
  // Bilinear interpolation in (|z_c|, |tan lambda|) between bin centres, clamped at the outer bin centres.
  // Every bin must be filled (> 0): the map builder fills regions without clusters (e.g. flat tracks at large |z|).
  class ClusterCorrMap
  {
   public:
    // withTrack: also load the track-level residual factor <key>_trk (TH1F in |eta|, trackResid.C), required for
    // the Stabilizer; the observer's calibration pass applies the cluster map only and measures it
    bool load(const std::string &file, const std::string &key, bool withTrack = false)
    {
      m_ok = false;
      m_trk.reset();
      std::unique_ptr<TFile> f(TFile::Open(file.c_str()));
      if (!f || f->IsZombie()) return false;
      if (withTrack)
      {
        auto *t = dynamic_cast<TH1F *>(f->Get(Form("%s_trk", key.c_str())));
        if (!t || t->GetNbinsX() < 2) return false;
        for (int i = 1; i <= t->GetNbinsX(); ++i)
          if (!(t->GetBinContent(i) > 0)) return false;  // incomplete: refuse
        m_trk.reset(static_cast<TH1F *>(t->Clone()));
        m_trk->SetDirectory(nullptr);
      }
      for (int sd = 0; sd < 2; ++sd)
      {
        auto *h = dynamic_cast<TH3F *>(f->Get(Form("%s_%s", key.c_str(), sd ? "north" : "south")));
        if (!h || h->GetNbinsZ() != 3) return false;
        m_h[sd].reset(static_cast<TH3F *>(h->Clone()));
        m_h[sd]->SetDirectory(nullptr);
        for (int i = 1; i <= h->GetNbinsX(); ++i)
          for (int j = 1; j <= h->GetNbinsY(); ++j)
            for (int k = 1; k <= 3; ++k)
              if (!(h->GetBinContent(i, j, k) > 0)) return false;  // incomplete map: refuse
      }
      m_ok = true;
      return true;
    }
    // in-memory map (tests, map builder); the clones are owned here
    bool set(const TH3F &south, const TH3F &north)
    {
      m_ok = false;
      for (int sd = 0; sd < 2; ++sd)
      {
        const TH3F &h = sd ? north : south;
        if (h.GetNbinsZ() != 3) return false;
        m_h[sd].reset(static_cast<TH3F *>(h.Clone()));
        m_h[sd]->SetDirectory(nullptr);
      }
      m_ok = true;
      return true;
    }
    bool ok() const { return m_ok; }
    bool hasTrack() const { return static_cast<bool>(m_trk); }
    // track-level residual factor R(|eta|), linear between bin centres, clamped at the outer centres (1 if not loaded)
    float trackFactor(float absEta) const
    {
      if (!m_trk) return 1.f;
      const int n = m_trk->GetNbinsX();
      const double x = std::clamp<double>(absEta, m_trk->GetBinCenter(1), m_trk->GetBinCenter(n));
      int b = m_trk->FindFixBin(x);
      if (x < m_trk->GetBinCenter(b)) --b;
      b = std::clamp(b, 1, n - 1);
      const double x0 = m_trk->GetBinCenter(b), x1 = m_trk->GetBinCenter(b + 1);
      const double w = std::clamp((x - x0) / (x1 - x0), 0., 1.);
      return float((1 - w) * m_trk->GetBinContent(b) + w * m_trk->GetBinContent(b + 1));
    }
    float factor(int side, int reg, float absZc, float absTanl) const
    {
      const TH3F &h = *m_h[side ? 1 : 0];
      const auto *ax = h.GetXaxis();
      const auto *ay = h.GetYaxis();
      auto lin = [](const TAxis *a, double v, int &b0, double &w)
      {
        // lower neighbour bin b0 (bin centre <= v) and weight w of b0+1; clamped at the outer bin centres
        const int n = a->GetNbins();
        if (n == 1)
        {
          b0 = 1;
          w = 0;
          return;
        }
        v = std::clamp(v, a->GetBinCenter(1), a->GetBinCenter(n));
        int b = a->FindFixBin(v);
        if (v < a->GetBinCenter(b)) --b;
        b0 = std::clamp(b, 1, n - 1);
        w = std::clamp((v - a->GetBinCenter(b0)) / (a->GetBinCenter(b0 + 1) - a->GetBinCenter(b0)), 0., 1.);
      };
      int ix, iy;
      double wx, wy;
      lin(ax, absZc, ix, wx);
      lin(ay, absTanl, iy, wy);
      const int k = reg + 1;
      const int ix1 = std::min(ix + 1, ax->GetNbins()), iy1 = std::min(iy + 1, ay->GetNbins());
      return (1 - wx) * (1 - wy) * h.GetBinContent(ix, iy, k) + wx * (1 - wy) * h.GetBinContent(ix1, iy, k) + (1 - wx) * wy * h.GetBinContent(ix, iy1, k) +
             wx * wy * h.GetBinContent(ix1, iy1, k);
    }

   private:
    std::array<std::unique_ptr<TH3F>, 2> m_h;
    std::unique_ptr<TH1F> m_trk;
    bool m_ok = false;
  };

  struct ClusterInfo
  {
    float value;  // as calc_dedx (uncorrected)
    float z;      // raw global z (cm)
    float absZc;  // crossing-corrected |z| (raw |z| if no valid crossing)
    float absTanl;
    int side;
    int region;
  };

  enum Status
  {
    kNoClusters = 0,
    kUncorrected = 1,      // no map given: plain calc_dedx
    kCorrected = 2,        // map applied
    kNoCrossing = 3        // map given but no valid crossing: NOT corrected (value = plain calc_dedx)
  };

  // dE/dx from a track's cluster list: 70% truncated mean of the cluster values, each multiplied by the map factor when
  // a map is given and the crossing is valid. The single place where the correction is applied.
  inline float dedxFromClusters(const std::vector<ClusterInfo> &cl, short crossing, const ClusterCorrMap *map, int &status)
  {
    status = kNoClusters;
    if (cl.empty()) return std::numeric_limits<float>::quiet_NaN();
    const bool doCorr = map && map->ok() && validCrossing(crossing);
    std::vector<float> dlist;
    dlist.reserve(cl.size());
    for (const auto &c : cl) dlist.push_back(doCorr ? c.value * map->factor(c.side, c.region, c.absZc, c.absTanl) : c.value);
    status = !map ? kUncorrected : (doCorr ? kCorrected : kNoCrossing);
    return truncatedMean(dlist);
  }

  // cluster list of a TPC seed (values exactly as calc_dedx, in cluster-key order)
  inline void trackClusters(TrackSeed *seed, TrkrClusterContainer *clustermap, ActsGeometry *geom, const float *thick, short crossing,
                            std::vector<ClusterInfo> &out)
  {
    out.clear();
    if (!seed) return;
    const float qOverR = seed->get_qOverR();
    const float absTanl = std::abs(seed->get_slope());
    const float betacorrRaw = std::cos(std::atan(seed->get_slope()));
    const float betacorr = (betacorrRaw < 0 || betacorrRaw > 4) ? 4 : betacorrRaw;
    const bool haveXing = validCrossing(crossing);
    for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
    {
      const TrkrDefs::cluskey key = *it;
      if (TrkrDefs::getTrkrId(key) != TrkrDefs::tpcId) continue;
      TrkrCluster *cl = clustermap->findCluster(key);
      if (!cl) continue;
      const unsigned int layer = TrkrDefs::getLayer(key);
      const auto cglob = geom->getGlobalPosition(key, cl);
      const float r = std::sqrt(cglob(0) * cglob(0) + cglob(1) * cglob(1));
      const float alpha = (r * r) / (2 * r * std::abs(1.0 / qOverR));
      float alphacorr = std::cos(alpha);
      if (alphacorr < 0 || alphacorr > 4) alphacorr = 4;
      float adc = cl->getAdc();
      adc /= thickness(layer, thick);
      adc *= alphacorr;
      adc *= betacorr;
      const int side = TpcDefs::getSide(key);
      const int reg = region(layer);
      const double z = cglob(2);
      const float absZc = haveXing ? std::abs(TpcClusterZCrossingCorrection::correctZ(z, side, crossing)) : std::abs(z);
      out.push_back({adc, (float) z, absZc, absTanl, side, reg});
    }
  }

  // dE/dx of a TPC seed. map: null -> calc_dedx. clusters (optional) receives every found cluster's info.
  inline float trackDedx(TrackSeed *seed, TrkrClusterContainer *clustermap, ActsGeometry *geom, const float *thick, short crossing,
                         const ClusterCorrMap *map, int &status, std::vector<ClusterInfo> *clusters = nullptr)
  {
    std::vector<ClusterInfo> local;
    std::vector<ClusterInfo> &cl = clusters ? *clusters : local;
    trackClusters(seed, clustermap, geom, thick, crossing, cl);
    return dedxFromClusters(cl, crossing, map, status);
  }
}  // namespace dedxcorr

#endif
