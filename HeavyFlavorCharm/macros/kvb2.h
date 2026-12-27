// [hf-p007 ks] kvb2.h (2026-12-26): second binning of the variables of kvb.h (same variables, order, names and tree content; only the number of bins and the
// ranges differ, chosen from the distributions of the first pass kv1: track chi2/ndf down to 10^-1.2, narrower ranges for the error variables).
#ifndef KVB2_H
#define KVB2_H
#include "kvb.h"
namespace kv2 {
const kv::Var V[kv::NV] = {
  {"pt", "K^{0}_{S} p_{T} (GeV/c)", 20, 0.5, 3, 1}, {"eta", "K^{0}_{S} #eta", 15, -1.5, 1.5, 1}, {"phi", "K^{0}_{S} #phi", 16, -TMath::Pi(), TMath::Pi(), 1},
  {"ptmin", "lower daughter p_{T} (GeV/c)", 12, 0, 1.2, 1}, {"ptmax", "higher daughter p_{T} (GeV/c)", 20, 0.2, 2.2, 1}, {"teta", "daughter #eta", 15, -1.5, 1.5, 2},
  {"tchi2", "log_{10}(track #chi^{2}/ndf)", 24, -1.2, 1.2, 2}, {"tndf", "track ndf", 17, 44, 112, 2}, {"tpterr", "log_{10}(track #sigma(p_{T})/p_{T})", 20, -2.4, -1.4, 2},
  {"kpterr", "log_{10}(K^{0}_{S} #sigma(p_{T})/p_{T})", 20, -2.5, -1.5, 1}, {"kmerr", "K^{0}_{S} mass error (MeV)", 24, 1.2, 3.6, 1}, {"ntv", "tracks of the primary vertex", 15, 1.5, 31.5, 1},
  {"pvndf", "primary-vertex ndf", 12, 0, 72, 1}, {"pvz", "primary-vertex z (cm)", 20, -10, 10, 1}, {"npv", "vertices in the crossing", 6, 0.5, 6.5, 1},
  {"lxy", "L_{xy} (cm)", 16, 0.5, 3.7, 1}, {"l3d", "decay length (cm)", 15, 0.5, 6.5, 1}, {"ctau", "KFParticle decay time", 16, 0, 96, 1},
  {"lpdca", "log_{10}(pair DCA / cm)", 13, -4.5, -1.9, 1}, {"lchi2", "log_{10}(vertex #chi^{2}/ndf)", 22, -3, 1.4, 1}, {"ldira", "log_{10}(1 - DIRA)", 24, -7.1, -2.3, 1},
  {"kip", "log_{10}(K^{0}_{S} DCA to PV / cm)", 13, -3.4, -0.8, 1}, {"fdchi2", "log_{10}(flight-distance #chi^{2})", 16, 3.4, 6.6, 1}, {"lerr", "log_{10}(#sigma(L_{xy}) / cm)", 20, -2.8, -1.8, 1},
  {"dcamin", "log_{10}(min |DCA_{xy}| / cm)", 20, -1.7, 0.3, 1}, {"dcamax", "log_{10}(max |DCA_{xy}| / cm)", 22, -1.7, 0.5, 1}, {"dcasig", "log_{10}(min |DCA_{xy}| / #sigma)", 24, 0.7, 3.1, 1},
  {"kipxy", "log_{10}(|K^{0}_{S} DCA_{xy} to PV| / cm)", 17, -4.4, -1.0, 1}, {"ldiraxy", "log_{10}(1 - DIRA_{xy})", 24, -7.1, -2.3, 1}, {"lpdcaxy", "log_{10}(pair DCA_{xy} / cm)", 19, -5.5, -1.7, 1}};
}
#endif
