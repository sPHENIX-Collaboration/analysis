// [hf-p007 ks] kvb4.h (2026-12-27; user "add K0S and daughter y distribution comparison plots"): the variables and binning of kvb2.h plus two that are not in
// the candidate trees' a[] / b[] but calculated when the trees are read (kvf10.C): y = K0S rapidity (reconstructed pT, pseudorapidity, PDG K0S mass: the quantity
// of the rapidity cut), ty = daughter rapidity (track pT of branch tp, track pseudorapidity, charged-pion mass; both tracks).
#ifndef KVB4_H
#define KVB4_H
#include "kvb2.h"
namespace kv4 {
const int NV = kv::NV + 2;
static kv::Var V[NV];
static const bool INIT = []() { for (int i = 0; i < kv::NV; i++) V[i] = kv2::V[i]; V[kv::NV] = {"y", "K^{0}_{S} y", 24, -1.2, 1.2, 1}; V[kv::NV + 1] = {"ty", "daughter y (pion mass)", 20, -1.5, 1.5, 2}; return true; }();
}
#endif
