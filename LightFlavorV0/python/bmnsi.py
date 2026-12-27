# [cls-bm] (Lambda+Lambda-bar)/2K0S integrated over 1.5<pT<3 GeV/c vs <N_Si> per nSiSeeds class, s7 18 runs (from cls4m_s7_yields.root)
import uproot, json, re, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
Y = uproot.open('../cls/cls4m_s7_yields.root'); R = uproot.open('../cls/cls4m_s7_ratios.root'); SB = json.load(open('../cls/sysbud.json'))['bins']
import os; A, B = float(os.environ.get('PTA', 1.5)), float(os.environ.get('PTB', 3.0))
plt.rcParams.update({'font.size': 16, 'axes.labelsize': 18})
def integ(x, s, g):
    # overlap width of each bin with [A,B]; the 1.4-1.6 bin enters with half its width (dN/dpT taken flat inside the bin)
    h = Y[f'y{x}_{s}_{g}']; e = h.axis().edges(); v = h.values(); er = h.errors(); w = np.clip(np.minimum(e[1:], B) - np.maximum(e[:-1], A), 0, None)
    assert abs(w.sum() - (B - A)) < 1e-6, (e, x, s, g)
    return (v * w).sum(), np.sqrt(((er * w) ** 2).sum())
def nsi(x, g): return float(re.findall(r'=\s*([\d.]+)', R[f'lab{x}_{g}'].member('fTitle'))[0])
def bm(x, g):
    K, L, Bb = integ(x, 0, g), integ(x, 1, g), integ(x, 2, g); r = (L[0] + Bb[0]) / (2 * K[0])
    return r, r * np.sqrt((L[1] ** 2 + Bb[1] ** 2) / (L[0] + Bb[0]) ** 2 + (K[1] / K[0]) ** 2)
f, a = plt.subplots(figsize=(9, 6.5)); C = {0: 'C0', 1: 'C3'}; M = {0: 'o', 1: 's'}; NM = {0: 'crossing 0 (bit 12)', 1: 'crossings 1-359'}
for x in (0, 1):
    P = [(nsi(x, g),) + bm(x, g) for g in (3, 2, 1, 0)]
    a.errorbar([p[0] for p in P], [p[1] for p in P], yerr=[p[2] for p in P], fmt=M[x], color=C[x], ms=9, lw=1.5, label=NM[x] + ', nSiSeeds classes')
    ra, ea = bm(x, 4); sb = [(min(r['hi'], B) - max(r['lo'], A), r['sys']) for r in SB[f'{x}_BM'] if min(r['hi'], B) > max(r['lo'], A)]
    rs = sum(w_ * s_ for w_, s_ in sb) / sum(w_ for w_, _ in sb)
    na = nsi(x, 4); a.errorbar(na, ra, yerr=ea, fmt=M[x], color=C[x], mfc='none', ms=12, mew=2, label=NM[x] + ', all collisions')
    a.add_patch(Rectangle((na - 0.35, ra * (1 - rs)), 0.7, 2 * ra * rs, fill=False, ec=C[x], lw=1.2))
    for p in P: print(f'BMNSI x{x} NSi {p[0]:5.1f} ratio {p[1]:.4f} +- {p[2]:.4f}')
    print(f'BMNSI x{x} all NSi {na:5.1f} ratio {ra:.4f} +- {ea:.4f} syst {ra*rs:.4f}')
a.set_xlabel(r'$\langle N_{Si}\rangle$ (nSiSeeds)'); a.set_ylabel(rf'$(\Lambda+\bar\Lambda)/2K^0_S$, ${A:g}<p_T<{B:g}$ GeV/$c$'); a.set_xlim(0, 20); a.set_ylim(0.32, 0.6); a.grid(alpha=0.3)
a.legend(fontsize=12, frameon=False, loc='best')
a.text(0.02, 0.02, 'sPHENIX p+p 200 GeV, s7, 18 runs; classes 70-100%, 30-70%, 10-30%, 0-10%\nbars: stat.; box: syst. of all collisions (class syst. not evaluated)', transform=a.transAxes, fontsize=10.5)
plt.tight_layout(); plt.savefig(f'bm_vs_nsi_{A:g}_{B:g}.png'.replace('.', 'p', 2) if False else f'bm_vs_nsi_{str(A).replace(".","p")}_{str(B).replace(".","p")}.png', dpi=120)
