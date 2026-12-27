# [emb-cls7] s7 per-collision yields and ratios vs pT in nSiSeeds classes (crossing 0 and crossings 1-359); lower pads class/all.
# sPHENIX syst boxes (all-class budget, sysbud.json) drawn on 'all' only. Lower pads also STAR/all: spectra as cross sections
# (STAR: 30 mb x NSD yield; sPHENIX 'all': per-collision yield x sigma, sigma = 24 mb x N_coll/N_bit12 for crossing 0 (= bit-12 normalisation), 42 mb for 1-359),
# compared on common bins (union of both binnings); ratios need no normalisation.
import os, json, math, uproot, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.ticker
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
Y = uproot.open('cls4m_s7_yields.root'); R = uproot.open('cls4m_s7_ratios.root'); SB = json.load(open('sysbud.json'))['bins']
S = open('stardata.h').read().replace('const int', '').replace('double ', '').replace('[]', '').replace('{', '[').replace('}', ']').replace('//', '#').replace('\n ', '\n'); exec(S)
FS = {'L': 0.0385 / 0.0436, 'B': 0.0351 / 0.0398}
SRP = {'BL': [], 'BM': []}
for i in range(len(xL)):
    q = [j for j in range(len(xK)) if abs(xK[j] - xL[i]) < 1e-6]
    if not q: continue
    q = q[0]; L, A, K = yL[i] * FS['L'], yLB[i] * FS['B'], yK[q]; eL, eA, eK = eyL[i] * FS['L'], eyLB[i] * FS['B'], eyK[q]
    SRP['BL'].append((xL[i], exL[i], A / L, A / L * math.hypot(eA / A, eL / L)))
    SRP['BM'].append((xL[i], exL[i], (L + A) / (2 * K), (L + A) / (2 * K) * math.hypot(math.hypot(eL, eA) / (L + A), eK / K)))
def lab(x, g): t = R[f'lab{x}_{g}'].member('fTitle'); return t.replace('#LTN_{Si}#GT', '$\\langle N_{Si}\\rangle$')
def hist(x, k, g):
    h = Y[f'y{x}_{"KLB".index(k)}_{g}'] if k in 'KLB' else R[f'q{x}_{1 if k == "BL" else 0}_{g}']
    e = h.axis().edges(); return e[:-1], e[1:], h.values(), h.errors()
K = [('K', 'K$^0_S$'), ('L', '$\\Lambda$ (FD corr.)'), ('B', '$\\bar\\Lambda$ (FD corr.)'), ('BM', '$(\\Lambda+\\bar\\Lambda)/2K^0_S$'), ('BL', '$\\bar\\Lambda/\\Lambda$')]
CL = {0: 'C3', 1: 'C1', 2: 'C2', 3: 'C0', 4: 'k'}; MK = {0: 'o', 1: 'D', 2: '^', 3: 'v', 4: 'o'}; OF = {3: -0.3, 2: -0.15, 4: 0.0, 1: 0.15, 0: 0.3}
XN = {0: 'crossing 0 (bit 12)', 1: 'crossings 1-359'}
plt.rcParams.update({'font.size': 16, 'axes.labelsize': 18, 'xtick.labelsize': 15, 'ytick.labelsize': 15})
NB12 = 2.91194e8; SIG = {0: 24.0 * Y['ncg0_4'].member('fVal') / NB12, 1: 42.0}; print('SIG', SIG)
def starh(k):   # STAR (edges, value, err) in the units of hist(): spectra -> dN/dydpT per NSD event x 30 mb (cross section, mb/(GeV/c))
    if k in ('BM', 'BL'): d = SRP[k]; x, ex, v, e = (np.array([t[i] for t in d]) for i in range(4))
    else:
        x, ex, v, e = (np.array(z) for z in {'K': (xK, exK, yK, eyK), 'L': (xL, exL, yL, eyL), 'B': (xLB, exLB, yLB, eyLB)}[k])
        fs = FS.get(k, 1.0); v = v * 2 * np.pi * x * fs * 30.0; e = e * 2 * np.pi * x * fs * 30.0
    return x - ex, x + ex, v, e
def common(l1, h1, l2, h2):   # coarse bins whose edges are edges of both binnings
    E1 = set(np.round(np.r_[l1, h1], 3)); E2 = set(np.round(np.r_[l2, h2], 3)); E = sorted(E1 & E2)
    return [(a, b) for a, b in zip(E[:-1], E[1:]) if b > a]
def integ(l, h, v, e, a, b):   # width-weighted mean and error over the bins inside [a,b]; None if not fully tiled
    m = (np.round(l, 3) >= a) & (np.round(h, 3) <= b) & (v > 0); w = (h - l)[m]
    if abs(w.sum() - (b - a)) > 1e-3: return None
    return (w * v[m]).sum() / w.sum(), np.sqrt((w * w * e[m] ** 2).sum()) / w.sum()
ALL = os.environ.get('ALLONLY') == '1'; NOSTAR = os.environ.get('NOSTAR') == '1'; OVL = os.environ.get('OVL') == '1'; NS2 = os.environ.get('NOSTARSYS') == '1'; AOV = ALL and OVL; CX = {0: 'C0', 1: 'C3'}; MX = {0: 'o', 1: 's'}; GS = (4,) if ALL else (3, 2, 1, 0, 4)
COMBO = os.environ.get('COMBO') == '1'   # all+STAR overlay (top) + separate row with the nSiSeeds classes only
if COMBO: ALL = OVL = AOV = True; GS = (4,)
if COMBO:
    f, axc = plt.subplots(4, 5, figsize=(25, 19), gridspec_kw={'height_ratios': [1.3, 0.75, 0.07, 1.3]}); ax = [axc[0], axc[1], axc[0], axc[1]]; AXC = axc[3]
    for a_ in axc[2]: a_.set_visible(False)
    for a_ in axc[0]: a_.tick_params(labelbottom=False)
    for a_ in axc[1]: a_.tick_params(labelbottom=False)   # no x-axis labels on the ratio row
elif OVL:   # crossing 0 (filled) and crossings 1-359 (open) overlaid in the same panels
    f, ax2 = plt.subplots(2, 5, figsize=(25, 11.5), sharex='col', gridspec_kw={'height_ratios': [1.3, 0.75]}); ax = [ax2[0], ax2[1], ax2[0], ax2[1]]
else:
    f, ax5 = plt.subplots(5, 5, figsize=(25, 22), sharex='col', gridspec_kw={'height_ratios': [1.3, 0.75, 0.22, 1.3, 0.75]})
    for a_ in ax5[2]: a_.set_visible(False)
    ax = [ax5[0], ax5[1], ax5[3], ax5[4]]
def MF(x, g): return (CL[g] if x == 0 else 'none') if OVL else ('none' if g == 4 else CL[g])
def XS(x): return (-0.07 if x == 0 else 0.07) if OVL else 0.0
for x in (0, 1):
    for j, (k, n) in enumerate(K):
        a, b = ax[2 * x][j], ax[2 * x + 1][j]
        lo, hi, va, ea = hist(x, k, 4)
        for g in GS:
            l, h, v, e = hist(x, k, g); w = h - l; m = v > 0
            if k in ('B', 'BL', 'BM') and x == 0: m &= l < 3.99
            xc = l + w * (0.5 + OF[g] * 0.5 + XS(x))
            a.errorbar(xc[m], v[m], yerr=e[m], fmt=MX[x] if AOV else MK[g], color=CX[x] if AOV else CL[g], mfc=CX[x] if AOV else MF(x, g), ms=6 if AOV else 4, lw=1, label=lab(x, g), zorder=3 + (g == 4))
            if g == 4 and not NOSTAR:   # syst boxes on 'all' (relative budget of the cross-section analysis, same bins)
                sb = {round(r['lo'], 2): r['sys'] for r in SB[f'{x}_{k}']}
                for i in np.where(m)[0]:
                    s = sb.get(round(l[i], 2))
                    if s: a.add_patch(Rectangle((xc[i] - (0.06 if OVL else 0.15) * w[i], v[i] * (1 - s)), (0.12 if OVL else 0.3) * w[i], 2 * v[i] * s, fill=False, ec=CX[x] if AOV else 'k', lw=0.9, zorder=2))

        sl, sh, sv, se = starh(k); sc = 1.0 if k in ('BM', 'BL') else SIG[x]
        if not NOSTAR and not NS2:   # STAR in the upper pad: spectra in per-collision units of this crossing class (30 mb x Y_NSD / sigma); ratios as published (FD-scaled)
            a.errorbar(0.5 * (sl + sh) + XS(x) * (sh - sl), sv / sc, xerr=0.5 * (sh - sl), yerr=se / sc, fmt='*', color='k' if AOV else 'm', mfc=('k' if AOV else 'm') if x == 0 or not OVL else 'none', ms=8 if not OVL else 10, lw=1, zorder=6, label='STAR (NSD) $\\times$ 30 mb/$\\sigma$')
        # lower pad: everything divided by sPHENIX 'all' of the same crossing
        if not ALL:   # class / all (same bins; stat. of the class only)
            for g in GS:
                if g == 4: continue
                l, h, v, e = hist(x, k, g); w = h - l; m = v > 0
                if k in ('B', 'BL', 'BM') and x == 0: m &= l < 3.99
                xc = l + w * (0.5 + OF[g] * 0.5 + XS(x)); mm = m & (va > 0); rr = np.where(mm, v / np.where(va > 0, va, 1), np.nan)
                b.errorbar(xc[mm], rr[mm], yerr=(e / np.where(va > 0, va, 1))[mm], fmt=MK[g], color=CL[g], mfc=MF(x, g), ms=3.5 if not OVL else 5, lw=1)
        if AOV:   # lower pad: sPHENIX all / STAR on common bins; grey band = STAR total uncertainty around 1; coloured boxes = sPHENIX syst.
            hm = (lo < 3.99) if (k in ('B', 'BL', 'BM') and x == 0) else np.ones(len(lo), bool)
            CB = [cb for cb in common(sl, sh, lo[hm], hi[hm]) if integ(sl, sh, sv, se, *cb) and integ(lo[hm], hi[hm], va[hm], ea[hm], *cb)]
            sbb = {round(r['lo'], 2): r['sys'] for r in SB[f'{x}_{k}']}
            for (c0, c1) in CB:
                S_ = integ(sl, sh, sv, se, c0, c1); A_ = integ(lo[hm], hi[hm], va[hm] * sc, ea[hm] * sc, c0, c1)
                b.fill_between([c0, c1], 1 - S_[1] / S_[0], 1 + S_[1] / S_[0], color='0.82', lw=0, zorder=1)
                r_ = A_[0] / S_[0]; xc_ = 0.5 * (c0 + c1) + XS(x) * (c1 - c0)
                ii = [q for q in range(len(lo)) if hm[q] and round(lo[q], 3) >= c0 and round(hi[q], 3) <= c1]; ws = [(hi[q] - lo[q], sbb.get(round(lo[q], 2))) for q in ii]
                if ws and all(t[1] is not None for t in ws):
                    rs = sum(w_ * s_ for w_, s_ in ws) / sum(w_ for w_, _ in ws); bw = 0.12 * (c1 - c0)
                    b.add_patch(Rectangle((xc_ - 0.5 * bw, r_ * (1 - rs)), bw, 2 * r_ * rs, fill=False, ec=CX[x], lw=0.9, zorder=4))
                b.errorbar(xc_, r_, yerr=r_ * A_[1] / A_[0], fmt=MX[x], color=CX[x], ms=6, lw=1, zorder=5)
        elif not NOSTAR:
            hm = (lo < 3.99) if (k in ('B', 'BL', 'BM') and x == 0) else np.ones(len(lo), bool)
            # sPHENIX 'all' syst. as boxes around 1 (its own binning)
            sb = {round(r['lo'], 2): r['sys'] for r in SB[f'{x}_{k}']}; wa = hi - lo
            for i_ in np.where(hm & (va > 0))[0]:
                s_ = sb.get(round(lo[i_], 2)); xa = lo[i_] + wa[i_] * (0.5 + XS(x)); bw = (0.12 if OVL else 0.3) * wa[i_]
                if s_: b.add_patch(Rectangle((xa - 0.5 * bw, 1 - s_), bw, 2 * s_, fill=False, ec='k', lw=0.9, zorder=4))
            # STAR / all on common bins: point error = sPHENIX 'all' stat.; grey band = STAR total uncertainty
            CB = [] if NS2 else [cb for cb in common(sl, sh, lo[hm], hi[hm]) if integ(sl, sh, sv, se, *cb) and integ(lo[hm], hi[hm], va[hm], ea[hm], *cb)]
            for (c0, c1) in CB:
                S_ = integ(sl, sh, sv, se, c0, c1); A_ = integ(lo[hm], hi[hm], va[hm] * sc, ea[hm] * sc, c0, c1)
                r_ = S_[0] / A_[0]; xc_ = 0.5 * (c0 + c1) + XS(x) * (c1 - c0)
                b.fill_between([c0, c1] if not OVL else [xc_ - 0.3 * (c1 - c0), xc_ + 0.3 * (c1 - c0)], r_ * (1 - S_[1] / S_[0]), r_ * (1 + S_[1] / S_[0]), color='0.6' if (x == 0 or not OVL) else '0.8', alpha=0.6, lw=0, zorder=1)
                b.errorbar(xc_, r_, yerr=r_ * A_[1] / A_[0], fmt='*', color='m', mfc='m' if (x == 0 or not OVL) else 'none', ms=9 if not OVL else 10, lw=1, zorder=5)
                pass  # print('STAR/all', x, k, round(c0, 2), round(c1, 2), round(r_, 3))
        b.axhline(1, color='k', lw=0.8, ls='--', zorder=2)
        YL = {'K': (0.2, 2.6) if ALL else (0, 7.5), 'L': (0.2, 2.6) if ALL else (0, 8), 'B': (0.2, 2.6) if ALL else (0, 8), 'BM': (0.2, 2.6), 'BL': (0.3, 1.9)}[k]; b.set_ylim(*({'K': (0, 6.5), 'L': (0, 8), 'B': (0, 8), 'BM': (0.4, 1.6), 'BL': (0.4, 1.6)}[k] if (NOSTAR or NS2) else YL))
        if AOV and k in ('L', 'B'): b.set_ylim(0.5, 1.7)
        if AOV and k == 'BM': b.set_ylim(0.3, 1.7)
        a.set_title(n if OVL else f'{n}, {XN[x]}', fontsize=17, loc='left')
        if k in 'KLB': a.set_yscale('log'); a.set_ylabel('(1/N) d$^2$N/d$y$d$p_T$ [(GeV/c)$^{-1}$]' if j == 0 else '')
        elif k == 'BM': a.set_ylim(0, 0.85)
        else: a.set_ylim(0.3, 1.8)
        b.set_ylabel(('class / all' if (NOSTAR or NS2) else 'sPHENIX / STAR' if AOV else 'STAR / all' if ALL else 'class, STAR / all') if j in (0, 3) else '', fontsize=17)
        a.set_xlim(0.2 if k == 'K' else 0.5, 4.6)
        if k == 'K' and OVL and not ALL: a.set_ylim(1e-10, 1)   # room for the class legend below the spectra
        elif k in 'KLB': a.set_ylim(1e-5 / 30, 1)   # same decades as the sPHENIX-vs-STAR figure (1e-5..30 mb at sigma~30 mb)
        elif k == 'K': a.set_ylim(3e-9, 1)   # room for the class legend below the spectra
        if x == 1 and not COMBO: b.set_xlabel('$p_T$ [GeV/c]')
        if j == 0 and not OVL: a.legend(fontsize=13, frameon=False, loc='lower left', title=('all collisions, ' if ALL else 'nSiSeeds class, ') + XN[x], title_fontsize=14, alignment='left')
if OVL:   # class legend (marker/colour, <N_Si> for crossing 0 / 1-359) + fill legend
    import re as _re
    hc = []
    for g in (() if AOV else GS):
        n0, n1 = lab(0, g), lab(1, g); v1 = _re.findall(r'=\s*([\d.]+)', n1)
        hc.append(Line2D([], [], marker=MK[g], color=CL[g], mfc=CL[g], ls='none', ms=7, label=n0 + (f' / {v1[0]}' if v1 else '')))
    if AOV: hc += [Line2D([], [], marker='o', color='C0', ls='none', ms=8, label='crossing 0 (bit 12), $\\langle N_{Si}\\rangle$ = ' + _re.findall(r'=\s*([\d.]+)', lab(0, 4))[0]), Line2D([], [], marker='s', color='C3', ls='none', ms=8, label='crossings 1-359, $\\langle N_{Si}\\rangle$ = ' + _re.findall(r'=\s*([\d.]+)', lab(1, 4))[0]), Line2D([], [], marker='*', color='k', ls='none', ms=11, label='STAR NSD $\\times$ 30 mb/$\\sigma$\n(filled: x0, open: x1-359)')]
    else: hc += [Line2D([], [], marker='o', color='0.3', mfc='0.3', ls='none', ms=7, label='filled: crossing 0 (bit 12)'), Line2D([], [], marker='o', color='0.3', mfc='none', ls='none', ms=7, label='open: crossings 1-359')]
    ax[0][0].legend(handles=hc, fontsize=13, frameon=False, loc='lower left', title=('sPHENIX all collisions' if AOV else ('all collisions' if ALL else 'nSiSeeds class') + ', $\\langle N_{Si}\\rangle$: x0 / x1-359'), title_fontsize=14, alignment='left')
h = [Rectangle((0, 0), 1, 1, fill=False, ec='k', label='sPHENIX syst. (all collisions)'), Line2D([], [], marker='*', color='m', ls='none', ms=9, label='STAR'), Rectangle((0, 0), 1, 1, color='0.6', alpha=0.6, label='STAR uncertainty (lower pads)')]
if NS2: h = h[:1]
if AOV: h = [Rectangle((0, 0), 1, 1, fill=False, ec='k', label='sPHENIX syst.'), Rectangle((0, 0), 1, 1, color='0.82', label='STAR total uncertainty (lower pads)')]
if not NOSTAR: (ax[0][3] if OVL else ax[2][3]).legend(handles=h, fontsize=12 if COMBO else 14, frameon=False, loc='lower right' if COMBO else 'upper right')
f.text(0.5, 0.004, 'sPHENIX p+p 200 GeV, s7, 18 runs, |y|<0.5, per collision (vertex-efficiency-corrected), class-by-class vertex efficiency. Bars: stat.' + (' (no syst. shown).\n' if NOSTAR else ' Boxes: syst. budget of the cross-section analysis' + ('.\n' if ALL else ' on "all" only (class-dependent syst. not evaluated).\n')) +
       ('' if (NOSTAR or NS2) else 'STAR (PRC 75 064901, NSD, total errors; ratios from the feed-down-scaled $\\Lambda$, $\\bar\\Lambda$ spectra): spectra shown as STAR yield x 30 mb / $\\sigma$ with $\\sigma$ = %.1f mb (crossing 0, = 24 mb bit-12 normalisation) and 42 mb (crossings 1-359); $\\Lambda$, $\\bar\\Lambda$ feed-down scaled.\n' % SIG[0]) +
       ('Ratio row: sPHENIX all / STAR on common bins (bars: sPHENIX stat.; boxes: sPHENIX syst.; grey band: STAR total uncertainty).' + (' Bottom row: nSiSeeds classes, stat. only.' if COMBO else '') if AOV else 'Lower pads: class/all (stat. of the class only).' if NOSTAR else 'Lower pads: class / all (class stat.); boxes at 1: sPHENIX all syst.' if NS2 else ('Lower pads: STAR / sPHENIX all' if ALL else 'Lower pads: class / all (class stat.) and STAR / sPHENIX all') + ' on common bins (bars: sPHENIX all stat.; grey band: STAR total uncertainty); boxes at 1: sPHENIX all syst.'), ha='center', va='bottom', fontsize=14)
if COMBO:   # separate row: nSiSeeds classes only (no 'all', no STAR); filled = crossings 1-359, open = crossing 0
    import re as _re
    for j, (k, n) in enumerate(K):
        c = AXC[j]
        for x in (0, 1):
            for g in (3, 2, 1, 0):
                l, h, v, e = hist(x, k, g); w = h - l; m = v > 0
                if k in ('B', 'BL', 'BM') and x == 0: m &= l < 3.99
                xc = l + w * (0.5 + OF[g] * 0.5 + XS(x))
                c.errorbar(xc[m], v[m], yerr=e[m], fmt=MK[g], color=CL[g], mfc=CL[g] if x == 1 else 'none', ms=5, lw=1)
        c.set_xlim(0.2 if k == 'K' else 0.5, 4.6); c.set_xlabel('$p_T$ [GeV/c]')
        if k in 'KLB': c.set_yscale('log'); c.set_ylim(1e-9 if k == 'K' else 1e-5 / 30, 1)
        elif k == 'BM': c.set_ylim(0, 0.85)
        else: c.set_ylim(0.3, 1.8)
        if j == 0: c.set_ylabel('(1/N) d$^2$N/d$y$d$p_T$ [(GeV/c)$^{-1}$]')
        if j == 3: c.set_ylabel('ratio')
    hk = []
    for g in (3, 2, 1, 0):
        n0 = lab(0, g); v1 = _re.findall(r'=\s*([\d.]+)', lab(1, g))
        hk.append(Line2D([], [], marker=MK[g], color=CL[g], mfc=CL[g], ls='none', ms=7, label=n0 + (f' / {v1[0]}' if v1 else '')))
    hk += [Line2D([], [], marker='o', color='0.3', mfc='0.3', ls='none', ms=7, label='filled: crossings 1-359'), Line2D([], [], marker='o', color='0.3', mfc='none', ls='none', ms=7, label='open: crossing 0 (bit 12)')]
    AXC[0].legend(handles=hk, fontsize=13, frameon=False, loc='lower left', title='nSiSeeds class, $\\langle N_{Si}\\rangle$: x0 / x1-359', title_fontsize=14, alignment='left')
plt.tight_layout(rect=(0, 0.055 if COMBO else 0.075 if OVL else 0.05, 1, 1)); f.subplots_adjust(hspace=0.06, left=0.05, right=0.995, wspace=0.26)
plt.savefig('cls_s7_sys_all_ovl_cls.png' if COMBO else ('cls_s7_sys_nostar' if NOSTAR else 'cls_s7_sys_nostar_syst' if NS2 else 'cls_s7_sys_all' if ALL else 'cls_s7_sys') + ('_ovl' if OVL else '') + '.png', dpi=110)
