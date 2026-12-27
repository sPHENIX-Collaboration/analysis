# [emb-sys7] two rows: top = sPHENIX (crossing 0, crossings 1-359) and STAR absolute; bottom = sPHENIX/STAR (as sysplot2)
import json, math, re, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
D = json.load(open('sysbud.json')); B, I = D['bins'], D['int']
S = open('stardata.h').read().replace('const int', '').replace('double ', '').replace('[]', '').replace('{', '[').replace('}', ']').replace('//', '#').replace('\n ', '\n'); exec(S)
SNSD, FS = 30.0, {'K': 1.0, 'L': 0.0385 / 0.0436, 'B': 0.0351 / 0.0398}   # as xsec0.C (STAR Lambda feed-down scaling)
SD = {'K': (xK, exK, yK, eyK), 'L': (xL, exL, yL, eyL), 'B': (xLB, exLB, yLB, eyLB)}
def sv(k): x, ex, y, e = SD[k]; return [2 * math.pi * x[i] * y[i] * FS[k] * SNSD for i in range(len(x))], [2 * math.pi * x[i] * e[i] * FS[k] * SNSD for i in range(len(x))]
def staravg(k, lo, hi):  # replica of starAvg (log-linear, 100 points)
    x = SD[k][0]; v = sv(k)[0]; s = 0
    for m in range(100):
        c = lo + (m + 0.5) * (hi - lo) / 100; i = 0
        while i + 2 < len(x) and c > x[i + 1]: i += 1
        t = (c - x[i]) / (x[i + 1] - x[i]); s += math.exp(math.log(v[i]) + t * (math.log(v[i + 1]) - math.log(v[i])))
    return s / 100
# STAR ratio values on sPHENIX bins from the XSRAT log lines (sPHENIX/STAR)
SR = {}
for l in open('logs/xs0_s7.txt'):
    w = l.split()
    if w and w[0] == 'XSRAT' and w[1] == 'x0': SR['BL' if w[2] == 'Lb/L' else 'BM'] = {float(a): float(c) for a, b, c in re.findall(r'([\d.]+)-[\d.]+:[\d.]+\(([\d.]+)/([\d.]+)\)', l)}
def starval(k, r): return staravg(k, r['lo'], r['hi']) if k in 'KLB' else SR[k][r['lo']]
# STAR ratio points (common pT points, as xsec0.C)
SRP = {'BL': [], 'BM': []}
for i in range(len(xL)):
    q = [j for j in range(len(xK)) if abs(xK[j] - xL[i]) < 1e-6]
    if not q: continue
    q = q[0]; L, A, K = yL[i] * FS['L'], yLB[i] * FS['B'], yK[q]; eL, eA, eK = eyL[i] * FS['L'], eyLB[i] * FS['B'], eyK[q]
    SRP['BL'].append((xL[i], exL[i], A / L, A / L * math.hypot(eA / A, eL / L)))
    SRP['BM'].append((xL[i], exL[i], (L + A) / (2 * K), (L + A) / (2 * K) * math.hypot(math.hypot(eL, eA) / (L + A), eK / K)))
K = [('K', 'K$^0_S$'), ('L', '$\\Lambda$'), ('B', '$\\bar\\Lambda$'), ('BM', '$(\\Lambda+\\bar\\Lambda)/2K^0_S$'), ('BL', '$\\bar\\Lambda/\\Lambda$')]
C = {0: 'C3', 1: 'C0'}; M = {0: 'o', 1: 's'}; DX = {0: -0.25, 1: 0.25}
plt.rcParams.update({'font.size': 16, 'axes.labelsize': 18, 'xtick.labelsize': 15, 'ytick.labelsize': 15})
f, ax = plt.subplots(2, 5, figsize=(25, 10.5), sharex='col', gridspec_kw={'height_ratios': [1.3, 0.75]})
for j, (k, n) in enumerate(K):
    a, b = ax[0][j], ax[1][j]
    for r in B[f'0_{k}']: b.add_patch(Rectangle((r['lo'], 1 - r['star']), r['hi'] - r['lo'], 2 * r['star'], color='0.87', lw=0))
    # STAR in the top row
    if k in 'KLB':
        x, ex = SD[k][0], SD[k][1]; v, e = sv(k); a.errorbar(x, v, xerr=ex, yerr=e, fmt='*', color='k', ms=9, lw=1, zorder=5)
    else:
        P = [p for p in SRP[k] if p[0] < 4.6]; a.errorbar([p[0] for p in P], [p[2] for p in P], xerr=[p[1] for p in P], yerr=[p[3] for p in P], fmt='*', color='k', ms=9, lw=1, zorder=5)
    txt = [n]
    for x in (0, 1):
        rows = [r for r in B[f'{x}_{k}'] if not (x == 0 and k in ('B', 'BL', 'BM') and r['lo'] > 3.99)]
        for r in rows:
            w = r['hi'] - r['lo']; xc = r['lo'] + w * (0.5 + DX[x] * 0.5); bw = w * 0.4
            for p, val in ((b, r['v']), (a, r['v'] * starval(k, r))):
                p.add_patch(Rectangle((xc - bw / 2, val * (1 - r['sys'])), bw, 2 * val * r['sys'], fill=False, ec=C[x], lw=1.1))
                p.errorbar(xc, val, yerr=val * r['stat'], fmt=M[x], color=C[x], ms=5)
        d = I[f'{x}_{k}']; nm = '' if k in ('BL', 'BM') else ' $\\pm$%.3f (norm)' % (0.117 * d['v'])
        txt.append(f"x{'0' if x == 0 else '1-359'}: {d['v']:.3f} $\\pm${d['v']*d['stat']:.3f} $\\pm${d['v']*d['sys']:.3f} (sys)\n      $\\pm${d['v']*d['star']:.3f} (STAR){nm}")
    if k in 'KLB': b.add_patch(Rectangle((0.52, 1 - 0.117), 0.06, 2 * 0.117, color='0.35', lw=0, zorder=6))   # STAR sigma_NSD 30+-3.5 mb
    b.axhline(1, color='k', lw=0.8); b.set_ylim(*{'K': (0.2, 2.6), 'L': (0.2, 2.6), 'B': (0.2, 2.6), 'BM': (0.2, 1.8), 'BL': (0.3, 1.9)}[k]); b.set_xlim(0.2 if k == 'K' else 0.5, 4.6); b.set_xlabel('$p_T$ [GeV/c]')
    b.text(0.03, 0.97, '\n'.join(txt[1:]), transform=b.transAxes, va='top', fontsize=10)
    a.text(0.5, 0.95, n, transform=a.transAxes, ha='center', va='top', fontsize=19)
    if k in 'KLB': a.set_yscale('log'); a.set_ylim(1e-5, 30)
    elif k == 'BL': a.set_ylim(0.3, 1.8)
    else: a.set_ylim(0, 0.85)
ax[0][0].set_ylabel('d$\\sigma$/d$p_T$d$y$ [mb/(GeV/c)]'); ax[0][3].set_ylabel('ratio'); ax[1][0].set_ylabel('sPHENIX / STAR')
h1 = [Line2D([], [], color=C[0], marker='o', ls='', label='crossing 0 ($\\sigma_{MBD}$=24 mb)'), Line2D([], [], color=C[1], marker='s', ls='', label='crossings 1-359 ($\\times\\sigma_{inel}$=42 mb)'),
      Rectangle((0, 0), 1, 1, fill=False, ec='k', label='syst. uncertainty')]
h2 = [Line2D([], [], color='k', marker='*', ls='', label='NSD yields $\\times\\sigma_{NSD}$=30 mb\n($\\Lambda$, $\\bar\\Lambda$ FD-scaled)'), Rectangle((0, 0), 1, 1, color='0.87', label='total errors (ratio row)'),
      Rectangle((0, 0), 1, 1, color='0.35', label='norm.: $\\sigma_{NSD}$ 30$\\pm$3.5 mb (box at 1)')]
l1 = ax[0][0].legend(handles=h1, loc='lower left', fontsize=12, frameon=False, title='sPHENIX p+p 200 GeV, |y|<0.5\n(s7, 18 runs)', title_fontsize=13, alignment='left')
ax[0][0].add_artist(l1)
ax[0][1].legend(handles=h2, loc='lower left', fontsize=12, frameon=False, title='STAR p+p 200 GeV, |y|<0.5\nPhys. Rev. C 75, 064901 (2007)', title_fontsize=13, alignment='left')
f.text(0.5, 0.008, 'sPHENIX p+p 200 GeV, s7, 18 runs, |y|<0.5. Bars: stat.; boxes: sPHENIX syst. (cuts, emb. stat., smoothing, PID width, vertex-eff. mapping and MC stat., signal extraction, pooling).\n'
       'Dark box at 1: STAR $\\sigma_{NSD}$ normalisation (11.7%). Not included: $\\sigma_{MBD}$, $\\sigma_{inel}$ (unknown). Normalisations cancel in $\\bar\\Lambda/\\Lambda$, $(\\Lambda+\\bar\\Lambda)/2K^0_S$.', ha='center', fontsize=13)
plt.tight_layout(rect=(0, 0.05, 1, 1)); f.subplots_adjust(hspace=0.06, wspace=0.26, left=0.05, right=0.995); plt.savefig('xs0_s7_sys_comb8.png', dpi=110)
# check: sPHENIX abs / STAR avg reproduces ratio (trivially) and STAR avg vs nearest STAR point
r = B['0_K'][0]; print('K 0.6-0.7 STARavg', staravg('K', 0.6, 0.7), 'STAR pt 0.65', sv('K')[0][4])
