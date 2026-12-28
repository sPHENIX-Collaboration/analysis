#!/usr/bin/env python3
# [hf-dplus-note] mk_p7b.py (2026-12-26): numbers and tables of Sec. p7emb2 (PYTHIA D+- and K0S embeddings at high and low rate, reconstructed
# vertices per embedded collision, vertex-finder test, low-pT single-D embedding). Reads logs/p7b/ (copied by scripts/p7dec26.sh, vpc.txt by
# scripts/p7vpc.sh) and the data logs of logs/p7/ (dp9b.txt, dp9c.txt, dvs_s.txt, ksfit2.txt; parsed as in mk_p7rate.py).
# Writes tables/numbers_p7b.tex (macros zs...) and tables/tab_p7b*.tex. Run after mk_p7rate.py.
import math, os, re
B = os.path.dirname(os.path.abspath(__file__)); NOTE = os.path.join(B, '..'); LG = os.path.join(NOTE, 'logs', 'p7b'); LP = os.path.join(NOTE, 'logs', 'p7'); TB = os.path.join(NOTE, 'analysis_note', 'tables')
def rd(f, d=LG): return open(os.path.join(d, f)).read().splitlines()
PM = r'\ensuremath{\pm}'
num = {}
def setn(k, v):
    assert re.fullmatch('[A-Za-z]+', k), k
    assert k not in num, k
    num[k] = str(v)
def wrap(t):  # scale a table wider than the text to the text width
    return [x.replace(r'\begin{tabular}', r'\resizebox{\textwidth}{!}{\begin{tabular}').replace(r'\end{tabular}', r'\end{tabular}}') for x in t]
def pm(v, e, nd=2): return ('%%.%df%s%%.%df' % (nd, PM, nd)) % (v, e)
def sg(x, f='%.1f'): return (r'\ensuremath{-}' if x < 0 else r'\ensuremath{+}') + f % abs(x)
def one(pat, lines, what):
    m = [re.search(pat, l) for l in lines]; m = [x for x in m if x]
    assert len(m) == 1, (what, len(m)); return m[0]
def rat(a, A, b, c):  # (a/A) / (b/c) with binomial errors
    q = (a / A) / (b / c); return q, q * math.sqrt((1 - a / A) / a + (1 - b / c) / b)
def bino(a, A): return a / A, math.sqrt(a * (A - a) / A) / A
def pull(x, y): return (x[0] - y[0]) / math.hypot(x[1], y[1])
HI, LO = 81556, 80908; RR = (HI, LO)

# ---------------- data (parsing of mk_p7rate.py) ----------------
R = {}
for l in rd('dp9b.txt', LP):
    if '|' not in l or not l[0].isdigit(): continue
    f = [x.split() for x in l.split('|')]; R[int(f[0][0])] = dict(ev=float(f[1][0]), nvx=float(f[2][0]), nvx1=float(f[2][1]), N=float(f[4][0]), eN=float(f[4][1]), y=float(f[5][0]), ey=float(f[5][1]))
runs = sorted(R); RHI = [r for r in runs if R[r]['nvx'] >= 17]; RLO = [r for r in runs if R[r]['nvx'] < 17]; assert len(runs) == 30 and len(RHI) == 9 and HI in RHI and LO in RLO
def wmean(vals):
    w = [1 / e ** 2 for _, e in vals]; return sum(a * b[0] for a, b in zip(w, vals)) / sum(w), 1 / math.sqrt(sum(w))
def hilo(vals):
    lo = wmean([vals[r] for r in RLO]); hi = wmean([vals[r] for r in RHI]); q = hi[0] / lo[0]; return q, q * math.hypot(lo[1] / lo[0], hi[1] / hi[0])
def two(vals): q = vals[HI][0] / vals[LO][0]; return q, q * math.hypot(vals[HI][1] / vals[HI][0], vals[LO][1] / vals[LO][0])
S = {}
for l in rd('dvs_s.txt', LP):
    p = l.split('|'); f = p[0].split(); a = S.setdefault(int(f[1]), [0] * 3)
    for i, v in enumerate(int(x) for x in f[3:6]): a[i] += v
E = {}
for l in rd('dp9c.txt', LP):
    f = l.split()
    if len(f) == 7 and f[2] != 'all': E.setdefault(f[1], {})[int(f[2])] = (float(f[5]), max(float(f[6]), 1.0))
KF = {}  # K0S per-run yields with the all-run width (ksfit2.txt): kept for the comparison only
for l in rd('ksfit2.txt', LP):
    f = l.split()
    if f[2] != 'all': KF.setdefault(f[1], {})[int(f[2])] = (float(f[4]), max(float(f[5]), 1.0))
K = {}  # K0S per-run yields with free mean and width (ksfit3.C, logs/p7c/ksfree.txt): used for every data ratio of this section, as in mk_p7rate.py
for l in rd('ksfree.txt', os.path.join(NOTE, 'logs', 'p7c')):
    f = l.split()
    if f[0] != 'KSFREE': continue
    assert f[16] == '1' and abs(float(f[18]) - KF[f[1]][int(f[2])][0]) < 0.06, l
    K.setdefault(f[1], {})[int(f[2])] = (float(f[4]), max(float(f[5]), 1.0))
assert sorted(K) == sorted(KF) and all(sorted(K[k]) == sorted(KF[k]) for k in K)
for a, b in (('ksfit2_now.txt', 'ksfit2.txt'), ('dp9b_now.txt', 'dp9b.txt'), ('dp9c_now.txt', 'dp9c.txt')): assert rd(a) == rd(b, LP), 'data log changed since the p7rate collection: ' + b
vA = {r: (R[r]['y'], R[r]['ey']) for r in runs}
vC = {r: (E['E1'][r][0] / (R[r]['ev'] * S[r][1] / S[r][0]) * 1e8, E['E1'][r][1] / (R[r]['ev'] * S[r][1] / S[r][0]) * 1e8) for r in runs}
dARun = hilo(vA); dCRun = hilo(vC); dA2Run = two(vA); dC2Run = two(vC)  # weighted means of per-run fits with fixed mean and width (cross-check)
# data ratios used in this section: summed histograms of the rate groups / the two runs fitted with free mean and width (dp9f.C, logs/p7d; as mk_p7dpf_block.py)
FG = {}; FRN = {}
for l in rd('dp9f.txt', os.path.join(NOTE, 'logs', 'p7d')):
    m = re.match(r'DP9F (E\d) (lo|hi) +runs (\d+) events \d+ entries \d+ \| free N ([\d.]+) ([\d.]+) .* ok (\d) \|', l)
    if m: assert m.group(6) == '1', l; FG[(m.group(1), m.group(2))] = (float(m.group(4)), float(m.group(5)), int(m.group(3)))
    m = re.match(r'DP9FR (E\d) (\d+) g \d entries \d+ \| free N ([\d.]+) ([\d.]+) mu [\d.]+ [\d.]+ s ([\d.]+) [\d.]+ ok (\d) \| fixed N ([\d.]+) ', l)
    if m and int(m.group(2)) in RR: assert m.group(6) == '1', l; FRN[(m.group(1), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)), float(m.group(5)), float(m.group(7)))
assert len(FG) == 6 and len(FRN) == 6 and FG[('E0', 'hi')][2] == len(RHI) and FG[('E0', 'lo')][2] == len(RLO)
for r in RR: assert abs(FRN[('E0', r)][3] - R[r]['N']) < 0.06 and abs(FRN[('E1', r)][3] - E['E1'][r][0]) < 0.06, ('per-run fixed-width yield of dp9f.C differs', r)
def _fden(e, rs): return sum(R[r]['ev'] * R[r]['nvx1'] for r in rs) if e == 'E0' else sum(R[r]['ev'] * S[r][1] / S[r][0] for r in rs)
def _fq(nh, dh, nl, dl): q = (nh[0] / dh) / (nl[0] / dl); return q, q * math.hypot(nh[1] / nh[0], nl[1] / nl[0])
dA = _fq(FG[('E0', 'hi')], _fden('E0', RHI), FG[('E0', 'lo')], _fden('E0', RLO)); dC = _fq(FG[('E1', 'hi')], _fden('E1', RHI), FG[('E1', 'lo')], _fden('E1', RLO))
dA2 = _fq(FRN[('E0', HI)], _fden('E0', [HI]), FRN[('E0', LO)], _fden('E0', [LO])); dC2 = _fq(FRN[('E1', HI)], _fden('E1', [HI]), FRN[('E1', LO)], _fden('E1', [LO]))
old = open(os.path.join(TB, 'numbers_p7rate.tex')).read()
for k, v in (('zrRatA', dA), ('zrRatC', dC), ('zrRatARun', dARun), ('zrRatCRun', dCRun)): assert ('newcommand{\\%s}{%s}' % (k, pm(*v))) in old, ('data ratio differs from numbers_p7rate.tex', k, v)
setn('zsDatDTwoA', pm(*dA2)); setn('zsDatDTwoC', pm(*dC2)); setn('zsDatNHi', pm(FRN[('E0', HI)][0], FRN[('E0', HI)][1], 0)); setn('zsDatNLo', pm(FRN[('E0', LO)][0], FRN[('E0', LO)][1], 0))
setn('zsDatDTwoARun', pm(*dA2Run)); setn('zsDatDTwoCRun', pm(*dC2Run)); setn('zsDatWidHi', '%.1f' % FRN[('E0', HI)][2]); setn('zsDatWidLo', '%.1f' % FRN[('E0', LO)][2])
def ksd(key, col, KK=None):  # K0S per sample vertex: 30-run high/low and the two-run ratio
    KK = KK or K; v = {r: (KK[key][r][0] / S[r][col], KK[key][r][1] / S[r][col]) for r in runs}; return hilo(v), two(v)

# ---------------- PYTHIA D+- embedding ----------------
ps = rd('py_summary.txt'); assert any(l.startswith('PYALL DONE') for l in ps) and 'PYALL error lines 0' in ps
P = {}
for r in RR:
    d = P[r] = {}
    m = one(r'EMBJOBS %d chunks started (\d+), ended rc 0 (\d+), ended not rc 0 (\d+), dmatch (\d+) \| segments (\d+),.*seeds distinct (\d+) .*wall\(h\) mean ([\d.]+) max ([\d.]+)' % r, ps, 'pyjobs')
    d['ch'], rc0, bad, dm, d['seg'], sd = [int(x) for x in m.groups()[:6]]; d['wm'], d['wx'] = float(m.group(7)), float(m.group(8)); assert d['ch'] == rc0 == dm == sd == 400 and bad == 0 and d['seg'] == 100, m.groups()
    m = one(r'PYTRUTH %d: events (\d+) with a side-file D (\d+) events with >= 2 D\+- -> K pi pi (\d+)' % r, ps, 'pytruth'); d['gen'], sf, d['two'] = [int(x) for x in m.groups()]; assert d['gen'] == sf == 100000
    m = one(r'EFFD %d raw: generated (\d+) KFP candidates (\d+) generated D with a matched candidate (\d+)' % r, ps, 'effd'); assert int(m.group(1)) == d['gen']; d['kfp'], d['m0'] = int(m.group(2)), int(m.group(3))
    m = one(r'EFFCMP p%d +files +400 \| vtx ok, \|y\|<1 +\| all +(\d+)/ *(\d+) =' % r, ps, 'effcmp'); d['ey'] = (int(m.group(1)), int(m.group(2)))
    m = one(r'PYEFF p%d chunks 400 \| DST events (\d+) .*\|z0\| < 10 cm (\d+) \| mean truth primaries.* ([\d.]+)$' % r, ps, 'pyeff'); d['dst'], d['nz'], d['prim'] = int(m.group(1)), int(m.group(2)), float(m.group(3))
    m = one(r'PYEFF p%d VTX N (\d+) \| found ([\d.]+) \+- ([\d.]+) \| \|dz\| < 0.1 cm ([\d.]+) \+- ([\d.]+) \| control ([\d.]+) \| alone in its crossing ([\d.]+) \+- ([\d.]+) \| vertices in the embedded crossing: mean ([\d.]+), >= 2 ([\d.]+) \+- ([\d.]+) \| control crossing: mean ([\d.]+), >= 1 ([\d.]+)' % r, ps, 'pyvtx')
    g = [float(x) for x in m.groups()]; assert int(g[0]) == d['nz']; d['found'] = (g[1], g[2]); d['alone'] = (g[6], g[7]); d['mx'] = g[8]; d['mc'] = g[11]
    for nm, key in (('prompt pi', 'tpi'), ('D daughter', 'tdd')):
        m = one(r'PYEFF p%d TRK %s +pT 0.2-6 +N +(\d+) \| matched ([\d.]+) \+- ([\d.]+)' % (r, nm), ps, 'pytrk'); d[key] = (float(m.group(2)), float(m.group(3)), int(m.group(1)))
    m = one(r'PYEFF p%d DCHAIN D pT all +\|y\|<1 N +(\d+) \| 3 daughters in acceptance ([\d.]+) \+- [\d.]+ \| all matched ([\d.]+) \+- [\d.]+ \| all with the crossing ([\d.]+) \+- [\d.]+ \| and vertex found ([\d.]+)' % r, ps, 'pychain')
    d['chain'] = [float(x) for x in m.groups()]
    for s in (0, 1, 2):
        m = one(r'sel%d EMC p%d +chunks 400 unreadable-or-misaligned 0 \| KFP candidates (\d+) .*\| matched (\d+), selected and used (\d+)' % (s, r), ps, 'emc'); assert int(m.group(1)) == d['kfp']; d['mc%d' % s] = int(m.group(2)); d['s%d' % s] = int(m.group(3))
    assert d['s0'] == d['mc0']
V = {}
for l in rd('vpc.txt'):
    m = re.match(r'VPC (\S+) entries (\d+) N (\d+) \| nxc ([\d.]+) \+- ([\d.]+) \| nctl ([\d.]+) \+- ([\d.]+) \| nxc-nctl ([\d.]+) \+- ([\d.]+) \| nxc-nctl/0.925 ([\d.]+) \+- ([\d.]+) \| found ([\d.]+) alone ([\d.]+)', l)
    if m: g = [float(x) for x in m.groups()[1:]]; V[m.group(1)] = dict(n=g[1], xc=(g[2], g[3]), ct=(g[4], g[5]), d=(g[6], g[7]), v=(g[8], g[9]), found=g[10], alone=g[11])
assert len(V) == 4 and 'error lines 0' not in ''.join(rd('vpc.err')) and not any(' error' in l.lower() for l in rd('vpc.err'))
for r in RR:
    v = V['pyd%d' % r]; d = P[r]; assert abs(v['n'] - d['nz']) <= 1 and abs(v['xc'][0] - d['mx']) < 6e-4 and abs(v['ct'][0] - d['mc']) < 6e-4 and abs(v['alone'] - d['alone'][0]) < 6e-5, (r, v)
def vr(pre, key='v'): a, b = V['%s%d' % (pre, HI)][key], V['%s%d' % (pre, LO)][key]; q = a[0] / b[0]; return q, q * math.hypot(a[1] / a[0], b[1] / b[0])
vD = vr('pyd'); vK = vr('pyks'); vDp = vr('pyd', 'd'); vKp = vr('pyks', 'd')
pH, pL = P[HI], P[LO]
def cr(a, b):  # ratio of two counts from samples of equal generated size
    q = a / b; return q, q * math.sqrt(1 / a + 1 / b)
q0 = cr(pH['m0'], pL['m0']); q1 = cr(pH['s1'], pL['s1']); q2 = cr(pH['s2'], pL['s2'])
nal = [P[r]['nz'] * P[r]['alone'][0] for r in RR]; qal = (nal[0] / nal[1], (nal[0] / nal[1]) * math.hypot(pH['alone'][1] / pH['alone'][0], pL['alone'][1] / pL['alone'][0]))
qone = (q2[0] / qal[0], (q2[0] / qal[0]) * math.hypot(q2[1] / q2[0], qal[1] / qal[0]))      # one-vertex class per vertex alone in its crossing
qall = (q1[0] / vD[0], (q1[0] / vD[0]) * math.hypot(q1[1] / q1[0], vD[1] / vD[0]))          # analysis cuts per reconstructed vertex
qprod = (q0[0] / vD[0], (q0[0] / vD[0]) * math.hypot(q0[1] / q0[0], vD[1] / vD[0]))
fz = [P[r]['nz'] / P[r]['dst'] for r in RR]; fa = [bino(P[r]['s1'], P[r]['mc1']) for r in RR]; qfa = (fa[0][0] / fa[1][0], fa[0][0] / fa[1][0] * math.hypot(fa[0][1] / fa[0][0], fa[1][1] / fa[1][0]))
def chs(r):  # conditional steps of the track chain with binomial errors
    n, a, mt, xg, vt = P[r]['chain']; c = [n * a, n * mt, n * xg, n * vt]; return [bino(c[0], n), bino(c[1], c[0]), bino(c[2], c[1]), bino(c[3], c[2]), bino(c[3], c[0])]
ch = {r: chs(r) for r in RR}
def rr2(a, b): q = a[0] / b[0]; return q, q * math.hypot(a[1] / a[0], b[1] / b[0])
chq = [rr2(ch[HI][i], ch[LO][i]) for i in range(5)]
qey = rat(pH['ey'][0], pH['ey'][1], pL['ey'][0], pL['ey'][1])
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{PYTHIA \Dpm\ embedding, %s events per run (%d chunks each, all rc 0): candidates, vertex of the embedded collision and track chain in run 81556 (high rate) and run 80908 (low rate). Rows 1--3: generated events with a truth-matched KFParticle candidate (row 1; \fcmd{EFFD} line) and truth-matched candidates passing the cuts (rows 2 and 3; \fcmd{EMC} lines of \fpath{embmass4.C}); the one-vertex class of row 3 is the class of the data yields (three tracks in one crossing 1--359, one vertex in the crossing, $|z_{\rm PV}|<10$~cm). Rows 4--7: embedded collisions with $|z|<10$~cm (\fpath{pyeff.C}); row 7 from \fpath{scripts/p7b/vpc.C}. Rows 8 and 9: the two ratios that have a counterpart in data. Rows 10--14: D with $|y|<1$, each step as a fraction of the step above (row 14: of row 10). Binomial or Poisson errors. Logs \fpath{logs/p7b/py_summary.txt}, \fpath{logs/p7b/vpc.txt}.}\label{tab:p7bpy}' % ('{:,}'.format(pH['gen']).replace(',', r'\,'), pH['ch']),
     r'\begin{tabular}{rlrrr}\toprule', r' & & 81556 (high) & 80908 (low) & high/low\\\midrule']
def row(i, lab, a, b, q): t.append('%d & %s & %s & %s & %s' % (i, lab, a, b, q) + r'\\')
row(1, 'generated events with a matched candidate, production cuts', pH['m0'], pL['m0'], pm(*q0, 3))
row(2, 'matched candidates, analysis cuts', pH['s1'], pL['s1'], pm(*q1)); row(3, 'matched candidates, analysis cuts, one-vertex class', pH['s2'], pL['s2'], pm(*q2)); t.append(r'\midrule')
row(4, r'embedded collisions with $|z|<10$~cm', pH['nz'], pL['nz'], '%.3f' % (pH['nz'] / pL['nz']))
row(5, 'vertex found', pm(*pH['found'], 4), pm(*pL['found'], 4), '%.4f' % (pH['found'][0] / pL['found'][0]))
row(6, 'found vertex alone in its crossing', pm(*pH['alone'], 4), pm(*pL['alone'], 4), pm(*rr2(pH['alone'], pL['alone']), 3))
row(7, 'reconstructed vertices per embedded collision', pm(*V['pyd%d' % HI]['v'], 3), pm(*V['pyd%d' % LO]['v'], 3), pm(*vD, 3)); t.append(r'\midrule')
row(8, 'one-vertex class per vertex alone in its crossing (row 3 / rows 4 $\\times$ 6)', '', '', pm(*qone)); row(9, 'analysis cuts per reconstructed vertex (row 2 / row 7)', '', '', pm(*qall)); t.append(r'\midrule')
row(10, 'three daughters in the track acceptance', pm(*ch[HI][0], 4), pm(*ch[LO][0], 4), pm(*chq[0], 3))
for i, lab in ((1, 'all three matched to a track'), (2, 'all three with the crossing of the collision'), (3, 'vertex of the collision found'), (4, 'rows 11--13 combined')): row(10 + i, lab, pm(*ch[HI][i], 4), pm(*ch[LO][i], 4), pm(*chq[i], 4 if i == 3 else 3))
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7bpy.tex'), 'w').write('\n'.join(wrap(t)) + '\n')
setn('zsPyGen', '{:,}'.format(pH['gen']).replace(',', r'\,')); setn('zsPyChunks', pH['ch']); setn('zsPySeg', pH['seg']); setn('zsPyWallHi', '%.1f' % pH['wm']); setn('zsPyWallHiMax', '%.1f' % pH['wx']); setn('zsPyWallLo', '%.1f' % pL['wm']); setn('zsPyWallLoMax', '%.1f' % pL['wx'])
setn('zsPyTwoHi', '%.1f' % (100 * pH['two'] / pH['gen'])); setn('zsPyTwoLo', '%.1f' % (100 * pL['two'] / pL['gen'])); setn('zsPyPrim', '%.1f' % pH['prim'])
setn('zsPyMatHi', pH['m0']); setn('zsPyMatLo', pL['m0']); setn('zsPyRatProd', pm(*q0, 3)); setn('zsPyRatAna', pm(*q1)); setn('zsPyRatOneGen', pm(*q2)); setn('zsPyRatOne', pm(*qone)); setn('zsPyRatAll', pm(*qall)); setn('zsPyRatProdVtx', pm(*qprod))
setn('zsPyAloneHi', '%.1f' % (100 * pH['alone'][0])); setn('zsPyAloneLo', '%.1f' % (100 * pL['alone'][0])); setn('zsPyFoundHi', '%.2f' % (100 * pH['found'][0])); setn('zsPyFoundLo', '%.2f' % (100 * pL['found'][0]))
setn('zsPyFzHi', '%.1f' % (100 * fz[0])); setn('zsPyFzLo', '%.1f' % (100 * fz[1])); setn('zsPyFzRat', '%.3f' % (fz[0] / fz[1]))
setn('zsPyAnaFracHi', pm(*fa[0], 3)); setn('zsPyAnaFracLo', pm(*fa[1], 3)); setn('zsPyAnaFracRat', pm(*qfa)); setn('zsPyEffY', pm(*qey))
setn('zsPyTrkPiHi', '%.1f' % (100 * pH['tpi'][0])); setn('zsPyTrkPiLo', '%.1f' % (100 * pL['tpi'][0])); setn('zsPyTrkPiRat', pm(*rr2(pH['tpi'], pL['tpi']), 3)); setn('zsPyTrkDRat', pm(*rr2(pH['tdd'], pL['tdd']), 3))
setn('zsPyChainRat', pm(*chq[4], 3)); setn('zsPyChainMatch', pm(*chq[1], 3)); setn('zsPyChainXing', pm(*chq[2], 3))
setn('zsVpcDHi', pm(*V['pyd%d' % HI]['v'], 3)); setn('zsVpcDLo', pm(*V['pyd%d' % LO]['v'], 3)); setn('zsVpcDRat', pm(*vD, 3)); setn('zsVpcKHi', pm(*V['pyks%d' % HI]['v'], 3)); setn('zsVpcKLo', pm(*V['pyks%d' % LO]['v'], 3)); setn('zsVpcKRat', pm(*vK, 3))
setn('zsVpcDRatPlain', '%.3f' % vDp[0]); setn('zsVpcKRatPlain', '%.3f' % vKp[0]); setn('zsVpcCtlHi', '%.3f' % V['pyd%d' % HI]['ct'][0]); setn('zsVpcCtlLo', '%.3f' % V['pyd%d' % LO]['ct'][0]); setn('zsVpcXcHi', '%.3f' % V['pyd%d' % HI]['xc'][0]); setn('zsVpcXcLo', '%.3f' % V['pyd%d' % LO]['xc'][0])
setn('zsPyPullOne', '%.1f' % pull(qone, dA)); setn('zsPyPullAll', '%.1f' % pull(qall, dC)); setn('zsPyGapOne', pm(qone[0] - dA[0], math.hypot(qone[1], dA[1]))); setn('zsPyGapAll', pm(qall[0] - dC[0], math.hypot(qall[1], dC[1])))
# against the weighted means of per-run fits with fixed mean and width
setn('zsPyGapOneRun', pm(qone[0] - dARun[0], math.hypot(qone[1], dARun[1]))); setn('zsPyPullOneRun', '%.1f' % pull(qone, dARun)); setn('zsPyGapAllRun', pm(qall[0] - dCRun[0], math.hypot(qall[1], dCRun[1]))); setn('zsPyPullAllRun', '%.1f' % pull(qall, dCRun))
setn('zsPyPullOneTwo', '%.1f' % pull(qone, dA2)); setn('zsPyPullAllTwo', '%.1f' % pull(qall, dC2))
setn('zsPyExplOne', '%.0f' % (100 * (1 - qone[0]) / (1 - dA[0]))); setn('zsPyExplAll', '%.0f' % (100 * (1 - qall[0]) / (1 - dC[0])))
# first 20,000 events against the other 80,000 (production cuts)
p2 = rd('py20_embana.txt'); m20 = {r: int(one(r'EFFD %d raw: generated 20000 KFP candidates \d+ generated D with a matched candidate (\d+)' % r, p2, 'effd20').group(1)) for r in RR}
qa = cr(m20[HI], m20[LO]); qb = cr(pH['m0'] - m20[HI], pL['m0'] - m20[LO]); setn('zsPyFirst', pm(*qa)); setn('zsPyRest', pm(*qb)); setn('zsPyFirstPull', '%.1f' % abs(pull(qa, qb)))
# D+- summary table: data against the PYTHIA embedding
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{High/low ratio of the \Dpm\ yield, $p_T$ 1.5--10 GeV/$c$, analysis cuts: data against the PYTHIA \Dpm\ embedding into runs 81556 and 80908. Data, 30 runs: rows A and C of the upper block of Tab.~\ref{tab:p7groups} (summed histograms of the \zrRunsHi\ high-rate and the \zrRunsLo\ low-rate runs, free mean and width). Data, two runs: fits of runs 81556 (%s \Dpm\ in the one-vertex class) and 80908 (%s) with free mean and width. Embedding: rows 8 and 9 of Tab.~\ref{tab:p7bpy}. Last column: embedding minus 30-run data, in units of the combined error. With per-run fits with mean and width fixed to the all-run fit the four data values are %s and %s (first row), %s and %s (second row). Statistical errors. \fpath{logs/p7d/dp9f.txt}.}\label{tab:p7bsum}' % (pm(FRN[('E0', HI)][0], FRN[('E0', HI)][1], 0), pm(FRN[('E0', LO)][0], FRN[('E0', LO)][1], 0), pm(*dARun), pm(*dA2Run), pm(*dCRun), pm(*dC2Run)),
     r'\begin{tabular}{lrrrr}\toprule', r'normalisation & data, 30 runs & data, 81556 / 80908 & PYTHIA embedding & difference ($\sigma$)\\\midrule',
     r'one-vertex class, per vertex alone in its crossing & %s & %s & %s & %s\\' % (pm(*dA), pm(*dA2), pm(*qone), sg(pull(qone, dA))),
     r'no one-vertex requirement, per reconstructed vertex & %s & %s & %s & %s\\' % (pm(*dC), pm(*dC2), pm(*qall), sg(pull(qall, dC))), r'\bottomrule\end{tabular}\end{table}']
open(os.path.join(TB, 'tab_p7bsum.tex'), 'w').write('\n'.join(wrap(t)) + '\n')

# ---------------- K0S embedding ----------------
ks = rd('ks_summary.txt'); assert any(l.startswith('KSALL DONE') for l in ks) and 'KSALL error lines 0' in ks
KJ = {}
for md in ('ks', 'pyks'):
    for r in RR:
        m = one(r'KSJOBS %s %d chunks with rc 0: (\d+) \| not rc 0: (\d+) \| segments (\d+) \| distinct seeds (\d+) \|.*wall\(h\) mean ([\d.]+) max ([\d.]+)' % (md, r), ks, 'ksjobs'); g = m.groups(); assert [int(x) for x in g[:4]] == [80, 0, 20, 80], g; KJ[(md, r)] = [float(g[4]), float(g[5])]
        m = one(r'KSINFO %s%d chunks 80 \| generated (\d+) \| KFP candidates (\d+) \| matched (\d+) \| chunks with unequal tree lengths 0 ' % (md, r), ks, 'ksinfo'); KJ[(md, r)] += [int(x) for x in m.groups()]
    for r in RR:
        if md == 'ks': m = one(r'KSTRUTH ks %d: generated K0S \(both crossing classes\) (\d+) placed at a data vertex (\d+)' % r, ks, 'kstruth'); KJ[(md, r)] += [int(m.group(1)), int(m.group(2))]
        else: m = one(r'KSTRUTH pyks %d: events (\d+) with a side-file K0S (\d+) K0S -> pi pi per event ([\d.]+)' % r, ks, 'kstruth'); assert m.group(1) == m.group(2) == '20000'; KJ[(md, r)] += [int(m.group(1)), float(m.group(3))]
KR = {}; KX = {}
for l in ks:
    m = re.match(r'KSRATIO (\S+) +(x[01]) pT ([\d.]+)-([\d.]+) (\w+) +\| high +(\d+) / +(\d+) = .*\| low +(\d+) / +(\d+) = .*\| high/low ([\d.]+) \+- ([\d.]+)', l)
    if m:
        a, A, b, c = [int(x) for x in m.groups()[5:9]]; q = rat(a, A, b, c) if a and b else (0.0, 0.0); assert min(a, b) < 50 or (abs(q[0] - float(m.group(10))) < 2e-3 and abs(q[1] - float(m.group(11))) < 2e-3), l
        KR[(m.group(1), m.group(2), m.group(3) + '-' + m.group(4), m.group(5))] = (q, a, A, b, c)
    m = re.match(r'KSRATLXY (\S+) +(x[01]) Lxy ([\d.]+)-([\d.]+) (\w+) +\| high +(\d+) / +(\d+) = .*\| low +(\d+) / +(\d+) = .*\| high/low ([\d.]+) \+- ([\d.]+)', l)
    if m: a, A, b, c = [int(x) for x in m.groups()[5:9]]; KX[(m.group(1), m.group(2), m.group(3) + '-' + m.group(4), m.group(5))] = (rat(a, A, b, c) if a and b else (0.0, 0.0), a, A, b, c)
for r in RR:
    v = V['pyks%d' % r]; m = one(r'PYEFF k%d VTX N (\d+) \| found ([\d.]+) \+- ([\d.]+) \|.*alone in its crossing ([\d.]+) \+- ([\d.]+) \| vertices in the embedded crossing: mean ([\d.]+),.*control crossing: mean ([\d.]+),' % r, rd('ks_vtx_%d.txt' % r), 'ksvtx')
    g = [float(x) for x in m.groups()]; assert g[0] == v['n'] and abs(g[5] - v['xc'][0]) < 6e-4 and abs(g[6] - v['ct'][0]) < 6e-4; v['fe'] = (g[1], g[2]); v['ae'] = (g[3], g[4])
    assert 'KSVTX %d error lines 0' % r in rd('ks_vtx_%d.txt' % r); v['prim'] = float(one(r'mean truth primaries.* ([\d.]+)$', [x for x in rd('ks_vtx_%d.txt' % r) if 'DST events' in x], 'ksprim').group(1))
SEL = (('L', 'E1_LA', 'skim cuts'), ('LS', 'E1_LS', r'skim cuts, $L_{xy}$ 0.5--2 cm'), ('LG', 'E1_LG', r'skim cuts, $L_{xy}\geq2$ cm'), ('D', 'E1_DA', 'D-like cuts'), ('DS', 'E1_DS', r'D-like cuts, $L_{xy}<2$ cm'), ('DG', 'E1_DG', r'D-like cuts, $L_{xy}\geq2$ cm'))
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{High/low ratio of the K$^0_S$ yield, $p_T$ 0.5--3 GeV/$c$, crossings 1--359, no one-vertex requirement except in the last row: data per reconstructed vertex against the K$^0_S$ embeddings into runs 81556 and 80908. Data: class and cuts of Tab.~\ref{tab:p7ks}; 30 runs = \zrRunsHi\ high-rate against \zrRunsLo\ low-rate runs, two runs = runs 81556 and 80908 alone (200 segments each, Gaussian + quadratic fits of each run with free mean and width; \fpath{logs/p7c/ksfree.txt}, vertex counts of \fpath{logs/p7/dvs_s.txt}). PYTHIA K$^0_S$: efficiency ratio per generated K$^0_S$ with $|y|<1$ in a collision with $|z|<10$~cm, and the same divided by the ratio of reconstructed vertices per embedded collision, %s. Single K$^0_S$: efficiency ratio per K$^0_S$ placed on a data vertex. Differences to the two-run data in units of the combined error. Last row: skim cuts with one vertex in the crossing; data per vertex alone in its crossing, PYTHIA embedding divided by the ratio of embedded collisions whose vertex is found alone in its crossing. Statistical errors; \fpath{kseff.C}, \fpath{logs/p7b/ks_summary.txt}.}\label{tab:p7bks}' % pm(*vK, 3),
     r'\begin{tabular}{l|rr|rrr|rr}\toprule', r' & \multicolumn{2}{c|}{data} & \multicolumn{3}{c|}{PYTHIA K$^0_S$ embedding} & \multicolumn{2}{c}{single-K$^0_S$ embedding}\\',
     r'selection & 30 runs & two runs & per K$^0_S$ & per vertex & diff.\ ($\sigma$) & per data vertex & diff.\ ($\sigma$)\\\midrule']
KT = {}
for code, key, lab in SEL:
    d30, d2 = ksd(key, 1); pg = KR[('pyks', 'x1', '0.5-3.0', code)][0]; pv = (pg[0] / vK[0], pg[0] / vK[0] * math.hypot(pg[1] / pg[0], vK[1] / vK[0])); sk = KR[('ks', 'x1', '0.5-3.0', code)][0]; KT[code] = (d30, d2, pg, pv, sk)
    t.append('%s & %s & %s & %s & %s & %s & %s & %s' % (lab, pm(*d30, 3), pm(*d2, 3), pm(*pg, 3), pm(*pv, 3), sg(pull(pv, d2)), pm(*sk, 3), sg(pull(sk, d2))) + r'\\')
d30o, d2o = ksd('E0_LA', 2); pgo = KR[('pyks', 'x1', '0.5-3.0', 'L1')][0]; qko = rr2(V['pyks%d' % HI]['ae'], V['pyks%d' % LO]['ae']); qko = (qko[0] * V['pyks%d' % HI]['n'] / V['pyks%d' % LO]['n'] / (KR[('pyks', 'x1', '0.5-3.0', 'L')][2] / KR[('pyks', 'x1', '0.5-3.0', 'L')][4]), qko[1])
pvo = (pgo[0] / qko[0], pgo[0] / qko[0] * math.hypot(pgo[1] / pgo[0], qko[1] / qko[0])); sko = KR[('ks', 'x1', '0.5-3.0', 'L1')][0]
t += [r'\midrule', 'skim cuts, one vertex in the crossing & %s & %s & %s & %s & %s & %s & ' % (pm(*d30o, 3), pm(*d2o, 3), pm(*pgo, 3), pm(*pvo, 3), sg(pull(pvo, d2o)), '') + r'\\', r'\bottomrule\end{tabular}\end{table}']
open(os.path.join(TB, 'tab_p7bks.tex'), 'w').write('\n'.join(wrap(t)) + '\n')
for code, nm in (('L', 'L'), ('LS', 'LS'), ('LG', 'LG'), ('D', 'D')):
    d30, d2, pg, pv, sk = KT[code]; setn('zsKsDat' + nm, pm(*d2, 3)); setn('zsKsPyGen' + nm, pm(*pg, 3)); setn('zsKsPy' + nm, pm(*pv)); setn('zsKsPyPull' + nm, '%.1f' % abs(pull(pv, d2))); setn('zsKsSi' + nm, pm(*sk)); setn('zsKsSiPull' + nm, '%.1f' % abs(pull(sk, d2)))
_f30, _f2 = ksd('E1_LA', 1, KF); setn('zsKsDatLFix', pm(*_f2, 3)); setn('zsKsDatAllFix', pm(*_f30, 3)); setn('zsKsFixLossHi', '%.1f' % (100 * (1 - KF['E1_LA'][HI][0] / K['E1_LA'][HI][0]))); setn('zsKsFixLossLo', sg(100 * (KF['E1_LA'][LO][0] / K['E1_LA'][LO][0] - 1)))
setn('zsKsDatAll', pm(*KT['L'][0], 3)); setn('zsKsPullMax', '%.1f' % max(abs(pull(KT[c][3], KT[c][1])) for c, _, _ in SEL)); setn('zsKsSiPullMax', '%.1f' % max(abs(pull(KT[c][4], KT[c][1])) for c, _, _ in SEL))
setn('zsKsGapGen', pm(KT['L'][2][0] - KT['L'][1][0], math.hypot(KT['L'][2][1], KT['L'][1][1]), 3)); setn('zsKsGapGenPull', '%.1f' % pull(KT['L'][2], KT['L'][1]))
setn('zsKsRecoLoss', '%.0f' % (100 * (1 - KT['L'][2][0]))); setn('zsKsVtxLoss', '%.0f' % (100 * (1 - 1 / vK[0])))
setn('zsKsOneDat', pm(*d2o, 3)); setn('zsKsOnePy', pm(*pvo)); setn('zsKsOnePull', '%.1f' % abs(pull(pvo, d2o)))
a = KR[('pyks', 'x1', '0.5-3.0', 'L')]; setn('zsKsPyEffHi', '%.1f' % (100 * a[1] / a[2])); setn('zsKsPyEffLo', '%.1f' % (100 * a[3] / a[4])); setn('zsKsPyDenHi', a[2]); setn('zsKsPyDenLo', a[4])
a = KR[('ks', 'x1', '0.5-3.0', 'L')]; setn('zsKsSiEffHi', '%.1f' % (100 * a[1] / a[2])); setn('zsKsSiEffLo', '%.1f' % (100 * a[3] / a[4])); setn('zsKsSiDenHi', a[2]); setn('zsKsSiDenLo', a[4])
setn('zsKsPerEvHi', '%.2f' % KJ[('pyks', HI)][6]); setn('zsKsPerEvLo', '%.2f' % KJ[('pyks', LO)][6]); setn('zsKsPrim', '%.1f' % V['pyks%d' % HI]['prim'])
setn('zsKsFoundHi', pm(100 * V['pyks%d' % HI]['fe'][0], 100 * V['pyks%d' % HI]['fe'][1], 1)); setn('zsKsFoundLo', pm(100 * V['pyks%d' % LO]['fe'][0], 100 * V['pyks%d' % LO]['fe'][1], 1))
setn('zsKsSiPlacedHi', KJ[('ks', HI)][6]); setn('zsKsSiPlacedLo', KJ[('ks', LO)][6]); setn('zsKsSiGen', '{:,}'.format(KJ[('ks', HI)][5]).replace(',', r'\,'))
for md, nm in (('ks', 'Si'), ('pyks', 'Py')): setn('zsKsWall%sHi' % nm, '%.1f' % KJ[(md, HI)][0]); setn('zsKsWall%sLo' % nm, '%.1f' % KJ[(md, LO)][0])
# single K0S: decay-length dependence and crossing 0
x = KX[('ks', 'x1', '2.0-4.5', 'L')][0]; y = KX[('pyks', 'x1', '2.0-4.5', 'L')][0]; setn('zsKsSiFar', pm(*x)); setn('zsKsPyFar', pm(*y)); setn('zsKsFarPull', '%.1f' % abs(pull(x, y)))
x = KX[('ks', 'x1', '0.5-2.0', 'L')][0]; y = KX[('pyks', 'x1', '0.5-2.0', 'L')][0]; setn('zsKsSiNear', pm(*x)); setn('zsKsPyNear', pm(*y))
assert all(KX[(md, 'x1', b, 'L')][1] == 0 and KX[(md, 'x1', b, 'L')][3] == 0 for md in ('ks', 'pyks') for b in ('4.5-10.0', '10.0-999.0'))
setn('zsKsXzL', pm(*KR[('ks', 'x0', '0.5-3.0', 'L')][0])); setn('zsKsXzLS', pm(*KR[('ks', 'x0', '0.5-3.0', 'LS')][0])); setn('zsKsXzLG', pm(*KR[('ks', 'x0', '0.5-3.0', 'LG')][0]))
a = KR[('ks', 'x0', '0.5-3.0', 'L')]; setn('zsKsXzDenHi', a[2]); setn('zsKsXzDenLo', a[4])
for b, nm in (('2.0-4.5', 'A'), ('4.5-10.0', 'B'), ('10.0-999.0', 'C')): a = KX[('ks', 'x0', b, 'L')]; setn('zsKsXzFar' + nm, pm(*a[0])); setn('zsKsXzEffLo' + nm, '%.0f' % (100 * a[3] / a[4])); setn('zsKsXzEffHi' + nm, '%.0f' % (100 * a[1] / a[2]))
setn('zsKsPyLowPt', '%.0f' % (100 * KR[('pyks', 'x1', '0.5-1.0', 'L')][2] / KR[('pyks', 'x1', '0.5-3.0', 'L')][2])); a = KR[('pyks', 'x1', '2.0-3.0', 'L')]; setn('zsKsPyHiPt', '%d of %d against %d of %d' % (a[1], a[2], a[3], a[4]))

# ---------------- samples table ----------------
lpe = rd('lowpt_embana.txt'); LJ = {}
for r in (80908, 81566):
    m = one(r'EMBJOBS %d chunks (\d+) rc0 (\d+) dmatch (\d+) .*pT range pT 1.5-4:(\d+) +seeds equal to the emb8v8 seed \+ 5: (\d+) of (\d+); release/code line differing from emb8v8t (\d+)' % r, lpe, 'lowjobs'); assert [int(x) for x in m.groups()] == [20, 20, 20, 20, 20, 20, 0], m.groups()
    m = one(r'EFFD %d raw: generated (\d+) matched (\d+)' % r, lpe, 'loweffd'); assert m.group(1) == '10000'; LJ[r] = [int(m.group(2))]
    m = one(r'EFFCMP l%d +files +20 \| vtx ok, \|y\|<1 +\| all +\d+/ *\d+ = [\d.]+ \+- [\d.]+ \| x0 [\d.]+ \+- [\d.]+ \| x1-359 ([\d.]+) \+- ([\d.]+)' % r, lpe, 'loweff'); LJ[r] += [float(m.group(1)), float(m.group(2))]
lgo = rd('lowpt_go.txt'); assert any(l.startswith('LOWPTGO DONE') for l in lgo) and not any('LOWPTGO STOP' in l for l in lgo)
kgo = rd('ksgo.txt'); assert any(l.startswith('KSGO DONE') for l in kgo) and not any('KSGO STOP' in l for l in kgo) and sum(1 for l in kgo if l.startswith('KSCHK') and l.endswith('| OK')) == sum(1 for l in kgo if l.startswith('KSCHK')) > 0
for f, tg in (('pygo2.txt', 'PYGO2'), ('pygo3.txt', 'PYGO3'), ('pygo4b.txt', 'PYGO4')): g = rd(f); assert any(l.startswith(tg + ' DONE') for l in g) and not any((tg + ' STOP') in l for l in g), f
setn('zsLowMatA', LJ[80908][0]); setn('zsLowMatB', LJ[81566][0]); setn('zsLowEffA', pm(100 * LJ[80908][1], 100 * LJ[80908][2])); setn('zsLowEffB', pm(100 * LJ[81566][1], 100 * LJ[81566][2]))
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{Embedding samples of this section. All use the job chain of the single-\Dpm\ embedding of Sec.~\ref{sec:p7rate} with simulation, reconstruction and KFParticle in ana.591 / 2026p007 (release line of the job scripts \fpath{scripts/p7b/py/job_emb9pyb.sh} and \fpath{scripts/p7b/ks/job_emb9ks.sh}), the survey-position distortion maps of the run, 250 data events per chunk, and KFParticle with the production cuts of the channel. Wall time per chunk: mean in run 81556 / run 80908 (low-$p_T$ sample: not collected). Chunk counts, return codes and seeds are asserted in \fpath{scripts/mk_p7b.py} on \fpath{logs/p7b/lowpt_embana.txt}, \fpath{logs/p7b/py_summary.txt} and \fpath{logs/p7b/ks_summary.txt}.}\label{tab:p7bsamples}',
     r'\begin{tabular}{llp{6.6cm}rr}\toprule', r'sample & runs & embedded per data event & chunks per run & wall (h)\\\midrule',
     r'single \Dpm, low $p_T$ & 80908, 81566 & one \Dpm$\to K\pi\pi$, flat $p_T$ 1.5--4 GeV/$c$, on a data vertex (crossing 0 and a crossing 1--359), as the samples of Sec.~\ref{sec:p7rate} & 20 & \\',
     r'PYTHIA \Dpm & 81556, 80908 & one PYTHIA8 inelastic collision (Detroit tune) with a \Dpm\ of $p_T>1.5$ GeV/$c$, $|y|<1.1$, forced to $K\pi\pi$, as an extra collision in a filled crossing 1--359 & %d & %.1f / %.1f\\' % (pH['ch'], pH['wm'], pL['wm']),
     r'single K$^0_S$ & 81556, 80908 & one K$^0_S\to\pi^+\pi^-$, flat $p_T$ 0.4--3.2 GeV/$c$, $|y|<1.1$, on a data vertex (crossing 0 and a crossing 1--359) & 80 & %.1f / %.1f\\' % (KJ[('ks', HI)][0], KJ[('ks', LO)][0]),
     r'PYTHIA K$^0_S$ & 81556, 80908 & one PYTHIA8 inelastic collision (Detroit tune) with a K$^0_S$ of $p_T>0.5$ GeV/$c$, $|y|<1.1$, K$^0_S$ forced to $\pi^+\pi^-$, as an extra collision in a filled crossing 1--359 & 80 & %.1f / %.1f\\' % (KJ[('pyks', HI)][0], KJ[('pyks', LO)][0]),
     r'\bottomrule\end{tabular}\end{table}']
open(os.path.join(TB, 'tab_p7bsamples.tex'), 'w').write('\n'.join(t) + '\n')

# ---------------- vertex finder test ----------------
iv = rd('ivfgo.txt'); assert any(l.startswith('IVFGO DONE') for l in iv); IV = {}
for r in RR:
    m = one(r'IVFJOBS %d: logs 10, ended 10, count lines 10, STOP/WARN/FAIL lines 0, error lines (\d+)' % r, iv, 'ivfjobs'); IV[(r, 'err')] = int(m.group(1))
    m = one(r'IVFSUM %d segments (\d+) events (\d+)' % r, iv, 'ivfev'); assert m.group(1) == '10'; IV[(r, 'ev')] = int(m.group(2))
    for k in ('production', 'IVF'):
        m = one(r'IVFSUM %d %s +good vertices/event ([\d.]+) \| alone in their crossing/event ([\d.]+) \(([\d.]+)%% of good\) \| tracks/good vertex ([\d.]+)' % (r, k), iv, 'ivfsum'); IV[(r, k)] = [float(x) for x in m.groups()]
    m = one(r'IVFSUM %d IVF/production: good vertices [\d.]+ \(mean of segments ([\d.]+) \+- ([\d.]+)\) \| alone in their crossing [\d.]+ \(mean of segments ([\d.]+) \+- ([\d.]+)\) \| crossings 1-359 with a good vertex: both (\d+), production only (\d+), IVF only (\d+)' % r, iv, 'ivfrat'); IV[(r, 'q')] = [float(x) for x in m.groups()]
m = one(r'IVFSUM double ratio .*good vertices ([\d.]+) \+- ([\d.]+) \| alone in their crossing ([\d.]+) \+- ([\d.]+)', iv, 'ivfdr'); dr = [float(x) for x in m.groups()]
assert len([l for l in rd('ivfcnt.txt') if l.startswith('IVFCNT')]) == 20
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{Vertices per event in crossings 1--359 with $\geq2$ tracks and $|z|<10$~cm from the production vertex map and from the Acts iterative vertex finder rerun on the same production tracks, %d events of ten segments per run. \emph{Alone}: the only vertex of its crossing in that map. Errors of the ratios from the spread over the ten segments. \fpath{ivfcnt.C}, \fpath{logs/p7b/ivfgo.txt}.}\label{tab:p7bivf}' % IV[(HI, 'ev')],
     r'\begin{tabular}{lrrr}\toprule', r' & 81556 (high) & 80908 (low) & high/low\\\midrule']
for k, lab in (('production', 'production finder'), ('IVF', 'iterative finder')):
    a, b = IV[(HI, k)], IV[(LO, k)]
    t += [r'%s: vertices per event & %.3f & %.3f & %.3f\\' % (lab, a[0], b[0], a[0] / b[0]), r'\quad alone in their crossing, per event & %.3f & %.3f & %.3f\\' % (a[1], b[1], a[1] / b[1]), r'\quad fraction alone (\%%) & %.1f & %.1f & \\' % (a[2], b[2]), r'\quad tracks per vertex & %.2f & %.2f & \\' % (a[3], b[3])]
a, b = IV[(HI, 'q')], IV[(LO, 'q')]
t += [r'\midrule', r'iterative / production: vertices & %s & %s & %s\\' % (pm(a[0], a[1], 4), pm(b[0], b[1], 4), pm(dr[0], dr[1], 4)), r'iterative / production: alone in their crossing & %s & %s & %s\\' % (pm(a[2], a[3], 4), pm(b[2], b[3], 4), pm(dr[2], dr[3], 4)),
      r'crossings with a vertex: both / production only / iterative only & %d / %d / %d & %d / %d / %d & \\' % (a[4], a[5], a[6], b[4], b[5], b[6]), r'\bottomrule\end{tabular}\end{table}']
open(os.path.join(TB, 'tab_p7bivf.tex'), 'w').write('\n'.join(wrap(t)) + '\n')
setn('zsIvfEv', IV[(HI, 'ev')]); setn('zsIvfQHi', '%.2f' % a[0]); setn('zsIvfQLo', '%.2f' % b[0]); setn('zsIvfDrAll', pm(dr[0], dr[1], 3)); setn('zsIvfDrOne', pm(dr[2], dr[3], 3)); setn('zsIvfRatA', '%.2f' % (dA[0] / dr[2]))
setn('zsIvfAloneProdHi', '%.1f' % IV[(HI, 'production')][2]); setn('zsIvfAloneProdLo', '%.1f' % IV[(LO, 'production')][2]); setn('zsIvfAloneHi', '%.1f' % IV[(HI, 'IVF')][2]); setn('zsIvfAloneLo', '%.1f' % IV[(LO, 'IVF')][2])
setn('zsIvfOnlyHi', '%.0f' % (100 * a[5] / (a[4] + a[5]))); setn('zsIvfOnlyLo', '%.0f' % (100 * b[5] / (b[4] + b[5]))); setn('zsIvfErrLines', IV[(HI, 'err')]); assert IV[(HI, 'err')] == IV[(LO, 'err')]

# ---------------- mass peak in common pT bins ----------------
def mass(f):
    emp = {}; dpd = {}
    for l in rd(f):
        m = re.match(r'EMP (\S+) +(reco|corr) pT ([\d.]+)-([\d.]+) \| N +(\d+) \| core fit mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV \| (used|not used)', l)
        if m: emp[(m.group(1), m.group(2), m.group(3) + '-' + m.group(4))] = [int(m.group(5))] + [float(x) for x in m.groups()[5:9]] + [m.group(10) == 'used']
        m = re.match(r'DPD data (low|high) rate +(R_raw-recomputed|K_kappa-corrected) +pT ([\d.]+)-([\d.]+) \| N ([\d.]+) \+- ([\d.]+) \(([\d.]+) sigma\) \| mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV \| (used|not used)', l)
        if m: dpd[(m.group(1), m.group(2)[0], m.group(3) + '-' + m.group(4))] = [float(m.group(5))] + [float(x) for x in m.groups()[7:11]] + [m.group(12) == 'used']
    return emp, dpd
eL, dL = mass('lowpt_mass4_sel1.txt'); eP, dP = mass('py_mass4_sel2.txt'); eS, dS = mass('embsv_mass4_sel1.txt') if os.path.exists(os.path.join(LG, 'embsv_mass4_sel1.txt')) else (None, None)
dref = [l for l in rd('embsv_mass4_sel1.txt', LP) if l.startswith('DPD')]; assert dref == [l for l in rd('lowpt_mass4_sel1.txt') if l.startswith('DPD')] == [l for l in rd('py_mass4_sel2.txt') if l.startswith('DPD')] and len(dref) == 24
lm = rd('lowpt_mass4_sel1.txt'); emc = {m.group(1): int(m.group(2)) for m in (re.match(r'EMC (\S+) +chunks 20 unreadable-or-misaligned 0 \|.*selected and used (\d+)', l) for l in lm) if m}; assert sorted(emc) == ['l80908', 'l81566', 't80908', 't81556', 't81566'], emc
assert emc['l80908'] + emc['l81566'] + emc['t80908'] + emc['t81566'] == eL[('lowNew', 'corr', '1.5-10.0')][0] and emc['t81556'] == eL[('highNew', 'corr', '1.5-10.0')][0]
BINS = ('1.5-2.0', '2.0-3.0', '3.0-4.0', '4.0-6.0')
def cell(x, nd=1): return (pm(x[1], x[2], nd), pm(x[3], x[4], nd)) if x and x[-1] else ('--', '--')
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{\Dpm\ mass peak position $\mu$ and width $\sigma$ (MeV) in $p_T$ bins, corrected track momenta (data: neural-network momentum-scale map; embedding: bias table of the single-\Dpm\ survey-map sample of the run). Data: one-vertex class with the analysis cuts, \zrRunsLo\ low-rate and \zrRunsHi\ high-rate runs (the fits of Fig.~\ref{fig:p7embmass}). Single-\Dpm\ embedding: truth-matched candidates with the analysis cuts, runs 80908 and 81566, flat-$p_T$ and low-$p_T$ samples together (%d candidates, %d of them from the low-$p_T$ samples). PYTHIA embedding: truth-matched candidates with the analysis cuts in the one-vertex class, run 80908 (low rate) and run 81556 (high rate). $N$: embedded candidates in the bin; --: fewer than 40 candidates. Gaussian core fits (\fpath{embmass4.C}); statistical errors. Logs \fpath{logs/p7b/lowpt_mass4_sel1.txt}, \fpath{logs/p7b/py_mass4_sel2.txt}.}\label{tab:p7bmass}' % (eL[('lowNew', 'corr', '1.5-10.0')][0], emc['l80908'] + emc['l81566']),
     r'\begin{tabular}{l|rr|rrr|rrr}\toprule', r' & \multicolumn{2}{c|}{data} & \multicolumn{3}{c|}{single-\Dpm\ embedding} & \multicolumn{3}{c}{PYTHIA embedding}\\', r'$p_T$ (GeV/$c$) & $\mu$ & $\sigma$ & $N$ & $\mu$ & $\sigma$ & $N$ & $\mu$ & $\sigma$\\\midrule', r'\multicolumn{9}{l}{low rate}\\']
MW = {}
for b in BINS:
    d = dL[('low', 'K', b)]; s = eL[('lowNew', 'corr', b)]; p = eP[('lowNew', 'corr', b)]; MW[('lo', b)] = (d, s, p)
    t.append('%s & %s & %s & %d & %s & %s & %d & %s & %s' % ((b.replace('.0', '').replace('-', '--'),) + cell(d) + (s[0],) + cell(s) + (p[0],) + cell(p)) + r'\\')
t.append(r'\midrule\multicolumn{9}{l}{high rate}\\')
for b in BINS:
    d = dL[('high', 'K', b)]; s = eL[('highNew', 'corr', b)]; p = eP[('highNew', 'corr', b)]; MW[('hi', b)] = (d, s, p)
    t.append('%s & %s & %s & %d & %s & %s & %d & %s & %s' % ((b.replace('.0', '').replace('-', '--'),) + cell(d) + (s[0],) + cell(s) + (p[0],) + cell(p)) + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7bmass.tex'), 'w').write('\n'.join(t) + '\n')
cb = [b for b in BINS if MW[('lo', b)][0][-1] and MW[('lo', b)][2][-1]]; cbs = [b for b in BINS if MW[('lo', b)][0][-1] and MW[('lo', b)][1][-1]]
def wr(b, i): d = MW[('lo', b)][0]; e = MW[('lo', b)][i]; return d[3] / e[3], (d[3] - e[3]) / math.hypot(d[4], e[4]), d[1] - e[1], (d[1] - e[1]) / math.hypot(d[2], e[2])
ws = [wr(b, 1) for b in cbs]; wp = [wr(b, 2) for b in cb]
setn('zsMsBins', len(cbs)); setn('zsMsBinFirst', cbs[0].replace('.0', '').replace('-', '--')); setn('zsMsBinLast', cbs[-1].replace('.0', '').replace('-', '--')); assert cbs == list(BINS[1:]) and cb == list(BINS)
setn('zsMsWidMin', '%.2f' % min(x[0] for x in ws)); setn('zsMsWidMax', '%.2f' % max(x[0] for x in ws)); setn('zsMsWidPullMin', '%.1f' % min(x[1] for x in ws)); setn('zsMsWidPullMax', '%.1f' % max(x[1] for x in ws))
setn('zsMsPyWidMin', '%.2f' % min(x[0] for x in wp)); setn('zsMsPyWidMax', '%.2f' % max(x[0] for x in wp)); setn('zsMsPyWidPullMin', '%.1f' % min(x[1] for x in wp)); setn('zsMsPyWidPullMax', '%.1f' % max(x[1] for x in wp)); setn('zsMsPyBinsWide', sum(1 for x in wp if x[1] > 2)); setn('zsMsPyWideList', ' and '.join(b.replace('.0', '').replace('-', '--') for b, x in zip(cb, wp) if x[1] > 2)); setn('zsMsPyWidAgree', ' and '.join(b.replace('.0', '').replace('-', '--') for b, x in zip(cb, wp) if abs(x[1]) <= 2)); setn('zsMsPyPullAgreeMax', '%.1f' % max(abs(x[1]) for x in wp if abs(x[1]) <= 2)); setn('zsMsPyBins', len(wp))
setn('zsMsMuFirst', sg(ws[0][2])); setn('zsMsMuLast', sg(ws[-1][2])); setn('zsMsMuPullLast', '%.1f' % abs(ws[-1][3])); setn('zsMsPyMuFirst', sg(wp[0][2])); setn('zsMsPyMuLast', sg(wp[-1][2])); setn('zsMsPyMuPullLast', '%.1f' % abs(wp[-1][3]))
ur = [(dL[('low', 'R', b)], eL[('lowNew', 'reco', b)]) for b in cbs]; setn('zsMsRawOffMin', '%.1f' % min(e[1] - d[1] for d, e in ur)); setn('zsMsRawOffMax', '%.1f' % max(e[1] - d[1] for d, e in ur)); setn('zsMsRawWidMin', '%.2f' % min(d[3] / e[3] for d, e in ur)); setn('zsMsRawWidMax', '%.2f' % max(d[3] / e[3] for d, e in ur))
setn('zsMsLowN', eL[('lowNew', 'corr', '1.5-10.0')][0]); setn('zsMsLowNew', emc['l80908'] + emc['l81566']); setn('zsMsLowBelow', sum(eL[('lowNew', 'corr', b)][0] for b in BINS[:3]))
hp = [(b, MW[('hi', b)]) for b in BINS if MW[('hi', b)][0][-1] and MW[('hi', b)][2][-1]]; hw = [(d[3] - p[3]) / math.hypot(d[4], p[4]) for b, (d, s, p) in hp]; setn('zsMsHiBins', len(hp)); setn('zsMsHiPullMin', sg(min(hw))); setn('zsMsHiPullMax', sg(max(hw)))
a, b = eP[('lowNew', 'corr', '1.5-10.0')], eP[('highNew', 'corr', '1.5-10.0')]; setn('zsMsPySigLo', pm(a[3], a[4], 1)); setn('zsMsPySigHi', pm(b[3], b[4], 1)); setn('zsMsPySigPull', '%.1f' % ((b[3] - a[3]) / math.hypot(a[4], b[4])))
a, b = dL[('low', 'K', '1.5-10.0')], dL[('high', 'K', '1.5-10.0')]; setn('zsMsDatSigLo', pm(a[3], a[4], 1)); setn('zsMsDatSigHi', pm(b[3], b[4], 1))

# ---------------- write ----------------
for f in ('numbers.tex', 'numbers_p7rate.tex'):
    o = open(os.path.join(TB, f)).read()
    for k in num: assert ('newcommand{\\%s}' % k) not in o, 'macro collides with %s: %s' % (f, k)
open(os.path.join(TB, 'numbers_p7b.tex'), 'w').write(''.join('\\newcommand{\\%s}{%s}\n' % (k, v) for k, v in num.items()))
print('MKP7B wrote %d macros, tables tab_p7bsamples tab_p7bpy tab_p7bsum tab_p7bks tab_p7bivf tab_p7bmass' % len(num))
