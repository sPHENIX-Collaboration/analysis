#!/usr/bin/env python3
# [hf-dplus-note] mk_p7c.py (2026-12-26): numbers and tables of the K0S data / embedding comparison in runs 81556 and 80908 (Sec. p7emb2, subsection
# "K0S in data and embedding, bin by bin"). Reads logs/p7c/ (copied by scripts/p7ksc.sh): kscmp.txt and kscgo.txt of code/ks/cmp/kscgo.sh, ksfree.txt of
# ksfit3.C; and for assertions logs/p7/dvs_s.txt, logs/p7b/vpc.txt. Writes tables/numbers_p7c.tex (macros zt...) and tables/tab_p7c*.tex. Run after mk_p7b.py.
import math, os, re, collections
B = os.path.dirname(os.path.abspath(__file__)); NOTE = os.path.join(B, '..'); LG = os.path.join(NOTE, 'logs', 'p7c'); TB = os.path.join(NOTE, 'analysis_note', 'tables')
def rd(f, d=LG): return open(os.path.join(d, f)).read().splitlines()
PM = r'\ensuremath{\pm}'
num = {}
def setn(k, v):
    assert re.fullmatch('[A-Za-z]+', k), k
    assert k not in num, k
    num[k] = str(v)
def pm(v, e, nd=2): return ('%%.%df%s%%.%df' % (nd, PM, nd)) % (v, e)
def sg(x, f='%.1f'): return (r'\ensuremath{-}' if x < 0 else r'\ensuremath{+}') + f % abs(x)
def wrap(t): return [x.replace(r'\begin{tabular}', r'\resizebox{\textwidth}{!}{\begin{tabular}').replace(r'\end{tabular}', r'\end{tabular}}') for x in t]
def one(pat, lines, what):
    m = [re.search(pat, l) for l in lines]; m = [x for x in m if x]
    assert len(m) == 1, (what, len(m)); return m[0]
HI, LO = '81556', '80908'
# ---------------- driver log: identities ----------------
SELD = {}; go = rd('kscgo.txt'); assert any(l.startswith('KSCGO DONE') for l in go) and 'KSCGO error lines 0' in go
for r in (HI, LO):
    a = int(one(r'KSCD run %s segments 200 files \d+ \| candidates in the segments \d+ \| selected \(class E1, cut set L\) (\d+)' % r, go, 'kscd').group(1))
    b = int(one(r'KSCGO check %s: entries of the E1 LA histogram of ksrate2 .* (\d+)$' % r, go, 'ksr').group(1)); assert a == b, (r, a, b); SELD[r] = a
DEN = {}; CND = {}
for md, pat in (('pyks', 'pyks'), ('ks', 'ks  ')):
    m = one(r'KSCGO check kseff: KSRATIO %s x1 pT 0.5-3.0 L +\| high +(\d+) / +(\d+) = .*\| low +(\d+) / +(\d+) =' % pat, go, 'kseff'); ref = {HI: (int(m.group(1)), int(m.group(2))), LO: (int(m.group(3)), int(m.group(4)))}
    for r in (HI, LO):
        m = one(r'KSCE %s%s chunks 80 unreadable-or-misaligned 0 \| generated \d+ \| denominator .* (\d+) \| KFP candidates \d+ \| matched, crossing 1-359 \d+ \| selected (\d+) \| with the generated K0S in the denominator (\d+) \(distinct generated K0S (\d+)\)' % (md, r), go, 'ksce')
        den, sel, cg, uq = [int(x) for x in m.groups()]; assert (uq, den) == ref[r], (md, r, uq, den, ref[r]); DEN[md + r] = den; CND[md + r] = (sel, cg, uq)
S = {}
for l in rd('dvs_s.txt', os.path.join(NOTE, 'logs', 'p7')):
    f = l.split('|')[0].split(); S[f[1]] = S.get(f[1], 0) + int(f[4])
NRM = {l.split()[0]: [float(x) for x in l.split()[1:]] for l in rd('norm.txt')}
for r in (HI, LO): assert NRM['nvx' + r][0] == S[r], (r, NRM, S[r])
for l in rd('vpc.txt', os.path.join(NOTE, 'logs', 'p7b')):
    m = re.match(r'VPC pyks(\d+) .*nxc-nctl/0.925 ([\d.]+) \+- ([\d.]+) ', l)
    if m: assert NRM['v' + m.group(1)] == [float(m.group(2)), float(m.group(3))], l
# ---------------- fit lines ----------------
K = collections.OrderedDict(); SH = {}; RT = {}
for l in rd('kscmp.txt'):
    f = l.split()
    if f[0] == 'KSC':
        m = re.match(r'KSC (\S+) +(\S+) +([-\d.]+) +([-\d.]+) \| cnt (\d+) \| N ([-\d.]+) ([\d.]+) \| mu ([\d.]+) ([\d.]+) \| sig ([\d.]+) ([\d.]+) \| chi2 ([\d.]+) (\d+) \| g (\d+) \| used (\d)', l); g = m.groups()
        K[(g[0], g[1], float(g[2]), float(g[3]))] = dict(cnt=int(g[4]), N=float(g[5]), eN=float(g[6]), mu=float(g[7]), emu=float(g[8]), s=float(g[9]), es=float(g[10]), chi2=float(g[11]), ndf=int(g[12]), g=int(g[13]), used=g[14] == '1')
    elif f[0] == 'KSCSH': SH[(f[1], f[2], float(f[3]), float(f[4]))] = (float(f[5]), float(f[6]))
    elif f[0] == 'KSCR': RT[(f[1], f[2], float(f[3]), float(f[4]))] = (float(f[5]), float(f[6]))
    elif f[0] == 'KSCDEN': assert DEN[f[1]] == int(f[2]), l
VARS = [('pt', r'K$^0_S$ $p_T$ (GeV/$c$)'), ('lxy', r'$L_{xy}$ (cm)'), ('pdca', 'pair DCA (cm)'), ('chi2n', r'vertex $\chi^2$/ndf'), ('ldira', r'$\log_{10}(1-{\rm DIRA})$'), ('dcaxy', r'min $|{\rm DCA}_{xy}|$ (cm)'),
        ('aeta', r'K$^0_S$ $|\eta|$'), ('ptmin', r'min track $p_T$ (GeV/$c$)'), ('npv', 'vertices in the crossing')]
OVF = {'lxy': 10.5, 'dcaxy': 1.02, 'npv': 6.5}
bins = collections.OrderedDict()
for (s, v, a, b) in K:
    if s == 'd' + LO and v != 'all': bins.setdefault(v, []).append((a, b))
assert [v for v, _ in VARS] == list(bins) and sum(len(x) for x in bins.values()) == 43
def lab(v, a, b):
    if v == 'npv': return (r'$\geq$%g' % (a + 0.5)) if b == OVF[v] else '%g' % (a + 0.5)
    if v in OVF and b == OVF[v]: return r'$\geq$%g' % a
    return ('%g--%g' % (a, b)) if a >= 0 else r'\ensuremath{-}%g to \ensuremath{-}%g' % (-a, -b)
A = lambda s: K[(s, 'all', 0.0, 0.0)]
for s in ('d' + LO, 'd' + HI, 'pyks' + LO, 'pyks' + HI, 'ks' + LO, 'ks' + HI): assert A(s)['used'], s
def rr2(a, b): q = a[0] / b[0]; return q, q * math.hypot(a[1] / a[0], b[1] / b[0])
def pull(x, y): return (x[0] - y[0]) / math.hypot(x[1], y[1])
def wmean(v): w = [1 / e ** 2 for _, e in v]; return sum(a * b[0] for a, b in zip(w, v)) / sum(w), 1 / math.sqrt(sum(w))

# ---------------- peak position and width in pT bins ----------------
PT = bins['pt']
def cell(k, key, nd=2): return pm(k[key], k['e' + key] if key == 'mu' else k['es'], nd) if k['used'] else '--'
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{K$^0_S$ mass peak position $\mu$ and width $\sigma$ (MeV) in bins of the K$^0_S$ $p_T$, KFParticle mass without momentum-scale correction, skim cuts, both tracks in one crossing 1--359, $|z_{\rm PV}|<10$~cm: data of the 200 sample segments of each run against truth-matched candidates of the PYTHIA K$^0_S$ embedding and of the single-K$^0_S$ embedding (K$^0_S$ embedded in crossings 1--359) into the same run. Data: Gaussian + quadratic $\chi^2$ fit; embedding: Gaussian + constant likelihood fit; 1~MeV bins, 0.42--0.58~GeV, mean and width free. --: fewer than 40 embedded candidates. Last block: ratio of the widths of run 81556 and run 80908. Statistical errors. \texttt{kscf.C}, \texttt{logs/p7c/kscmp.txt}.}\label{tab:p7cpeak}',
     r'\begin{tabular}{l|rrr|rrr}\toprule', r' & \multicolumn{3}{c|}{$\mu$ (MeV)} & \multicolumn{3}{c}{$\sigma$ (MeV)}\\', r'$p_T$ (GeV/$c$) & data & PYTHIA K$^0_S$ & single K$^0_S$ & data & PYTHIA K$^0_S$ & single K$^0_S$\\']
for r, rl in ((LO, 'run 80908 (low rate)'), (HI, 'run 81556 (high rate)')):
    t.append(r'\midrule\multicolumn{7}{l}{%s}\\' % rl)
    for (a, b) in PT:
        ks = [K[(s + r, 'pt', a, b)] for s in ('d', 'pyks', 'ks')]
        t.append('%g--%g & ' % (a, b) + ' & '.join(cell(k, 'mu') for k in ks) + ' & ' + ' & '.join(cell(k, 's') for k in ks) + r'\\')
    ks = [A(s + r) for s in ('d', 'pyks', 'ks')]; t.append('0.5--3 & ' + ' & '.join(cell(k, 'mu') for k in ks) + ' & ' + ' & '.join(cell(k, 's') for k in ks) + r'\\')
t.append(r'\midrule\multicolumn{7}{l}{width, run 81556 / run 80908}\\'); WID = {}
for (a, b) in PT:
    c = []
    for s in ('d', 'pyks', 'ks'):
        h, l = K[(s + HI, 'pt', a, b)], K[(s + LO, 'pt', a, b)]
        if h['used'] and l['used']: q = rr2((h['s'], h['es']), (l['s'], l['es'])); WID[(s, a)] = q; c.append(pm(*q))
        else: c.append('--')
    t.append('%g--%g & & & & ' % (a, b) + ' & '.join(c) + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7cpeak.tex'), 'w').write('\n'.join(t) + '\n')
for s, nm in (('d', 'Dat'), ('pyks', 'Py'), ('ks', 'Si')):
    for r, rn in ((LO, 'Lo'), (HI, 'Hi')): setn('ztMu%s%s' % (nm, rn), pm(A(s + r)['mu'], A(s + r)['emu'])); setn('ztSig%s%s' % (nm, rn), pm(A(s + r)['s'], A(s + r)['es']))
    d = (A(s + HI)['mu'] - A(s + LO)['mu'], math.hypot(A(s + HI)['emu'], A(s + LO)['emu'])); setn('ztMuShift' + nm, sg(d[0], '%.2f') + PM + '%.2f' % d[1])
md = []; wr = []
for r in (LO, HI):
    for (a, b) in PT:
        d, p = K[('d' + r, 'pt', a, b)], K[('pyks' + r, 'pt', a, b)]
        if not (d['used'] and p['used']): continue
        md.append((b, d['mu'] - p['mu'], math.hypot(d['emu'], p['emu']))); wr.append((b, rr2((d['s'], d['es']), (p['s'], p['es'])), (d['s'] - p['s']) / math.hypot(d['es'], p['es'])))
assert len(wr) == 8
lowmd = [x for x in md if x[0] <= 1.5]; setn('ztMuDiffMin', '%.1f' % min(-x[1] for x in lowmd)); setn('ztMuDiffMax', '%.1f' % max(-x[1] for x in lowmd)); setn('ztMuDiffErrMax', '%.1f' % max(x[2] for x in lowmd)); assert len(lowmd) == 6
setn('ztWidBins', len(wr)); setn('ztWidRatMin', '%.2f' % min(x[1][0] for x in wr)); setn('ztWidRatMax', '%.2f' % max(x[1][0] for x in wr)); setn('ztWidWide', sum(1 for x in wr if x[2] > 2)); setn('ztWidNarrow', sum(1 for x in wr if x[2] < 0))
wm = wmean([x[1] for x in wr]); setn('ztWidRatMean', pm(*wm)); setn('ztWidRatMeanSig', '%.1f' % ((wm[0] - 1) / wm[1])); setn('ztWidPullMax', '%.1f' % max(x[2] for x in wr))
cb = [a for (a, b) in PT if ('d', a) in WID and ('pyks', a) in WID]; assert len(cb) == 4
setn('ztWidenDatMin', '%.2f' % min(WID[('d', a)][0] for a in cb)); setn('ztWidenDatMax', '%.2f' % max(WID[('d', a)][0] for a in cb)); setn('ztWidenDat', pm(*wmean([WID[('d', a)] for a in cb]))); setn('ztWidenPy', pm(*wmean([WID[('pyks', a)] for a in cb])))
setn('ztWidenPyPullMax', '%.1f' % max(abs(pull(WID[('pyks', a)], WID[('d', a)])) for a in cb)); setn('ztWidenSi', pm(*wmean([WID[('ks', a)] for a in cb]))); setn('ztWidenSiMin', '%.2f' % min(WID[('ks', a)][0] for a in cb)); setn('ztWidenSiMax', '%.2f' % max(WID[('ks', a)][0] for a in cb)); setn('ztWidenSiHigh', pm(*WID[('ks', 2.0)])); setn('ztWidenDatHigh', pm(*WID[('d', 2.0)]))
setn('ztWidenSiPull', '%.1f' % abs(pull(wmean([WID[('ks', a)] for a in cb]), wmean([WID[('d', a)] for a in cb]))))
setn('ztWidenAll', pm(*rr2((A('d' + HI)['s'], A('d' + HI)['es']), (A('d' + LO)['s'], A('d' + LO)['es'])))); setn('ztWidenAllPy', pm(*rr2((A('pyks' + HI)['s'], A('pyks' + HI)['es']), (A('pyks' + LO)['s'], A('pyks' + LO)['es']))))
dk = [k for k in K if k[0].startswith('d8') and K[k]['used']]; c2 = [K[k]['chi2'] / K[k]['ndf'] for k in dk]; setn('ztChiMin', '%.1f' % min(c2)); setn('ztChiMax', '%.1f' % max(c2)); setn('ztChiAllLo', '%.1f' % (A('d' + LO)['chi2'] / A('d' + LO)['ndf'])); setn('ztChiAllHi', '%.1f' % (A('d' + HI)['chi2'] / A('d' + HI)['ndf']))
gs = [100 * A(s)['N'] / A(s)['cnt'] for s in ('pyks' + LO, 'pyks' + HI, 'ks' + LO, 'ks' + HI)]; setn('ztGaussMin', '%.0f' % min(gs)); setn('ztGaussMax', '%.0f' % max(gs))
for r, rn in ((LO, 'Lo'), (HI, 'Hi')): setn('ztDatSel' + rn, '{:,}'.format(SELD[r]).replace(',', r'\,')); setn('ztDatN' + rn, pm(A('d' + r)['N'], A('d' + r)['eN'], 0)); setn('ztPyCand' + rn, CND['pyks' + r][0]); setn('ztSiCand' + rn, CND['ks' + r][0])
setn('ztPyDupHi', '%d of %d' % (CND['pyks' + HI][1] - CND['pyks' + HI][2], CND['pyks' + HI][1])); setn('ztPyDupLo', '%d of %d' % (CND['pyks' + LO][1] - CND['pyks' + LO][2], CND['pyks' + LO][1]))

# ---------------- run 81556 / run 80908 per bin ----------------
ra = {k: RT[(k, 'all', 0.0, 0.0)] for k in ('data', 'pyks', 'pyksgen', 'ks')}
setn('ztRatDat', pm(*ra['data'], 3)); setn('ztRatPy', pm(*ra['pyks'], 3)); setn('ztRatPyGen', pm(*ra['pyksgen'], 3)); setn('ztRatSi', pm(*ra['ks'], 3)); setn('ztRatPyPull', '%.1f' % abs(pull(ra['pyks'], ra['data']))); setn('ztRatSiPull', '%.1f' % abs(pull(ra['ks'], ra['data'])))
# free-width per-run fit of the 2 MeV histograms (ksfit3.C) against the 1 MeV fit of kscf.C
fr = {}
for l in rd('ksfree.txt'):
    f = l.split()
    if f[0] == 'KSFREE' and f[1] == 'E1_LA' and f[2] in (HI, LO): fr[f[2]] = (float(f[4]), float(f[5]), float(f[18]))
q3 = (fr[HI][0] / S[HI]) / (fr[LO][0] / S[LO]); assert abs(q3 - ra['data'][0]) < 0.003, (q3, ra['data']); setn('ztRatDatTwoMeV', '%.3f' % q3)
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{K$^0_S$ yield of run 81556 divided by that of run 80908 in bins of the reconstructed K$^0_S$ $p_T$ and transverse decay length, selection of Tab.~\ref{tab:p7cpeak}. Data: Gaussian yields of the free-width fits per reconstructed vertex. PYTHIA K$^0_S$ embedding: truth-matched candidates per generated K$^0_S$ of the efficiency denominator of Tab.~\ref{tab:p7bks}, divided by the ratio of reconstructed vertices per embedded collision (\zsVpcKRat). Single-K$^0_S$ embedding: candidates per K$^0_S$ placed on a data vertex. Differences to the data in units of the combined error. No entry: fewer than ten embedded candidates in one of the runs; no K$^0_S$ signal is fitted beyond $L_{xy}=4.5$~cm in data, and no embedded candidate is found there. Statistical errors. \texttt{logs/p7c/kscmp.txt}.}\label{tab:p7cratio}',
     r'\begin{tabular}{ll|r|rr|rr}\toprule', r' & bin & data & PYTHIA K$^0_S$ & diff.\ ($\sigma$) & single K$^0_S$ & diff.\ ($\sigma$)\\\midrule']
def rrow(v, a, b, first):
    d = RT.get(('data', v, a, b)); p = RT.get(('pyks', v, a, b)); k = RT.get(('ks', v, a, b))
    t.append('%s & %s & %s & %s & %s & %s & %s' % (first, lab(v, a, b) if v != 'all' else '', pm(*d, 3) if d else '--', pm(*p, 3) if p else '--', sg(pull(p, d)) if (p and d) else '', pm(*k, 3) if k else '--', sg(pull(k, d)) if (k and d) else '') + r'\\')
rrow('all', 0.0, 0.0, 'all'); t.append(r'\midrule')
for i, (a, b) in enumerate(PT): rrow('pt', a, b, r'$p_T$ (GeV/$c$)' if i == 0 else '')
t.append(r'\midrule')
for i, (a, b) in enumerate(bins['lxy'][:-1]): rrow('lxy', a, b, r'$L_{xy}$ (cm)' if i == 0 else '')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7cratio.tex'), 'w').write('\n'.join(t) + '\n')
assert ('data', 'lxy', 4.5, 10.5) not in RT and not K[('pyks' + HI, 'lxy', 4.5, 10.5)]['cnt'] and not K[('ks' + LO, 'lxy', 4.5, 10.5)]['cnt']
pl = []; sl = []
for (kind, v, a, b), x in RT.items():
    if v == 'all' or kind not in ('pyks', 'ks'): continue
    d = RT.get(('data', v, a, b))
    if d: (pl if kind == 'pyks' else sl).append((v, a, b, pull(x, d)))
vn = dict(VARS)
def names(lst): return ', '.join('%s %s (%s$\\,\\sigma$)' % (vn[v], lab(v, a, b), sg(p)) for v, a, b, p in lst)
big = [x for x in pl if abs(x[3]) > 2]; setn('ztRatBins', len(pl)); setn('ztRatBig', len(big)); setn('ztRatBigList', names(big)); setn('ztRatPullMax', '%.1f' % max(abs(x[3]) for x in pl))
bigs = [x for x in sl if abs(x[3]) > 2]; assert [x[:3] for x in bigs] == [('lxy', 2.0, 3.0)], bigs; setn('ztRatSiBins', len(sl)); setn('ztRatSiBig', len(bigs)); setn('ztRatSiBigList', names(bigs))
ptd = [RT[('data', 'pt', a, b)] for (a, b) in PT]; setn('ztRatDatPtMin', '%.2f' % min(x[0] for x in ptd)); setn('ztRatDatPtMax', '%.2f' % max(x[0] for x in ptd))
x = RT[('ks', 'lxy', 2.0, 3.0)]; d = RT[('data', 'lxy', 2.0, 3.0)]; setn('ztRatSiFar', pm(*x)); setn('ztRatDatFar', pm(*d)); setn('ztRatSiFarPull', '%.1f' % abs(pull(x, d))); setn('ztRatPyFar', pm(*RT[('pyks', 'lxy', 2.0, 3.0)]))
x = RT[('data', 'npv', 0.5, 1.5)]; setn('ztRatDatOne', pm(*x, 3)); setn('ztRatPyOne', pm(*RT[('pyks', 'npv', 0.5, 1.5)], 3))

# ---------------- shares ----------------
t = [r'\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{3pt}',
     r'\caption{Share (\%) of the K$^0_S$ signal in bins of the K$^0_S$ and cut variables, data against truth-matched candidates of the PYTHIA K$^0_S$ embedding, selection of Tab.~\ref{tab:p7cpeak}, $p_T$ 0.5--3 GeV/$c$. A share is the Gaussian yield of the bin divided by the sum over the bins of the variable (embedding bins with fewer than 40 candidates: candidates times the Gaussian share of the sample; data bins with a non-positive fitted yield count as zero). Bins with less than 0.5\% in all four samples are not listed. Differences embedding minus data in units of the combined error. Pair DCA: distance of closest approach of the two tracks; DIRA: cosine of the pointing angle; DCA$_{xy}$: transverse distance of a track to the vertex (the smaller of the two); vertices in the crossing: the KFParticle count of primary vertices in the crossing of the candidate. Statistical errors. \texttt{logs/p7c/kscmp.txt}.}\label{tab:p7cshare}',
     r'\begin{tabular}{ll|rrr|rrr}\toprule', r' & & \multicolumn{3}{c|}{run 80908 (low rate)} & \multicolumn{3}{c}{run 81556 (high rate)}\\', r'variable & bin & data & PYTHIA K$^0_S$ & diff.\ ($\sigma$) & data & PYTHIA K$^0_S$ & diff.\ ($\sigma$)\\']
SP = []
for v, vl in VARS:
    t.append(r'\midrule'); first = True
    for (a, b) in bins[v]:
        c = []; keep = False
        for r in (LO, HI):
            d = SH[('d' + r, v, a, b)]; p = SH[('pyks' + r, v, a, b)]; keep = keep or d[0] >= 0.005 or p[0] >= 0.005; e = math.hypot(d[1], p[1]); pu = (p[0] - d[0]) / e if e > 0 else 0
            c += [pm(100 * d[0], 100 * d[1], 1), pm(100 * p[0], 100 * p[1], 1), sg(pu)]; SP.append((v, a, b, r, pu, d, p, keep))
        if keep: t.append('%s & %s & ' % (vl if first else '', lab(v, a, b)) + ' & '.join(c) + r'\\'); first = False
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7cshare.tex'), 'w').write('\n'.join(t) + '\n')
SP = [x for x in SP if x[7]]; nb = len(SP) // 2; assert len(SP) % 2 == 0
setn('ztShBins', nb); setn('ztShBigLo', sum(1 for x in SP if x[3] == LO and abs(x[4]) > 2)); setn('ztShBigHi', sum(1 for x in SP if x[3] == HI and abs(x[4]) > 2)); setn('ztShBigThree', sum(1 for x in SP if abs(x[4]) > 3)); setn('ztShPullMax', '%.1f' % max(abs(x[4]) for x in SP))
three = sorted({x[0] for x in SP if abs(x[4]) > 3}, key=lambda v: [a for a, _ in VARS].index(v)); setn('ztShThreeVars', ', '.join(vn[v] for v in three))
quiet = [v for v, _ in VARS if all(abs(x[4]) <= 2 for x in SP if x[0] == v)]; setn('ztShQuiet', ', '.join(vn[v] for v in quiet)); setn('ztShQuietN', len(quiet))
def shm(v, a, b, r, i): x = [y for y in SP if y[:4] == (v, a, b, r)][0]; return '%.0f' % (100 * x[5 + i][0])
for r, rn in ((LO, 'Lo'), (HI, 'Hi')):
    setn('ztShPtDat' + rn, shm('pt', 0.5, 0.75, r, 0)); setn('ztShPtPy' + rn, shm('pt', 0.5, 0.75, r, 1)); setn('ztShEtaDat' + rn, shm('aeta', 0.9, 1.5, r, 0)); setn('ztShEtaPy' + rn, shm('aeta', 0.9, 1.5, r, 1))
    setn('ztShDiraDat' + rn, shm('ldira', -7.0, -5.0, r, 0)); setn('ztShDiraPy' + rn, shm('ldira', -7.0, -5.0, r, 1)); setn('ztShOneDat' + rn, shm('npv', 0.5, 1.5, r, 0)); setn('ztShOnePy' + rn, shm('npv', 0.5, 1.5, r, 1))
    x = [y for y in SP if y[:4] == ('pt', 0.5, 0.75, r)][0]; setn('ztShPtPull' + rn, '%.1f' % abs(x[4])); x = [y for y in SP if y[:4] == ('aeta', 0.9, 1.5, r)][0]; setn('ztShEtaPull' + rn, '%.1f' % abs(x[4])); x = [y for y in SP if y[:4] == ('ldira', -7.0, -5.0, r)][0]; setn('ztShDiraPull' + rn, '%.1f' % abs(x[4]))

# ---------------- write ----------------
for f in ('numbers.tex', 'numbers_p7rate.tex', 'numbers_p7b.tex'):
    o = open(os.path.join(TB, f)).read()
    for k in num: assert ('newcommand{\\%s}' % k) not in o, 'macro collides with %s: %s' % (f, k)
open(os.path.join(TB, 'numbers_p7c.tex'), 'w').write(''.join('\\newcommand{\\%s}{%s}\n' % (k, v) for k, v in num.items()))
print('MKP7C wrote %d macros, tables tab_p7cpeak tab_p7cratio tab_p7cshare' % len(num))
