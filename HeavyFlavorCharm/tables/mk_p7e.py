#!/usr/bin/env python3
# [hf-dplus-note] mk_p7e.py (2026-12-26): numbers and tables of the comparison of the K0S variable distributions in data, the pT-reweighted single-K0S embedding
# and the PYTHIA K0S embedding, runs 81556 and 80908 (Sec. p7emb2, subsection "K0S variable distributions in data and embedding").
# Reads logs/p7e/ (copied by scripts/p7kv.sh): kvcmp.txt (signal window +-20 MeV) and kvcmp_alt.txt (+-12 MeV) of code/ks/cmp/kvf3.C, drivers kvgo.txt
# (trees, kvgo.sh) and kvgo3.txt (comparison, kvgo3.sh); for assertions logs/p7c/kscgo.txt and kscmp.txt. Sample types in the log: data, ksw (single K0S,
# pT-reweighted), pyks (PYTHIA K0S as generated), ks (single K0S unweighted, not used), pyksw (PYTHIA K0S pT-reweighted).
# logs/p7e/kvgo5.txt, same3.txt (scripts/p7kv3.sh): the pass with kvf5.C that adds the two figures of the data of the two runs overlaid.
# logs/p7f/ (scripts/p7kv4.sh): the comparison repeated with the MDC2 simulation as a further sample (types mdc = as generated, mdcw = pT-reweighted), the MDC2
# tree logs kvmgo.txt / kvmgo_first.txt (kvm2.C / kvm.C), the silicon-hit table of the embedding kvhgo.txt. All other numbers stay on logs/p7e/.
# logs/p7g/ (scripts/p7kv5.sh; user 2026-12-27): the comparison of all four samples with the K0S rapidity cut |y| < 0.5 (kvf9.C, driver kvgo6.sh): kvcmp.txt,
# kvcmp_alt.txt and the pass without the cut kvcmp_nocut.txt, which must equal logs/p7f/kvcmp.txt. SINCE THEN ALL NUMBERS AND TABLES OF THE SUBSECTION COME FROM
# logs/p7g (A, C below); logs/p7e and logs/p7f (A0, C0, A60, C60: no rapidity cut) serve the closure assertions, the excess over the fitted yield (zuSbFit) and
# the eta shares without the cut (zuEtaOut...).
# logs/p7h/ (scripts/p7kv6.sh; user 2026-12-27): the comparison with two more variables (K0S rapidity y, daughter rapidity ty; kvf10.C, driver kvgo7.sh) for
# |y| < 0.5 (cmp_y05*.txt) and |y| < 1.0 (cmp_y10*.txt), and the hit counts of the simulated samples (kvn.C: hit_y05*.txt, hit_y10*.txt). SINCE THEN the numbers and
# tables of the subsection come from logs/p7h: A, C = |y| < 0.5 (32 variables; macros zu...), B1, D1 = |y| < 1.0 (macros zw...), hits (macros zh...).
# logs/p7g (30 variables, |y| < 0.5) is kept for the closure assertions.
# Writes tables/numbers_p7e.tex (macros zu...) and tables/tab_p7evars.tex, tab_p7eruns.tex. Run after mk_p7c.py.
import math, os, re, glob, collections
B = os.path.dirname(os.path.abspath(__file__)); NOTE = os.path.join(B, '..'); LG = os.path.join(NOTE, 'logs', 'p7e'); TB = os.path.join(NOTE, 'analysis_note', 'tables')
def rd(f, d=LG):
    with open(os.path.join(d, f)) as fh: return fh.read().splitlines()
PM = r'\ensuremath{\pm}'
num = {}
def setn(k, v):
    assert re.fullmatch('[A-Za-z]+', k), k
    assert k not in num, k
    num[k] = str(v)
def sgn(x, f): return (r'\ensuremath{-}' if x < 0 else r'\ensuremath{+}') + f % abs(x)
def nde(e): return max(0, 1 - int(math.floor(math.log10(e)))) if e > 0 else 2
def pme(v, e, signed=False):
    nd = nde(e); f = '%%.%df' % nd
    return (sgn(v, f) if signed else (r'\ensuremath{-}' if v < 0 else '') + f % abs(v)) + PM + f % e
HI, LO = '81556', '80908'; RUNS = (LO, HI); PTH = 1e-3
# ---------------- variables: short tag -> label; L = the plotted quantity is log10 ----------------
VL = collections.OrderedDict([
    ('pt', (r'K$^0_S$ $p_T$ (GeV/$c$)', 0, 'kin')), ('eta', (r'K$^0_S$ $\eta$', 0, 'kin')), ('phi', (r'K$^0_S$ $\phi$', 0, 'kin')),
    ('ptmin', (r'lower daughter $p_T$ (GeV/$c$)', 0, 'kin')), ('ptmax', (r'higher daughter $p_T$ (GeV/$c$)', 0, 'kin')), ('teta', (r'daughter $\eta$', 0, 'kin')),
    ('tchi2', (r'track $\chi^2$/ndf', 1, 'trk')), ('tndf', ('track ndf', 0, 'trk')), ('tpterr', (r'track $\sigma(p_T)/p_T$', 1, 'trk')),
    ('kpterr', (r'K$^0_S$ $\sigma(p_T)/p_T$', 1, 'trk')), ('kmerr', (r'K$^0_S$ mass error (MeV)', 0, 'trk')),
    ('ntv', ('tracks of the primary vertex', 0, 'vtx')), ('pvndf', ('primary-vertex ndf', 0, 'vtx')), ('pvz', (r'primary-vertex $z$ (cm)', 0, 'vtx')), ('npv', ('vertices in the crossing', 0, 'vtx')),
    ('lxy', (r'$L_{xy}$ (cm)', 0, 'dec')), ('l3d', ('decay length (cm)', 0, 'dec')), ('ctau', ('decay time', 0, 'dec')), ('lpdca', ('pair DCA', 1, 'dec')), ('lpdcaxy', (r'pair DCA$_{xy}$', 1, 'dec')),
    ('lchi2', (r'vertex $\chi^2$/ndf', 1, 'dec')), ('fdchi2', (r'flight-distance $\chi^2$', 1, 'dec')), ('lerr', (r'$\sigma(L_{xy})$', 1, 'dec')),
    ('ldira', (r'$1-{\rm DIRA}$', 1, 'dec')), ('ldiraxy', (r'$1-{\rm DIRA}_{xy}$', 1, 'dec')), ('kip', (r'K$^0_S$ DCA to the vertex', 1, 'dec')), ('kipxy', (r'K$^0_S$ DCA$_{xy}$ to the vertex', 1, 'dec')),
    ('dcamin', (r'smaller track DCA$_{xy}$', 1, 'dec')), ('dcamax', (r'larger track DCA$_{xy}$', 1, 'dec')), ('dcasig', (r'smaller track DCA$_{xy}/\sigma$', 1, 'dec')),
    ('y', (r'K$^0_S$ $y$', 0, 'kin')), ('ty', (r'daughter $y$', 0, 'kin'))])
GRP = [('kin', 'Kinematics'), ('trk', 'Track quality and error estimates'), ('vtx', 'Primary vertex'), ('dec', 'Decay topology and cut variables')]
def unit(s): return re.sub(r' \((GeV/\$c\$|cm|MeV)\)$', '', s)
def nm(v): return unit(VL[v][0])
def names(lst): lst = [nm(v) for v in lst]; return 'none' if not lst else (lst[0] if len(lst) == 1 else ', '.join(lst[:-1]) + ' and ' + lst[-1])
# ---------------- drivers: identities ----------------
go = rd('kvgo.txt'); go3 = rd('kvgo3.txt'); same = rd('same.txt')
assert any(l.startswith('KVGO DONE') for l in go) and 'KVGO error lines 0' in go and any(l.startswith('KVGO3 DONE') for l in go3) and any('error lines 0' in l for l in go3)
assert same[0].count(':yes') == 8 and ':no' not in same[0] and same[1].endswith('yes'), same
assert rd('copy.err') == [] or rd('copy.err') == ['']
SEL = {}
for l in go:
    m = re.match(r'KVGO check (data|embedding) (\S+): selected (\d+), cmp1 (\d+)$', l)
    if m: assert m.group(3) == m.group(4), l; SEL[m.group(2)] = int(m.group(3))
assert len(SEL) == 6, SEL
for l in rd('kscgo.txt', os.path.join(NOTE, 'logs', 'p7c')):
    m = re.match(r'KSCD run (\d+) segments 200 files \d+ \| candidates in the segments \d+ \| selected \(class E1, cut set L\) (\d+)', l)
    if m: assert SEL[m.group(1)] == int(m.group(2)), l
FITN = {}
for l in rd('kscmp.txt', os.path.join(NOTE, 'logs', 'p7c')):
    m = re.match(r'KSC d(\d+) +all .*\| N ([\d.]+) ([\d.]+) \|', l)
    if m: FITN[m.group(1)] = float(m.group(2))
assert len(FITN) == 2, FITN
# ---------------- leaf inventory (lq.C on one data file and one embedding chunk; copied by scripts/p7kv2.sh): leaves empty in the data trees ----------------
def lqr(fn):
    q = {}; hd = None
    for l in rd(fn):
        m = re.match(r'LQ file (\S+) entries read (\d+) selected in 0.48-0.51 (\d+)', l)
        if m: hd = (m.group(1), int(m.group(3))); continue
        m = re.match(r'LQ (\S+) +min (\S+) \|.*\| max (\S+)', l)
        if m: q[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return hd, q
lqd, QD = lqr('lq.txt'); lqe, QE = lqr('lq_emb.txt'); assert 'KFP_Ks_run00081556_p1.root' in lqd[0] and 'kfpP_pyks_' in lqe[0]
for k in ('track_1_MVTX_nHits', 'track_1_INTT_nHits', 'track_1_TPC_nHits', 'track_1_TPOT_nHits'): assert QD[k] == (0, 0) and QE[k][1] > 0, k
for k in ('track_1_calculated_dEdx', 'nSiSeedMultiplicity'): assert QD[k] == (-1, -1) and QE[k][0] > 0, k
lbh = re.match(r'LB data leaves (\d+) entries \d+ \| embedding leaves (\d+) entries', rd('lb.txt')[0]); assert lbh.group(1) == lbh.group(2) and not any('ONLY' in l or 'EMBTYPE' in l for l in rd('lb.txt'))
setn('zuLqCand', lqd[1]); setn('zuLeaves', lbh.group(1))
# ---------------- comparison logs ----------------
SRC = {'d': 'data', 'e_ks': 'ks', 'e_pyks': 'pyks', 'e_mdc': 'mdc'}
def parse(fn, d=LG):
    P = dict(S={}, R={}, RR={}, M={}, B=collections.defaultdict(list), N={}, E={}, W=collections.defaultdict(list), order=[], Y={})
    for l in rd(fn, d):
        f = l.split()
        if f[0] == 'KVF' and f[1] == 'window': P['hw'] = float(f[3])
        elif f[0] == 'KVN':
            m = re.match(r'KVN (\S+) (\d+) selected (\d+) \| window \S+ (\d+) \| sidebands (\d+) \| signal (\S+) \+- (\S+)', l); P['N'][(SRC[m.group(1)], m.group(2))] = (int(m.group(3)), float(m.group(6)), float(m.group(7)))
        elif f[0] == 'KVE': P['E'][(f[1], f[2])] = float(f[-1])
        elif f[0] == 'KVY':
            m = re.match(r'KVY \./(\S+)_(\d+)\.root candidates (\d+) \| \|y\| < (\S+) (\d+)$', l); P['Y'][(SRC[m.group(1)], m.group(2))] = (int(m.group(3)), float(m.group(4)), int(m.group(5)))
        elif f[0] == 'KVW': P['W'][(SRC[f[1]], f[2])].append(float(f[-1]))
        elif f[0] == 'KVM':
            P['M'][(f[1], f[2], f[3])] = (float(f[5]), float(f[7]))
            if f[1] not in P['order']: P['order'].append(f[1])
        elif f[0] == 'KVS':
            m = re.match(r'KVS (\S+) (\d+) (\S+) vs data chi2 (\S+) ndf (\S+) prob (\S+) maxpull (\S+) at (\S+) \| mean diff (\S+) \+- (\S+) \((\S+) sigma', l)
            P['S'][(m.group(1), m.group(2), m.group(3))] = dict(chi2=float(m.group(4)), ndf=int(m.group(5)), prob=float(m.group(6)), dm=float(m.group(9)), de=float(m.group(10)), ds=float(m.group(11)))
        elif f[0] == 'KVR':
            m = re.match(r'KVR (\S+) (\S+) 81556 vs 80908 chi2 (\S+) ndf (\S+) prob (\S+) maxpull (\S+) at (\S+) \| mean diff (\S+) \+- (\S+) \((\S+) sigma', l)
            P['R'][(m.group(1), m.group(2))] = dict(chi2=float(m.group(3)), ndf=int(m.group(4)), prob=float(m.group(5)), dm=float(m.group(8)), de=float(m.group(9)), ds=float(m.group(10)))
        elif f[0] == 'KVRR':
            m = re.match(r'KVRR (\S+) (\S+) .* chi2 (\S+) ndf (\S+) prob (\S+) maxpull', l); P['RR'][(m.group(1), m.group(2))] = dict(chi2=float(m.group(3)), ndf=int(m.group(4)), prob=float(m.group(5)))
        elif f[0] == 'KVB':
            q = [x.split() for x in l.split(' | ')]; P['B'][(f[1], f[2])].append((float(f[3]), float(f[4]), {x[0]: (float(x[1]), float(x[2])) for x in q[1:]}))
    return P
A0 = parse('kvcmp.txt'); C0 = parse('kvcmp_alt.txt'); VARS = list(VL); VARS0 = [v for v in VARS if v not in ('y', 'ty')]; assert len(VARS) == 32 and len(VARS0) == 30  # without the rapidity cut (scripts/p7kv.sh)
LF = os.path.join(NOTE, 'logs', 'p7f'); A60 = parse('kvcmp.txt', LF); C60 = parse('kvcmp_alt.txt', LF)  # without the rapidity cut, with the MDC2 simulation added (scripts/p7kv4.sh)
LY = os.path.join(NOTE, 'logs', 'p7g'); G = parse('kvcmp.txt', LY); GC = parse('kvcmp_alt.txt', LY); AN = parse('kvcmp_nocut.txt', LY)
LH = os.path.join(NOTE, 'logs', 'p7h'); A = parse('cmp_y05.txt', LH); C = parse('cmp_y05_alt.txt', LH); B1 = parse('cmp_y10.txt', LH); D1 = parse('cmp_y10_alt.txt', LH); AN2 = parse('cmp_nocut.txt', LH); A6 = A; C6 = C  # 32 variables (scripts/p7kv6.sh)  # |y| < 0.5, all four samples (scripts/p7kv5.sh)
for P in (A0, C0, G, GC, AN): assert sorted(P['order']) == sorted(VARS0), P['order']
for P in (A, C, B1, D1, AN2): assert sorted(P['order']) == sorted(VARS) and P['order'][30:] == ['y', 'ty'], P['order']
assert abs(A0['hw'] - 0.020) < 1e-9 and abs(C0['hw'] - 0.012) < 1e-9 and abs(A['hw'] - 0.020) < 1e-9 and abs(C['hw'] - 0.012) < 1e-9 and abs(AN['hw'] - 0.020) < 1e-9 and abs(B1['hw'] - 0.020) < 1e-9 and abs(D1['hw'] - 0.012) < 1e-9 and abs(G['hw'] - 0.020) < 1e-9 and abs(GC['hw'] - 0.012) < 1e-9
for P in (A0, C0):
    assert len(P['S']) == 240 and len(P['R']) == 150 and len(P['RR']) == 120 and len(P['M']) == 300 and len(P['N']) == 6, [len(P[k]) for k in 'SRM']
    for r in RUNS:
        assert P['N'][('data', r)][0] == SEL[r] and P['N'][('ks', r)][0] == SEL['ks' + r] and P['N'][('pyks', r)][0] == SEL['pyks' + r]
        for v in VARS0: assert abs(sum(x[2]['data'][0] for x in P['B'][(v, r)]) - 1) < 1e-3, (v, r)
for l in go3:  # the signal lines echoed by the driver equal those of the log
    m = re.match(r'kvcmp.txt: KVN d (\d+) .* signal (\S+) \+- ', l)
    if m: assert float(m.group(2)) == A0['N'][('data', m.group(1))][1], l
# rapidity cut (kvf9.C): driver finished, the pass without the cut reproduces logs/p7f, the candidates read are those of the trees, the candidates kept are those compared
go6 = rd('kvgo6.txt', LY); s5 = rd('same5.txt', LY); YCUT = 0.5
assert any(l.startswith('KVGO6 DONE') for l in go6) and 'KVGO6 figures 5 | error lines 0' in go6 and 'KVGO6 rapidity cut |y| < 0.5' in go6 and len(s5) == 3 and all(l.endswith(' yes') for l in s5), s5
assert any(l.startswith('KVGO6 SAME kvcmp_nocut.txt') and l.endswith(': yes') for l in go6)
for kk in ('S', 'R', 'RR', 'M', 'N', 'E'): assert AN[kk] == A60[kk] and len(AN[kk]) > 0, kk
assert dict(AN['B']) == dict(A60['B']) and not A60['Y'] and len(AN['Y']) == 8 and all(n == kept and yc > 10 for n, yc, kept in AN['Y'].values())
for P in (G, GC):
    assert len(P['S']) == 360 and len(P['R']) == 150 and len(P['RR']) == 120 and len(P['M']) == 420 and len(P['N']) == 8 and len(P['Y']) == 8, [len(P[k]) for k in 'SRMNY']
# logs/p7h: drivers finished, every SAME line yes, 32 variables; the lines of the first 30 variables equal those of logs/p7g (|y| < 0.5 and no cut)
go7 = rd('kvgo7.txt', LH); s6 = rd('same6.txt', LH); gn = rd('kvngo.txt', LH); gn2 = rd('kvngo2.txt', LH)
assert any(l.startswith('KVGO7 DONE') for l in go7) and 'KVGO7 figures 18 | error lines 0' in go7 and len([l for l in go7 if 'SAME' in l]) == 17 and all(l.endswith(': yes') for l in go7 if 'SAME' in l)
assert len(s6) == 10 and all(l.endswith(' yes') for l in s6), s6
assert any(l.startswith('KVNGO DONE') for l in gn) and any(l.startswith('KVNGO2 DONE') for l in gn2) and len([l for l in gn2 if 'SAME' in l]) == 2 and all(l.endswith(': yes') for l in gn2 if 'SAME' in l)
for X, Y in ((G, A), (GC, C), (AN, AN2)):
    for kk in ('S', 'R', 'RR', 'M', 'N', 'E', 'Y'):
        assert len(X[kk]) > 0
        for key in X[kk]: assert Y[kk][key] == X[kk][key], (kk, key)
for P, yc0 in ((A, 0.5), (C, 0.5), (B1, 1.0), (D1, 1.0)):
    assert len(P['S']) == 384 and len(P['R']) == 160 and len(P['RR']) == 128 and len(P['M']) == 448 and len(P['N']) == 8 and len(P['Y']) == 8, [len(P[k]) for k in 'SRMNY']
    for key, (n, yc, kept) in P['Y'].items(): assert abs(yc - yc0) < 1e-9 and P['N'][key][0] == kept and AN['N'][key][0] == n and 0 < kept < n, key
    for r in RUNS:
        for v in VARS: assert abs(sum(x[2]['data'][0] for x in P['B'][(v, r)]) - 1) < 1e-3 and abs(sum(x[2]['mdc'][0] for x in P['B'][(v, r)]) - 1) < 1e-3, (v, r)
setn('zuYCut', '%.1f' % YCUT)
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    for s_, tt in (('data', 'Dat'), ('ks', 'Si'), ('pyks', 'Py')): setn('zuYKeep%s%s' % (tt, tg), A['Y'][(s_, r)][2]); setn('zuYAll%s%s' % (tt, tg), A['Y'][(s_, r)][0])
    setn('zuYPctDat' + tg, '%.0f' % (100. * A['Y'][('data', r)][2] / A['Y'][('data', r)][0]))
assert A['Y'][('mdc', LO)] == A['Y'][('mdc', HI)]; setn('zuYKeepMd', A['Y'][('mdc', LO)][2]); setn('zuYPctMd', '%.0f' % (100. * A['Y'][('mdc', LO)][2] / A['Y'][('mdc', LO)][0]))
setn('zuVars', len(VARS)); setn('zuWin', '%.0f' % (1000 * A['hw'])); setn('zuWinAlt', '%.0f' % (1000 * C['hw']))
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    setn('zuSigDat' + tg, '%.0f%s%.0f' % (A['N'][('data', r)][1], PM, A['N'][('data', r)][2])); setn('zuSigSi' + tg, '%.0f' % A['N'][('ks', r)][1]); setn('zuSigPy' + tg, '%.0f' % A['N'][('pyks', r)][1])
    setn('zuSigAltDat' + tg, '%.0f' % C['N'][('data', r)][1]); setn('zuNeffSi' + tg, '%.0f' % A['E'][('ksw', r)]); setn('zuNeffPw' + tg, '%.0f' % A['E'][('pyksw', r)])
    assert A0['N'][('data', r)][1] > FITN[r]; setn('zuSbFit' + tg, '%.1f' % (100 * (A0['N'][('data', r)][1] / FITN[r] - 1)))  # without the rapidity cut: the fit of logs/p7c has none
wall = [w for r in RUNS for w in A['W'][('ks', r)]]; assert len(wall) == 24 and min(wall) > 0; setn('zuWtMin', '%.3f' % min(wall)); setn('zuWtMax', '%.1f' % max(wall)); setn('zuWtBins', len(wall) // 2)
# ---------------- per run: embedding against data ----------------
def cls(P, t):
    both = [v for v in VARS if all(P['S'][(v, r, t)]['prob'] < PTH for r in RUNS)]; none = [v for v in VARS if all(P['S'][(v, r, t)]['prob'] >= PTH for r in RUNS)]
    return both, [v for v in VARS if v not in both and v not in none], none
for t, tg in (('ksw', 'Si'), ('pyks', 'Py'), ('pyksw', 'Pw')):
    b, o, n = cls(A, t); setn('zu%sBoth' % tg, len(b)); setn('zu%sBothList' % tg, names(b)); setn('zu%sOne' % tg, len(o)); setn('zu%sOneList' % tg, names(o)); setn('zu%sNone' % tg, len(n))
    ch = [(v, r) for v in VARS for r in RUNS if (A['S'][(v, r, t)]['prob'] < PTH) != (C['S'][(v, r, t)]['prob'] < PTH)]; setn('zu%sAltChange' % tg, len(ch))
setn('zuTests', 2 * len(VARS))
bS, oS, nS = cls(A, 'ksw'); bP, oP, nP = cls(A, 'pyks'); bW, oW, nW = cls(A, 'pyksw')
agree = [v for v in VARS if v in nS and v in nP]; setn('zuAgree', len(agree)); setn('zuAgreeList', names(agree))
pmin = min((A['S'][(v, r, t)]['prob'], v) for v in agree for r in RUNS for t in ('ksw', 'pyks')); setn('zuAgreePmin', '%.4f' % pmin[0]); assert pmin[0] >= PTH; setn('zuAgreePminVar', nm(pmin[1]))
fixed = [v for v in bP + oP if v in nW]; setn('zuPwFixedList', names(fixed)); setn('zuPwFixed', len(fixed))
for v in ('lxy', 'lpdca', 'dcamin', 'dcamax', 'y', 'ty'): assert v in agree, v  # named in the conclusions and in the rapidity bullet
constr0 = ['ntv', 'pvndf', 'kip', 'kipxy', 'ldira', 'ldiraxy']; constr = [v for v in constr0 if v in bS + oS]; rest = [v for v in VARS if v in bS + oS and v not in constr0]; assert constr and all(v in bS for v in ('ntv', 'pvndf', 'kip')); setn('zuSiConstrList', names(constr)); setn('zuSiRestList', names(rest)); setn('zuSiRest', len(rest))
def frac(P, v, r, t, lo, hi):
    x = [d[t] for a, b, d in P['B'][(v, r)] if a >= lo - 1e-6 and b <= hi + 1e-6]; assert x, (v, lo, hi); return sum(a for a, _ in x), math.sqrt(sum(e * e for _, e in x))
def gratio(v, r, t):  # ratio of the geometric means embedding / data of a log10 variable
    assert VL[v][1] == 1; a = A['M'][(v, r, t)]; d = A['M'][(v, r, 'data')]; q = 10 ** (a[0] - d[0]); return q, q * math.log(10) * math.hypot(a[1], d[1])
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    for t, tt in (('ksw', 'Si'), ('pyks', 'Py')):
        q = gratio('tchi2', r, t); setn('zuChiLow%s%s' % (tt, tg), '%.0f' % (100 * (1 - q[0]))); assert q[1] < 0.05
        q = gratio('kip', r, t); setn('zuKip%s%s' % (tt, tg), '%.0f' % (100 * (1 - q[0]))); assert 0 < 1 - q[0] and q[1] < 0.05, q; setn('zuKipSig%s%s' % (tt, tg), '%.1f' % abs(A['S'][('kip', r, t)]['ds']))
        setn('zuNtv%s%s' % (tt, tg), '%.1f' % A['M'][('ntv', r, t)][0])
    for t, tt in (('data', 'Dat'), ('ksw', 'Si'), ('pyks', 'Py')):
        f = frac(A, 'tchi2', r, t, -1.2, -0.3); setn('zuChiHalf%s%s' % (tt, tg), '%.0f' % (100 * f[0]))
    setn('zuNtvDat' + tg, '%.1f' % A['M'][('ntv', r, 'data')][0])
    for t, tt in (('data', 'Dat'), ('pyks', 'Py')):
        f = frac(A, 'kmerr', r, t, 1.2, 1.5); setn('zuMerrLow%s%s' % (tt, tg), '%.0f' % (100 * f[0])); setn('zuPt%s%s' % (tt, tg), '%.3f' % A['M'][('pt', r, t)][0])
    x = A['S'][('pt', r, 'pyks')]; setn('zuPtPyChi' + tg, '%.0f/%d' % (x['chi2'], x['ndf'])); setn('zuPtPySig' + tg, '%.1f' % abs(x['ds'])); assert x['dm'] < 0
_cl = sorted(int(num['zuChiLowPy' + tg]) for tg in ('Lo', 'Hi')); setn('zuChiLowPyMin', _cl[0]); setn('zuChiLowPyMax', _cl[1])
errdev = max(abs((10 ** A['S'][(v, r, 'pyks')]['dm'] if VL[v][1] else 1 + A['S'][(v, r, 'pyks')]['dm'] / A['M'][(v, r, 'data')][0]) - 1) for v in ('tpterr', 'kpterr', 'kmerr') for r in RUNS)
setn('zuErrMeanMax', '%.0f' % math.ceil(100 * errdev)); _ev = ('tpterr', 'kpterr', 'kmerr'); assert all(v in bP + oP for v in _ev); setn('zuErrPyBothList', names([v for v in _ev if v in bP])); setn('zuErrPyOneList', names([v for v in _ev if v in oP]))
# ---------------- between the runs ----------------
dR = [v for v in VARS if A['R'][(v, 'data')]['prob'] < PTH]; dRalt = [v for v in VARS if C['R'][(v, 'data')]['prob'] < PTH]; dboth = [v for v in dR if v in dRalt]; done = [v for v in VARS if (v in dR) != (v in dRalt)]
setn('zuRunDat', len(dboth)); setn('zuRunDatList', names(dboth)); setn('zuRunDatOne', len(done)); setn('zuRunDatOneList', names(done))
dec = [v for v in VARS if VL[v][2] == 'dec']; assert not [v for v in dec if v in dR]; _da = [v for v in dec if v in dRalt]; setn('zuRunDecAltList', names(_da)); setn('zuRunDecAlt', len(_da)); setn('zuRunDecAltP', ', '.join('%.1e' % C['R'][(v, 'data')]['prob'] for v in _da) if _da else 'none'); pm_ = min((A['R'][(v, 'data')]['prob'], v) for v in dec); setn('zuRunDecPmin', '%.3f' % pm_[0]); setn('zuRunDecPminVar', nm(pm_[1])); setn('zuRunDec', len(dec))
for t, tg in (('ksw', 'Si'), ('pyks', 'Py')):
    e = [v for v in VARS if A['R'][(v, t)]['prob'] < PTH]; setn('zuRun%sList' % tg, names(e)); setn('zuRun%s' % tg, len(e))
    e = [v for v in VARS if A['RR'][(v, t)]['prob'] < PTH]; setn('zuRR%sList' % tg, names(e)); setn('zuRR%s' % tg, len(e))
    dd = sorted(((A['R'][(v, t)]['dm'] - A['R'][(v, 'data')]['dm']) / math.hypot(A['R'][(v, t)]['de'], A['R'][(v, 'data')]['de']), v) for v in VARS)
    big = max(dd, key=lambda x: abs(x[0])); setn('zuShift%sMax' % tg, '%.1f' % abs(big[0])); setn('zuShift%sMaxVar' % tg, nm(big[1])); setn('zuShift%sTwo' % tg, sum(1 for x in dd if abs(x[0]) > 2))
    setn('zuNdfShift' + tg, pme(A['R'][('tndf', t)]['dm'], A['R'][('tndf', t)]['de'], True)); setn('zuNdfShift%sPull' % tg, '%.1f' % abs([x for x in dd if x[1] == 'tndf'][0][0]))
x = A['R'][('npv', 'pyks')]; setn('zuNpvPyRunChi', '%.1f/%d' % (x['chi2'], x['ndf'])); setn('zuNpvPyRunSig', '%.1f' % abs(x['ds']))
setn('zuNpvDatLo', '%.2f' % A['M'][('npv', LO, 'data')][0]); setn('zuNpvDatHi', '%.2f' % A['M'][('npv', HI, 'data')][0]); setn('zuNpvPyLo', '%.2f' % A['M'][('npv', LO, 'pyks')][0]); setn('zuNpvPyHi', '%.2f' % A['M'][('npv', HI, 'pyks')][0])
x = A['R'][('tchi2', 'data')]; setn('zuChiRun', '%.0f' % (100 * (10 ** x['dm'] - 1))); setn('zuChiRunSig', '%.1f' % x['ds']); setn('zuChiShiftDat', pme(x['dm'], x['de'], True))
x = A['R'][('tchi2', 'pyks')]; setn('zuChiShiftPy', pme(x['dm'], x['de'], True)); setn('zuChiShiftPySig', '%.1f' % abs(x['ds'])); x = A['R'][('tchi2', 'ksw')]; setn('zuChiShiftSi', pme(x['dm'], x['de'], True))
for v, tg in (('tndf', 'Ndf'), ('kmerr', 'Merr'), ('pvz', 'Pvz'), ('ldira', 'Dira')):
    x = A['R'][(v, 'data')]; setn('zu%sRunDat' % tg, pme(x['dm'], x['de'], True)); setn('zu%sRunDatSig' % tg, '%.1f' % abs(x['ds']))
setn('zuDiraRunP', '%.3f' % A['R'][('ldira', 'data')]['prob']); setn('zuDiraRunPct', '%.0f' % (100 * (10 ** A['R'][('ldira', 'data')]['dm'] - 1)))
# ---------------- tables ----------------
def cc(d): return ('%.0f' if d['chi2'] >= 100 else '%.1f') % d['chi2'] + '/%d' % d['ndf'] + (r'$^{*}$' if d['prob'] < PTH else '')
def lab(v): return VL[v][0] + (r'$^{L}$' if VL[v][1] else '')
def vartab(P, ycm, label, fname, figs, logf):
    t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
         r'\caption{Shape comparison of the K$^0_S$ signal distributions of embedding and data for K$^0_S$ with $|y|<' + ycm + r'$, per run: $\chi^2$/ndf between the shares per bin (bins of ' + figs + r'; bins with fewer than eight effective entries in either sample are pooled into one). Single K$^0_S$: reweighted per run to the reconstructed $p_T$ spectrum of the data; PYTHIA K$^0_S$: as generated and with the same reweighting. MDC2 simulation (one sample without a run, compared with the data of each run; selection differences in the text): as generated and with the same reweighting. $^{*}$: probability below $10^{-3}$. $^{L}$: the decimal logarithm of the quantity is histogrammed. Daughter $y$: with the pion mass. Statistical errors; the errors of the weights are not included and the probabilities are not corrected for the number of variables. \texttt{' + logf + r'} (\texttt{KVS} lines).}\label{' + label + '}',
         r'\resizebox{\textwidth}{!}{\begin{tabular}{l|rr|rr|rr|rr|rr}\toprule', r' & \multicolumn{2}{c|}{single K$^0_S$, reweighted} & \multicolumn{2}{c|}{PYTHIA K$^0_S$} & \multicolumn{2}{c|}{PYTHIA K$^0_S$, reweighted} & \multicolumn{2}{c|}{MDC2 simulation} & \multicolumn{2}{c}{MDC2, reweighted}\\', r'variable & 80908 & 81556 & 80908 & 81556 & 80908 & 81556 & 80908 & 81556 & 80908 & 81556\\']
    for g, gt in GRP:
        t += [r'\midrule\multicolumn{11}{l}{\emph{%s}}\\' % gt]
        for v in VARS:
            if VL[v][2] == g: t += [lab(v) + ' & ' + ' & '.join(cc(P['S'][(v, r, ty)]) for ty in ('ksw', 'pyks', 'pyksw', 'mdc', 'mdcw') for r in RUNS) + r'\\']
    t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, fname), 'w').write('\n'.join(t) + '\n')
vartab(A, r'\zuYCut', 'tab:p7evars', 'tab_p7evars.tex', r'Figs.~\ref{fig:p7ekin}--\ref{fig:p7erap}', 'logs/p7h/cmp\\_y05.txt')
vartab(B1, r'\zwYCut', 'tab:p7evarsb', 'tab_p7evarsb.tex', r'Figs.~\ref{fig:p7fkin}--\ref{fig:p7frap}', 'logs/p7h/cmp\\_y10.txt')
def sh(d): return pme(d['dm'], d['de'], True) + ' (%s)' % sgn(d['ds'], '%.1f')
t = [r'\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{3pt}',
     r'\caption{Run 81556 (high rate) against run 80908 (low rate) for the K$^0_S$ signal distributions. Mean of the binned distribution in the data of run 80908; shift of the mean from run 80908 to run 81556 with its distance from zero in standard deviations; $\chi^2$/ndf between the shares per bin of the two runs; last two columns: $\chi^2$/ndf of the bin-by-bin ratio of the two runs in the embedding against the same ratio in data. Values outside the histogram range are counted in the first or last bin, so a mean is that of the truncated distribution. $^{*}$: probability below $10^{-3}$. $^{L}$: decimal logarithm of the quantity. Statistical errors; errors of the weights not included. K$^0_S$ with $|y|<\zuYCut$. \texttt{logs/p7h/cmp\_y05.txt} (\texttt{KVM}, \texttt{KVR}, \texttt{KVRR} lines).}\label{tab:p7eruns}',
     r'\resizebox{\textwidth}{!}{\begin{tabular}{l|r|rrr|rrr|rr}\toprule', r' & mean, & \multicolumn{3}{c|}{shift of the mean, 81556 $-$ 80908 ($\sigma$)} & \multicolumn{3}{c|}{$\chi^2$/ndf, 81556 against 80908} & \multicolumn{2}{c}{ratio against data}\\',
     r'variable & data 80908 & data & single K$^0_S$ & PYTHIA K$^0_S$ & data & single & PYTHIA & single & PYTHIA\\']
for g, gt in GRP:
    t += [r'\midrule\multicolumn{10}{l}{\emph{%s}}\\' % gt]
    for v in VARS:
        if VL[v][2] != g: continue
        m0 = A['M'][(v, LO, 'data')]
        t += [lab(v) + ' & ' + (r'\ensuremath{-}' if m0[0] < 0 else '') + ('%%.%df' % min(nde(m0[1]), 3)) % abs(m0[0]) + ' & ' + ' & '.join(sh(A['R'][(v, ty)]) for ty in ('data', 'ksw', 'pyks')) + ' & ' + ' & '.join(cc(A['R'][(v, ty)]) for ty in ('data', 'ksw', 'pyks')) + ' & ' + ' & '.join(cc(A['RR'][(v, ty)]) for ty in ('ksw', 'pyks')) + r'\\']
t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, 'tab_p7eruns.tex'), 'w').write('\n'.join(t) + '\n')
# ---------------- MDC2 simulation as a further sample (logs/p7f) ----------------
s4 = rd('same4.txt', LF); assert len(s4) == 8 and all(l.endswith(' yes') for l in s4), s4
go5 = rd('kvgo5.txt', LF); assert any(l.startswith('KVGO5 DONE') for l in go5) and 'KVGO5 figures 5 | error lines 0' in go5
for X, Y in ((A0, A60), (C0, C60)):  # without the rapidity cut: the lines of data and embedding are those of logs/p7e
    for kk in ('S', 'R', 'RR', 'M', 'N', 'E'):
        for key in X[kk]: assert Y[kk][key] == X[kk][key], (kk, key)
    assert len(Y['S']) == 360 and len(Y['M']) == 420 and len(Y['R']) == 150 and len(Y['RR']) == 120
    for v in VARS0:
        assert Y['M'][(v, LO, 'mdc')] == Y['M'][(v, HI, 'mdc')]  # one sample under both run numbers
        for r in RUNS: assert abs(sum(x[2]['mdc'][0] for x in Y['B'][(v, r)]) - 1) < 1e-3
mg = rd('kvmgo.txt', LF); assert any(l.startswith('KVMGO DONE') for l in mg) and any(l.endswith('| error lines 0') for l in mg)
ms = [re.match(r'KVMGO sum files (\d+) \| candidates (\d+) \| mass and pT (\d+) \| crossing 0 (\d+) \| z_PV (\d+) \| skim cuts (\d+) \| production cuts (\d+) \| MVTX (\d+)', l) for l in mg]; ms = [int(x) for x in [m for m in ms if m][0].groups()]
mf = [re.match(r'KVMGO files in the directory (\d+), used (\d+)', l) for l in mg]; mf = [int(x) for x in [m for m in mf if m][0].groups()]; assert mf[1] == ms[0] and ms[2] == ms[3]
mv = [0, 0, 0, 0]
for l in mg:
    m = re.match(r'KMCS \S+ after the production cuts, smaller MVTX hit count of the two daughters 0 / 1 / 2 / 3: (\d+) (\d+) (\d+) (\d+)', l)
    if m: mv = [a + int(b) for a, b in zip(mv, m.groups())]
assert sum(mv) == ms[6] and mv[2] + mv[3] == ms[7] and all(A60['N'][('mdc', r)][0] == ms[7] for r in RUNS) and A['Y'][('mdc', LO)][0] == ms[7], (mv, ms)
assert any(l.startswith('KVMGO e_mdc.root entries %d ' % ms[6]) for l in rd('kvmgo_first.txt', LF))  # the first pass (kvm.C) = the candidates before the MVTX requirement
hh = [0, 0, 0]
for l in rd('kvhgo.txt', LF):
    m = re.match(r'KVH \S+ smaller MVTX hits (\d) \| smaller INTT hits 0\.\.4: (\d+) (\d+) (\d+) (\d+) (\d+)', l)
    if m: q = [int(x) for x in m.groups()]; hh[0] += sum(q[1:]); hh[1] += sum(q[1:]) if q[0] < 2 else 0; hh[2] += q[1]
assert hh[0] > 10000 and hh[1] == 0, hh
with open(os.path.join(NOTE, 'scripts', 'p7h', 'kvf10.C')) as fh: cen = re.search(r'CEN\[NS\] = \{0\.495, 0\.498, 0\.498, ([\d.]+)\}', fh.read()).group(1)
setn('zuMdFiles', mf[1]); setn('zuMdFilesAll', mf[0]); setn('zuMdCandAll', '%.1f' % (ms[1] / 1e6)); setn('zuMdSelNoSi', ms[6]); setn('zuMdSel', ms[7]); setn('zuMdNoMvtxPct', '%.0f' % (100. * (mv[0] + mv[1]) / ms[6]))
setn('zuHitCand', hh[0]); setn('zuHitInttZeroPct', '%.1f' % (100. * hh[2] / hh[0])); setn('zuMdCen', '%.1f' % (1000 * float(cen)))
setn('zuMdSig', '%.0f%s%.0f' % (A6['N'][('mdc', LO)][1], PM, A6['N'][('mdc', LO)][2])); setn('zuMdSigAlt', '%.0f' % C6['N'][('mdc', LO)][1])
def cls6(P, t):
    both = [v for v in VARS if all(P['S'][(v, r, t)]['prob'] < PTH for r in RUNS)]; none = [v for v in VARS if all(P['S'][(v, r, t)]['prob'] >= PTH for r in RUNS)]
    return both, [v for v in VARS if v not in both and v not in none], none
for t, tg in (('mdc', 'Md'), ('mdcw', 'Mw')):
    b, o, n = cls6(A6, t); setn('zu%sBoth' % tg, len(b)); setn('zu%sOne' % tg, len(o)); setn('zu%sOneList' % tg, names(o)); setn('zu%sNone' % tg, len(n)); setn('zu%sNoneList' % tg, names(n))
    setn('zu%sAltChange' % tg, sum(1 for v in VARS for r in RUNS if (A6['S'][(v, r, t)]['prob'] < PTH) != (C6['S'][(v, r, t)]['prob'] < PTH)))
bM, oM, nM = cls6(A6, 'mdc'); bMw, oMw, nMw = cls6(A6, 'mdcw'); setn('zuMwFixedList', names([v for v in bM + oM if v in nMw]))
def gm6(v, r, t='mdc'): assert VL[v][1] == 1; return 10 ** A6['S'][(v, r, t)]['dm']
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    setn('zuMdChiFac' + tg, '%.1f' % gm6('tchi2', r)); setn('zuNdfDat' + tg, '%.1f' % A['M'][('tndf', r, 'data')][0]); setn('zuMdPtErr' + tg, '%.0f' % (100 * (1 - gm6('tpterr', r)))); setn('zuMdKptErr' + tg, '%.0f' % (100 * (1 - gm6('kpterr', r))))
    setn('zuMerrDat' + tg, '%.2f' % A['M'][('kmerr', r, 'data')][0]); setn('zuMdLerr' + tg, '%.0f' % (100 * (1 - gm6('lerr', r)))); setn('zuMdKip' + tg, '%.0f' % (100 * (1 - gm6('kip', r)))); setn('zuMdDira' + tg, '%.0f' % (100 * (1 - gm6('ldira', r))))
    setn('zuMdFdFac' + tg, '%.1f' % gm6('fdchi2', r)); setn('zuMdDcaSigFac' + tg, '%.1f' % gm6('dcasig', r)); setn('zuMdVtxChiFac' + tg, '%.1f' % gm6('lchi2', r)); setn('zuLxyDat' + tg, '%.2f' % A['M'][('lxy', r, 'data')][0])
    eo = frac(A0, 'eta', r, 'data', -1.5, -0.9)[0] + frac(A0, 'eta', r, 'data', 0.9, 1.5)[0]; setn('zuEtaOutDat' + tg, '%.0f' % (100 * eo))  # without the rapidity cut
    for P, tt in ((A, ''), (A60, 'No')): x = P['S'][('eta', r, 'mdc')]; setn('zuMdEtaChi%s%s' % (tt, tg), '%.0f/%d' % (x['chi2'], x['ndf']))
    assert A['S'][('eta', r, 'mdc')]['chi2'] < 0.05 * A60['S'][('eta', r, 'mdc')]['chi2']
    for v in ('tpterr', 'kpterr', 'lerr', 'kip', 'ldira'): assert gm6(v, r) < 1, v
_cf = sorted(gm6('tchi2', r) for r in RUNS); setn('zuMdChiFacMin', '%.1f' % _cf[0]); setn('zuMdChiFacMax', '%.1f' % _cf[1]); _er = sorted(100 * (1 - gm6(v, r)) for v in ('tpterr', 'kpterr', 'lerr') for r in RUNS); setn('zuMdErrMin', '%.0f' % _er[0]); setn('zuMdErrMax', '%.0f' % _er[-1])
assert A6['N'][('mdc', LO)][1] > 10 * max(A['N'][(s, r)][1] for s in ('ks', 'pyks') for r in RUNS) and A6['N'][('mdc', LO)][1] > max(A['N'][('data', r)][1] for r in RUNS)
setn('zuMdNdf', '%.1f' % A6['M'][('tndf', LO, 'mdc')][0]); setn('zuMdMerr', '%.2f' % A6['M'][('kmerr', LO, 'mdc')][0]); setn('zuMdNtv', '%.1f' % A6['M'][('ntv', LO, 'mdc')][0]); setn('zuMdNpv', '%.2f' % A6['M'][('npv', LO, 'mdc')][0])
setn('zuMdPt', '%.3f' % A6['M'][('pt', LO, 'mdc')][0]); setn('zuMdLxy', '%.2f' % A6['M'][('lxy', LO, 'mdc')][0]); setn('zuMdEtaOut', '%.0f' % (100 * (frac(A60, 'eta', LO, 'mdc', -1.5, -0.9)[0] + frac(A60, 'eta', LO, 'mdc', 0.9, 1.5)[0])))  # without the rapidity cut
# ---------------- second rapidity selection |y| < 1.0 (logs/p7h/cmp_y10*.txt; macros zw...) ----------------
setn('zwYCut', '%.1f' % 1.0)
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    setn('zwYKeepDat' + tg, B1['Y'][('data', r)][2]); setn('zwYPctDat' + tg, '%.0f' % (100. * B1['Y'][('data', r)][2] / B1['Y'][('data', r)][0]))
    setn('zwSigDat' + tg, '%.0f%s%.0f' % (B1['N'][('data', r)][1], PM, B1['N'][('data', r)][2])); setn('zwSigSi' + tg, '%.0f' % B1['N'][('ks', r)][1]); setn('zwSigPy' + tg, '%.0f' % B1['N'][('pyks', r)][1]); setn('zwNeffSi' + tg, '%.0f' % B1['E'][('ksw', r)])
    q = 10 ** (B1['M'][('tchi2', r, 'pyks')][0] - B1['M'][('tchi2', r, 'data')][0]); setn('zwChiLowPy' + tg, '%.0f' % (100 * (1 - q))); setn('zwMdChiFac' + tg, '%.1f' % 10 ** B1['S'][('tchi2', r, 'mdc')]['dm'])
    for v, tt in (('y', 'Y'), ('eta', 'Eta')):
        x = B1['S'][(v, r, 'mdc')]; setn('zwMd%sChi%s' % (tt, tg), '%.0f/%d' % (x['chi2'], x['ndf']))
    yo = frac(B1, 'y', r, 'data', -1.2, -0.6)[0] + frac(B1, 'y', r, 'data', 0.6, 1.2)[0]; setn('zwYOutDat' + tg, '%.0f' % (100 * yo))
    for v, tt in (('y', 'Y'), ('ty', 'Ty')):
        for t_, t2 in (('ksw', 'Si'), ('pyks', 'Py')):
            x = B1['S'][(v, r, t_)]; setn('zw%sChi%s%s' % (tt, t2, tg), '%.0f/%d' % (x['chi2'], x['ndf'])); x = A['S'][(v, r, t_)]; setn('zu%sChi%s%s' % (tt, t2, tg), '%.0f/%d' % (x['chi2'], x['ndf']))
setn('zwYKeepMd', B1['Y'][('mdc', LO)][2]); setn('zwSigMd', '%.0f%s%.0f' % (B1['N'][('mdc', LO)][1], PM, B1['N'][('mdc', LO)][2]))
setn('zwMdYOut', '%.0f' % (100 * (frac(B1, 'y', LO, 'mdc', -1.2, -0.6)[0] + frac(B1, 'y', LO, 'mdc', 0.6, 1.2)[0])))
for t, tg in (('ksw', 'Si'), ('pyks', 'Py'), ('pyksw', 'Pw'), ('mdc', 'Md'), ('mdcw', 'Mw')):
    b, o, n = cls(B1, t); setn('zw%sBoth' % tg, len(b)); setn('zw%sBothList' % tg, names(b)); setn('zw%sOne' % tg, len(o)); setn('zw%sOneList' % tg, names(o)); setn('zw%sNoneList' % tg, names(n))
    setn('zw%sAltChange' % tg, sum(1 for v in VARS for r in RUNS if (B1['S'][(v, r, t)]['prob'] < PTH) != (D1['S'][(v, r, t)]['prob'] < PTH)))
_bs, _os, _ns = cls(B1, 'ksw'); _bp, _op, _np = cls(B1, 'pyks'); _ag = [v for v in VARS if v in _ns and v in _np]; setn('zwAgree', len(_ag)); setn('zwAgreeList', names(_ag))
_dr = [v for v in VARS if B1['R'][(v, 'data')]['prob'] < PTH]; _da2 = [v for v in VARS if D1['R'][(v, 'data')]['prob'] < PTH]
setn('zwRunDat', len([v for v in _dr if v in _da2])); setn('zwRunDatList', names([v for v in _dr if v in _da2])); setn('zwRunDatOneList', names([v for v in VARS if (v in _dr) != (v in _da2)]))
for t, tg in (('ksw', 'Si'), ('pyks', 'Py')): setn('zwRun%sList' % tg, names([v for v in VARS if B1['R'][(v, t)]['prob'] < PTH]))
# ---------------- hit counts of the daughter tracks in the simulated samples (logs/p7h/hit_y*.txt, kvn.C; reference = PYTHIA embedding; macros zh...) ----------------
def parseh(fn):
    Hh = dict(M={}, S={}, R={}, B=collections.defaultdict(list), C={}, K=[])
    for l in rd(fn, LH):
        f = l.split()
        if f[0] == 'KHM': Hh['M'][(f[1], f[2], f[3])] = (float(f[5]), float(f[7]))
        elif f[0] == 'KHS':
            m = re.match(r'KHS (\S+) (\d+) (\S+) vs pyks chi2 (\S+) ndf (\S+) prob (\S+) maxpull (\S+) at (\S+) \| mean diff (\S+) \+- (\S+) \((\S+) sigma', l)
            Hh['S'][(m.group(1), m.group(2), m.group(3))] = dict(chi2=float(m.group(4)), ndf=int(m.group(5)), prob=float(m.group(6)), dm=float(m.group(9)), de=float(m.group(10)), ds=float(m.group(11)))
        elif f[0] == 'KHR':
            m = re.match(r'KHR (\S+) (\S+) 81556 vs 80908 chi2 (\S+) ndf (\S+) prob (\S+) maxpull (\S+) at (\S+) \| mean diff (\S+) \+- (\S+) \((\S+) sigma', l)
            Hh['R'][(m.group(1), m.group(2))] = dict(chi2=float(m.group(3)), ndf=int(m.group(4)), prob=float(m.group(5)), dm=float(m.group(8)), de=float(m.group(9)), ds=float(m.group(10)))
        elif f[0] == 'KHB':
            q = [x.split() for x in l.split(' | ')]; Hh['B'][(f[1], f[2])].append((float(f[3]), float(f[4]), {x[0]: (float(x[1]), float(x[2])) for x in q[1:]}))
        elif f[0] == 'KHC':
            m = re.match(r'KHC (\S+) (\d+) candidates (\d+) \| with a negative hit count: MVTX (\d+) INTT (\d+) TPC (\d+)$', l); Hh['C'][(SRC[m.group(1)], m.group(2))] = [int(x) for x in m.groups()[2:]]
        elif f[0] in ('KVF', 'KVY', 'KVN', 'KVW', 'KVE'): Hh['K'].append(l)
    return Hh
HVAR = [('nmvtx', 'MVTX'), ('nintt', 'INTT'), ('ntpc', 'TPC')]; HA = parseh('hit_y05.txt'); HB = parseh('hit_y10.txt'); HAalt = parseh('hit_y05_alt.txt')
for Hh, P in ((HA, A), (HB, B1)):
    assert len(Hh['M']) == 36 and len(Hh['S']) == 24 and len(Hh['R']) == 12 and len(Hh['C']) == 6, [len(Hh[k]) for k in 'MSRC']
    for key, c in Hh['C'].items(): assert c[0] == P['N'][key][0] and c[1:] == [0, 0, 0], (key, c)  # the candidates of the comparison above, all with hit counts
    for hv, _ in HVAR:
        assert Hh['M'][(hv, LO, 'mdc')] == Hh['M'][(hv, HI, 'mdc')]
        for r in RUNS:
            for ty in ('ksw', 'pyks', 'mdc'): assert abs(sum(x[2][ty][0] for x in Hh['B'][(hv, r)]) - 1) < 1e-3, (hv, r, ty)
klh = [l for r in RUNS for l in rd('lh_%s.log' % r, LH) if l.startswith('KLH ')]; assert len(klh) == 5 and not any('STOP' in l for l in klh), klh
_ent = 0
for l in klh:
    m = re.match(r'KLH (\S+) entries (\d+) \| non-zero entries, largest value:(.*)$', l); _ent += int(m.group(2)); q = [x.split() for x in m.group(3).split('|') if x.strip()]
    assert len(q) == 6 and all(x[1] == '0' and x[2] == '0' for x in q), l
setn('zhDataFiles', len(klh)); setn('zhDataEntries', '%.1f' % (_ent / 1e6))
def hshare(Hh, hv, r, ty, lo, hi): x = [d[ty][0] for a, b, d in Hh['B'][(hv, r)] if a >= lo - 1e-6 and b <= hi + 1e-6]; assert x; return sum(x)
def hm(Hh, hv, r, ty): return ('%.1f' if hv == 'ntpc' else '%.2f') % Hh['M'][(hv, r, ty)][0]
def hc(d): return ('%.0f' if d['chi2'] >= 100 else '%.1f') % d['chi2'] + '/%d' % d['ndf'] + (r'$^{*}$' if d['prob'] < PTH else '')
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{Hit counts of the K$^0_S$ daughter tracks in the simulated samples (both daughters of each signal K$^0_S$; no data, see text): mean number of hits and $\chi^2$/ndf of the distribution against that of the PYTHIA embedding of the same run (bins of Figs.~\ref{fig:p7ehit} and \ref{fig:p7fhit}; bins with fewer than eight effective entries pooled), and of run 81556 against run 80908 for the PYTHIA embedding. Single K$^0_S$: $p_T$-reweighted. The MDC2 sample is selected with at least two MVTX hits and 20 TPC hits per daughter. $^{*}$: probability below $10^{-3}$. Statistical errors. \texttt{logs/p7h/hit\_y05.txt}, \texttt{hit\_y10.txt} (\texttt{KHM}, \texttt{KHS}, \texttt{KHR} lines).}\label{tab:p7ehits}',
     r'\begin{tabular}{ll|rr|rr|r|rr|rr|r}\toprule', r' & & \multicolumn{5}{c|}{mean hits per track} & \multicolumn{4}{c|}{$\chi^2$/ndf against the PYTHIA embedding} & 81556 against\\',
     r' & & \multicolumn{2}{c|}{single K$^0_S$} & \multicolumn{2}{c|}{PYTHIA K$^0_S$} & MDC2 & \multicolumn{2}{c|}{single K$^0_S$} & \multicolumn{2}{c|}{MDC2} & 80908,\\', r'$|y|<$ & detector & 80908 & 81556 & 80908 & 81556 & & 80908 & 81556 & 80908 & 81556 & PYTHIA\\']
for Hh, yc in ((HA, '0.5'), (HB, '1.0')):
    t += [r'\midrule']
    for hv, hn in HVAR:
        t += [yc + ' & ' + hn + ' & ' + ' & '.join(hm(Hh, hv, r, ty) for ty in ('ksw', 'pyks') for r in RUNS) + ' & ' + hm(Hh, hv, LO, 'mdc') + ' & ' + ' & '.join(hc(Hh['S'][(hv, r, ty)]) for ty in ('ksw', 'mdc') for r in RUNS) + ' & ' + hc(Hh['R'][(hv, 'pyks')]) + r'\\']
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7ehits.tex'), 'w').write('\n'.join(t) + '\n')
for _r in RUNS:
    for _ty in ('pyks', 'ks', 'ksw'): assert abs(hshare(HA, 'nmvtx', _r, _ty, -0.5, 1.5)) < 1e-9 and abs(hshare(HB, 'nmvtx', _r, _ty, -0.5, 1.5)) < 1e-9  # no embedded daughter with fewer than two MVTX hits
setn('zhSiPmin', '%.2f' % min(HA['S'][(hv, r, 'ksw')]['prob'] for hv, _ in HVAR for r in RUNS)); setn('zhSiPminB', '%.2f' % min(HB['S'][(hv, r, 'ksw')]['prob'] for hv, _ in HVAR for r in RUNS))
assert min(HA['S'][(hv, r, 'ksw')]['prob'] for hv, _ in HVAR for r in RUNS) > 0.05 and all(HA['S'][(hv, r, 'mdc')]['prob'] < PTH for hv, _ in HVAR for r in RUNS)
setn('zhTpcMd', hm(HA, 'ntpc', LO, 'mdc')); setn('zhTpcPyLo', hm(HA, 'ntpc', LO, 'pyks')); setn('zhTpcPyHi', hm(HA, 'ntpc', HI, 'pyks')); setn('zhTpcDiffLo', '%.1f' % HA['S'][('ntpc', LO, 'mdc')]['dm']); setn('zhTpcDiffHi', '%.1f' % HA['S'][('ntpc', HI, 'mdc')]['dm'])
setn('zhTpcFullMd', '%.0f' % (100 * hshare(HA, 'ntpc', LO, 'mdc', 47.5, 48.5))); setn('zhTpcFullPyLo', '%.1f' % (100 * hshare(HA, 'ntpc', LO, 'pyks', 47.5, 48.5))); setn('zhTpcFullPyHi', '%.1f' % (100 * hshare(HA, 'ntpc', HI, 'pyks', 47.5, 48.5)))
for ty, tt in (('pyks', 'Py'), ('ksw', 'Si'), ('mdc', 'Md')):
    setn('zhMvtxThree%sLo' % tt, '%.0f' % (100 * hshare(HA, 'nmvtx', LO, ty, 2.5, 3.5))); setn('zhMvtxThree%sHi' % tt, '%.0f' % (100 * hshare(HA, 'nmvtx', HI, ty, 2.5, 3.5))); setn('zhInttTwo%sLo' % tt, '%.0f' % (100 * hshare(HA, 'nintt', LO, ty, 1.5, 2.5))); setn('zhInttTwo%sHi' % tt, '%.0f' % (100 * hshare(HA, 'nintt', HI, ty, 1.5, 2.5)))
x = HA['R'][('nmvtx', 'pyks')]; setn('zhMvtxRunPy', pme(x['dm'], x['de'], True)); setn('zhMvtxRunPySig', '%.1f' % abs(x['ds'])); setn('zhMvtxRunPyP', '%.1e' % x['prob']); setn('zhMvtxRunPyPalt', '%.1e' % HAalt['R'][('nmvtx', 'pyks')]['prob'])
setn('zhRunSiPmin', '%.2f' % min(HA['R'][(hv, 'ksw')]['prob'] for hv, _ in HVAR)); setn('zhRunPyPminRest', '%.2f' % min(HA['R'][(hv, 'pyks')]['prob'] for hv in ('nintt', 'ntpc')))
# redrawn rapidity figures (scripts/p7kv7.sh, kvf11.C: figure change only)
s7 = rd('same7.txt', os.path.join(NOTE, 'logs', 'p7i')); g8 = rd('kvgo8.txt', os.path.join(NOTE, 'logs', 'p7i'))
assert len(s7) == 4 and all(l.endswith(' yes') for l in s7) and any(l.startswith('KVGO8 DONE') for l in g8) and sum(1 for l in g8 if l.endswith(': differs')) == 2 and all('_rap.png' in l for l in g8 if l.endswith(': differs')), s7
# ---------------- TPC dead-channel treatment of the simulated samples (logs/p7j/deadmap.txt, scripts/p7kv8.sh; user 2026-12-27; macros zd...) ----------------
dm = rd('deadmap.txt', os.path.join(NOTE, 'logs', 'p7j'))
assert 'DMS joblog lines with TPC and (dead, hot, mask or badchan): 0' in dm  # job log of the MDC2-conditions simulation: no TPC dead / hot map
_jl = [l for l in dm if l.startswith('DMS joblog line ')]; assert len(_jl) == 1 and 'INTT_HotMap' in _jl[0], _jl
assert any(l.startswith('DMS macro line 316:') and 'TPC_Cells();' in l for l in dm)
NPADMOD = (24 * 6 * 256, 24 * 8 * 256, 24 * 12 * 256)  # NOMINAL pads of the three TPC module rings: 24 sectors x 6 / 8 / 12 front-end cards x 256 channels (159,744 in total); not read from a log
DMD = {}
for r, tg in ((LO, 'Lo'), (HI, 'Hi')):
    _m = [x for x in (re.match(r'DMM %s pads (\d+) distinct (\d+) md5 \S+ layers 7-54 R1 (\d+) R2 (\d+) R3 (\d+)$' % r, l) for l in dm) if x]; assert len(_m) == 1, r
    _n, _d, _a, _b, _c = [int(x) for x in _m[0].groups()]; assert _n == _d == _a + _b + _c
    for _s in ('ks', 'pyks'): assert 'DME %s %s chunks 80 TPC dead pads %d' % (_s, r, _n) in dm and sum(1 for l in dm if l.startswith('DME %s %s ' % (_s, r))) == 1, (_s, r)  # every chunk used this list
    _loss = 16. * sum(x / float(y) for x, y in zip((_a, _b, _c), NPADMOD)); DMD[r] = (_n, _loss)  # 16 pad rows per ring; one hit lost per dead pad crossed, tracks uniform over the pads of a ring
    setn('zdDead' + tg, _n); setn('zdDeadPct' + tg, '%.0f' % (100. * _n / sum(NPADMOD))); setn('zdLoss' + tg, '%.1f' % _loss)
setn('zdPadsNom', sum(NPADMOD)); setn('zdDeadRatio', '%.2f' % (DMD[HI][0] / float(DMD[LO][0])))
_obs = {r: HA['S'][('ntpc', r, 'mdc')]['dm'] for r in RUNS}
assert all(0.5 * _obs[r] < DMD[r][1] < _obs[r] for r in RUNS), (_obs, DMD)  # text: the estimate is more than half of the observed difference and below it, in both runs
assert DMD[HI][0] < 0.75 * DMD[LO][0] and HA['R'][('ntpc', 'pyks')]['prob'] > 0.05 and HA['R'][('ntpc', 'ksw')]['prob'] > 0.05  # text: fewer dead pads in 81556, same TPC hit count in the embeddings
# figure captions: the variables of each page, in the order of the log (= kvb2.h)
s3 = rd('same3.txt'); assert len(s3) == 3 and all(l.endswith(' yes') for l in s3), s3  # the kv5 pass (kvf5.C, adds the two data-overlay figures) gives the same text output
assert any(l.startswith('KVGO3 DONE') for l in rd('kvgo5.txt'))
for i, tg in enumerate(('DatA', 'DatB')): setn('zuFig' + tg, ', '.join(nm(v) + (' (log)' if VL[v][1] else '') for v in A['order'][16 * i:16 * i + 16]))
for i, tg in enumerate(('Kin', 'Trk', 'Vtx', 'CutOne', 'CutTwo', 'Rap')): setn('zuFig' + tg, ', '.join(nm(v) + (' (log)' if VL[v][1] else '') for v in A['order'][6 * i:6 * i + 6]))
other = ''.join(open(f).read() for f in glob.glob(os.path.join(TB, 'numbers*.tex')) if not f.endswith('numbers_p7e.tex'))
for k in num: assert ('newcommand{\\%s}' % k) not in other, k
open(os.path.join(TB, 'numbers_p7e.tex'), 'w').write(''.join('\\newcommand{\\%s}{%s}\n' % (k, v) for k, v in num.items()))
print('MKP7E wrote %d macros, tables tab_p7evars tab_p7eruns' % len(num))
