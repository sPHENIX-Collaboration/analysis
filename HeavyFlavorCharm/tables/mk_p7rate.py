#!/usr/bin/env python3
# [hf-dplus-note] mk_p7rate.py (2026-12-22): tables + numbers of Sec. p7rate (ana.591/2026p007 rate study, low-rate main sample)
# from logs/p7/ (collected by scripts/p7logs6.sh: D+- yield chain on merge parts 1-6; scripts/p7probes.sh: D0 and D* rate probes; scripts/p7emb8.sh: embedding in the current setup; scripts/p7emb8b.sh: mass peak versus pT, data against embedding; scripts/p7ksm.sh: K0S mass peak in data; scripts/p7tilt.sh: survey-position map test of run 80908; scripts/p7tilt3.sh: the three runs with survey-position maps (current embedding pass; block scripts/mk_p7embcore.py)). Writes analysis_note/tables/{numbers_p7rate.tex, tab_p7*.tex}.
# Run groups: by nvx/evt of logs/p7/dp9b.txt (vertex-count sample of vcnt_runs_v2.txt); high rate = nvx/evt >= 17.
import math, os, re
B = os.path.dirname(os.path.abspath(__file__)); NOTE = os.path.join(B, '..'); LG = os.path.join(NOTE, 'logs', 'p7'); TB = os.path.join(NOTE, 'analysis_note', 'tables')
def rd(f): return open(os.path.join(LG, f)).read().splitlines()
PM = r'\ensuremath{\pm}'
num = {}
SFX = ''   # macro-name suffix, set by the embedding passes
def setn(k, v):
    k = k + SFX
    assert re.fullmatch('[A-Za-z]+', k), k
    assert k not in num, k
    num[k] = str(v)
def wmean(vals):
    w = [1 / e ** 2 for _, e in vals]; m = sum(a * b[0] for a, b in zip(w, vals)) / sum(w); return m, 1 / math.sqrt(sum(w))
GR = [(0, 10), (10, 13), (13, 17), (17, 1e9)]; GL = [r'$<10$', r'10--13', r'13--17', r'$\geq17$']

# ---- per-run inputs (dp9b: one-vertex class, per-run fit with fixed mu/sigma) ----
R = {}
for l in rd('dp9b.txt'):
    if l.startswith('DP9 all'):
        m = re.search(r'entries (\d+) \| N ([\d.]+) \+- ([\d.]+) \| mu ([\d.]+) sigma ([\d.]+)', l); allfit = [float(x) for x in m.groups()]
    if '|' not in l or not l[0].isdigit(): continue
    f = [x.split() for x in l.split('|')]; r = int(f[0][0])
    R[r] = dict(ev=float(f[1][0]), nvx=float(f[2][0]), nvx1=float(f[2][1]), ent=float(f[3][0]), N=float(f[4][0]), eN=float(f[4][1]), y=float(f[5][0]), ey=float(f[5][1]))
runs = sorted(R); HI = [r for r in runs if R[r]['nvx'] >= 17]; LO = [r for r in runs if R[r]['nvx'] < 17]
assert len(runs) == 30 and len(HI) == 9, (len(runs), len(HI))
lo_list = [int(x) for x in rd('dp8lo_runs.txt') if x.strip()]
assert sorted(lo_list) == LO, 'dp8lo run list differs from the nvx<17 selection'
def grp(vals):  # vals: {run: (y, ey)} -> group means, hi/lo, chi2
    g = [wmean([vals[r] for r in runs if a <= R[r]['nvx'] < b]) for a, b in GR]
    lo = wmean([vals[r] for r in LO]); hi = wmean([vals[r] for r in HI]); q = hi[0] / lo[0]; eq = q * math.hypot(lo[1] / lo[0], hi[1] / hi[0])
    m, _ = wmean(list(vals.values())); c2 = sum(((vals[r][0] - m) / vals[r][1]) ** 2 for r in runs)
    return g, (q, eq, (lo[0] - hi[0]) / math.hypot(lo[1], hi[1])), c2
# sample vertex counts of the split-vertex study (200 segments per run): events, nvx, nvx1, merged single crossings (0.5, 1, 2, 3 cm)
S = {}
for l in rd('dvs_s.txt'):
    p = l.split('|'); f = p[0].split(); r = int(f[1]); a = S.setdefault(r, [0] * 7)
    for i, v in enumerate([int(x) for x in f[3:6]] + [int(x) for x in p[1].split()]): a[i] += v
assert sorted(S) == runs
nseg = len(rd('dvs_s.txt'))
E = {}  # dp9c: classes E0, E1, E2
for l in rd('dp9c.txt'):
    f = l.split()
    if len(f) == 7 and f[2] != 'all': E.setdefault(f[1], {})[int(f[2])] = (float(f[5]), max(float(f[6]), 1.0))
M = {}  # dvsfit: merged classes
for l in rd('dvsfit.txt'):
    f = l.split()
    if f[2] != 'all': M.setdefault(f[1], {})[int(f[2])] = (float(f[4]), max(float(f[5]), 1.0))
K = {}; Kall = {}
for l in rd('ksfit2.txt'):
    f = l.split()
    if f[2] == 'all': Kall[f[1]] = [float(f[4]), float(f[5]), float(f[7]), float(f[9])]
    else: K.setdefault(f[1], {})[int(f[2])] = (float(f[4]), max(float(f[5]), 1.0))
# K0S per-run yields with free mean and width (ksfit3.C; logs/p7c/ksfree.txt, collected by scripts/p7ksc.sh) replace the fixed-width ones of ksfit2.txt,
# which stay in KF for the comparison column: the peak is wider in the high-rate runs, so the all-run width loses part of their yield.
KF = K; K = {}; KW = {}
for l in open(os.path.join(NOTE, 'logs', 'p7c', 'ksfree.txt')).read().splitlines():
    f = l.split()
    if f[0] != 'KSFREE': continue
    assert f[16] == '1', 'free-width K0S fit not usable: ' + l
    assert abs(float(f[18]) - KF[f[1]][int(f[2])][0]) < 0.06, 'fixed-width yield of ksfit3.C differs from ksfit2.txt: ' + l
    K.setdefault(f[1], {})[int(f[2])] = (float(f[4]), max(float(f[5]), 1.0)); KW.setdefault(f[1], {})[int(f[2])] = (float(f[10]), float(f[11]))
assert sorted(K) == sorted(KF) and all(sorted(K[k]) == sorted(KF[k]) for k in K)

# ---- group table of D+- per vertex ----
rowsG = []
vA = {r: (R[r]['y'], R[r]['ey']) for r in runs}; gA = grp(vA); rowsG.append(('A', gA))
def pervtx(d, col):  # N / (events x sample vertices per event), x1e8
    return {r: (d[r][0] / (R[r]['ev'] * S[r][col] / S[r][0]) * 1e8, d[r][1] / (R[r]['ev'] * S[r][col] / S[r][0]) * 1e8) for r in runs}
gB = grp(pervtx(M['E0m1'], 4)); rowsG.append(('B', gB))
vC = pervtx(E['E1'], 1); gC = grp(vC); rowsG.append(('C', gC))
def kscorr(key, pw, KK=None):
    KK = KK or K; kl = sum(KK[key][r][0] for r in LO) / sum(S[r][1] for r in LO)
    return {r: (vC[r][0] / ((KK[key][r][0] / S[r][1]) / kl) ** pw, vC[r][1] / ((KK[key][r][0] / S[r][1]) / kl) ** pw) for r in runs}
gD = grp(kscorr('E1_DS', 1.0)); rowsG.append(('D', gD)); gF = grp(kscorr('E1_DS', 1.5)); rowsG.append(('E', gF)); gAll = grp(kscorr('E1_DA', 1.5))
# D+- headline values from the summed histograms with free mean and width, per-run fixed-width values as cross-check, and tab_p7groups
exec(compile(open(os.path.join(B, 'mk_p7dpf_block.py')).read(), 'mk_p7dpf_block.py', 'exec'), globals())
mr = [grp(pervtx(M[k], c))[1][0] for k, c in (('E0m0.5', 3), ('E0m1', 4), ('E0m2', 5), ('E0m3', 6))]
setn('zrMergeMin', '%.2f' % min(mr)); setn('zrMergeMax', '%.2f' % max(mr))
tot = [sum(S[r][i] for r in runs) for i in range(7)]
setn('zrMergeExA', '%.1f' % (100 * (tot[3] / tot[2] - 1))); setn('zrMergeExD', '%.1f' % (100 * (tot[6] / tot[2] - 1))); setn('zrSampSeg', nseg); setn('zrSampEv', '%.2f' % (tot[0] / 1e6))
def frac(d1, d2): return ' / '.join('%.3f' % (sum(d1[r][0] for r in runs if a <= R[r]['nvx'] < b) / sum(d2[r][0] for r in runs if a <= R[r]['nvx'] < b)) for a, b in GR)
setn('zrFracD', frac(E['E0'], E['E1'])); setn('zrFracK', frac(K['E0_DA'], K['E1_DA']))
setn('zrAllN', '%.0f%s%.0f' % (allfit[1], PM, allfit[2])); setn('zrAllMu', '%.1f' % allfit[3]); setn('zrAllSig', '%.1f' % allfit[4])

# constant and linear fit of row A vs vertices per event; spread inside the low- and high-rate groups
_m, _em = wmean(list(vA.values())); setn('zrConstA', '%.1f%s%.1f' % (_m, PM, _em))
_w = {r: 1 / vA[r][1] ** 2 for r in runs}; _sw = sum(_w.values()); _sx = sum(_w[r] * R[r]['nvx'] for r in runs); _sy = sum(_w[r] * vA[r][0] for r in runs)
_sxx = sum(_w[r] * R[r]['nvx'] ** 2 for r in runs); _sxy = sum(_w[r] * R[r]['nvx'] * vA[r][0] for r in runs); _dd = _sw * _sxx - _sx ** 2
_sl = (_sw * _sxy - _sx * _sy) / _dd; _ic = (_sxx * _sy - _sx * _sxy) / _dd; _c2 = sum(_w[r] * (vA[r][0] - _ic - _sl * R[r]['nvx']) ** 2 for r in runs)
setn('zrSlopeA', '\\ensuremath{%.2f\\pm%.2f}' % (_sl, math.sqrt(_sw / _dd))); setn('zrChiLinA', '%.0f' % _c2); setn('zrSlopeSigA', '%.1f' % (abs(_sl) / math.sqrt(_sw / _dd)))
for _nm, _rs in (('Lo', LO), ('Hi', HI)):
    _mm, _ = wmean([vA[r] for r in _rs]); setn('zrChiIn' + _nm, '%.0f/%d' % (sum(((vA[r][0] - _mm) / vA[r][1]) ** 2 for r in _rs), len(_rs) - 1))
def _lin(rs):
    w = {r: 1 / vA[r][1] ** 2 for r in rs}; sw = sum(w.values()); sx = sum(w[r] * R[r]['nvx'] for r in rs); sy = sum(w[r] * vA[r][0] for r in rs)
    sxx = sum(w[r] * R[r]['nvx'] ** 2 for r in rs); sxy = sum(w[r] * R[r]['nvx'] * vA[r][0] for r in rs); dd = sw * sxx - sx ** 2
    return (sw * sxy - sx * sy) / dd, math.sqrt(sw / dd)
_sll = _lin(LO); assert abs(_lin(runs)[0] - _sl) < 1e-9
setn('zrSlopeLo', '\\ensuremath{%.2f\\pm%.2f}' % (_sll[0], _sll[1])); setn('zrSlopeLoSig', '%.1f' % (abs(_sll[0]) / _sll[1]))
# cross-check of the two vertex-count samples (vcnt_runs_v2 vs the 200-segment split-vertex sample)
_dv = [(S[r][1] / S[r][0]) / R[r]['nvx'] - 1 for r in runs]; _dv1 = [(S[r][2] / S[r][0]) / R[r]['nvx1'] - 1 for r in runs]
setn('zrVcDvsMax', '%.1f' % (100 * max(abs(x) for x in _dv))); setn('zrVcDvsMaxOne', '%.1f' % (100 * max(abs(x) for x in _dv1)))
setn('zrNvxLoMax', '%.1f' % max(R[r]['nvx'] for r in LO)); setn('zrNvxHiMin', '%.1f' % min(R[r]['nvx'] for r in HI))

# ---- per-run table ----
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{Per run: events processed by the KFParticle production (millions), crossing-1..359 vertices per event ($n_{\rm vx}$: $\geq$2 tracks, $|z|<10$~cm; $n_{\rm vx1}$: those alone in their crossing; vertex-count sample of \fpath{logs/p7/vcnt_runs_v2.txt}), \Dpm\ yield of the one-vertex class at 1.5--10 GeV/$c$ (fit with mean and width fixed to the all-run fit) and yield per single-vertex-crossing vertex. Last column: sample (L = low-rate main sample, H = high-rate cross-check). \fpath{dp9.C}, \fpath{logs/p7/dp9b.txt}.}\label{tab:p7runs}',
     r'\begin{tabular}{r|r|rr|r|r|c}\toprule', r'run & events (M) & $n_{\rm vx}$/evt & $n_{\rm vx1}$/evt & $N_D$ & $N_D/(N_{\rm ev}n_{\rm vx1})$ ($10^{-8}$) & \\\midrule']
for r in runs:
    x = R[r]; t.append('%d & %.2f & %.2f & %.2f & %.1f%s%.1f & %.1f%s%.1f & %s' % (r, x['ev'] / 1e6, x['nvx'], x['nvx1'], x['N'], PM, x['eN'], x['y'], PM, x['ey'], 'H' if r in HI else 'L') + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7runs.tex'), 'w').write('\n'.join(t) + '\n')

# ---- K0S table ----
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{K$^0_S$ per crossing-1..359 vertex ($10^{-3}$) in the four run groups of Tab.~\ref{tab:p7groups} (weighted means of per-run values; 200 segments per run), K$^0_S$ $p_T$ 0.5--3 GeV/$c$, both daughters in one crossing 1--359, $|z_{\rm PV}|<10$~cm, no one-vertex requirement. Skim: the production and skim cuts of X.~Dong only. D-like: in addition vertex $\chi^2$/ndf $<10$, pair DCA $<150\,\mu$m, both daughters $p_T>0.5$~GeV/$c$ and 3D PV-DCA $>100\,\mu$m. Skim cuts: DIRA $>0.995$, $L_{xy}>0.5$~cm, pair DCA $<0.2$~cm, both daughters $|{\rm DCA}_{xy}|>0.02$~cm. Split in transverse decay length $L_{xy}$. Gaussian + quadratic fits of each run with free mean and width (\fpath{ksrate2.C}, \fpath{scripts/p7c/ksfit3.C}, \fpath{logs/p7c/ksfree.txt}). Last column: high/low from fits of the same histograms with mean and width fixed to the all-run fit of the row (\fpath{ksfit.C}, \fpath{logs/p7/ksfit2.txt}). Statistical errors only.}\label{tab:p7ks}',
     r'\resizebox{\textwidth}{!}{\begin{tabular}{ll|rrrr|r|r|r}\toprule', r'cuts & $L_{xy}$ & ' + ' & '.join(GL) + r' & high/low & $\chi^2$/29 & high/low, fixed width\\\midrule']
ksr = {}; ksrF = {}
for cn, ck in (('skim', 'L'), ('D-like', 'D')):
    for ln, lk in (('all ($>0.5$ cm)', 'A'), ('0.5--2 cm', 'S'), (r'$\geq2$ cm', 'G')):
        key = 'E1_' + ck + lk; g, q, c2 = grp({r: (K[key][r][0] / S[r][1] * 1e3, K[key][r][1] / S[r][1] * 1e3) for r in runs}); ksr[ck + lk] = q
        _qf = grp({r: (KF[key][r][0] / S[r][1] * 1e3, KF[key][r][1] / S[r][1] * 1e3) for r in runs})[1]; ksrF[ck + lk] = _qf
        t.append('%s & %s & ' % (cn, ln) + ' & '.join('%.3f%s%.3f' % (a, PM, b) for a, b in g) + ' & %.3f%s%.3f & %.0f & %.3f%s%.3f' % (q[0], PM, q[1], c2, _qf[0], PM, _qf[1]) + r'\\')
t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, 'tab_p7ks.tex'), 'w').write('\n'.join(t) + '\n')
for k, nm in (('LA', 'zrKsLA'), ('LS', 'zrKsLS'), ('DA', 'zrKsDA'), ('DS', 'zrKsDS'), ('DG', 'zrKsDG')): setn(nm, '%.3f%s%.3f' % (ksr[k][0], PM, ksr[k][1]))
for k, nm in (('LA', 'zrKsLAFix'), ('DA', 'zrKsDAFix'), ('DS', 'zrKsDSFix')): setn(nm, '%.3f%s%.3f' % (ksrF[k][0], PM, ksrF[k][1]))
_wl = wmean([KW['E1_LA'][r] for r in LO]); _wh = wmean([KW['E1_LA'][r] for r in HI]); setn('zrKsWidLo', '%.2f' % _wl[0]); setn('zrKsWidHi', '%.2f' % _wh[0]); setn('zrKsWidGain', '%.0f' % (100 * (_wh[0] / _wl[0] - 1)))
setn('zrKsWidMin', '%.2f' % min(KW['E1_LA'][r][0] for r in runs)); setn('zrKsWidMax', '%.2f' % max(KW['E1_LA'][r][0] for r in runs))
setn('zrKsFreeHiInv', '%+.1f' % (100 * (sum(KF['E1_LA'][r][0] for r in HI) / sum(K['E1_LA'][r][0] for r in HI) - 1))); setn('zrKsFreeLoInv', '%+.1f' % (100 * (sum(KF['E1_LA'][r][0] for r in LO) / sum(K['E1_LA'][r][0] for r in LO) - 1)))
setn('zrKsN', '%.0f' % (Kall['E1_LA'][0] / 1e3)); setn('zrKsMu', '%.1f' % (1e3 * Kall['E1_LA'][2])); setn('zrKsSig', '%.1f' % (1e3 * Kall['E1_LA'][3]))
setn('zrKsFracS', '%.0f' % (100 * Kall['E1_LS'][0] / Kall['E1_LA'][0])); setn('zrKsFracDS', '%.0f' % (100 * Kall['E1_DS'][0] / Kall['E1_DA'][0]))

# ---- embedding, earlier setup (emb8n591: maps built with one fixed drift velocity, shift +15); macros *Old, table file not input ----
EF = {}
for l in rd('effcmp.txt'):
    f = l.split(' | '); tag = f[0].split()[1]; m = re.search(r'all\s+(\d+)/\s*(\d+) = ([\d.]+) \+- ([\d.]+)', f[2]); x = re.search(r'x1-359 ([\d.]+) \+- ([\d.]+)', f[4])
    EF.setdefault(tag, []).append((f[1].strip(), int(m.group(1)), int(m.group(2)), float(x.group(1)), float(x.group(2))))
assert len(EF['n81556']) == 4 and len(EF['n80908']) == 4
def be(m, n): return m / n, math.sqrt(m * (n - m) / n) / n
lab = ['all generated', 'host vertex', r'host vertex, $|y|<1$', r'host vertex, $|y|<1$, daughters accepted']
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}',
     r'\caption{\Dpm\ embedding efficiency (truth-matched candidates after the production KFParticle cuts / generated D) in run 81556 (high rate) and run 80908 (low rate), 20 chunks of 250 events each, TPC time shift $+15$, TrkEmbedding package distortion maps, ana.591/2026p007 production macros (\fpath{job_emb8s1221.sh}); four denominators (host vertex: the event has a usable host data vertex for the generated D; daughters accepted: all three with $p_T>0.2$~GeV/$c$ and $|\eta|<1.1$); last row: crossings 1--359 only (errors from the log). \fpath{effcmp.C}, \fpath{logs/p7/effcmp.txt}. Binomial errors.}\label{tab:p7embold}',
     r'\begin{tabular}{l|rr|rr|r}\toprule', r'denominator & \multicolumn{2}{c|}{run 81556} & \multicolumn{2}{c|}{run 80908} & ratio\\\midrule']
for i in range(4):
    a = EF['n81556'][i]; b = EF['n80908'][i]; ea = be(a[1], a[2]); eb = be(b[1], b[2]); q = ea[0] / eb[0]; eq = q * math.hypot(ea[1] / ea[0], eb[1] / eb[0])
    t.append('%s & %d/%d & %.2f%s%.2f\\%% & %d/%d & %.2f%s%.2f\\%% & %.2f%s%.2f' % (lab[i], a[1], a[2], 100 * ea[0], PM, 100 * ea[1], b[1], b[2], 100 * eb[0], PM, 100 * eb[1], q, PM, eq) + r'\\')
    if i == 0: setn('zrEffAllHiOld', '%.2f%s%.2f' % (100 * ea[0], PM, 100 * ea[1])); setn('zrEffAllLoOld', '%.2f%s%.2f' % (100 * eb[0], PM, 100 * eb[1])); setn('zrEffAllRatOld', '%.2f%s%.2f' % (q, PM, eq))
    if i == 1: setn('zrVokHiOld', '%.0f' % (100 * a[2] / EF['n81556'][0][2])); setn('zrVokLoOld', '%.0f' % (100 * b[2] / EF['n80908'][0][2]))
    if i == 2: setn('zrEffHiOld', '%.2f%s%.2f' % (100 * ea[0], PM, 100 * ea[1])); setn('zrEffLoOld', '%.2f%s%.2f' % (100 * eb[0], PM, 100 * eb[1])); setn('zrEffRatOld', '%.2f%s%.2f' % (q, PM, eq))
a = EF['n81556'][2]; b = EF['n80908'][2]; q = a[3] / b[3]
t.append(r'\midrule host vertex, $|y|<1$, crossings 1--359 & & %.2f%s%.2f\%% & & %.2f%s%.2f\%% & %.2f%s%.2f' % (100 * a[3], PM, 100 * a[4], 100 * b[3], PM, 100 * b[4], q, PM, q * math.hypot(a[4] / a[3], b[4] / b[3])) + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7embold.tex'), 'w').write('\n'.join(t) + '\n')
TQ = {}
for l in rd('tq.txt'):
    f = l.split(); tag = f[1]
    if f[2] == 'emb' and 'pt>=0.5&&pt<6' in l: m = re.search(r'N\s+(\d+) \| chi2/ndf<5 ([\d.]+) \+- ([\d.]+) \| in-vertex ([\d.]+) \+- ([\d.]+)', l); TQ[tag + 'e'] = [float(x) for x in m.groups()]
    if f[2] == 'data': m = re.search(r'N (\d+) \| chi2/ndf<5 ([\d.]+) \| in-vertex ([\d.]+) \| per event ([\d.]+)', l); TQ[tag + 'd'] = [float(x) for x in m.groups()]
setn('zrTqEmbHiOld', '%.3f' % TQ['n81556e'][1]); setn('zrTqEmbLoOld', '%.3f' % TQ['n80908e'][1]); setn('zrTqEmbRatOld', '%.3f' % (TQ['n81556e'][1] / TQ['n80908e'][1]))
setn('zrTqDatHiOld', '%.3f' % TQ['n81556d'][1]); setn('zrTqDatLoOld', '%.3f' % TQ['n80908d'][1]); setn('zrTqDatRatOld', '%.3f' % (TQ['n81556d'][1] / TQ['n80908d'][1]))
setn('zrTqVtxEmbRatOld', '%.2f' % (TQ['n81556e'][3] / TQ['n80908e'][3])); setn('zrTqVtxDatRatOld', '%.2f' % (TQ['n81556d'][2] / TQ['n80908d'][2]))
setn('zrTqNembOld', '%.0f' % TQ['n81556e'][0]); setn('zrTqTrkHiOld', '%.0f' % TQ['n81556d'][3]); setn('zrTqTrkLoOld', '%.0f' % TQ['n80908d'][3])
BS = {}
for l in rd('bsp2.txt'):
    m = re.match(r'BSP2 (\S+)\s+all\s+(\S+)\s+N\s+(\d+) mean ([-+\d.]+) \+- ([\d.]+)', l)
    if m: BS[(m.group(1), m.group(2))] = (100 * float(m.group(4)), 100 * float(m.group(5)))
def bl(tag): return ', '.join('%s $%+.2f$%s%.2f' % ({'K-': 'K$^-$', 'K+': 'K$^+$', 'pi-': r'$\pi^-$', 'pi+': r'$\pi^+$'}[s], BS[(tag, s)][0], PM, BS[(tag, s)][1]) for s in ('K-', 'K+', 'pi-', 'pi+'))
setn('zrBiasHiOld', bl('n81556')); setn('zrBiasLoOld', bl('n80908'))
SH = {}; SE = {}
for l in rd('shift81556.txt'):
    m = re.search(r'R81556S(\d+) x1-359 TPC-seed minus own Si seed.*z<0 side mean ([-+\d.]+).*z>0 side mean ([-+\d.]+)', l)
    if m: SH[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    m = re.search(r'SHIFTEFF S(\d+) EFF crossing 1-359: N (\d+) matched ([\d.]+)', l)
    if m: SE[int(m.group(1))] = (int(m.group(2)), float(m.group(3)))
assert sorted(SH) == [7, 15, 23] and sorted(SE) == [7, 15, 23]
def zero(i):
    xs = [7, 15, 23]; ys = [SH[x][i] for x in xs]; mx = sum(xs) / 3; my = sum(ys) / 3; sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs); return mx - my / sl, abs(sl)
z0 = zero(0); z1 = zero(1)
setn('zrShZeroN', '%.1f' % z0[0]); setn('zrShZeroP', '%.1f' % z1[0]); setn('zrShSlope', '%.2f' % (0.5 * (z0[1] + z1[1])))
setn('zrShDz', '; '.join('shift %d: $%+.2f$ / $%+.2f$~cm, matched fraction %.2f' % (s, SH[s][0], SH[s][1], SE[s][1]) for s in (7, 15, 23))); setn('zrShNpi', SE[15][0])
EJ = {}
for l in rd('embjobs.txt'):
    m = re.match(r'EMBJOBS (\d+) chunks (\d+) rc0 (\d+)', l)
    if m: EJ[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
assert EJ[81556] == (20, 20) and EJ[80908] == (20, 20), EJ

# ---- embedding, current setup (emb8v8: package maps built with the run drift velocity, table TPC time shift; job_emb8s1222.sh) ----
# logs/p7/embana_v8.txt (embana.sh: EMBJOBS, EFFCMP, BSP2, TQ, TSD4 lines), embmaps_v8.txt (map build logs), emb8_bphi.txt (bphi.C),
# emb8_mass3_sel1.txt (embmass3.C with the analysis cuts); collected by scripts/p7emb8.sh. The block above keeps the earlier setup as *Old.
SFX = 'Nom'; CF = dict(pre='v', ana='embana_v8.txt', maps='embmaps_v8.txt', tilt='0', pos='nominal', label='tab:p7embnom', tab='tab_p7embnom.tex', phicmp=('v81556', 'v81566', 'o80908', 'o81556'),
                       bphi='emb8_bphi.txt', m3='emb8_mass3_sel1.txt', m4='emb8_mass4_sel1.txt', m4z='emb8_mass4_sel0.txt', nemp=48)
exec(compile(open(os.path.join(B, 'mk_p7embcore.py')).read(), 'mk_p7embcore.py', 'exec'), globals())
EVN, PHN, EMN, E4N, D4N, RQN, BSVN = EV, PH, EM, E4, D4, RQ, BSV   # nominal-position pass (macros *Nom, table tab_p7embnom.tex not input)
SFX = ''; CF = dict(pre='t', ana='embana_sv.txt', maps='embmaps_sv.txt', tilt='1', pos='survey', label='tab:p7emb', tab='tab_p7emb.tex', phicmp=('t81556', 't81566'),
                    bphi='embsv_bphi.txt', m3='embsv_mass3_sel1.txt', m4='embsv_mass4_sel1.txt', m4z='embsv_mass4_sel0.txt', nemp=24)
exec(compile(open(os.path.join(B, 'mk_p7embcore.py')).read(), 'mk_p7embcore.py', 'exec'), globals())
assert D4 == D4N and EV is not EVN and PH is not PHN   # same data fit lines in both passes
# ---- end of the emb8v8 mass-versus-pT block ----
# ---- K0S mass peak position and width in data versus K0S pT, eta, phi (ksmslim.C, ksmfit.C; logs/p7/ksmfit_mass.txt, ksmgo.txt, ksmparts.txt from scripts/p7ksm.sh) ----
# KSF lines: variable (pt, eta, phis = phi at eta < 0, phin = phi at eta > 0), curve 'data raw' (stored track pT) or 'data NN-corrected' (momentum-scale map),
# low- or high-rate runs, bin index, bin centre, entries within +-17 MeV, Gaussian mean and width (Gaussian + quadratic fit), ok flag.
KM = {}; kmf = None
for kml in rd('ksmfit_mass.txt'):
    m4 = re.match(r'KSF files: low (\d+) high (\d+) embedding (\d+)', kml)
    if m4: kmf = [int(x) for x in m4.groups()]
    m4 = re.match(r'KSF (\S+)\s+data (raw|NN-corrected), (low|high) rate\s+bin\s+(\d+) x ([-+\d.]+) \| N\(\+-17 MeV\) (\d+) \| mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV \| (ok|not used)', kml)
    if m4: KM[(m4.group(1), m4.group(2)[0], m4.group(3), int(m4.group(4)))] = (float(m4.group(7)), float(m4.group(8)), float(m4.group(9)), float(m4.group(10)), m4.group(11) == 'ok', float(m4.group(5)))
kmn = {'pt': 10, 'eta': 8, 'phis': 12, 'phin': 12}
assert len(KM) == 4 * sum(kmn.values()) and all(v[4] for v in KM.values()), len(KM)
kmg = [l for l in rd('ksmgo.txt') if l.startswith('KSMGO')]; m4 = re.search(r'logs with KSM line (\d+) slim files (\d+) error lines (\d+)', ' '.join(kmg)); m5 = re.search(r'sum: entries (\d+) selected (\d+) sameSign (\d+)', ' '.join(kmg))
kmp = rd('ksmparts.txt')[0].split(); kmpn = [int(x) for x in kmp[0::2]]
assert kmf[2] == 0 and kmf[0] + kmf[1] == int(m4.group(1)) == int(m4.group(2)) == sum(kmpn) and m4.group(3) == '0', (kmf, m4.groups(), kmpn)
assert len([l for l in rd('ksmslim.txt') if l.startswith('KSM run')]) == sum(kmpn) and sum(int(l.split()[6]) for l in rd('ksmslim.txt') if l.startswith('KSM run')) == int(m5.group(2))
kmrf = rd('ksmrefit.txt')[0]; assert '1 done, error lines 0, KSF lines 169, lines differing from the ksmgo.sh output 0' in kmrf, kmrf
setn('zrKmFiles', sum(kmpn)); setn('zrKmFilesLo', kmf[0]); setn('zrKmFilesHi', kmf[1]); setn('zrKmParts', len(kmpn)); setn('zrKmSel', '%.1f' % (int(m5.group(2)) / 1e6)); setn('zrKmSameSign', m5.group(3))
KPDG = 497.611; KE = [0.3, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 6]
assert all(abs(KM[('pt', 'r', 'low', b + 1)][5] - 0.5 * (KE[b] + KE[b + 1])) < 2e-3 for b in range(10))
def kmbin(b): return '%g--%g' % (KE[b], KE[b + 1])
def kmsg(x, f='%.2f'): return (r'\ensuremath{-}' if x < 0 else r'\ensuremath{+}') + f % abs(x)
def kmv(var, c, r, i=0): return [KM[(var, c, r, b + 1)][i] for b in range(kmn[var])]
rp = kmv('pt', 'r', 'low'); cp = kmv('pt', 'N', 'low'); assert all(rp[b] < rp[b + 1] for b in range(9))
setn('zrKmPdg', '%.3f' % KPDG); setn('zrKmRawFirst', '%.2f' % rp[0]); setn('zrKmRawLast', '%.2f' % rp[-1]); setn('zrKmRawDevFirst', kmsg(rp[0] - KPDG)); setn('zrKmRawDevLast', kmsg(rp[-1] - KPDG))
ib = cp.index(max(cp)); assert 0 < ib < 9 and all(cp[b] > cp[b + 1] for b in range(ib, 9)) and cp.index(min(cp)) == 0
setn('zrKmCorFirst', '%.2f' % cp[0]); setn('zrKmCorMax', '%.2f' % cp[ib]); setn('zrKmCorMaxBin', kmbin(ib)); setn('zrKmCorLast', '%.2f%s%.2f' % (cp[-1], PM, KM[('pt', 'N', 'low', 10)][1]))
setn('zrKmCorDevFirst', kmsg(cp[0] - KPDG)); setn('zrKmCorDevMax', kmsg(cp[ib] - KPDG)); setn('zrKmCorDevLast', kmsg(cp[-1] - KPDG))
setn('zrKmCorFall', '%.1f' % (cp[ib] - cp[-1])); setn('zrKmCorFallRel', '%.2f' % (100 * (cp[ib] - cp[-1]) / KPDG))
# D+- corrected peak of the low-rate runs (DPD lines of the emb8v8 mass-versus-pT block): fall between 1.5-2 and 4-6 GeV/c
kd1 = D4[('low', 'corr', 1.5, 2.0)]; kd2 = D4[('low', 'corr', 4.0, 6.0)]; assert kd1[5] and kd2[5] and kd1[1] > kd2[1]
setn('zrKmDpFall', '%.0f%s%.0f' % (kd1[1] - kd2[1], PM, math.hypot(kd1[2], kd2[2]))); setn('zrKmDpFallRel', '%.2f' % (100 * (kd1[1] - kd2[1]) / 1869.66))
for c4, cn in (('r', 'Raw'), ('N', 'Cor')):
    e4v = kmv('eta', c4, 'low'); setn('zrKmEtaSpr' + cn, '%.2f' % (max(e4v) - min(e4v)))
    setn('zrKmPhiAmp' + cn, '%.2f' % max(0.5 * (max(kmv(v, c4, 'low')) - min(kmv(v, c4, 'low'))) for v in ('phis', 'phin')))
    s4lo = kmv('pt', c4, 'low', 2); s4hi = kmv('pt', c4, 'high', 2); r4 = [s4hi[b] / s4lo[b] for b in range(8)]  # width ratio high/low, pT 0.3-3 GeV/c (8 bins)
    setn('zrKmHLSigMin' + cn, '%.2f' % min(r4)); setn('zrKmHLSigMax' + cn, '%.2f' % max(r4)); assert min(r4) > 1
    d4mu = KM[('pt', c4, 'high', 2)][0] - KM[('pt', c4, 'low', 2)][0]; setn('zrKmHLMu' + cn, kmsg(d4mu)); assert d4mu < 0
s4r = kmv('pt', 'r', 'low', 2); s4c = kmv('pt', 'N', 'low', 2); setn('zrKmSigMin', '%.1f' % min(s4r)); setn('zrKmSigMax', '%.1f' % max(s4r)); assert s4r.index(max(s4r)) == 9
n4 = [1 - s4c[b] / s4r[b] for b in range(10)]; ib = n4.index(max(n4)); setn('zrKmNarrow', '%.0f' % (100 * n4[ib])); setn('zrKmNarrowBin', kmbin(ib)); setn('zrKmHLBin', kmbin(1))
# ---- end of the K0S mass block ----
# ---- survey-position map test, run 80908 (logs/p7/tilt_*.txt from scripts/p7tilt.sh; driver scripts/p7/tiltgo.sh) ----
# Sample tags: v80908 = emb8v8 (default map, TPC at its nominal position), t80908 = same 20 chunks and seeds with the survey-position map.
# Mass logs (embmass3.C / embmass4.C): group 'nominal' = v80908, 'survey' = t80908; reco = uncorrected, corr = divided by the sample's own bias table.
tlgo = rd('tilt_go.txt'); assert tlgo[-1].startswith('TILTGO DONE') and not any('TILTGO STOP' in x for x in tlgo)
tlj = [x for x in tlgo if x.startswith('EMBJOBS 80908')]; assert len(tlj) == 1, tlj
assert re.search(r'chunks 20 rc0 20 dmatch 20 shift\s+20 74.4\s+20 8\s+maps fwd80908_static_2026p007_tilt.root:20\s+seeds same as emb8v8 0 differing', tlj[0]), tlj[0]
assert any('error lines 0' in x and x.startswith('== analysis') for x in tlgo)
tlmp = rd('tilt_map.txt'); tlmn = [x for x in rd('embmaps_v8.txt') if 'fwd_80908_' in x]; assert len(tlmn) == 1 and 'tiltlines 0' in tlmn[0]
tlk = lambda s: re.search(r'CM (\S+) kEff (\S+) (\S+) IFC-S (\S+) tag (\S+) survey \S+ v2maps (\S+) vsim (\S+) rc 0 ', s).groups()
assert tlmp[0].startswith('PREP fwd run 80908') and tlk(tlmp[0]) == tlk(tlmn[0]) and any(x.startswith('FWDMAPR test: TPC survey position and tilt set by hand') for x in tlmp), tlmp[0]
setn('zrTlChunks', 20)
# efficiency rows (EFFCMP): 0 all generated, 1 data vertex ok, 2 vtx ok |y|<1, 3 + daughter acceptance; fields (matched, denominator, eff x1-359, error)
tlEV = []
for tll in rd('tilt_embana.txt'):
    if tll.startswith('EFFCMP t80908'):
        tlf = tll.split(' | '); tlm = re.search(r'all\s+(\d+)/\s*(\d+) = ([\d.]+) \+- ([\d.]+)', tlf[2]); tlx = re.search(r'x1-359 ([\d.]+) \+- ([\d.]+)', tlf[4]); tlEV.append((int(tlm.group(1)), int(tlm.group(2)), float(tlx.group(1)), float(tlx.group(2))))
tlEN = EVN['v80908']; assert len(tlEV) == 4 and len(tlEN) == 4 and [x[1] for x in tlEV] == [x[1] for x in tlEN] and tlEV[0][1] == 10000, (tlEV, tlEN)
setn('zrTlMatch', tlEV[0][0]); setn('zrTlMatchNom', tlEN[0][0])
setn('zrTlEff', '%.2f%s%.2f' % (100 * tlEV[2][2], PM, 100 * tlEV[2][3])); setn('zrTlEffNom', '%.2f%s%.2f' % (100 * tlEN[2][2], PM, 100 * tlEN[2][3]))
tlq = tlEV[2][2] / tlEN[2][2]; setn('zrTlEffRat', '%.2f%s%.2f' % (tlq, PM, tlq * math.hypot(tlEV[2][3] / tlEV[2][2], tlEN[2][3] / tlEN[2][2])))
# azimuthal bias (bphi.C): charge-odd sin(phi) amplitude in percent
tlPH = {}
for tll in rd('tilt_bphi.txt'):
    tlm = re.match(r'BPH (\S+)\s+pT (\S+)\s+(all eta|eta<-0.4|\|eta\|<0.4|eta>0.4)\s+N\+\s+(\d+) N-\s+(\d+) \| odd: mean ([-+\d.]+) \+- ([\d.]+) sin ([-+\d.]+) \+- ([\d.]+) cos ([-+\d.]+) \+- ([\d.]+)', tll)
    if tlm: assert tlm.group(1) == 't80908'; tlPH[(tlm.group(2), tlm.group(3))] = (100 * float(tlm.group(8)), 100 * float(tlm.group(9)), 100 * float(tlm.group(10)), 100 * float(tlm.group(11)), 100 * float(tlm.group(6)), 100 * float(tlm.group(7)))
assert len(tlPH) == 12, len(tlPH)
tlEB = (('S', 'eta<-0.4'), ('Mid', '|eta|<0.4'), ('N', 'eta>0.4'))
for tlk2, tleb in tlEB:
    tla = tlPH[('2-10', tleb)]; setn('zrTlPhi' + tlk2, '$%+.2f$%s%.2f' % (tla[0], PM, tla[1]))
    tla = tlPH[('1-2', tleb)]; tlb = PHN[('v80908', '1-2', tleb)]; setn('zrTlPhiLo' + tlk2, '$%+.2f$%s%.2f' % (tla[0], PM, tla[1])); setn('zrTlPhiLoNom' + tlk2, '$%+.1f$%s%.1f' % (tlb[0], PM, tlb[1]))
tlpl = {(tp, tleb): abs(tlPH[(tp, tleb)][0]) / tlPH[(tp, tleb)][1] for tp in ('0.5-1', '1-2', '2-10') for tk, tleb in tlEB}; tlmx = max(tlpl, key=tlpl.get)
assert tlmx == ('2-10', '|eta|<0.4') and sorted(tlpl.values())[-2] < 1.6, tlpl
setn('zrTlPhiMaxPull', '%.1f' % tlpl[tlmx]); setn('zrTlPhiNextPull', '%.1f' % sorted(tlpl.values())[-2])
setn('zrTlPhiCosMax', '%.1f' % max(abs(tlPH[(tp, tleb)][2]) for tp in ('0.5-1', '1-2', '2-10') for tk, tleb in tlEB))
for tk, tleb in (tlEB[0], tlEB[2]): assert abs(PHN[('v80908', '2-10', tleb)][0]) / PHN[('v80908', '2-10', tleb)][1] > 15  # the default map has the bias at > 15 sigma
tla = tlPH[('2-10', 'all eta')]; tlb = PHN[('v80908', '2-10', 'all eta')]
# phi-averaged bias and r.m.s. of pT_reco/pT_true - 1 by species (BSP2 'all' lines), percent
def tlbs(fn, tag):
    o = {}
    for tll in rd(fn):
        tlm = re.match(r'BSP2 (\S+)\s+all\s+(\S+)\s+N\s+(\d+) mean ([-+\d.]+) \+- ([\d.]+) rms ([\d.]+)', tll)
        if tlm and tlm.group(1) == tag: o[tlm.group(2)] = (100 * float(tlm.group(4)), 100 * float(tlm.group(5)), 100 * float(tlm.group(6)))
    assert sorted(o) == ['K+', 'K-', 'pi+', 'pi-'], o
    return o
tlBN = tlbs('embana_v8.txt', 'v80908'); tlBS = tlbs('tilt_embana.txt', 't80908')
setn('zrTlRmsNom', '%.1f--%.1f' % (min(x[2] for x in tlBN.values()), max(x[2] for x in tlBN.values()))); setn('zrTlRmsSurv', '%.1f--%.1f' % (min(x[2] for x in tlBS.values()), max(x[2] for x in tlBS.values())))
assert max(x[2] for x in tlBS.values()) < min(x[2] for x in tlBN.values())
for tk, ts in (('Km', 'K-'), ('Pim', 'pi-')): setn('zrTlBias' + tk, '$%+.2f$%s%.2f' % (tlBS[ts][0], PM, tlBS[ts][1])); setn('zrTlBiasNom' + tk, '$%+.2f$%s%.2f' % (tlBN[ts][0], PM, tlBN[ts][1]))
setn('zrTlBiasPosMax', '%.2f' % max(abs(tlBS[ts][0]) for ts in ('K+', 'pi+')))
# pT-integrated mass peak of the two samples (EMS 'all' lines of embmass3.C); only compared with each other, never with data
def tlems(fn):
    o = {}
    for tll in rd(fn):
        tlm = re.match(r'EMS (nominal|survey)\s+all (reco|corr) N\s+(\d+) \| core fit mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV', tll)
        if tlm: o[(tlm.group(1), tlm.group(2))] = (int(tlm.group(3)), float(tlm.group(4)), float(tlm.group(5)), float(tlm.group(6)), float(tlm.group(7)))
    assert len(o) == 4, o
    return o
assert rd('tilt_mass3_sel1.txt')[0].strip() == 'EMSEL selection 1' and rd('tilt_mass3_sel0.txt')[0].strip() == 'EMSEL selection 0'
tlMA = tlems('tilt_mass3_sel1.txt'); tlMP = tlems('tilt_mass3_sel0.txt'); tln = tlMA[('nominal', 'reco')]
assert any(('all reco N  %d | core fit mu %.2f +- %.2f sigma %.2f +- %.2f' % tln) in x and x.startswith('EMS v80908') for x in rd('emb8_mass3_sel1.txt')), tln  # reproduces the emb8v8 log
setn('zrTlNNom', tln[0]); setn('zrTlNSurv', tlMA[('survey', 'reco')][0])
for tk, tg in (('Nom', 'nominal'), ('Surv', 'survey')):
    tla = tlMA[(tg, 'reco')]; setn('zrTlSig' + tk, q4pm(tla[3], tla[4])); setn('zrTlMu' + tk, q4pm(tla[1], tla[2])); tla = tlMP[(tg, 'reco')]; setn('zrTlSigProd' + tk, q4pm(tla[3], tla[4])); setn('zrTlNProd' + tk, tla[0])
assert tlMA[('survey', 'reco')][3] < tlMA[('nominal', 'reco')][3] and tlMP[('survey', 'reco')][3] < tlMP[('nominal', 'reco')][3]
# per pT bin (EMP lines of embmass4.C) with the analysis cuts; data DPD lines must equal those of the emb8v8 mass-versus-pT block
tlE, tlD = q4rd('tilt_mass4_sel1.txt'); assert tlD == D4 and len(tlE) == 24, (len(tlE), len(tlD))
assert [b for b in B4 if tlE[('survey', 'reco') + b][5] and D4[('low', 'reco') + b][5]] == [(4.0, 6.0)] and [b for b in B4 if tlE[('survey', 'reco') + b][5]] == [(4.0, 6.0), (6.0, 10.0)]
tlbb = (4.0, 6.0); setn('zrTlBinN', tlE[('survey', 'reco') + tlbb][0]); setn('zrTlBinNNom', tlE[('nominal', 'reco') + tlbb][0]); setn('zrTlBinSigNom', q4pm(*tlE[('nominal', 'reco') + tlbb][3:5]))
for tk4, tkn in (('reco', ''), ('corr', 'Corr')):
    tle = tlE[('survey', tk4) + tlbb]; tld = D4[('low', tk4) + tlbb]; setn('zrTlBinSig' + tkn, q4pm(tle[3], tle[4])); setn('zrTlBinMu' + tkn, q4pm(tle[1], tle[2]))
    tlps = q4pull(tld[3], tld[4], tle[3], tle[4]); tlpm = q4pull(tle[1], tle[2], tld[1], tld[2]); assert tlps > 0 and tlpm > 0
    setn('zrTlBinSigPull' + tkn, '%.1f' % tlps); setn('zrTlBinMuPull' + tkn, '%.1f' % tlpm); setn('zrTlBinMuDiff' + tkn, '%.0f' % (tle[1] - tld[1]))
tlhb = (6.0, 10.0); setn('zrTlHiSigNom', q4pm(*tlE[('nominal', 'reco') + tlhb][3:5])); setn('zrTlHiSig', q4pm(*tlE[('survey', 'reco') + tlhb][3:5])); setn('zrTlHiN', tlE[('survey', 'reco') + tlhb][0]); setn('zrTlHiNNom', tlE[('nominal', 'reco') + tlhb][0])
# ---- end of the survey-position map block ----
# ---- survey-position against nominal-position maps, three runs (same chunks and seeds; logs/p7/tilt3_go.txt, embana_sv.txt, embmaps_sv.txt from scripts/p7tilt3.sh) ----
# EVN / PHN / EMN = nominal-position pass (tags v<run>), EV / PH / EM = survey-position pass (tags t<run>), both filled by scripts/mk_p7embcore.py.
cmgo = rd('tilt3_go.txt'); assert cmgo[-1].startswith('TILTGO2 DONE') and not any('TILTGO2 STOP' in x for x in cmgo)
cmj = [x for x in cmgo if x.startswith('EMBJOBS')]; assert len(cmj) == 2 and all('chunks 20 rc0 20 dmatch 20' in x and 'seeds same as emb8v8 0 differing' in x for x in cmj), cmj
assert 'maps fwd81566_static_2026p007_tilt.root:20 ' in cmj[0] and 'maps fwd81556_static_2026p007_k0_tilt.root:10 fwd81556_static_2026p007_k1_tilt.root:10 ' in cmj[1], cmj
assert any(x.startswith('== analysis') and 'error lines 0' in x for x in cmgo)
cmmn = {a[1]: a[4:a.index('wall')] for a in (x.split() for x in rd('embmaps_v8.txt'))}; cmms = {a[1][:-5]: a[4:a.index('wall')] for a in (x.split() for x in rd('embmaps_sv.txt')) if a[1].endswith('_tilt')}
assert len(cmms) == 4 and cmmn == cmms, (cmmn, cmms)   # same build parameters (space-charge scales, drift velocity, rc 0) in the two map sets
cmR = (('81556', 'Hi'), ('80908', 'Lo'), ('81566', 'LoB')); cmEB = ('eta<-0.4', '|eta|<0.4', 'eta>0.4')
cmrn = {r: tlbs('embana_v8.txt', 'v' + r) for r, k in cmR}; cmrs = {r: tlbs('embana_sv.txt', 't' + r) for r, k in cmR}
for r, k in cmR:
    assert [x[1] for x in EVN['v' + r]] == [x[1] for x in EV['t' + r]]   # same denominators: same generated D and host vertices
    assert all(cmrs[r][sp][2] < cmrn[r][sp][2] for sp in ('K-', 'K+', 'pi-', 'pi+')), (r, cmrn[r], cmrs[r])   # r.m.s. falls for every species
    assert all(abs(PHN[('v' + r, '2-10', eb)][0]) / PHN[('v' + r, '2-10', eb)][1] > 10 for eb in (cmEB[0], cmEB[2]))
    assert EM[('t' + r, 'all', 'reco')][3] < EMN[('v' + r, 'all', 'reco')][3]
    setn('zrCmMatch' + k, EV['t' + r][0][0]); setn('zrCmMatch' + k + 'Nom', EVN['v' + r][0][0])
cmpl = {(r, eb): abs(PH[('t' + r, '2-10', eb)][0]) / PH[('t' + r, '2-10', eb)][1] for r, k in cmR for eb in cmEB}; cmmx = max(cmpl, key=cmpl.get)
assert cmmx == ('80908', '|eta|<0.4') and '%.1f' % cmpl[cmmx] == num['zrTlPhiMaxPull'], (cmmx, cmpl[cmmx])
setn('zrCmPhiNextPull', '%.1f' % sorted(cmpl.values())[-2])
cmsn = sum(EVN['v' + r][0][0] for r, k in cmR); cmss = sum(EV['t' + r][0][0] for r, k in cmR); setn('zrCmMatchAllNom', cmsn); setn('zrCmMatchAll', cmss); setn('zrCmGain', '%.1f' % (100. * (cmss - cmsn) / cmsn)); assert cmss > cmsn
setn('zrCmGainLoB', EV['t81566'][0][0] - EVN['v81566'][0][0]); assert EV['t81566'][0][0] > EVN['v81566'][0][0]
def cmpm(v, e, f='%.2f'): return (f + '%s' + f) % (v, PM, e)
def cmsg(v, e): return '$%+.2f$%s%.2f' % (v, PM, e)
cmrow = [('matched D of 10\\,000 generated', lambda r, w: '%d' % (EVN['v' + r] if w == 'n' else EV['t' + r])[0][0]),
         ('efficiency, crossings 1--359, host vertex, $|y|<1$ (\\%)', lambda r, w: cmpm(*[100 * x for x in (EVN['v' + r] if w == 'n' else EV['t' + r])[2][2:4]])),
         ('$\\sin\\phi$ amplitude, $\\eta<-0.4$ (\\%)', lambda r, w: cmsg(*(PHN[('v' + r, '2-10', cmEB[0])] if w == 'n' else PH[('t' + r, '2-10', cmEB[0])])[:2])),
         ('$\\sin\\phi$ amplitude, $|\\eta|<0.4$ (\\%)', lambda r, w: cmsg(*(PHN[('v' + r, '2-10', cmEB[1])] if w == 'n' else PH[('t' + r, '2-10', cmEB[1])])[:2])),
         ('$\\sin\\phi$ amplitude, $\\eta>0.4$ (\\%)', lambda r, w: cmsg(*(PHN[('v' + r, '2-10', cmEB[2])] if w == 'n' else PH[('t' + r, '2-10', cmEB[2])])[:2])),
         ('r.m.s. of $p_T^{\\rm reco}/p_T^{\\rm true}-1$ (\\%)', lambda r, w: '%.1f--%.1f' % (min(x[2] for x in (cmrn if w == 'n' else cmrs)[r].values()), max(x[2] for x in (cmrn if w == 'n' else cmrs)[r].values()))),
         ('candidates with the analysis cuts', lambda r, w: '%d' % (EMN[('v' + r, 'all', 'reco')] if w == 'n' else EM[('t' + r, 'all', 'reco')])[0]),
         ('mass peak width, analysis cuts (MeV)', lambda r, w: cmpm(*(EMN[('v' + r, 'all', 'reco')] if w == 'n' else EM[('t' + r, 'all', 'reco')])[3:5], f='%.1f')),
         ('mass peak position, analysis cuts (MeV)', lambda r, w: cmpm(*(EMN[('v' + r, 'all', 'reco')] if w == 'n' else EM[('t' + r, 'all', 'reco')])[1:3], f='%.1f'))]
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{\Dpm\ embedding with distortion maps built with the TPC at its nominal position (nom.) and at its survey position (surv.; the pass used in this section), same chunks and random seeds. Matched candidates after the production KFParticle cuts; efficiency as in Tab.~\ref{tab:p7emb}; charge-odd $\sin\phi$ amplitude of $p_T^{\rm reco}/p_T^{\rm true}-1$ of the matched daughters at $p_T$ 2--10 GeV/$c$; r.m.s. of the same quantity, range over K$^-$, K$^+$, $\pi^-$, $\pi^+$; Gaussian core fit of the truth-matched candidates passing the analysis cuts, integrated over $p_T$ and without bias correction (the two passes have the same generated D; these widths are not comparable with data). Statistical errors that treat the two passes as independent. \fpath{effcmp.C}, \fpath{bphi.C}, \fpath{biassplit2.C}, \fpath{embmass3.C}; \fpath{logs/p7/embana_v8.txt}, \fpath{logs/p7/embana_sv.txt}, \fpath{logs/p7/emb8_bphi.txt}, \fpath{logs/p7/embsv_bphi.txt}, \fpath{logs/p7/emb8_mass3_sel1.txt}, \fpath{logs/p7/embsv_mass3_sel1.txt}.}\label{tab:p7embcmp}',
     r'\resizebox{\textwidth}{!}{\begin{tabular}{l|rr|rr|rr}\toprule', r' & \multicolumn{2}{c|}{81556 (high rate)} & \multicolumn{2}{c|}{80908 (low rate)} & \multicolumn{2}{c}{81566 (low rate)}\\', r' & nom. & surv. & nom. & surv. & nom. & surv.\\\midrule']
for cml, cmf in cmrow: t.append(cml + ''.join(' & %s & %s' % (cmf(r, 'n'), cmf(r, 's')) for r, k in cmR) + r'\\')
t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, 'tab_p7embcmp.tex'), 'w').write('\n'.join(t) + '\n')
cmb = ('lowNew', 'reco', 4.0, 6.0); assert E4[cmb][3] < E4N[cmb][3] and E4[cmb][1] - D4[('low', 'reco', 4.0, 6.0)][1] >= E4N[cmb][1] - D4[('low', 'reco', 4.0, 6.0)][1]   # caveat: not closer to data
# ---- end of the nominal / survey comparison block ----



# ---- yields of the main (low-rate) sample and the high-rate cross-check (dp8.C, kappa-corrected) ----
def dp8(f):
    ev = None; o = []
    for l in rd(f):
        m = re.match(r'DP8 events (\d+)', l)
        if m: ev = float(m.group(1))
        m = re.match(r'DP8 K_kappa-corrected pT (\S+)\s*\| entries (\d+) \| N ([\d.]+) \+- ([\d.]+) \(([\d.]+) sigma\) \| mu ([\d.]+) \+- ([\d.]+) MeV sigma ([\d.]+) \+- ([\d.]+)', l)
        if m: o.append([m.group(1)] + [float(x) for x in m.groups()[1:]])
    return ev, o
evL, yL = dp8('dp8lo.txt'); evH, yH = dp8('dp8hi.txt')
assert abs(evL - sum(R[r]['ev'] for r in LO)) < 1 and abs(evH - sum(R[r]['ev'] for r in HI)) < 1
dL = sum(R[r]['ev'] * R[r]['nvx1'] for r in LO); dH = sum(R[r]['ev'] * R[r]['nvx1'] for r in HI)
t = [r'\begin{table}[htbp]\centering\small',
     r'\caption{\Dpm\ yields of the low-rate main sample (21 runs) and the high-rate cross-check (9 runs), one-vertex event class, kappa-corrected mass, Gaussian + quadratic fits to the summed mass histograms with free mean and width per $p_T$ bin (\fpath{dp8.C}; \fpath{logs/p7/dp8lo.txt}, \fpath{dp8hi.txt}), and per single-vertex-crossing vertex ($10^{-8}$; denominator $\sum_{\rm runs}N_{\rm ev}n_{\rm vx1}$). The ratio is omitted where a yield is below $2\sigma$. $^\dagger$: fitted width at a limit of the fit (8--50~MeV), yield and error not reliable. Statistical errors only; no efficiency correction.}\label{tab:p7yield}',
     r'\begin{tabular}{l|rr|rr|r}\toprule', r'$p_T$ (GeV/$c$) & \multicolumn{2}{c|}{low rate: $N_D$, per vertex} & \multicolumn{2}{c|}{high rate: $N_D$, per vertex} & high/low\\\midrule']
for a, b in zip(yL, yH):
    assert a[0] == b[0]; pl = a[2] / dL * 1e8; ph = b[2] / dH * 1e8; ok = a[2] / a[3] >= 2 and b[2] / b[3] >= 2; q = ph / pl
    lim = lambda x: r'$^\dagger$' if (x[7] <= 8.05 or x[7] >= 49.9) else ''  # fitted width at a limit of the fit (8--50 MeV)
    t.append(('%s & %.1f%s%.1f%s & %.2f%s%.2f & %.1f%s%.1f%s & %.2f%s%.2f & ' % (a[0].replace('-', '--'), a[2], PM, a[3], lim(a), pl, PM, a[3] / dL * 1e8, b[2], PM, b[3], lim(b), ph, PM, b[3] / dH * 1e8)) + ('%.2f%s%.2f' % (q, PM, q * math.hypot(a[3] / a[2], b[3] / b[2])) if ok else '--') + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7yield.tex'), 'w').write('\n'.join(t) + '\n')
aL = yL[-1]; aH = yH[-1]; assert aL[0].startswith('1.5-10')
_qa = (aH[2] / dH) / (aL[2] / dL); _pq = []
for _a, _b in zip(yL[:-1], yH[:-1]):
    if _a[2] / _a[3] >= 2 and _b[2] / _b[3] >= 2: _q = (_b[2] / dH) / (_a[2] / dL); _pq.append((_q, (_q - _qa) / (_q * math.hypot(_a[3] / _a[2], _b[3] / _b[2]))))
setn('zrPtRatMin', '%.2f' % min(x[0] for x in _pq)); setn('zrPtRatMax', '%.2f' % max(x[0] for x in _pq)); setn('zrPtRatN', len(_pq)); setn('zrPtPullMax', '%.1f' % max(abs(x[1]) for x in _pq))
setn('zrLoN', '%.0f%s%.0f' % (aL[2], PM, aL[3])); setn('zrLoZ', '%.0f' % aL[4]); setn('zrLoMu', '%.1f%s%.1f' % (aL[5], PM, aL[6])); setn('zrLoSig', '%.1f%s%.1f' % (aL[7], PM, aL[8]))
setn('zrHiN', '%.0f%s%.0f' % (aH[2], PM, aH[3])); setn('zrLoPv', '%.1f%s%.1f' % (aL[2] / dL * 1e8, PM, aL[3] / dL * 1e8)); setn('zrHiPv', '%.1f%s%.1f' % (aH[2] / dH * 1e8, PM, aH[3] / dH * 1e8))
q = (aH[2] / dH) / (aL[2] / dL); setn('zrSumRat', '%.2f%s%.2f' % (q, PM, q * math.hypot(aL[3] / aL[2], aH[3] / aH[2]))); assert num['zrSumRat'] == num['zrRatA'], 'dp8.C and dp9f.C disagree on the free-width ratio of the one-vertex class'
setn('zrEvLo', '%.1f' % (evL / 1e6)); setn('zrEvHi', '%.1f' % (evH / 1e6)); setn('zrEvAll', '%.1f' % ((evL + evH) / 1e6)); setn('zrEvFrac', '%.0f' % (100 * evL / (evL + evH))); setn('zrVtxFrac', '%.1f' % (100 * dL / (dL + dH)))
_px = {}; _pt = {}
for l in rd('xin_counts_v3.txt'):
    m = re.match(r'XC KFP_EventInfo_run000(\d+)_p(\d+)\.root nEvP (\d+)', l)
    if m: _px[(int(m.group(1)), int(m.group(2)))] = float(m.group(3)); _pt[int(m.group(2))] = _pt.get(int(m.group(2)), 0) + float(m.group(3))
assert abs(sum(_px.values()) - (evL + evH)) < 1 and max(_pt) == 6, (sum(_px.values()), evL + evH, sorted(_pt))
setn('zrPsixEv', '%.2f' % (_pt[6] / 1e6)); setn('zrPsixEvRun', '%.2f' % (_px[(80878, 6)] / 1e6)); setn('zrPsixRuns', ', '.join(str(r) for r, p in sorted(_px) if p == 6)); setn('zrParts', max(_pt))
setn('zrKsParts', len(rd('ksparts.txt')[0].split()) // 2)
setn('zrRunsLo', len(LO)); setn('zrRunsHi', len(HI)); setn('zrRunsAll', len(runs)); setn('zrFiles', len([x for x in rd('files.txt') if x.strip()]))
setn('zrLoList', ', '.join(str(r) for r in LO)); setn('zrHiList', ', '.join(str(r) for r in HI))
setn('zrNvxMin', '%.1f' % min(R[r]['nvx'] for r in runs)); setn('zrNvxMax', '%.1f' % max(R[r]['nvx'] for r in runs)); setn('zrNvxEmbLo', '%.1f' % R[80908]['nvx']); setn('zrNvxEmbLoB', '%.1f' % R[81566]['nvx']); setn('zrNvxEmbHi', '%.1f' % R[81556]['nvx'])
setn('zrEmbFrac', '%.0f' % (100 * (R[80908]['ev'] + R[81566]['ev']) / evL)); setn('zrSumBins', '%.0f' % sum(x[2] for x in yL[:-1]))
vs = [int(l.split()[3]) for l in rd('vcnt_runs_v2.txt') if l.startswith('VCNT')]; setn('zrVcSegMin', min(vs)); setn('zrVcSegMax', max(vs))
CV = [l.split() for l in rd('cover.txt')]; cv = [float(x[4]) for x in CV]; setn('zrCovRuns', len(CV)); setn('zrCovNover', sum(1 for x in cv if x > 1.001)); setn('zrCovMin', '%.4f' % min(cv)); setn('zrCovHiMin', '%.4f' % min(float(x[4]) for x in CV if int(x[1]) in HI)); setn('zrCovHiN', sum(1 for x in CV if int(x[1]) in HI))
# ---- D0 -> K pi and D* -> D0 pi rate probes (d0fit.C, dstfit.C; logs collected by scripts/p7probes.sh) ----
# d0fit.txt: D0A = all-run fit per cut set and class; D0G = weighted mean of per-run fits (mean/width fixed to the all-run fit), the method
# of the D+- headline ratio. dstfit.txt: DSA = all-run fit (+ wrong-sign fit); DSR = fits of the summed low-rate / high-rate histograms
# with mean/width fixed to the all-run fit. Class E0 = one vertex in the crossing, E1 = no such requirement.
_qd = {}; _qs = {}
for _l in rd('d0fit.txt'):
    _m = re.match(r'D0A set (\S+) \((.*?)\) class E(\d) \| entries (\d+) \| N (\S+) \+- (\S+) \((\S+) sigma\) \| mu (\S+) \+- (\S+) sigma (\S+) \+- (\S+) MeV', _l)
    if _m: _qd.setdefault((_m.group(1), int(_m.group(3))), {}).update(cuts=re.findall(r'[<>]([\d.]+)', _m.group(2)), N=float(_m.group(5)), eN=float(_m.group(6)), mu=float(_m.group(8)), sg=float(_m.group(10)))
    _m = re.match(r'D0G (\S+) E(\d) per-run fits: low (\S+) \+- (\S+) \((\d+) runs, chi2 \S+\) high (\S+) \+- (\S+) \((\d+) runs, chi2 \S+\) x1e-8 per vertex \| high/low (\S+) \+- (\S+)', _l)
    if _m: _qd.setdefault((_m.group(1), int(_m.group(2))), {}).update(lo=(float(_m.group(3)), float(_m.group(4))), hi=(float(_m.group(6)), float(_m.group(7))), nr=(int(_m.group(5)), int(_m.group(8))))
for _l in rd('dstfit.txt'):
    _m = re.match(r'DSA set (\S+) \((.*?)\) class E(\d) pT 3-10 \| entries (\d+) \| N (\S+) \+- (\S+) \((\S+) sigma\) \| mu (\S+) \+- (\S+) sigma (\S+) \+- (\S+) MeV \| chi2/ndf \S+ \| wrong sign N (\S+) \+- (\S+)', _l)
    if _m: _qs.setdefault((_m.group(1), int(_m.group(3))), {}).update(cuts=re.findall(r'[<>]([\d.]+)', _m.group(2)), N=float(_m.group(5)), eN=float(_m.group(6)), mu=float(_m.group(8)), emu=float(_m.group(9)), sg=float(_m.group(10)), esg=float(_m.group(11)), ws=(float(_m.group(12)), float(_m.group(13))))
    _m = re.match(r'DSR set (\S+) class E(\d) \(fixed mu/sigma\): low N (\S+) \+- (\S+) \(chi2/ndf \S+\) = (\S+) \+- (\S+), high N (\S+) \+- (\S+) \(chi2/ndf \S+\) = (\S+) \+- (\S+) x1e-8', _l)
    if _m: _qs.setdefault((_m.group(1), int(_m.group(2))), {}).update(lo=(float(_m.group(5)), float(_m.group(6))), hi=(float(_m.group(9)), float(_m.group(10))))
_qdn = sorted(set(k[0] for k in _qd)); _qsn = sorted(set(k[0] for k in _qs))
assert len(_qdn) == 6 and len(_qsn) == 5 and all(len(v) == 8 for v in _qd.values()) and all(len(v) == 10 for v in _qs.values()), (_qdn, _qsn)
assert all(v['nr'] == (len(LO), len(HI)) for v in _qd.values()), 'D0 run groups differ from the D+- groups'
_qm = re.match(r'DSF slim entries (\d+), runs in slim (\d+), runs with events (\d+) \(low (\d+), high (\d+)\)', rd('dstfit.txt')[0]); assert (int(_qm.group(4)), int(_qm.group(5))) == (len(LO), len(HI))
def _qsum(f, tag):  # per-file slim job lines: sums of events, tree entries, kept candidates
    _x = [l.split() for l in rd(f) if l.startswith(tag + ' run')]; return len(_x), sum(float(a[6]) for a in _x), sum(float(a[8]) for a in _x), sum(float(a[12]) for a in _x)
_qdj = _qsum('d0slim.txt', 'D0S'); _qsj = _qsum('dstslim.txt', 'DSS')
assert abs(_qdj[1] - (evL + evH)) < 1 and abs(_qsj[1] - (evL + evH)) < 1, 'probe event sums differ from the D+- sample'
def _qok(v, lo, hi):  # usable: all-run signal >= 3 sigma, width not at a fit limit, both group yields positive
    if v['N'] < 3 * v['eN']: return 'n'
    if not (lo < v['sg'] < hi): return 'w'
    return '' if v['lo'][0] > 0 and v['hi'][0] > 0 else 'n'
def _qrat(v): _q = v['hi'][0] / v['lo'][0]; return _q, _q * math.hypot(v['hi'][1] / v['hi'][0], v['lo'][1] / v['lo'][0])
_qmark = {'n': r'--$^{\ddagger}$', 'w': r'--$^{\dagger}$'}
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{D$^0\to K\pi$ ($p_T$ 1.5--10 GeV/$c$) and D$^{*\pm}\to D^0\pi$ (right sign, $p_T$ 3--10 GeV/$c$) in the same production and event class as the \Dpm: all-run yield and yield per single-vertex-crossing vertex ($10^{-8}$) in the low- and high-rate runs for the one-vertex class, and the high/low ratio with and without the one-vertex requirement (the latter per vertex of any crossing 1--359). Cut sets were chosen by hand and share candidates, so the rows of one block are not independent. D$^0$ cuts: min daughter $|$PV-DCA$|$ (cm) / DIRA / $L/\sigma_L$ / vertex $\chi^2$/ndf / pair DCA (cm) / min daughter $p_T$ (GeV/$c$); ratio from the weighted mean of per-run fits with mean and width fixed to the all-run fit. D$^*$ cuts: $|m(K\pi)-m_{D^0}|$ (GeV) / D$^0$ DIRA / D$^0$ $L/\sigma_L$ / D$^0$ pair DCA (cm) / min D$^0$-daughter $p_T$ / min D$^0$-daughter $|$PV-DCA$|$ (cm); ratio from fits of the summed low- and high-rate $\Delta m$ histograms with mean and width fixed to the all-run fit. $^{\ddagger}$: all-run signal below $3\sigma$; $^{\dagger}$: fitted width at a limit of the fit. Statistical errors only. Sources: \texttt{logs/p7/d0fit.txt}, \texttt{logs/p7/dstfit.txt}.}\label{tab:p7probes}',
     r'\resizebox{\textwidth}{!}{\begin{tabular}{ll|r|rr|rr}\toprule', r' & & & \multicolumn{2}{c|}{per vertex, one-vertex class} & \multicolumn{2}{c}{high/low}\\',
     r'set & cuts & $N$ all runs & low rate & high rate & one vertex & no requirement\\\midrule']
_qres = {}
def _qf(x, e): return ('$-$' if x < 0 else '') + '%.1f%s%.1f' % (abs(x), PM, e)
for _nm, _d, _names, _lim, _tg in (('D$^0\\to K\\pi$', _qd, _qdn, (8.05, 49.9), 'dz'), ('D$^{*\\pm}\\to D^0\\pi$', _qs, _qsn, (0.2005, 1.4995), 'ds')):
    t.append(r'\multicolumn{7}{l}{%s}\\' % _nm)
    for _s in _names:
        _a, _b = _d[(_s, 0)], _d[(_s, 1)]; _fa, _fb = _qok(_a, *_lim), _qok(_b, *_lim); _c = []
        for _v, _f, _cl in ((_a, _fa, 0), (_b, _fb, 1)):
            if _f: _c.append(_qmark[_f])
            else: _q = _qrat(_v); _c.append('%.2f%s%.2f' % (_q[0], PM, _q[1])); _qres[(_tg, _s, _cl)] = _q
        t.append('%s & %s & %s%.0f%s%.0f ($%.1f\\sigma$) & %s & %s & %s & %s' % (_s.split('_')[0], ' / '.join(_a['cuts']), '$-$' if _a['N'] < 0 else '', abs(_a['N']), PM, _a['eN'], _a['N'] / _a['eN'], _qf(*_a['lo']), _qf(*_a['hi']), _c[0], _c[1]) + r'\\')
    if _d is _qd: t.append(r'\midrule')
t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, 'tab_p7probes.tex'), 'w').write('\n'.join(t) + '\n')
_qz0 = [v for k, v in sorted(_qres.items()) if k[0] == 'dz' and k[2] == 0]; _qz1 = [v for k, v in sorted(_qres.items()) if k[0] == 'dz' and k[2] == 1]
_qt0 = [v for k, v in sorted(_qres.items()) if k[0] == 'ds' and k[2] == 0]; _qt1 = [v for k, v in sorted(_qres.items()) if k[0] == 'ds' and k[2] == 1]
assert len(_qz0) >= 3 and len(_qt0) == 5 and len(_qt1) == 5, (len(_qz0), len(_qz1), len(_qt0), len(_qt1))
_qD = (_fA[1][0], _fA[1][1]); _qK = ksr['DS']  # D+- per-run high/low; K0S D-like cuts, Lxy < 2 cm
def _qpull(q, ref): return (q[0] - ref[0]) / math.hypot(q[1], ref[1])
setn('zrDzFiles', _qdj[0]); setn('zrDzEntries', '%.1f' % (_qdj[2] / 1e6)); setn('zrDzKept', '%.2f' % (_qdj[3] / 1e6))
setn('zrDzSets', len(_qdn)); setn('zrDzUse', len(_qz0)); setn('zrDzUseNo', len(_qz1))
_qsg = [v['N'] / v['eN'] for k, v in _qd.items() if k[1] == 0 and not _qok(v, 8.05, 49.9)]; setn('zrDzSigMin', '%.1f' % min(_qsg)); setn('zrDzSigMax', '%.1f' % max(_qsg))
_qb = max((v for k, v in _qd.items() if k[1] == 0 and not _qok(v, 8.05, 49.9)), key=lambda v: v['N'] / v['eN']); setn('zrDzBestN', '%.0f%s%.0f' % (_qb['N'], PM, _qb['eN'])); setn('zrDzBestMu', '%.1f' % _qb['mu']); setn('zrDzBestWid', '%.1f' % _qb['sg'])
setn('zrDzBestSet', [k[0] for k, v in _qd.items() if v is _qb][0].split('_')[0])
setn('zrDzRatMin', '%.2f' % min(q[0] for q in _qz0)); setn('zrDzRatMax', '%.2f' % max(q[0] for q in _qz0)); setn('zrDzErrMin', '%.2f' % min(q[1] for q in _qz0)); setn('zrDzErrMax', '%.2f' % max(q[1] for q in _qz0))
setn('zrDzRatMinNo', '%.2f' % min(q[0] for q in _qz1)); setn('zrDzRatMaxNo', '%.2f' % max(q[0] for q in _qz1))
setn('zrDzPullD', '%.1f' % max(abs(_qpull(q, _qD)) for q in _qz0)); setn('zrDzPullK', '%.1f' % max(abs(_qpull(q, _qK)) for q in _qz0))
setn('zrDsFiles', _qsj[0]); setn('zrDsEntries', '%.1f' % (_qsj[2] / 1e6)); setn('zrDsKept', '%.2f' % (_qsj[3] / 1e6)); setn('zrDsSets', len(_qsn))
_qa = _qs[('A', 0)]; assert max(_qs.items(), key=lambda kv: kv[1]['N'] / kv[1]['eN'] if kv[0][1] == 0 else 0)[0] == ('A', 0), 'D* set A is not the most significant set'
setn('zrDsN', '%.0f%s%.0f' % (_qa['N'], PM, _qa['eN'])); setn('zrDsSig', '%.1f' % (_qa['N'] / _qa['eN'])); setn('zrDsMu', '%.2f%s%.2f' % (_qa['mu'], PM, _qa['emu'])); setn('zrDsWid', '%.2f%s%.2f' % (_qa['sg'], PM, _qa['esg']))
setn('zrDsRatA', '%.2f%s%.2f' % (_qres[('ds', 'A', 0)][0], PM, _qres[('ds', 'A', 0)][1]))
setn('zrDsRatANo', '%.2f%s%.2f' % (_qres[('ds', 'A', 1)][0], PM, _qres[('ds', 'A', 1)][1]))
setn('zrDsRatMin', '%.2f' % min(q[0] for q in _qt0)); setn('zrDsRatMax', '%.2f' % max(q[0] for q in _qt0)); setn('zrDsErrMin', '%.2f' % min(q[1] for q in _qt0)); setn('zrDsErrMax', '%.2f' % max(q[1] for q in _qt0))
setn('zrDsRatMinNo', '%.2f' % min(q[0] for q in _qt1)); setn('zrDsRatMaxNo', '%.2f' % max(q[0] for q in _qt1))
setn('zrDsPullD', '%.1f' % abs(_qpull(_qres[('ds', 'A', 0)], _qD))); setn('zrDsPullK', '%.1f' % abs(_qpull(_qres[('ds', 'A', 0)], _qK)))
setn('zrDsPullDMax', '%.1f' % max(abs(_qpull(q, _qD)) for q in _qt0)); setn('zrDsPullKMax', '%.1f' % max(abs(_qpull(q, _qK)) for q in _qt0))
setn('zrDsWsA', '%.0f%s%.0f' % (_qa['ws'][0], PM, _qa['ws'][1])); _qw = [v['ws'][0] / v['N'] for k, v in _qs.items() if k[1] == 0]; setn('zrDsWsMin', '%.0f' % (100 * min(_qw))); setn('zrDsWsMax', '%.0f' % (100 * max(_qw)))
setn('zrProbeGap', '%.2f' % (_qK[0] - _qD[0])); setn('zrProbeParts', len(rd('probeparts.txt')[0].split()) // 2); assert rd('probeparts.txt')[0].split() == rd('probeparts.txt')[1].split(), 'D0 and D* file lists differ in merge parts'
# ---- end of the probe block ----
old = open(os.path.join(TB, 'numbers.tex')).read()
for k in num: assert ('newcommand{\\%s}' % k) not in old, 'macro collides with numbers.tex: ' + k
open(os.path.join(TB, 'numbers_p7rate.tex'), 'w').write(''.join('\\newcommand{\\%s}{%s}\n' % (k, v) for k, v in num.items()))
print('MKP7 wrote %d macros, tables tab_p7groups tab_p7runs tab_p7ks tab_p7emb tab_p7embcmp tab_p7yield tab_p7probes' % len(num))
