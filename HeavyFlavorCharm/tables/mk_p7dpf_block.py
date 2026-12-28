# [hf-dplus-note] mk_p7dpf_block.py (2026-12-26; user "Yes" to the D+- rate ratio from free-width fits): exec'd by mk_p7rate.py after the per-run group rows.
# Reads logs/p7d/ (dp9f.C: summed mass histograms of run groups fitted with free mean and width; copied by scripts/p7dpf.sh) and sets the HEADLINE macros
# of the D+- rate ratio (zrRatA, zrRatC, zrRatD, zrRatE, zrResE, ...) from them. The weighted means of per-run fits with fixed mean and width, which these
# macros held before, keep their values under the suffix Run (zrRatARun, ...). Writes tables/tab_p7groups.tex with both blocks.
# Uses from mk_p7rate.py: R, runs, LO, HI, GR, GL, S, K, KF, grp, wmean, kscorr, vA, gA, gB, gC, gD, gF, gAll. Own names carry the prefix _f / FG / FRN.
_fd = os.path.join(NOTE, 'logs', 'p7d')
_fgo = open(os.path.join(_fd, 'dp9fgo.txt')).read().splitlines()
assert any(l.startswith('DP9FGO DONE') for l in _fgo) and 'DP9FGO error lines 0' in _fgo, 'dp9fgo.txt: driver not done'
assert open(os.path.join(_fd, 'dp9f_fixed.txt')).read() == open(os.path.join(LG, 'dp9c.txt')).read(), 'dp9f.C does not reproduce dp9c.txt'
_fgr = {int(l.split()[0]): int(l.split()[1]) for l in open(os.path.join(_fd, 'groups.txt')) if l.strip()}
assert sorted(_fgr) == runs and all(GR[_fgr[r]][0] <= R[r]['nvx'] < GR[_fgr[r]][1] for r in runs), 'run groups of dp9fgo.sh differ from GR'
FG = {}; FRN = {}
for _l in open(os.path.join(_fd, 'dp9f.txt')).read().splitlines():
    _m = re.match(r'DP9F (E\d) (\S+) +runs (\d+) events (\d+) entries (\d+) \| free N ([-\d.]+) ([\d.]+) mu ([\d.]+) ([\d.]+) s ([\d.]+) ([\d.]+) chi2 ([\d.]+) (\d+) ok (\d) \| fixed N ([-\d.]+) ([\d.]+) chi2 ([\d.]+) (\d+)', _l)
    if _m:
        _g = _m.groups(); FG[(_g[0], _g[1])] = dict(runs=int(_g[2]), ent=int(_g[4]), N=float(_g[5]), eN=float(_g[6]), mu=float(_g[7]), emu=float(_g[8]), s=float(_g[9]), es=float(_g[10]), chi2=float(_g[11]), ndf=int(_g[12]), ok=_g[13] == '1', Nf=float(_g[14]), eNf=float(_g[15])); continue
    _m = re.match(r'DP9FR (E\d) (\d+) g (\d) entries (\d+) \| free N ([-\d.]+) ([\d.]+) mu ([\d.]+) ([\d.]+) s ([\d.]+) ([\d.]+) ok (\d) \| fixed N ([-\d.]+) ([\d.]+)', _l); assert _m, _l
    _g = _m.groups(); FRN[(_g[0], int(_g[1]))] = dict(ent=int(_g[3]), N=float(_g[4]), eN=float(_g[5]), mu=float(_g[6]), s=float(_g[8]), es=float(_g[9]), ok=_g[10] == '1', Nf=float(_g[11]), eNf=float(_g[12]))
assert len(FG) == 21 and len(FRN) == 90 and all(_v['ok'] for _v in FG.values()), 'dp9f.txt: lines missing or a group fit not usable'
_fruns = {'g%d' % _i: [r for r in runs if _fgr[r] == _i] for _i in range(4)}; _fruns['lo'] = LO; _fruns['hi'] = HI; _fruns['all'] = runs
for (_e, _g), _v in FG.items(): assert _v['runs'] == len(_fruns[_g]), (_e, _g)
for r in runs: assert abs(FRN[('E0', r)]['Nf'] - R[r]['N']) < 0.06, ('per-run fixed-width yield of dp9f.C differs from dp9b.txt', r)
def _fden(e, rs):  # E0: vertices alone in their crossing (events x nvx1 per event, as row A); E1: all crossing-1..359 vertices (events x sample vertices per event, as row C)
    return sum(R[r]['ev'] * R[r]['nvx1'] for r in rs) if e == 'E0' else sum(R[r]['ev'] * S[r][1] / S[r][0] for r in rs)
def _fpv(e, g, k='N'): _d = _fden(e, _fruns[g]) / 1e8; _v = FG[(e, g)]; return _v[k] / _d, _v['e' + k] / _d
def _fq(hi, lo): _q = hi[0] / lo[0]; return _q, _q * math.hypot(hi[1] / hi[0], lo[1] / lo[0]), (lo[0] - hi[0]) / math.hypot(lo[1], hi[1])
def _fk(key, rs, KK):  # K0S per sample vertex of a run group: summed yields / summed vertices
    _d = sum(S[r][1] for r in rs); return sum(KK[key][r][0] for r in rs) / _d, math.sqrt(sum(KK[key][r][1] ** 2 for r in rs)) / _d
def _fks(key, pw, KK=None):  # class E1 per vertex divided by (K0S per vertex of the group / of the low-rate runs)^pw
    KK = KK or K; _kl = _fk(key, LO, KK); _o = {}
    for _gn in ('g0', 'g1', 'g2', 'g3', 'lo', 'hi'):
        _k = _fk(key, _fruns[_gn], KK); _c = _fpv('E1', _gn); _f = (_k[0] / _kl[0]) ** pw; _o[_gn] = (_c[0] / _f, _c[0] / _f * math.hypot(_c[1] / _c[0], pw * _k[1] / _k[0]))
    return [_o['g%d' % _i] for _i in range(4)], _fq(_o['hi'], _o['lo'])
_fA = ([_fpv('E0', 'g%d' % _i) for _i in range(4)], _fq(_fpv('E0', 'hi'), _fpv('E0', 'lo'))); _fC = ([_fpv('E1', 'g%d' % _i) for _i in range(4)], _fq(_fpv('E1', 'hi'), _fpv('E1', 'lo')))
_fD = _fks('E1_DS', 1.0); _fE = _fks('E1_DS', 1.5); _fEall = _fks('E1_DA', 1.5); _fDk = _fks('E1_DS', 1.0, KF); _fEk = _fks('E1_DS', 1.5, KF)
_gDf = grp(kscorr('E1_DS', 1.0, KF)); _gFf = grp(kscorr('E1_DS', 1.5, KF))
# ---- table: summed histograms with free mean and width (headline), then weighted means of per-run fits with fixed mean and width ----
ng = [sum(1 for r in runs if a <= R[r]['nvx'] < b) for a, b in GR]
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{\Dpm\ yield per vertex ($10^{-8}$) in four groups of runs ordered by the number of crossing-1..359 vertices per event, $p_T$ 1.5--10 GeV/$c$. Upper block (headline values): Gaussian + quadratic fits to the summed mass histogram of each group with free mean and width; high/low from the fits to the summed histograms of the %d runs with $\geq17$ and the %d runs with $<17$ vertices per event (\fpath{scripts/p7d/dp9f.C}, \fpath{logs/p7d/dp9f.txt}). Lower block: weighted means of per-run fits with mean and width fixed to the all-run fit of the class, with the $\chi^2$ of a constant over the 30 runs (29 dof). A: one-vertex event class, per vertex alone in its crossing (lower block: \fpath{dp9.C}, \fpath{logs/p7/dp9b.txt}). B: as A after merging same-crossing vertices closer than 1~cm in $z$, per merged single crossing (\fpath{dvsfit.C}; per-run fits only). C: no one-vertex requirement, per vertex (lower block: \fpath{dp9c.C}). D, E: C divided by the K$^0_S$ per-vertex yield (D-like cuts, $L_{xy}<2$~cm, free-width K$^0_S$ fits) relative to the low-rate runs, to the power 1 and 1.5; in the upper block with the K$^0_S$ yield of the run group, in the lower block run by run. Denominators of B--E from 200 segments per run. Statistical errors only.}\label{tab:p7groups}' % (len(HI), len(LO)),
     r'\begin{tabular}{l|rrrr|r|r}\toprule', 'row & ' + ' & '.join('%s (%d runs)' % (GL[i], ng[i]) for i in range(4)) + r' & high/low & $\chi^2$\\\midrule',
     r'\multicolumn{7}{l}{summed histograms, free mean and width}\\']
for _nm, (_g4, _q) in (('A', _fA), ('C', _fC), ('D', _fD), ('E', _fE)):
    t.append(_nm + ' & ' + ' & '.join('%.1f%s%.1f' % (a, PM, b) for a, b in _g4) + ' & %.2f%s%.2f & ' % (_q[0], PM, _q[1]) + r'\\')
t.append(r'\midrule\multicolumn{7}{l}{weighted means of per-run fits, fixed mean and width}\\')
for nm, (g, q, c2) in rowsG:
    t.append(nm + ' & ' + ' & '.join('%.1f%s%.1f' % (a, PM, b) for a, b in g) + ' & %.2f%s%.2f & %.0f' % (q[0], PM, q[1], c2) + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(os.path.join(TB, 'tab_p7groups.tex'), 'w').write('\n'.join(t) + '\n')
def _f2(q): return '%.2f%s%.2f' % (q[0], PM, q[1])
def _f1(v): return '%.1f%s%.1f' % (v[0], PM, v[1])
# headline: summed histograms, free mean and width
setn('zrRatA', _f2(_fA[1])); setn('zrSigA', '%.1f' % _fA[1][2]); setn('zrRatC', _f2(_fC[1])); setn('zrSigC', '%.1f' % _fC[1][2])
setn('zrRatD', _f2(_fD[1])); setn('zrRatE', _f2(_fE[1])); setn('zrResD', '%.0f%s%.0f' % (100 * (1 - _fD[1][0]), PM, 100 * _fD[1][1])); setn('zrResSigD', '%.1f' % _fD[1][2])
setn('zrResE', '%.0f%s%.0f' % (100 * (1 - _fE[1][0]), PM, 100 * _fE[1][1])); setn('zrResSigE', '%.1f' % _fE[1][2]); setn('zrRatEall', _f2(_fEall[1]))
setn('zrRatDFix', _f2(_fDk[1])); setn('zrRatEFix', _f2(_fEk[1]))
setn('zrDropA', '%.0f' % (100 * (1 - _fA[1][0]))); setn('zrDropErrA', '%.0f' % (100 * _fA[1][1])); setn('zrLoA', _f1(_fpv('E0', 'lo'))); setn('zrHiA', _f1(_fpv('E0', 'hi'))); setn('zrLoC', _f1(_fpv('E1', 'lo'))); setn('zrHiC', _f1(_fpv('E1', 'hi')))
setn('zrLoNC', '%.0f%s%.0f' % (FG[('E1', 'lo')]['N'], PM, FG[('E1', 'lo')]['eN'])); setn('zrHiNC', '%.0f%s%.0f' % (FG[('E1', 'hi')]['N'], PM, FG[('E1', 'hi')]['eN']))
# the same summed histograms with mean and width fixed to the all-run fit; change of the yield
_fAx = _fq(_fpv('E0', 'hi', 'Nf'), _fpv('E0', 'lo', 'Nf')); _fCx = _fq(_fpv('E1', 'hi', 'Nf'), _fpv('E1', 'lo', 'Nf')); setn('zrRatAFixSum', _f2(_fAx)); setn('zrRatCFixSum', _f2(_fCx))
for _e, _nm in (('E0', ''), ('E1', 'C')):
    for _gn, _gl in (('hi', 'Hi'), ('lo', 'Lo')): setn('zrDpFix%s%s' % (_gl, _nm), '%+.1f' % (100 * (FG[(_e, _gn)]['Nf'] / FG[(_e, _gn)]['N'] - 1)))
    _a, _b = FG[(_e, 'lo')], FG[(_e, 'hi')]; setn('zrDpWidSig' + _nm, '%.1f' % ((_b['s'] - _a['s']) / math.hypot(_a['es'], _b['es'])))
    setn('zrDpChiLo' + _nm, '%.0f/%d' % (_a['chi2'], _a['ndf'])); setn('zrDpChiHi' + _nm, '%.0f/%d' % (_b['chi2'], _b['ndf']))
    if _e == 'E1': setn('zrDpWidLoC', _f1((_a['s'], _a['es']))); setn('zrDpWidHiC', _f1((_b['s'], _b['es'])))  # class E0: widths are quoted from dp8.C (zrLoSig, zrHiSig; same fits)
assert abs(FG[('E0', 'all')]['s'] - allfit[4]) < 0.06 and abs(FG[('E0', 'all')]['N'] - allfit[1]) < 0.06, 'all-run fit of dp9f.C differs from dp9b.txt'
# weighted means of per-run fits with fixed mean and width (the values these macros held before)
setn('zrRatARun', _f2(gA[1])); setn('zrSigARun', '%.1f' % gA[1][2]); setn('zrChiA', '%.0f' % gA[2]); setn('zrRatCRun', _f2(gC[1])); setn('zrChiC', '%.0f' % gC[2])
setn('zrRatDRun', _f2(gD[1])); setn('zrRatERun', _f2(gF[1])); setn('zrResERun', '%.0f%s%.0f' % (100 * (1 - gF[1][0]), PM, 100 * gF[1][1])); setn('zrResSigERun', '%.1f' % gF[1][2])
_l = wmean([vA[r] for r in LO]); _h = wmean([vA[r] for r in HI]); setn('zrLoARun', _f1(_l)); setn('zrHiARun', _f1(_h))
# per-run fits with free mean and width: spread of the fitted widths, runs with a width at a limit, weighted-mean ratio
_fw = [FRN[('E0', r)]['s'] for r in runs]; setn('zrDpRunWidMin', '%.0f' % min(_fw)); setn('zrDpRunWidMax', '%.0f' % max(_fw)); setn('zrDpRunLim', sum(1 for r in runs if not FRN[('E0', r)]['ok'])); assert num['zrDpRunLim'] == '1', 'the text says: 1 fit at a width limit'
setn('zrDpRunWidOut', sum(1 for r in runs if abs(FRN[('E0', r)]['s'] - allfit[4]) > 5))
_fv = {r: (FRN[('E0', r)]['N'] / (R[r]['ev'] * R[r]['nvx1']) * 1e8, max(FRN[('E0', r)]['eN'], 1.0) / (R[r]['ev'] * R[r]['nvx1']) * 1e8) for r in runs}; setn('zrRatARunFree', _f2(grp(_fv)[1]))
setn('zrRatARunFreeSum', '%.2f' % ((sum(FRN[('E0', r)]['N'] for r in HI) / _fden('E0', HI)) / (sum(FRN[('E0', r)]['N'] for r in LO) / _fden('E0', LO))))
