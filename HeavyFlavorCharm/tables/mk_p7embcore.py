# [hf-dplus-note] mk_p7embcore.py (2026-12-24): embedding block of mk_p7rate.py, executed there once per pass with the dict CF and the macro
# suffix SFX set: pass 'Nom' = emb8v8 (maps built with the TPC at its nominal position; logs embana_v8.txt, embmaps_v8.txt, emb8_*.txt) and
# pass '' = emb8v8t (maps built with the TPC at its survey position; logs embana_sv.txt, embmaps_sv.txt, embsv_*.txt from scripts/p7tilt3.sh).
# Efficiency table, track quality, azimuthally averaged bias, TPC-silicon dz0, sin(phi) bias (bphi.C), pT-integrated embedded mass (embmass3.C),
# mass peak versus pT against data (embmass4.C). Not a standalone script: uses rd, setn, num, be, lab, PM, TB of mk_p7rate.py.
VT = [CF['pre'] + x for x in ('81556', '80908', '81566')]; EV = {}; TQV = {}; BSV = {}; DZV = {}; EJV = {}
for l in rd(CF['ana']):
    if l.startswith('EFFCMP'):
        f = l.split(' | '); tag = f[0].split()[1]; m = re.search(r'all\s+(\d+)/\s*(\d+) = ([\d.]+) \+- ([\d.]+)', f[2]); x = re.search(r'x1-359 ([\d.]+) \+- ([\d.]+)', f[4])
        EV.setdefault(tag, []).append((int(m.group(1)), int(m.group(2)), float(x.group(1)), float(x.group(2))))
    elif l.startswith('TQ'):
        f = l.split(); tag = f[1]
        if f[2] == 'emb' and 'pt>=0.5&&pt<6' in l: m = re.search(r'N\s+(\d+) \| chi2/ndf<5 ([\d.]+) \+- ([\d.]+) \| in-vertex ([\d.]+) \+- ([\d.]+)', l); TQV[tag + 'e'] = [float(x) for x in m.groups()]
        if f[2] == 'data': m = re.search(r'N (\d+) \| chi2/ndf<5 ([\d.]+) \| in-vertex ([\d.]+) \| per event ([\d.]+)', l); TQV[tag + 'd'] = [float(x) for x in m.groups()]
    elif l.startswith('BSP2'):
        m = re.match(r'BSP2 (\S+)\s+all\s+(\S+)\s+N\s+(\d+) mean ([-+\d.]+) \+- ([\d.]+)', l)
        if m: BSV[(m.group(1), m.group(2))] = (100 * float(m.group(4)), 100 * float(m.group(5)))
    elif l.startswith('TSD4'):
        m = re.match(r'TSD4 (\S+)\s+dz0 (south|north)\S* N\s+(\d+) median ([-+\d.]+)', l)
        if m: DZV[(m.group(1), m.group(2))] = (float(m.group(4)), int(m.group(3)))
    elif l.startswith('EMBJOBS'):
        m = re.match(r'EMBJOBS (\d+) chunks (\d+) rc0 (\d+) dmatch (\d+) shift (.*?) maps (.*?) wall', l); sh = m.group(5).split()
        EJV[int(m.group(1))] = (int(m.group(2)), int(m.group(3)), int(m.group(4)), dict(zip(sh[1::2], sh[0::2])), m.group(6).split())
assert all(len(EV[x]) == 4 for x in VT) and all(EJV[r][:3] == (20, 20, 20) and EJV[r][3].get('8') == '20' for r in (81556, 80908, 81566)), EJV
MP = [l.split() for l in rd(CF['maps'])]; assert len(MP) == 4 and all(a[3] == CF['tilt'] and a[a.index('survey') + 1] == '0' and a[a.index('rc') + 1] == '0' for a in MP), MP
assert len(set(a[a.index('vsim') + 1] for a in MP)) == 1; setn('zrMapVd', MP[0][MP[0].index('vsim') + 1])
def wm2(a, b): w1 = 1 / a[1] ** 2; w2 = 1 / b[1] ** 2; return (a[0] * w1 + b[0] * w2) / (w1 + w2), 1 / math.sqrt(w1 + w2)
def rq2(a, b): q = a[0] / b[0]; return q, q * math.hypot(a[1] / a[0], b[1] / b[0])
def pm2(x, s=1, f='%.2f'): return (f + '%s' + f) % (s * x[0], PM, s * x[1])
t = [r'\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{3pt}',
     r'\caption{\Dpm\ embedding efficiency (truth-matched candidates after the production KFParticle cuts / generated D) in the high-rate run 81556 and the low-rate runs 80908 and 81566, 20 chunks of 250 events each, TrkEmbedding package distortion maps built with the run drift velocity and the TPC at its ' + CF['pos'] + r' position, TPC time shift 8, ana.591/2026p007 production macros (\fpath{job_emb8s1222.sh}). Four denominators (host vertex: the event has a usable host data vertex for the generated D; daughters accepted: all three with $p_T>0.2$~GeV/$c$ and $|\eta|<1.1$), for all generated D and for those embedded into crossings 1--359, the crossings of the data event class (efficiency and error from the log). Last column: run 81556 over the two low-rate runs combined (counts summed; inverse-variance mean for crossings 1--359). \fpath{effcmp.C}, \fpath{logs/p7/' + CF['ana'] + r'}. Binomial errors.}\label{' + CF['label'] + '}',
     r'\resizebox{\textwidth}{!}{\begin{tabular}{l|rr|rr|rr|r}\toprule', r'denominator & \multicolumn{2}{c|}{81556 (high rate)} & \multicolumn{2}{c|}{80908 (low rate)} & \multicolumn{2}{c|}{81566 (low rate)} & high/low\\\midrule']
RQ = {}
for i in range(4):
    e = [be(EV[x][i][0], EV[x][i][1]) for x in VT]; lo = be(EV[VT[1]][i][0] + EV[VT[2]][i][0], EV[VT[1]][i][1] + EV[VT[2]][i][1]); RQ[('a', i)] = rq2(e[0], lo); RQ[('alo', i)] = lo; RQ[('ae', i)] = e
    t.append(lab[i] + ''.join(' & %d/%d & %s\\%%' % (EV[x][i][0], EV[x][i][1], pm2(e[k], 100)) for k, x in enumerate(VT)) + ' & %s' % pm2(RQ[('a', i)]) + r'\\')
t.append(r'\midrule\multicolumn{8}{l}{generated D embedded into crossings 1--359}\\')
for i in range(1, 4):
    e = [(EV[x][i][2], EV[x][i][3]) for x in VT]; lo = wm2(e[1], e[2]); RQ[('x', i)] = rq2(e[0], lo); RQ[('xe', i)] = e; RQ[('xll', i)] = rq2(e[2], e[1])
    t.append(lab[i] + ''.join(' & & %s\\%%' % pm2(e[k], 100) for k in range(3)) + ' & %s' % pm2(RQ[('x', i)]) + r'\\')
t += [r'\bottomrule\end{tabular}}\end{table}']; open(os.path.join(TB, CF['tab']), 'w').write('\n'.join(t) + '\n')
setn('zrEffAllHi', pm2(RQ[('ae', 0)][0], 100)); setn('zrEffAllLo', pm2(RQ[('alo', 0)], 100)); setn('zrEffAllRat', pm2(RQ[('a', 0)]))
setn('zrVokHi', '%.0f' % (100 * EV[VT[0]][1][1] / EV[VT[0]][0][1])); setn('zrVokLo', '%.0f' % (100 * EV[VT[1]][1][1] / EV[VT[1]][0][1])); setn('zrVokLoB', '%.0f' % (100 * EV[VT[2]][1][1] / EV[VT[2]][0][1]))
setn('zrEffHi', pm2(RQ[('xe', 2)][0], 100)); setn('zrEffLo', pm2(RQ[('xe', 2)][1], 100)); setn('zrEffLoB', pm2(RQ[('xe', 2)][2], 100))
setn('zrEffRat', pm2(RQ[('x', 2)])); setn('zrEffLoLo', pm2(RQ[('xll', 2)])); setn('zrEffRatAllX', pm2(RQ[('a', 2)]))
setn('zrTqEmbHi', '%.3f' % TQV[CF['pre'] + '81556e'][1]); setn('zrTqEmbLo', '%.3f' % TQV[CF['pre'] + '80908e'][1]); setn('zrTqEmbLoB', '%.3f' % TQV[CF['pre'] + '81566e'][1]); setn('zrTqEmbRat', '%.3f' % (TQV[CF['pre'] + '81556e'][1] / TQV[CF['pre'] + '80908e'][1]))
setn('zrTqDatHi', '%.3f' % TQV[CF['pre'] + '81556d'][1]); setn('zrTqDatLo', '%.3f' % TQV[CF['pre'] + '80908d'][1]); setn('zrTqDatLoB', '%.3f' % TQV[CF['pre'] + '81566d'][1]); setn('zrTqDatRat', '%.3f' % (TQV[CF['pre'] + '81556d'][1] / TQV[CF['pre'] + '80908d'][1]))
setn('zrTqNemb', '%.0f' % TQV[CF['pre'] + '81556e'][0]); setn('zrTqTrkHi', '%.0f' % TQV[CF['pre'] + '81556d'][3]); setn('zrTqTrkLo', '%.0f' % TQV[CF['pre'] + '80908d'][3]); setn('zrTqTrkLoB', '%.0f' % TQV[CF['pre'] + '81566d'][3])
def blv(tag): return ', '.join('%s $%+.2f$%s%.2f' % ({'K-': 'K$^-$', 'K+': 'K$^+$', 'pi-': r'$\pi^-$', 'pi+': r'$\pi^+$'}[s], BSV[(tag, s)][0] if abs(BSV[(tag, s)][0]) >= 0.005 else 0.0, PM, BSV[(tag, s)][1]) for s in ('K-', 'K+', 'pi-', 'pi+'))
setn('zrBiasHi', blv(CF['pre'] + '81556')); setn('zrBiasLo', blv(CF['pre'] + '80908')); setn('zrBiasLoB', blv(CF['pre'] + '81566'))
for k, tg in (('Hi', CF['pre'] + '81556'), ('Lo', CF['pre'] + '80908'), ('LoB', CF['pre'] + '81566')): setn('zrDz' + k, '$%+.2f$ / $%+.2f$' % (DZV[(tg, 'south')][0], DZV[(tg, 'north')][0])); assert max(abs(DZV[(tg, s)][0]) for s in ('south', 'north')) < 0.2
PH = {}
for l in rd(CF['bphi']):
    m = re.match(r'BPH (\S+)\s+pT (\S+)\s+(all eta|eta<-0.4|\|eta\|<0.4|eta>0.4)\s+N\+\s+(\d+) N-\s+(\d+) \| odd: mean ([-+\d.]+) \+- ([\d.]+) sin ([-+\d.]+) \+- ([\d.]+) cos ([-+\d.]+) \+- ([\d.]+)', l)
    if m: PH[(m.group(1), m.group(2), m.group(3))] = (100 * float(m.group(8)), 100 * float(m.group(9)), 100 * float(m.group(10)), 100 * float(m.group(11)))
for k, eb in (('S', 'eta<-0.4'), ('Mid', '|eta|<0.4'), ('N', 'eta>0.4')):
    a = PH[(CF['pre'] + '80908', '2-10', eb)]; setn('zrPhi' + k, '$%+.1f$%s%.1f' % (a[0], PM, a[1]))
    for tg in CF['phicmp']: b = PH[(tg, '2-10', eb)]; assert abs(b[0] - a[0]) < 3 * math.hypot(a[1], b[1]), (tg, eb, a, b)
setn('zrPhiCosMax', '%.1f' % max(abs(PH[(tg, '2-10', eb)][2]) for tg in VT for eb in ('eta<-0.4', '|eta|<0.4', 'eta>0.4')))
EM = {}
for l in rd(CF['m3']):
    m = re.match(r'EMS (\S+)\s+(\S+)\s+(reco|corr) N\s+(\d+) \| core fit mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV', l)
    if m: EM[(m.group(1), m.group(2), m.group(3))] = (int(m.group(4)), float(m.group(5)), float(m.group(6)), float(m.group(7)), float(m.group(8)))
assert rd(CF['m3'])[0].strip() == 'EMSEL selection 1'
for k, g in (('Lo', 'lowNew'), ('Hi', 'highNew')):
    a = EM[(g, 'all', 'reco')]; b = EM[(g, 'all', 'corr')]; setn('zrEmN' + k, a[0]); setn('zrEmSig' + k, '%.1f%s%.1f' % (a[3], PM, a[4])); setn('zrEmSig' + k + 'Corr', '%.1f%s%.1f' % (b[3], PM, b[4]))
    setn('zrEmMu' + k, '%.1f%s%.1f' % (a[1], PM, a[2])); setn('zrEmMu' + k + 'Corr', '%.1f%s%.1f' % (b[1], PM, b[2]))
for k, f in (('Lo', 'dp8lo.txt'), ('Hi', 'dp8hi.txt')):
    for kk, pat in (('Raw', 'R_raw-recomputed'), ('', 'K_kappa-corrected')):
        x = [re.search(r'mu ([\d.]+) \+- ([\d.]+) MeV sigma ([\d.]+) \+- ([\d.]+) MeV', l) for l in rd(f) if l.startswith('DP8 ' + pat + ' pT 1.5-10')]; assert len(x) == 1, (f, pat)
        setn('zrDatSig' + kk + k, '%s%s%s' % (x[0].group(3), PM, x[0].group(4))); setn('zrDatMu' + kk + k, '%s%s%s' % (x[0].group(1), PM, x[0].group(2)))
# ---- end of the efficiency / bias / integrated-mass part ----
# ---- mass peak position and width versus D pT, data against embedding (embmass4.C; logs CF['m4'], CF['m4z']) ----
# EMP lines: embedding (group lowNew = runs 80908 + 81566, highNew = run 81556; reco = uncorrected, corr = own bias table), Gaussian core fit.
# DPD lines: data DP8 fits copied by the macro (R_raw-recomputed = uncorrected, K_kappa-corrected = NN momentum-scale map), 'data low rate' / 'data high rate'.
def q4rd(fn):
    e4 = {}; d4 = {}
    for l4 in rd(fn):
        m4 = re.match(r'EMP (\S+)\s+(reco|corr) pT ([\d.]+)-([\d.]+) \| N\s+(\d+) \| core fit mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV \| (used|not used)', l4)
        if m4: e4[(m4.group(1), m4.group(2), float(m4.group(3)), float(m4.group(4)))] = (int(m4.group(5)), float(m4.group(6)), float(m4.group(7)), float(m4.group(8)), float(m4.group(9)), m4.group(10) == 'used')
        m4 = re.match(r'DPD data (low|high) rate\s+(R_raw-recomputed|K_kappa-corrected)\s+pT ([\d.]+)-([\d.]+) \| N ([\d.]+) \+- ([\d.]+) \(([\d.]+) sigma\) \| mu ([\d.]+) \+- ([\d.]+) sigma ([\d.]+) \+- ([\d.]+) MeV \| (used|not used)', l4)
        if m4: d4[(m4.group(1), 'reco' if m4.group(2)[0] == 'R' else 'corr', float(m4.group(3)), float(m4.group(4)))] = (float(m4.group(5)), float(m4.group(8)), float(m4.group(9)), float(m4.group(10)), float(m4.group(11)), m4.group(12) == 'used')
    return e4, d4
E4, D4 = q4rd(CF['m4']); E4z, D4z = q4rd(CF['m4z'])
assert len(E4) == CF['nemp'] and len(D4) == 24 and len(E4z) == CF['nemp'], (len(E4), len(D4), len(E4z))
B4 = [(1.5, 2.0), (2.0, 3.0), (3.0, 4.0), (4.0, 6.0), (6.0, 10.0)]
def q4pm(v, e): return '%.1f%s%.1f' % (v, PM, e)
def q4pull(a, ea, b, eb): return (a - b) / math.hypot(ea, eb)
n4all = E4[('lowNew', 'reco', 1.5, 10.0)][0]; assert n4all == sum(E4[('lowNew', 'reco') + b][0] for b in B4) and str(n4all) == num['zrEmNLo' + SFX], n4all
setn('zrEpNHiPt', E4[('lowNew', 'reco', 6.0, 10.0)][0]); setn('zrEpFracHiPt', '%.0f' % (100. * E4[('lowNew', 'reco', 6.0, 10.0)][0] / n4all)); setn('zrEpNBelow', sum(E4[('lowNew', 'reco') + b][0] for b in B4[:3]))
# bins with a used embedding fit AND a used data fit, per rate group and version
ov4 = {(g, k): [b for b in B4 if E4[(g, k) + b][5] and D4[(r, k) + b][5]] for g, r in (('lowNew', 'low'), ('highNew', 'high')) for k in ('reco', 'corr')}
assert ov4[('lowNew', 'reco')] == [(4.0, 6.0)] and ov4[('lowNew', 'corr')] == [(4.0, 6.0)] and ov4[('highNew', 'reco')] == [] and ov4[('highNew', 'corr')] == [(4.0, 6.0)], ov4
assert not any(D4[(r, k, 6.0, 10.0)][5] for r in ('low', 'high') for k in ('reco', 'corr'))
bb = (4.0, 6.0); setn('zrEpNBin', E4[('lowNew', 'reco') + bb][0]); setn('zrEpNBinHi', E4[('highNew', 'corr') + bb][0])
for k4, kn in (('reco', ''), ('corr', 'Corr')):
    e = E4[('lowNew', k4) + bb]; d = D4[('low', k4) + bb]
    setn('zrEpSig' + kn, q4pm(e[3], e[4])); setn('zrDpSig' + kn, q4pm(d[3], d[4])); setn('zrEpMu' + kn, q4pm(e[1], e[2])); setn('zrDpMu' + kn, q4pm(d[1], d[2]))
    ps = q4pull(d[3], d[4], e[3], e[4]); pmu = q4pull(e[1], e[2], d[1], d[2]); assert ps > 0 and pmu > 0, (ps, pmu)
    setn('zrEpSigPull' + kn, '%.1f' % ps); setn('zrEpMuPull' + kn, '%.1f' % pmu); setn('zrEpMuDiff' + kn, '%.0f' % (e[1] - d[1]))
e = E4[('highNew', 'corr') + bb]; d = D4[('high', 'corr') + bb]; setn('zrEpSigHiCorr', q4pm(e[3], e[4])); setn('zrDpSigHiCorr', q4pm(d[3], d[4])); setn('zrEpSigHiPull', '%.1f' % abs(q4pull(d[3], d[4], e[3], e[4])))
# production cuts only (sel 0): the 3-4 GeV/c bin of the low-rate runs has enough embedded candidates
bz = (3.0, 4.0); assert all(E4z[('lowNew', k) + bz][5] and D4z[('low', k) + bz][5] for k in ('reco', 'corr')); setn('zrEqN', E4z[('lowNew', 'reco') + bz][0])
for k4, kn in (('reco', ''), ('corr', 'Corr')):
    e = E4z[('lowNew', k4) + bz]; d = D4z[('low', k4) + bz]; setn('zrEqSig' + kn, q4pm(e[3], e[4])); setn('zrDqSig' + kn, q4pm(d[3], d[4])); setn('zrEqSigPull' + kn, '%.1f' % q4pull(d[3], d[4], e[3], e[4])); assert d[3] > e[3]
d1 = D4[('low', 'corr', 1.5, 2.0)]; assert d1[5]; setn('zrDpMuFirst', q4pm(d1[1], d1[2]))
