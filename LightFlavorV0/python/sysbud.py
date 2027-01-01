# [emb-sys7] systematic budget of the s7 sPHENIX/STAR ratios (per bin and integrated 0.6-4.5), from existing variation logs.
import re, math, json
L = 'logs/'
def rd(f): return open(L + f).read().splitlines()
SP = {'K0S': 'K', 'Lambda': 'L', 'Lambdabar': 'B'}
def xs(tag):
    """per-bin sPHENIX/STAR: R[(x, sp)] = {lo: (val, stat)}, ratios RR[(x, 'BL'|'BM')] = {lo: val}, integrals I[(x, sp)] = (val_mb, stat_mb, ratio)"""
    R, RR, I = {}, {}, {}
    for l in rd(f'xs0_{tag}.txt'):
        w = l.split()
        if not w: continue
        if w[0] in ('XS0', 'XSX') and w[1] in SP:
            x = 0 if w[0] == 'XS0' else 1
            R[(x, SP[w[1]])] = {float(m[0]): (float(m[1]), float(m[2])) for m in re.findall(r'([\d.]+)-[\d.]+:([\d.]+)\+-([\d.]+)', l)}
        elif w[0] == 'XSRAT':
            x = 0 if w[1] == 'x0' else 1; k = 'BL' if w[2] == 'Lb/L' else 'BM'
            RR[(x, k)] = {float(m[0]): float(m[1]) for m in re.findall(r'([\d.]+)-[\d.]+:([\d.]+)\(', l)}
        elif w[0] == 'XSINT':
            m = re.search(r'crossing 0: ([\d.]+) \+- ([\d.]+) mb \| STAR x [\d.]+ mb: ([\d.]+) mb \| ratio', l); I[(0, SP[w[1]])] = (float(m[1]), float(m[2]), float(m[3]))
        elif w[0] == 'XSINT1':
            m = re.search(r'\(0.6-4.5\) ([\d.]+) \+- ([\d.]+) mb \| STAR x [\d.]+ mb ([\d.]+)', l); I[(1, SP[w[1]])] = (float(m[1]), float(m[2]), float(m[3]))
    return R, RR, I
V = {t: xs(t) for t in ('s7', 's7n25', 's7n35', 's7va', 's6', 's6p3', 's6p5', 's5', 's7k0')}  # [k7def] + s7k0
# cut variation (CUTSUM, data/embedding double ratio, s6 selection) and efficiency toys (EFFTOY, embedding statistics, 200 toys)
CS, CSI = {}, {}
for l in rd('cutsys6.txt'):
    m = re.match(r'CUTSUM x(\d) (\S+)\s+total', l)
    if not m: continue
    k = {'K_S0': 'K', 'Lambda0': 'L', 'Lambda0bar': 'B', '(L+Lb)/2K': 'BM', 'Lb/L': 'BL'}[m[2]]; x = int(m[1])
    CS[(x, k)] = {float(a): float(b) / 100 for a, b in re.findall(r' ([\d.]+):([\d.]+)%', l)}
    CSI[(x, k)] = float(re.search(r'all:([\d.]+)%', l)[1]) / 100
TY, TYI = {}, {}
for l in rd('cls4m_s6t.txt'):
    m = re.match(r'EFFTOY (x0|xx) (\S+) rel\.rms%: (.*)', l)
    if not m: continue
    x = 0 if m[1] == 'x0' else 1
    if m[2].startswith('integral'):
        d = dict(re.findall(r'(K0S|L|Lb|\(L\+Lb\)/2K|Lb/L) ([\d.]+)', m[3])); TYI.update({(x, 'K'): float(d['K0S']) / 100, (x, 'L'): float(d['L']) / 100, (x, 'B'): float(d['Lb']) / 100, (x, 'BM'): float(d['(L+Lb)/2K']) / 100, (x, 'BL'): float(d['Lb/L']) / 100})
    else:
        k = {'K_S0': 'K', 'Lambda0': 'L', 'Lambda0bar': 'B', '(L+Lb)/2K': 'BM', 'Lb/L': 'BL'}[m[2]]
        TY[(x, k)] = {float(a): float(b) / 100 for a, b in re.findall(r'([\d.]+):([\d.]+)', m[3])}
# [emb-vtxtoy 2026-12-27] MC statistics of the vertex/trigger efficiency (crossing-0 pure simulation and crossings 1-359 embedded simulation):
# relative rms of the s7 result over 60 toys of the vertex file, each run through effcls4 + xsec0 (scripts/vtxtoy.sh, vtxtoy.py; logs/vtxtoy.txt)
VT, VTI = {}, {}
for l in rd('vtxtoy.txt'):
    m = re.match(r'VTXTOY x(\d) (\S+) rel\.rms%: (.*)', l)
    if not m: continue
    x = int(m[1])
    if m[2].startswith('integral'):
        d = dict(re.findall(r'(K0S|L|Lb|\(L\+Lb\)/2K|Lb/L) ([\d.]+) \(', m[3])); VTI.update({(x, 'K'): float(d['K0S']) / 100, (x, 'L'): float(d['L']) / 100, (x, 'B'): float(d['Lb']) / 100, (x, 'BM'): float(d['(L+Lb)/2K']) / 100, (x, 'BL'): float(d['Lb/L']) / 100})
    else:
        VT[(x, {'K0S': 'K', 'L': 'L', 'Lb': 'B', '(L+Lb)/2K': 'BM', 'Lb/L': 'BL'}[m[2]])] = {float(a): float(b) / 100 for a, b in re.findall(r'([\d.]+):([\d.]+)', m[3])}
assert len(VT) == 10 and len(VTI) == 10, (len(VT), len(VTI))
def near(d, lo):  # value of the coarse bin containing lo
    ks = sorted(d); c = [k for k in ks if k <= lo + 1e-6]; return d[c[-1]] if c else d[ks[0]]
# STAR (total errors per point) averaged over a bin: relative error
exec(open('stardata.h').read().replace('const int', '').replace('double ', '').replace('[]', '').replace('{', '[').replace('}', ']').replace('//', '#').replace('\n ', '\n'))
ST = {'K': (xK, yK, eyK), 'L': (xL, yL, eyL), 'B': (xLB, yLB, eyLB)}
def strel(s, lo, hi):
    x, y, e = ST[s]; r = [e[i] / y[i] for i in range(len(x)) if lo - 1e-6 <= x[i] <= hi + 1e-6]
    if not r: i = min(range(len(x)), key=lambda i: abs(x[i] - (lo + hi) / 2)); r = [e[i] / y[i]]
    return sum(r) / len(r)
def stardsig(s, lo, hi):  # STAR dN/dy in [lo,hi] (point-wise 2 pi pT y dpT over STAR points inside)
    x, y, e = ST[s]; v = sum(2 * math.pi * x[i] * y[i] * 2 * (0.05 if x[i] < 1 else 0.1 if x[i] < 3 else 0.25) for i in range(len(x)) if lo - 1e-6 <= x[i] <= hi + 1e-6)
    ev = sum(2 * math.pi * x[i] * e[i] * 2 * (0.05 if x[i] < 1 else 0.1 if x[i] < 3 else 0.25) for i in range(len(x)) if lo - 1e-6 <= x[i] <= hi + 1e-6); return v, ev
# signal extraction (approved 2026-12-15, from the fit/count check): Lb/L 10% below 1.2, 2% above; K0S 2% below 2.0, 5% above 2.4 (3.5% between)
def sext(k, lo):
    if k == 'K': return 0.02 if lo < 2.0 - 1e-6 else (0.035 if lo < 2.4 - 1e-6 else 0.05)
    if k == 'BL': return 0.10 if lo < 1.2 - 1e-6 else 0.02
    if k in ('L', 'B'): return (0.10 if lo < 1.2 - 1e-6 else 0.02) / math.sqrt(2)   # split of the Lb/L value
    if k == 'BM': return math.hypot(math.hypot(sext('L', lo), sext('B', lo)) / 2, sext('K', lo))
COMP = ['cut', 'embstat', 'smooth', 'pid', 'kpid', 'vtxcls', 'vtxstat', 'sigext', 'pool']  # [k7def] kpid = K0S dE/dx cut on/off
def comps(x, k, lo):
    """relative systematic components of sPHENIX quantity k (K, L, B, BL, BM) at bin lo, crossing x"""
    c = {}
    c['cut'] = near(CS[(x, k)], lo); c['embstat'] = near(TY[(x, k)], lo) if lo in TY[(x, k)] else near(TY[(x, k)], lo)
    def val(tag):
        R, RR, I = V[tag]
        if k in ('BL', 'BM'): return RR[(x, k)].get(lo)
        return R[(x, k)][lo][0] if lo in R[(x, k)] else None
    def dev(a, *bs):
        va = val(a); ds = [abs(val(b) / va - 1) for b in bs if va and val(b)]; return max(ds) if ds else 0.0
    c['smooth'] = dev('s6', 's6p3', 's6p5')
    c['pid'] = dev('s7', 's7n25', 's7n35')  # [k7def] K0S carries the dE/dx cut too
    c['kpid'] = dev('s7', 's7k0') if k in ('K', 'BM') else 0.0
    c['vtxcls'] = dev('s7', 's7va')
    c['vtxstat'] = VT[(x, k)][lo]
    c['sigext'] = sext(k, lo)
    pl = dev('s6', 's5') if k in ('L', 'B', 'BL') else 0.0   # pooled vs per-crossing eps_L/eps_Lb shape (approved: crossing spread)
    if k in ('L', 'B'): pl = dev('s6', 's5') / 1.0
    c['pool'] = pl if k != 'BM' else 0.0
    return c
out = {}
R7, RR7, I7 = V['s7']
for x in (0, 1):
    for k in ('K', 'L', 'B', 'BL', 'BM'):
        rows = []
        bins = sorted(R7[(x, k)]) if k in ('K', 'L', 'B') else sorted(RR7[(x, k)])
        for lo in bins:
            if lo < 0.6 - 1e-6 or lo > 4.0 + 1e-6: continue
            hi = round(lo + (0.1 if lo < 1.2 - 1e-6 else 0.2 if lo < 3.0 - 1e-6 else 0.5), 2)
            if k in ('K', 'L', 'B'): v, st = R7[(x, k)][lo]; st /= v; ss = strel(k, lo, hi)
            else:
                v = RR7[(x, k)][lo]; a = [R7[(x, s)][lo][1] / R7[(x, s)][lo][0] for s in ('L', 'B')]
                st = math.hypot(*a) if k == 'BL' else math.hypot(math.hypot(*a) / 2, R7[(x, 'K')][lo][1] / R7[(x, 'K')][lo][0])
                ss = math.hypot(strel('L', lo, hi), strel('B', lo, hi)) if k == 'BL' else math.hypot(math.hypot(strel('L', lo, hi), strel('B', lo, hi)) / 2, strel('K', lo, hi))
            c = comps(x, k, lo); sy = math.sqrt(sum(e * e for e in c.values()))
            rows.append(dict(lo=lo, hi=hi, v=v, stat=st, sys=sy, star=ss, **c))
        out[(x, k)] = rows
# integrated 0.6-4.5: component = yield-weighted linear sum per bin (fully correlated within a component), STAR = linear sum of point errors
INT = {}
for x in (0, 1):
    for k in ('K', 'L', 'B'):
        v, st, sv = I7[(x, k)]; r = v / sv
        w = {}; tot = 0
        for row in out[(x, k)]:
            sd, _ = stardsig(k, row['lo'], row['hi']); w[row['lo']] = row['v'] * sd; tot += row['v'] * sd
        c = {n: sum(w[row['lo']] * row[n] for row in out[(x, k)]) / tot for n in COMP}
        c['cut'] = CSI[(x, k)]; c['embstat'] = TYI[(x, k)]; c['vtxstat'] = VTI[(x, k)]
        def iv(tag): return V[tag][2].get((x, k), (None,))[0]
        def idev(a, *bs): return max([abs(iv(b) / iv(a) - 1) for b in bs if iv(b) and iv(a)] or [0.0])
        c['smooth'] = idev('s6', 's6p3', 's6p5'); c['pid'] = idev('s7', 's7n25', 's7n35'); c['vtxcls'] = idev('s7', 's7va'); c['kpid'] = idev('s7', 's7k0') if k == 'K' else 0.0  # [k7def]
        c['pool'] = idev('s6', 's5') if (k != 'K' and V['s5'][2].get((x, k))) else (c['pool'] if k != 'K' else 0.0)
        _, se = stardsig(k, 0.6, 4.5); sdv, _ = stardsig(k, 0.6, 4.5)
        INT[(x, k)] = dict(v=r, stat=st / v, sys=math.sqrt(sum(e * e for e in c.values())), star=se / sdv, **c)
    # ratios of the integrals
    for k, f in (('BL', lambda a: a['B'] / a['L']), ('BM', lambda a: (a['L'] + a['B']) / 2 / a['K'])):
        a = {s: INT[(x, s)]['v'] for s in 'KLB'}
        c = {n: (math.hypot(INT[(x, 'L')][n], INT[(x, 'B')][n]) if n in ('sigext', 'pool') else 0.0) for n in COMP}
        if k == 'BM': c['sigext'] = math.hypot(math.hypot(INT[(x, 'L')]['sigext'], INT[(x, 'B')]['sigext']) / 2, INT[(x, 'K')]['sigext']); c['pool'] = 0.0
        c['cut'] = CSI[(x, k)]; c['embstat'] = TYI[(x, k)]; c['vtxstat'] = VTI[(x, k)]
        def rv(tag):
            I = V[tag][2]; q = {s: I.get((x, s)) for s in 'KLB'}
            if not all(q.values()): return None
            r = {s: q[s][0] / q[s][2] for s in 'KLB'}; return f(r)
        def rdev(a, *bs): return max([abs(rv(b) / rv(a) - 1) for b in bs if rv(b) and rv(a)] or [0.0])
        c['smooth'] = rdev('s6', 's6p3', 's6p5'); c['pid'] = rdev('s7', 's7n25', 's7n35'); c['vtxcls'] = rdev('s7', 's7va'); c['kpid'] = rdev('s7', 's7k0') if k == 'BM' else 0.0  # [k7def]
        if k == 'BL' and rv('s5'): c['pool'] = rdev('s6', 's5')
        sl, sb, sk = INT[(x, 'L')]['star'], INT[(x, 'B')]['star'], INT[(x, 'K')]['star']
        st = math.hypot(INT[(x, 'L')]['stat'], INT[(x, 'B')]['stat']) if k == 'BL' else math.hypot(math.hypot(INT[(x, 'L')]['stat'], INT[(x, 'B')]['stat']) / 2, INT[(x, 'K')]['stat'])
        INT[(x, k)] = dict(v=f(a), stat=st, sys=math.sqrt(sum(e * e for e in c.values())), star=math.hypot(sl, sb) if k == 'BL' else math.hypot(math.hypot(sl, sb) / 2, sk), **c)
json.dump({'bins': {f'{x}_{k}': v for (x, k), v in out.items()}, 'int': {f'{x}_{k}': v for (x, k), v in INT.items()}}, open('sysbud.json', 'w'), indent=1)
N = {'K': 'K0S', 'L': 'Lambda', 'B': 'Lbar', 'BL': 'Lbar/L', 'BM': '(L+Lb)/2K'}
for x in (0, 1):
    print(f'== INTEGRATED x{x}')
    for k in ('K', 'L', 'B', 'BL', 'BM'):
        d = INT[(x, k)]; print(f"{N[k]:10s} {d['v']:.3f} stat {100*d['stat']:.1f}% sys {100*d['sys']:.1f}% STAR {100*d['star']:.1f}% | " + ' '.join(f"{n} {100*d[n]:.1f}" for n in COMP))
for x in (0, 1):
    for k in ('K', 'L', 'B', 'BL', 'BM'):
        print(f'== x{x} {N[k]}')
        for r in out[(x, k)]: print(f"{r['lo']:.2f}-{r['hi']:.2f} {r['v']:.3f} stat {100*r['stat']:.1f} sys {100*r['sys']:.1f} STAR {100*r['star']:.1f} | " + ' '.join(f"{n} {100*r[n]:.1f}" for n in COMP))
