# [emb-vtxtoy] MC-statistical error of the vertex/trigger efficiency (logs/vtxcls_p2_s1.txt) on the s7 results, by toys through the full chain.
#   gen <vtxfile> <outdir> <N> : N toy vertex files outdir/vtx_tNNN.txt. Every efficiency (tune, sample MB|K0S|Lambda|Lambdabar, class 0-6,
#                                both crossing classes) is redrawn as Binomial(n, eff)/n with n = its denominator (column 6 of the file);
#                                class 7 (all classes) is recomputed from the redrawn classes 0-6 when its n is their sum, so each toy is
#                                self-consistent. Toy 000 is the unchanged file (reproduction check). Needs numpy (run in the plotting venv).
#   sum <dir> <ref xs0 log> <out> : reads dir/xs0_tNNN.txt (xsec0.C logs of the toys), writes VTXTOY lines: relative rms over the toys per
#                                pT bin and for the integrals 0.6-4.5 (K0S, Lambda, Lambdabar, Lb/L, (L+Lb)/2K), per crossing class. Stdlib only.
import sys, re, math, glob, os
SP = {'K0S': 'K', 'Lambda': 'L', 'Lambdabar': 'B'}
def xs(fn):
    R, RR, I = {}, {}, {}
    for l in open(fn):
        w = l.split()
        if not w: continue
        if w[0] in ('XS0', 'XSX') and w[1] in SP:
            x = 0 if w[0] == 'XS0' else 1
            R[(x, SP[w[1]])] = {float(m[0]): float(m[1]) for m in re.findall(r'([\d.]+)-[\d.]+:([\d.]+)\+-([\d.]+)', l)}
        elif w[0] == 'XSRAT':
            x = 0 if w[1] == 'x0' else 1; k = 'BL' if w[2] == 'Lb/L' else 'BM'
            RR[(x, k)] = {float(m[0]): float(m[1]) for m in re.findall(r'([\d.]+)-[\d.]+:([\d.]+)\(', l)}
        elif w[0] == 'XSINT':
            m = re.search(r'crossing 0: ([\d.]+) \+- ([\d.]+) mb', l); I[(0, SP[w[1]])] = float(m[1])
        elif w[0] == 'XSINT1':
            m = re.search(r'\(0.6-4.5\) ([\d.]+) \+- ([\d.]+) mb', l); I[(1, SP[w[1]])] = float(m[1])
    for x in (0, 1):
        if all((x, s) in I for s in 'KLB'):
            I[(x, 'BL')] = I[(x, 'B')] / I[(x, 'L')]; I[(x, 'BM')] = (I[(x, 'L')] + I[(x, 'B')]) / 2 / I[(x, 'K')]
    return R, RR, I
def rms(v):
    m = sum(v) / len(v); return math.sqrt(sum((a - m) ** 2 for a in v) / (len(v) - 1)), m
if sys.argv[1] == 'gen':
    import numpy as np
    src, od, N = sys.argv[2], sys.argv[3], int(sys.argv[4]); os.makedirs(od, exist_ok=True)
    rows = [l.split() for l in open(src) if l.startswith('VTXCLS')]; assert len(rows) == 128 and all(len(r) == 7 for r in rows), len(rows)
    rng = np.random.default_rng(20261227)
    for t in range(N + 1):
        K = {}
        for r in rows:
            key = (r[1], r[2], r[6]); c = int(r[3]); e = float(r[4]); n = int(float(r[5]))
            K[(key, c)] = (rng.binomial(n, e) if (t and n > 0) else e * n, n)
        out = []
        for r in rows:
            key = (r[1], r[2], r[6]); c = int(r[3]); k, n = K[(key, c)]
            if c == 7 and t:
                ns = sum(K[(key, j)][1] for j in range(7))
                if ns == n: k = sum(K[(key, j)][0] for j in range(7))
            out.append(f"VTXCLS {r[1]} {r[2]} {c} {(k / n if n else float(r[4])):.5f} {n} {r[6]}")
        open(f'{od}/vtx_t{t:03d}.txt', 'w').write('\n'.join(out) + '\n')
    a = open(src).read().split(); b = open(f'{od}/vtx_t000.txt').read().split()
    print('VTXTOY gen', N, 'toys; toy 000 vs source: fields differing', sum(1 for i, j in zip(a, b) if i != j), 'of', len(a), len(b))
else:
    d, ref, out = sys.argv[2], sys.argv[3], sys.argv[4]
    R0, RR0, I0 = xs(ref); T = [xs(f) for f in sorted(glob.glob(d + '/xs0_t[0-9][0-9][0-9].txt')) if not f.endswith('t000.txt')]
    T = [t for t in T if len(t[2]) == 10]; o = [f'VTXTOY toys {len(T)} ref {os.path.basename(ref)}']
    if os.path.exists(d + '/xs0_t000.txt'):
        a = [l for l in open(d + '/xs0_t000.txt') if l.startswith('XS')]; b = [l for l in open(ref) if l.startswith('XS')]
        a = [re.sub(r'\S*xs0si', 'X', l) for l in a]; b = [re.sub(r'\S*xs0si', 'X', l) for l in b]
        o.append(f'VTXTOY reproduction toy 000 (unchanged vertex file) vs ref: {sum(1 for i, j in zip(a, b) if i != j) + abs(len(a) - len(b))} differing XS lines of {len(b)}')
    N = {'K': 'K0S', 'L': 'L', 'B': 'Lb', 'BL': 'Lb/L', 'BM': '(L+Lb)/2K'}
    for x in (0, 1):
        for k in ('K', 'L', 'B', 'BL', 'BM'):
            src0 = R0 if k in 'KLB' else RR0; s = []
            for lo in sorted(src0[(x, k)]):
                v = [(t[0] if k in 'KLB' else t[1])[(x, k)].get(lo) for t in T]; v = [a for a in v if a]
                if len(v) < 10 or not src0[(x, k)][lo]: continue
                r, m = rms(v); s.append(f'{lo:.2f}:{100 * r / src0[(x, k)][lo]:.2f}')
            o.append(f'VTXTOY x{x} {N[k]} rel.rms%: ' + ' '.join(s))
        s = []
        for k in ('K', 'L', 'B', 'BM', 'BL'):
            r, m = rms([t[2][(x, k)] for t in T]); s.append(f'{N[k]} {100 * r / I0[(x, k)]:.2f} (mean/ref {m / I0[(x, k)]:.4f})')
        o.append(f'VTXTOY x{x} integral(0.6-4.5) rel.rms%: ' + ' ; '.join(s) + f' (N={len(T)})')
    open(out, 'w').write('\n'.join(o) + '\n'); print('\n'.join(o[:2] + [l for l in o if 'integral' in l]))
