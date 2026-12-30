# ks_trend.py: K0S yield per vertex of each run against vertices per event, from KSFREE lines (ksfit3.C, free mean and width) and the vertex
# counts of the 200-segment samples (DVS lines). Classes: E1_LA (the note's K0S quantity: per vertex of crossings 1-359, skim cuts, all Lxy) and
# E0_LA (one-vertex crossings, per single-vertex-crossing vertex). Optional prescale file (EVF lines): denominators x fraction of events kept.
# Usage: python3 ks_trend.py ksfree.txt dvs_s.txt groups.txt evf.txt|- outprefix "description"
import sys, math, re
kf, dvs, grp, evf, out, desc = sys.argv[1:7]
S = {}
for l in open(dvs):
    if not l.startswith('DVS ') or 'FAIL' in l: continue
    p = l.split('|'); f = p[0].split(); a = S.setdefault(int(f[1]), [0, 0, 0]); a[0] += int(f[3]); a[1] += int(f[4]); a[2] += int(f[5])
G = {int(a): int(b) for a, b in (l.split() for l in open(grp) if l.strip())}
F = {}
if evf != '-':
    for l in open(evf):
        m = re.match(r'EVF (\d+) .*\| fraction (\S+)', l)
        if m: F[int(m.group(1))] = float(m.group(2))
K = {}; bad = []
for l in open(kf):
    f = l.split()
    if not f or f[0] != 'KSFREE' or f[1] not in ('E1_LA', 'E0_LA'): continue
    r = int(f[2])
    if f[16] != '1': bad.append((f[1], r)); continue
    K.setdefault(f[1], {})[r] = (float(f[4]), max(float(f[5]), 1.0), float(f[10]))
def wfit(pts):
    S0 = sum(1 / e ** 2 for _, _, e in pts); Sx = sum(x / e ** 2 for x, _, e in pts); Sy = sum(y / e ** 2 for _, y, e in pts)
    Sxx = sum(x * x / e ** 2 for x, _, e in pts); Sxy = sum(x * y / e ** 2 for x, y, e in pts); D = S0 * Sxx - Sx * Sx
    b = (S0 * Sxy - Sx * Sy) / D; a = (Sxx * Sy - Sx * Sxy) / D; chi = sum(((y - a - b * x) / e) ** 2 for x, y, e in pts)
    c = Sy / S0; chc = sum(((y - c) / e) ** 2 for _, y, e in pts); return a, math.sqrt(Sxx / D), b, math.sqrt(S0 / D), chi, c, 1 / math.sqrt(S0), chc
L = open(out + '_summary.txt', 'w'); P = lambda s: (print(s), L.write(s + '\n'))
P('KST %s | runs with vertex counts %d, with a prescale fraction %d | free-width fits not usable: %s' % (desc, len(S), len(F), bad or 'none'))
rows = {}
for cl, col in (('E1_LA', 1), ('E0_LA', 2)):
    pts = []; T = open('%s_%s.txt' % (out, cl), 'w')
    for r in sorted(K.get(cl, {})):
        if r not in S or r not in G: continue
        fr = F.get(r, 1.0) if evf != '-' else 1.0
        if evf != '-' and r not in F: continue
        den = S[r][col] * fr; x = S[r][1] / S[r][0]; N, eN, sg = K[cl][r]; y, e = 1e3 * N / den, 1e3 * eN / den
        pts.append((x, y, e)); T.write('%d %d %.4f %.5f %.5f\n' % (r, G[r], x, y, e)); rows.setdefault(r, {})[cl] = (y, e, N, eN, sg, x, S[r][0], fr)
    T.close(); a, ea, b, eb, chi, c, ec, chc = wfit(pts)
    P('KST %s runs %d | y = a + b x: a %.4f +- %.4f b %.5f +- %.5f | chi2/ndf %.1f/%d | y(5) %.4f y(20) %.4f ratio %.3f | constant %.4f +- %.4f chi2/ndf %.1f/%d' % (cl, len(pts), a, ea, b, eb, chi, len(pts) - 2, a + 5 * b, a + 20 * b, (a + 20 * b) / (a + 5 * b), c, ec, chc, len(pts) - 1))
    for lo, hi in ((4, 7), (7, 10), (10, 13), (13, 17), (17, 23)):
        s = [(x, y, e) for x, y, e in pts if lo <= x < hi]
        if s: w = sum(1 / e ** 2 for _, _, e in s); P('KST %s bin %d-%d | runs %d | mean x %.2f | yield %.4f +- %.4f' % (cl, lo, hi, len(s), sum(x / e ** 2 for x, _, e in s) / w, sum(y / e ** 2 for _, y, e in s) / w, 1 / math.sqrt(w)))
GN = {0: '79477--79513', 1: 'note, low', 2: 'note, high', 3: '80858--80901'}; PM = r'$\pm$'
t = [r'\begin{table}[htbp]\centering\footnotesize', r'\caption{K$^0_S$ per vertex ($10^{-3}$) of each run, %s: free-width fits, skim cuts, all $L_{xy}$, K$^0_S$ $p_T$ 0.5--3 GeV/$c$, 200 track-DST segments per run. E1: per vertex of crossings 1--359; E0: one-vertex crossings, per single-vertex-crossing vertex.}' % desc,
     r'\begin{tabular}{rlrrrrr}\toprule', r'run & group & vertices/event & $N$ (E1) & per vertex (E1) & $\sigma$ (MeV, E1) & per vertex (E0)\\\midrule']
for r in sorted(rows):
    q = rows[r]; e1 = q.get('E1_LA'); e0 = q.get('E0_LA')
    t.append('%d & %s & %.2f & %.0f%s%.0f & %.3f%s%.3f & %.2f & %s' % (r, GN[G[r]], e1[5], e1[2], PM, e1[3], e1[0], PM, e1[1], e1[4], ('%.3f%s%.3f' % (e0[0], PM, e0[1])) if e0 else '--') + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']; open(out + '_tab.tex', 'w').write('\n'.join(t) + '\n'); P('KST table rows %d' % len(rows))
