#!/usr/bin/env python3
# ovl5.py (2026-12-29): K0S embedding efficiencies of all five embedded runs (level L = skim cuts of the data rate study, crossings 1-359,
# pT 0.5-3 GeV/c; kseff KSE lines) overlaid on the data K0S yield per vertex (class E1). One scale factor per sample (PYTHIA + K0S, single K0S) so
# that the 80908 point equals the data straight-line fit at the vertices per event of 80908. Usage: ovl5.py fitsummary.txt out.txt kseff files...
import sys, re
fits, out, files = sys.argv[1], sys.argv[2], sys.argv[3:]
X = {'79516': 4.043, '80913': 7.087, '80908': 10.250, '80893': 15.566, '81556': 22.145}   # vertices per event (vertex counts of the normalisation)
a = b = None
for l in open(fits):
    m = re.match(r'KST E1_LA runs (\d+) \| y = a \+ b x: a (\S+) \+- \S+ b (\S+)', l)
    if m: nr, a, b = int(m.group(1)), float(m.group(2)), float(m.group(3))
E = {}
for f in files:
    for l in open(f):
        m = re.match(r'KSE (ks|pyks)(\d+) x1 0\.5 3\.0 L (\d+) (\d+) (\S+) (\S+)', l)
        if m: E[(m.group(1), m.group(2))] = (int(m.group(3)), int(m.group(4)), float(m.group(5)), float(m.group(6)))
o = open(out, 'w'); y80908 = a + b * X['80908']
print('OVL5 data fit (%d runs): a %.4f b %.5f -> %.3f at 80908' % (nr, a, b, y80908))
for s, k, dx in ((0, 'pyks', 0.0), (1, 'ks', 0.35)):
    f = y80908 / E[(k, '80908')][2]
    for r in sorted(X, key=lambda r: X[r]):
        n, d, e, de = E[(k, r)]; o.write('%d %.3f %.4f %.4f\n' % (s, X[r] + dx, e * f, de * f))
        print('OVL5 %-4s %s vtx/evt %6.3f | eff %4d/%5d = %.4f +- %.4f | scaled %.3f +- %.3f | data fit %.3f | ratio to 80908 %.3f +- %.3f' % (
            k, r, X[r], n, d, e, de, e * f, de * f, a + b * X[r], e / E[(k, '80908')][2], e / E[(k, '80908')][2] * ((de / e) ** 2 + (E[(k, '80908')][3] / E[(k, '80908')][2]) ** 2) ** 0.5))
