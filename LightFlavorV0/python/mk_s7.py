#!/usr/bin/env python3
# [emb-s7] tables + macros for Sec. 08r2_s7 (s7 = s6 + data dE/dx PID cut) from logs/xs0_{s6,s7,s7n25,s7n35}.txt and logs/pideff7.txt
# XS0/XSX lines: data / (STAR x sigma_NSD) per pT bin (crossing 0 / crossings 1-359, per collision); XSRAT: ratio(data/STAR) per bin
import re, os
D = os.path.dirname(os.path.abspath(__file__)) + '/..'
L, T = D + '/logs', D + '/analysis_note/tables'
V = ['s6', 's7', 's7n25', 's7n35']
# [emb-s7v 2026-12-26, emb-s7p 2026-12-27] 's6' is read from xs0_s6v.txt = s6 inputs with the same crossing-0 vertex efficiency as s7 (production finder cuts,
# previous Acts payloads pinned: logs/vtxcls_p2_s1.txt, sample inelp). The inelv version (payloads of 12-15) is kept as xs0_s6vV.txt.
FN = {'s6': 's6v'}
def rd(v):
    r = {}
    for l in open(f'{L}/xs0_{FN.get(v, v)}.txt'):
        m = re.match(r'(XS0|XSX) (K0S|Lambda|Lambdabar)\s+(.*)', l)
        if m:
            for a, b, c, e in re.findall(r'([\d.]+)-([\d.]+):([\d.]+)\+-([\d.]+)', m.group(3)): r[(m.group(1), m.group(2), a)] = (float(c), float(e))
        m = re.match(r'XSINT (K0S|Lambda|Lambdabar)\s+dsigma/dy\(0.6-4.5\) crossing 0: ([\d.]+) \+- ([\d.]+) mb \| STAR x 30.0 mb: ([\d.]+) mb \| ratio ([\d.]+)', l)
        if m: r[('INT0', m.group(1))] = (float(m.group(2)), float(m.group(3)), float(m.group(5)))
        m = re.match(r'XSINT1 (K0S|Lambda|Lambdabar)\s+crossings 1-359 x sigma_inel 42.0 mb: dsigma/dy\(0.6-4.5\) ([\d.]+) \+- ([\d.]+) mb \| STAR x 30.0 mb [\d.]+ \| ratio ([\d.]+)', l)
        if m: r[('INT1', m.group(1))] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
        m = re.match(r'XSRAT (x[01]) (Lb/L|\(L\+Lb\)/2K)\s+(.*)', l)
        if m:
            for a, b, q, dd, st in re.findall(r'([\d.]+)-([\d.]+):([\d.]+)\(([\d.]+)/([\d.]+)\)', m.group(3)): r[('RAT', m.group(1), m.group(2), a)] = (float(q), float(dd), float(st))
    return r
R = {v: rd(v) for v in V}
E = {}
for l in open(f'{L}/pideff7.txt'):
    m = re.match(r'PIDEFF x(\d) (\S+)\s+b(\d+)\s+pT ([\d.]+)-([\d.]+) eps_p ([\d.]+) eps_pi ([\d.]+) eps_PID\(3 sigma\) ([\d.]+) \| 2.5 sigma ([\d.]+) 3.5 sigma ([\d.]+)', l)
    if m: E[(int(m.group(1)), m.group(2), m.group(4))] = tuple(float(m.group(i)) for i in range(6, 11)) + (m.group(5),)
assert len(E) == 52, len(E)
SP = {'Lambda': r'\Lam', 'Lambdabar': r'\Lbar'}
mac = []
def nm(*a): return ''.join(a)
# integrated
LET = {'Lambda': 'L', 'Lambdabar': 'B', 'K0S': 'K'}
for sp in ('Lambda', 'Lambdabar'):
    for x, k in (('INT0', 'Z'), ('INT1', 'X')):
        for v, t in zip(V, ('Six', 'Sev', 'Low', 'Hig')):
            mac.append((f'sv{LET[sp]}{k}{t}', '%.3f' % R[v][(x, sp)][2]))
# cut-width spread (half of 3.5 - 2.5 sigma, relative to s7) and s7/s6 per bin, crossings 1-359 and 0
bins = sorted({k[2] for k in R['s7'] if k[0] == 'XSX' and k[1] == 'Lambda'}, key=float)
bins = [b for b in bins if float(b) < 2.4 - 1e-6]
spr = {}
for sp in ('Lambda', 'Lambdabar'):
    for x in ('XS0', 'XSX'):
        for b in bins:
            n, lo, hi, s6 = R['s7'][(x, sp, b)][0], R['s7n25'][(x, sp, b)][0], R['s7n35'][(x, sp, b)][0], R['s6'][(x, sp, b)][0]
            spr[(sp, x, b)] = (max(abs(hi - n), abs(lo - n)) / n, n / s6)
def mx(sel): return max(v[0] for k, v in spr.items() if sel(k))
mac.append(('svSprLow', '%.1f' % (100 * mx(lambda k: float(k[2]) < 0.7 - 1e-6))))   # 0.6-0.7 bin
mac.append(('svSprSec', '%.1f' % (100 * mx(lambda k: abs(float(k[2]) - 0.7) < 1e-6))))  # 0.7-0.8 bin
mac.append(('svSprHigh', '%.1f' % (100 * mx(lambda k: float(k[2]) >= 0.8 - 1e-6))))  # 0.8-2.4, incl. statistically limited bins
mac.append(('svSprMidr', '%.1f' % (100 * mx(lambda k: 0.8 - 1e-6 <= float(k[2]) < 1.8 - 1e-6))))  # 0.8-1.8
ints = [abs(R[v][(x, sp)][2] / R['s7'][(x, sp)][2] - 1) for v in ('s7n25', 's7n35') for x in ('INT0', 'INT1') for sp in ('Lambda', 'Lambdabar')]
mac.append(('svSprInt', '%.1f' % (100 * max(ints))))
hi6 = [spr[k][1] for k in spr if float(k[2]) >= 0.9 - 1e-6]
mac.append(('svHighLo', '%.3f' % min(hi6))); mac.append(('svHighHi', '%.3f' % max(hi6)))
ep3 = [E[k][2] for k in E if float(k[2]) >= 1.0 - 1e-6]
mac.append(('svEffHighLo', '%.2f' % min(ep3))); mac.append(('svEffHighHi', '%.2f' % max(ep3)))
mac.append(('svEffLamLow', '%.3f' % E[(1, 'Lambda0', '0.6')][2])); mac.append(('svEffLbLow', '%.3f' % E[(1, 'Lambda0bar', '0.6')][2]))
for v in V: assert R[v][('INT0', 'K0S')] == R['s6'][('INT0', 'K0S')]
with open(f'{T}/numbers_s7.tex', 'w') as f:
    for a, b in mac: f.write('\\newcommand{\\%s}{%s}\n' % (a, b))
assert not any(re.search(r'\d', a) for a, b in mac), [a for a, b in mac if re.search(r'\d', a)]
# table: integrated
with open(f'{T}/tab_s7_int.tex', 'w') as f:
    f.write('\\begin{table}[htbp]\\centering\\small\n\\begin{tabular}{@{}llccccc@{}}\\toprule\n')
    f.write(' & & s6 & s7 ($3\\sigma$) & $2.5\\sigma$ & $3.5\\sigma$ & s7/s6\\\\\\midrule\n')
    for x, lab in (('INT0', 'crossing 0, $\\sigma_\\mathrm{MBD}=24$~mb'), ('INT1', 'crossings 1--359 $\\times$ 42~mb')):
        for sp in ('K0S', 'Lambda', 'Lambdabar'):
            r = [R[v][(x, sp)] for v in V]
            f.write('%s & %s & %s\\\\\n' % (lab if sp == 'K0S' else '', {'K0S': '\\KS', **SP}[sp], ' & '.join('%.3f' % q[2] for q in r) + ' & %.3f' % (r[1][0] / r[0][0])))
        if x == 'INT0': f.write('\\midrule\n')
    f.write('\\bottomrule\\end{tabular}\n\\caption{Integrated $d\\sigma/dy$ ($0.6\\le\\pT<4.5$~GeV/$c$) relative to STAR$\\times\\sigma_\\mathrm{NSD}=30$~mb for the s6 selection, s7 (PID cut at $3\\sigma$, default) and the PID-cut widths $2.5\\sigma$ and $3.5\\sigma$; last column: s7 / s6 cross section. \\KS\\ is unchanged by construction. Logs \\texttt{xs0\\_s6.txt}, \\texttt{xs0\\_s7*.txt}.}\\label{tab:s7int}\n\\end{table}\n')
# table: per bin spectra
with open(f'{T}/tab_s7_bins.tex', 'w') as f:
    f.write('\\begin{table}[htbp]\\centering\\footnotesize\\setlength{\\tabcolsep}{3pt}\n\\begin{tabular}{@{}lcccccc@{}}\\toprule\n')
    f.write('\\pT\\ [GeV/$c$] & \\Lam\\ s6 & \\Lam\\ s7 & \\Lam\\ width & \\Lbar\\ s6 & \\Lbar\\ s7 & \\Lbar\\ width\\\\\\midrule\n')
    for x, lab in (('XS0', 'crossing 0 (bit 12), absolute'), ('XSX', 'crossings 1--359, per collision $\\times\\,\\sigma_\\mathrm{inel}=42$~mb')):
        f.write('\\multicolumn{7}{@{}l}{\\emph{%s}}\\\\\n' % lab)
        for b in bins:
            hi = [k for k in R['s7'] if k[0] == x and k[1] == 'Lambda' and k[2] == b]
            ub = '%.2f' % [float(q) for q in sorted({kk[2] for kk in R['s7'] if kk[0] == x and kk[1] == 'Lambda'}, key=float) if float(q) > float(b)][0]
            cells = []
            for sp in ('Lambda', 'Lambdabar'):
                s6, s7 = R['s6'][(x, sp, b)], R['s7'][(x, sp, b)]
                cells += ['%.3f' % s6[0], '%.3f\\ensuremath{\\pm}%.3f' % s7, '%.1f\\%%' % (100 * spr[(sp, x, b)][0])]
            f.write('%.2f--%s & %s\\\\\n' % (float(b), ub, ' & '.join(cells)))
    f.write('\\bottomrule\\end{tabular}\n\\caption{\\Lam\\ and \\Lbar\\ spectra relative to STAR per \\pT\\ bin, s6 vs s7 (stat.\\ error on s7). \\emph{width}: largest relative change of s7 when the PID cut is moved to $2.5\\sigma$ or $3.5\\sigma$ (efficiency recomputed for each width). Bins above 2.4~GeV/$c$ change by less than the statistical error and are omitted.}\\label{tab:s7bins}\n\\end{table}\n')
# table: ratios
with open(f'{T}/tab_s7_rat.tex', 'w') as f:
    f.write('\\begin{table}[htbp]\\centering\\footnotesize\\setlength{\\tabcolsep}{3pt}\n\\begin{tabular}{@{}lcccccc@{}}\\toprule\n')
    f.write(' & \\multicolumn{3}{c}{$\\bar\\Lambda/\\Lambda$} & \\multicolumn{3}{c}{$(\\Lambda+\\bar\\Lambda)/2\\mathrm{K^0_S}$}\\\\\n\\pT\\ [GeV/$c$] & s6 & s7 & STAR & s6 & s7 & STAR\\\\\\midrule\n')
    for x, lab in (('x0', 'crossing 0 (bit 12)'), ('x1', 'crossings 1--359')):
        f.write('\\multicolumn{7}{@{}l}{\\emph{%s}}\\\\\n' % lab)
        rb = sorted({k[3] for k in R['s7'] if k[0] == 'RAT' and k[1] == x and k[2] == 'Lb/L'}, key=float)
        for i, b in enumerate(rb):
            if float(b) >= 2.4 - 1e-6: break
            c = []
            for q in ('Lb/L', '(L+Lb)/2K'):
                c += ['%.3f' % R['s6'][('RAT', x, q, b)][1], '%.3f' % R['s7'][('RAT', x, q, b)][1], '%.3f' % R['s7'][('RAT', x, q, b)][2]]
            f.write('%.2f--%.2f & %s\\\\\n' % (float(b), float(rb[i + 1]), ' & '.join(c)))
    f.write('\\bottomrule\\end{tabular}\n\\caption{Particle ratios s6 vs s7 with the STAR values averaged over each bin. Logs \\texttt{xs0\\_s6v.txt}, \\texttt{xs0\\_s7.txt} (XSRAT lines).}\\label{tab:s7rat}\n\\end{table}\n')
# table: PID efficiency
with open(f'{T}/tab_s7_eff.tex', 'w') as f:
    f.write('\\begin{table}[htbp]\\centering\\footnotesize\\setlength{\\tabcolsep}{3pt}\n\\begin{tabular}{@{}lcccccccc@{}}\\toprule\n')
    f.write(' & \\multicolumn{4}{c}{\\Lam} & \\multicolumn{4}{c}{\\Lbar}\\\\\n\\pT\\ [GeV/$c$] & $\\varepsilon_p$ & $\\varepsilon_\\pi$ & $\\varepsilon_\\mathrm{PID}$ & ($2.5\\sigma$/$3.5\\sigma$) & $\\varepsilon_p$ & $\\varepsilon_\\pi$ & $\\varepsilon_\\mathrm{PID}$ & ($2.5\\sigma$/$3.5\\sigma$)\\\\\\midrule\n')
    for b in sorted({k[2] for k in E}, key=float):
        c = []
        for sp in ('Lambda0', 'Lambda0bar'):
            e = E[(1, sp, b)]; c += ['%.3f' % e[0], '%.3f' % e[1], '%.3f' % e[2], '%.3f/%.3f' % (e[3], e[4])]
        f.write('%.1f--%.1f & %s\\\\\n' % (float(b), float(E[(1, 'Lambda0', b)][5]), ' & '.join(c)))
    f.write('\\bottomrule\\end{tabular}\n\\caption{Data-driven efficiency of the PID cut for crossings 1--359 (crossing 0 agrees within 0.5\\%): per-track efficiencies from sideband-subtracted data (pions from \\KS\\ daughters, (anti)protons from \\Lam/\\Lbar) folded with the daughter momenta of the embedded signal. Values above 1 are clipped to 1 in the weights. Script \\texttt{pideff7.C}, log \\texttt{pideff7.txt}.}\\label{tab:s7eff}\n\\end{table}\n')
print('\n'.join('%s %s' % m for m in mac))
