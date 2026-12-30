# mktab.py: LaTeX table of dp9trend.txt (TRR, TRF, TRB lines). Usage: python3 mktab.py dp9trend.txt tab_trend.tex
import sys, re
L = open(sys.argv[1]).read().split('\n'); PM = r'$\pm$'
G = {0: '79477--79513', 1: 'note, low', 2: 'note, high', 3: '80858--80901'}
t = [r'\begin{table}[htbp]\centering\footnotesize', r'\caption{D$^\pm$ yield per single-vertex-crossing vertex ($10^{-8}$) of each run of the second production, from fits with mean and width fixed to the fit of all runs, against the vertices per event of the run. Group: run block or run class of the note.}', r'\label{tab:p7trend}', r'\begin{tabular}{rlrrrrr}\toprule', r'run & group & events (M) & vertices/event & entries & $N$ & yield\\\midrule']
for l in L:
    m = re.match(r'TRR (\d+) group (\d) \| events (\S+) \| nvx/evt (\S+) nvx1/evt (\S+) \| entries (\S+) \| N (\S+) (\S+) \| yield (\S+) (\S+)', l)
    if m: t.append('%s & %s & %.1f & %.2f & %s & %s%s%s & %s%s%s' % (m.group(1), G[int(m.group(2))], float(m.group(3)) / 1e6, float(m.group(4)), m.group(6), m.group(7), PM, m.group(8), m.group(9), PM, m.group(10)) + r'\\')
t.append(r'\midrule')
for l in L:
    m = re.match(r'TRB vertices per event (\S+) \| runs (\d+) \| mean vertices per event (\S+) \| yield (\S+) \+- (\S+)', l)
    if m: t.append(r'\multicolumn{3}{l}{bin %s vertices/event (%s runs)} & %s & & & %s%s%s' % (m.group(1).replace('-', '--'), m.group(2), m.group(3), m.group(4), PM, m.group(5)) + r'\\')
t += [r'\bottomrule\end{tabular}\end{table}']
open(sys.argv[2], 'w').write('\n'.join(t) + '\n'); print('MKTAB rows', sum(1 for l in L if l.startswith('TRR')))
