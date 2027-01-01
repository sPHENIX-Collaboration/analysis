#!/usr/bin/env python3
# [emb-hij] Select the HIJING events of one embedding chunk from the official sHijing HepMC2 sample (.hepmc.gz; older copies .dat or .dat.gz):
# N events after an offset in the first file (continuing in the following files), in an impact-parameter range, optionally
# with at least one trigger particle. Writes a HepMC2 file with the selected events and a list of them.
# usage: hijsel.py IN1[,IN2,...] OUT.dat LIST.txt OFFSET N BMIN BMAX [PIDS PTMIN YMAX [CENTDIR CLO CHI]]
#   PIDS e.g. "310 3122 -3122", "" = none
# [emb-cent] With CENTDIR the events are selected by the MBD centrality of the official simulation instead of the impact
# parameter: CENTDIR/hijing_oo_mbd_<NN>.txt.gz (NN = number of the HepMC file) has one line per event (event number = event
# index + 1, impact parameter, 0, 0, minimum-bias flag, centile as a fraction, ...); an event is kept when it is minimum-bias
# and CLO < 100 * centile <= CHI (whole percent). The impact parameter of the table must equal that of the sample.
# The impact parameter is field 10 of the heavy-ion line (H); a trigger particle has pT > PTMIN and |y| < YMAX (any status).
# List columns: file index in the list, event index in that file, b (fm), charged final-state particles with |eta| < 1.1,
# trigger particles; with CENTDIR also the centile. Return code 0 = N events written, 3 = fewer (the inputs ended),
# 4 = a table is missing or does not belong to the sample.
import gzip
import math
import sys

files, fout, flist = sys.argv[1].split(','), sys.argv[2], sys.argv[3]
off, n, bmin, bmax = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
pids = set(int(p) for p in sys.argv[8].split()) if len(sys.argv) > 8 else set()
ptmin = float(sys.argv[9]) if len(sys.argv) > 9 else 0.5
ymax = float(sys.argv[10]) if len(sys.argv) > 10 else 1.1
cdir = sys.argv[11] if len(sys.argv) > 11 else ''
clo = int(sys.argv[12]) if len(sys.argv) > 12 else 0
chi = int(sys.argv[13]) if len(sys.argv) > 13 else 100
CH = {211, 321, 2212, 11, 13}
st = dict(sel=0, seen=0, inb=0)
tab = None
o = open(fout, 'w')
ls = open(flist, 'w')
if cdir:
    ls.write("# %s offset %d | MBD centile %d-%d%% of the official simulation (%s) | trigger pids %s pT>%.2f |y|<%.2f\n"
             % (files[0], off, clo, chi, cdir, sorted(pids), ptmin, ymax))
    ls.write("# file event b_fm nch_eta1.1 ntrig centile\n")
else:
    ls.write("# %s offset %d | b %.4f-%.4f fm | trigger pids %s pT>%.2f |y|<%.2f\n" % (files[0], off, bmin, bmax, sorted(pids), ptmin, ymax))
    ls.write("# file event b_fm nch_eta1.1 ntrig\n")


def table(fin):
    nn = fin.split('/')[-1].split('-')[-1][:5]
    t = {}
    try:
        with gzip.open('%s/hijing_oo_mbd_%s.txt.gz' % (cdir, nn[-2:]), 'rt') as g:
            for l in g:
                s = l.split()
                t[int(s[0])] = (int(s[4]), float(s[5]), float(s[1]))
    except OSError as e:
        print("HIJSEL no centile table for %s: %s" % (fin.split('/')[-1], e))
        sys.exit(4)
    return t


def flush(k, iev, blk, info):
    if blk is None:
        return
    st['seen'] += 1
    cen = -1.0
    if cdir:
        r = tab.get(iev + 1)
        if r is None or abs(r[2] - info['b']) > 1.0e-4:
            print("HIJSEL the centile table of %s in %s does not belong to this sample: event %d has %s"
                  % (files[k].split('/')[-1], cdir, iev + 1, "no line" if r is None else "impact parameter %.4f, the sample %.4f" % (r[2], info['b'])))
            sys.exit(4)
        cen = r[1]
        if r[0] != 1 or not clo < round(100 * cen) <= chi:
            return
    elif not bmin <= info['b'] < bmax:
        return
    st['inb'] += 1
    if pids and info['ntrig'] == 0:
        return
    o.write(''.join(blk))
    if cdir:
        ls.write("%d %d %.4f %d %d %.2f\n" % (k, iev, info['b'], info['nch'], info['ntrig'], cen))
    else:
        ls.write("%d %d %.4f %d %d\n" % (k, iev, info['b'], info['nch'], info['ntrig']))
    st['sel'] += 1


head_done = False
last = (0, -1)
for k, fin in enumerate(files):
    if st['sel'] >= n:
        break
    skip = off if k == 0 else 0
    if cdir:
        tab = table(fin)
    iev, blk, info, head = -1, None, None, []
    with (gzip.open(fin, 'rt') if fin.endswith('.gz') else open(fin)) as g:
        for l in g:
            c = l[0] if l[1:2] == ' ' else ''
            if c == 'E':
                flush(k, iev, blk, info)
                if st['sel'] >= n:
                    blk = None
                    break
                iev += 1
                last = (k, iev)
                blk = [l] if iev >= skip else None
                info = dict(b=-1.0, nch=0, ntrig=0)
                if not head_done:
                    o.write(''.join(head))
                    head_done = True
                continue
            if iev < 0:
                head.append(l)
                continue
            if blk is None or c == '':  # before the offset, or the end-of-listing line
                continue
            blk.append(l)
            if c == 'H':
                info['b'] = float(l.split()[10])
            elif c == 'P':
                s = l.split()
                pid, stt = int(s[2]), int(s[8])
                if stt != 1 and pid not in pids:
                    continue
                px, py, pz, e = float(s[3]), float(s[4]), float(s[5]), float(s[6])
                pt = math.hypot(px, py)
                if stt == 1 and abs(pid) in CH and pt > 0 and abs(math.asinh(pz / pt)) < 1.1:
                    info['nch'] += 1
                if pid in pids and pt > ptmin and e > abs(pz) and abs(0.5 * math.log((e + pz) / (e - pz))) < ymax:
                    info['ntrig'] += 1
        else:
            flush(k, iev, blk, info)
o.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
o.close()
ls.close()
trg = " (trigger %s pT>%.2f |y|<%.2f)" % (sorted(pids), ptmin, ymax) if pids else ""
if cdir:
    print("HIJSEL %s offset %d: read %d events | min-bias with MBD centile %d-%d%%: %d | selected %d of %d wanted%s | last event read: file %d event %d"
          % (files[0].split('/')[-1], off, st['seen'], clo, chi, st['inb'], st['sel'], n, trg, last[0], last[1]))
else:
    print("HIJSEL %s offset %d: read %d events | in b %.4f-%.4f fm: %d | selected %d of %d wanted%s | last event read: file %d event %d"
          % (files[0].split('/')[-1], off, st['seen'], bmin, bmax, st['inb'], st['sel'], n, trg, last[0], last[1]))
sys.exit(0 if st['sel'] == n else 3)
