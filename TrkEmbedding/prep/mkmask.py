#!/usr/bin/env python3
# [emb-mask] TPC dead-pad list from HitOcc occupancy files: a pad is dead if its count is < FRAC x the median count of
# its (layer, side, sector) row, for rows with median >= MINMED. [emb-79512 fix] A row whose median is < FRAC x the
# median of the row medians of its layer (fully dead row with only noise hits) is masked entirely (nominal pad range +
# any pad seen); previously such rows were skipped. Usage: mkmask.py out.txt occ1.txt [occ2.txt ...]
import sys, statistics, collections

FRAC, MINMED = 0.05, 20
out, files = sys.argv[1], sys.argv[2:]
cnt = collections.Counter()
nev = 0
for f in files:
    for l in open(f):
        w = l.split()
        if w[0] == "NEV":
            nev += int(w[1])
        elif w[0] == "TPC":
            cnt[tuple(map(int, w[1:5]))] += int(w[5])
rows = collections.defaultdict(dict)
pmaxl = collections.Counter()
for (l, sd, sc, p), n in cnt.items():
    rows[(l, sd, sc)][p] = n
    pmaxl[l] = max(pmaxl[l], p)
npad = {
    l: (pmaxl[l] + 1 + 11) // 12 for l in pmaxl
}  # pads are numbered per layer (global in phi); nominal sector range sc*N .. sc*N+N-1
layref = {}
for l in npad:
    ms = [statistics.median(d.values()) for (ll, sd, sc), d in rows.items() if ll == l]
    layref[l] = statistics.median(ms) if ms else 0
dead = []
nrow = 0
nfull = 0
nlow = 0
for l in sorted(npad):
    for sd in (0, 1):
        for sc in range(12):
            d = rows.get((l, sd, sc), {})
            N = npad[l]
            rng = range(sc * N, sc * N + N)
            if not d:
                dead += [(l, sd, sc, p) for p in rng]
                nfull += 1
                continue
            med = statistics.median(d.values())
            if med < FRAC * layref[l]:
                dead += [(l, sd, sc, p) for p in sorted(set(rng) | set(d))]
                nlow += 1
                print("MKMASK dead row L%d side%d sec%d median %.0f (layer ref %.0f)" % (l, sd, sc, med, layref[l]))
                continue
            if med < MINMED:
                continue
            nrow += 1
            for p in rng:
                if d.get(p, 0) < FRAC * med:
                    dead.append((l, sd, sc, p))
print(
    "MKMASK rows with no hits at all (fully dead): %d | rows below %.0f%% of the layer reference (masked entirely): %d"
    % (nfull, 100 * FRAC, nlow)
)
with open(out, "w") as o:
    for x in dead:
        o.write("%d %d %d %d\n" % x)
tot = sum(npad[l] * 24 for l in npad)
print(
    "MKMASK events %d rows %d (used %d) nominal pads %d dead %d (%.2f%%) -> %s"
    % (nev, len(rows), nrow, tot, len(dead), 100.0 * len(dead) / max(1, tot), out)
)
bys = collections.Counter((l // 16, sd, sc) for (l, sd, sc, p) in dead)
print("MKMASK dead pads by (layer group 0-2, side, sector), top 12:", bys.most_common(12))
