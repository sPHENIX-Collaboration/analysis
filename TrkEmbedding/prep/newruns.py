#!/usr/bin/env python3
# [emb-prep] per-run map inputs from the ana.591 InitRun samples (prep/logs/initrun_<run>_<seg>.txt): fwd list lines fwd
#   RUN CM K0 K1 IFCS CFG NAME CMF0 CMF1 SKREF (CM = mean P/T-corrected CM field, K = mean final kEff, CMF = reco CM
#   field / P/T CM, SKREF = CDB base kEff side 0)
# usage: newruns.py check -> reproduce prep/fwd591pp.lst from the logs (validation of this parser) newruns.py segmap
#        SUFFIX RUN -> segmap lines "seg_first seg_last map_stem" (kEff linearly interpolated between the samples;
#        nothing for single-map runs) newruns.py list CFG SUFFIX RUN... -> print list lines (+ segmap lines "SEGMAP run
#        first last name" for runs that need kEff bins > +-3%)
import sys, re, glob, os, statistics as st

E = os.environ.get("EMBTOP") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # package directory


def samples(run):
    out = []
    for f in sorted(glob.glob(f"{E}/prep/logs/initrun_{run}_*.txt")):
        t = open(f, errors="ignore").read()
        seg = int(re.search(r"_(\d+)\.txt$", f).group(1))
        a = re.search(r"ConfigurePTCorrectedField - P=.*-> CM field ([0-9.]+)", t)
        b = re.search(r"base kEff: side0=([0-9.]+).*side1=([0-9.]+)", t)
        c = re.search(r"final kEff: side0=([0-9.]+), side1=([0-9.]+)", t)
        d = re.search(r"CM field factor side0=([0-9.]+) side1=([0-9.]+) -> CM field side0=([0-9.]+) side1=([0-9.]+)", t)
        i = re.search(r"IFC South=([-0-9.]+) V", t)
        if not (a and b and c and d):
            continue
        out.append(
            dict(
                seg=seg,
                cm=float(a.group(1)),
                b0=float(b.group(1)),
                k0=float(c.group(1)),
                k1=float(c.group(2)),
                f0=float(d.group(3)) / float(a.group(1)),
                f1=float(d.group(4)) / float(a.group(1)),
                ff0=float(d.group(1)),
                ff1=float(d.group(2)),
                ifc=float(i.group(1)) if i else 0,
            )
        )
    return out


def line(run, S, cfg, name):
    m = lambda k: st.mean(s[k] for s in S)
    return f"fwd {run} {m('cm'):.2f} {m('k0'):.4f} {m('k1'):.4f} {S[0]['ifc']:.0f} {cfg} {name} {m('f0'):.7f} {m('f1'):.7f} {S[0]['b0']:.5f}"


def bins(S):
    k = [s["k0"] for s in S]
    lo, hi = min(k), max(k)
    if hi / lo <= 1.06:
        return 1, [lo, hi]
    nb = 2
    while (hi / lo) ** (1.0 / nb) > 1.06:
        nb += 1
    return nb, [lo * (hi / lo) ** (j / nb) for j in range(nb + 1)]


if sys.argv[1] == "segmap":
    suf, run = sys.argv[2], sys.argv[3]
    S = samples(run)
    nb, edges = bins(S) if S else (1, [])
    if nb > 1:
        bin_of = lambda x: min(nb - 1, max(0, sum(x >= e for e in edges[1:-1])))
        have = sorted(set(bin_of(s["k0"]) for s in S))

        def kat(g):
            if g <= S[0]["seg"]:
                return S[0]["k0"]
            if g >= S[-1]["seg"]:
                return S[-1]["k0"]
            for a, b in zip(S, S[1:]):
                if a["seg"] <= g <= b["seg"]:
                    return a["k0"] + (b["k0"] - a["k0"]) * (g - a["seg"]) / max(b["seg"] - a["seg"], 1)

        prev, first = None, 0
        print(f"# seg_first seg_last map (ana.591 / 2026p007 kEff bin, from {len(S)} InitRun samples, newruns.py)")
        for g in range(0, 100000):
            j = bin_of(kat(g))
            j = min(have, key=lambda h: abs(h - j))
            if prev is not None and j != prev:
                print(f"{first} {g - 1} fwd{run}_static_2026p007_k{prev}{suf}")
                first = g
            prev = j
        print(f"{first} 99999 fwd{run}_static_2026p007_k{prev}{suf}")
    sys.exit(0)
if sys.argv[1] == "check":
    for l in open(f"{E}/prep/fwd591pp.lst"):
        w = l.split()
        run, name = w[1], w[7]
        if "tol110" in name or "_k" in name:
            continue
        S = samples(run)
        mine = line(run, S, w[6], name).split()
        d = [
            abs(float(x) - float(y)) / max(abs(float(y)), 1e-9)
            for x, y in zip(mine[2:5] + mine[8:11], w[2:5] + w[8:11])
        ]
        print(
            f"CHECK {run} n {len(S)} max rel diff CM/K0/K1 {max(d[:3]):.1e} CMF/SKREF {max(d[3:], default=0):.1e} | kEff0 spread {min(s['k0'] for s in S) / st.mean(s['k0'] for s in S) - 1:+.3f} {max(s['k0'] for s in S) / st.mean(s['k0'] for s in S) - 1:+.3f}"
        )
else:
    cfg, suf = sys.argv[2], sys.argv[3]
    for run in sys.argv[4:]:
        S = samples(run)
        if not S:
            print(f"NOINIT {run}")
            continue
        k = [s["k0"] for s in S]
        lo, hi, mean = min(k), max(k), st.mean(k)
        print(
            f"INFO {run} samples {len(S)} segs {S[0]['seg']}-{S[-1]['seg']} kEff0 {lo:.4f}..{hi:.4f} ({lo / mean - 1:+.3f} {hi / mean - 1:+.3f}) CM {min(s['cm'] for s in S):.2f}..{max(s['cm'] for s in S):.2f} base {S[0]['b0']:.5f} CMF {S[0]['ff0']:.4f} {S[0]['ff1']:.4f}"
        )
        if hi / lo <= 1.06:
            print(line(run, S, cfg, f"fwd{run}_static_2026p007{suf}"))
            continue
        nb = 2
        while (hi / lo) ** (1.0 / nb) > 1.06:
            nb += 1
        edges = [lo * (hi / lo) ** (j / nb) for j in range(nb + 1)]
        bin_of = lambda x: min(nb - 1, max(0, sum(x >= e for e in edges[1:-1])))
        for j in range(nb):
            Sj = [s for s in S if bin_of(s["k0"]) == j]
            if Sj:
                print(
                    line(run, Sj, cfg, f"fwd{run}_static_2026p007_k{j}{suf}")
                    + f"   # bin {j}: {len(Sj)} samples kEff0 {min(s['k0'] for s in Sj):.4f}..{max(s['k0'] for s in Sj):.4f}"
                )
        print(
            f"BINS {run} {nb} edges "
            + " ".join(f"{e:.4f}" for e in edges)
            + " | seg:bin "
            + " ".join(f"{s['seg']}:{bin_of(s['k0'])}" for s in S)
        )
