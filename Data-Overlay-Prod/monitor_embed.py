#!/usr/bin/env python3
"""
Monitor for the data-overlay (calo embedding) productions written by
macros/DataOverlayProduction/condor/submit_embed.sh.  It never queries condor (no condor_q or
condor_history): everything comes from files.

A production is PRODROOT/<TAG>; every subdirectory with an embed.sub and a submitted file is a
sample (Jet20, Jet30, ...).  For each job index of a sample the monitor combines
  - the condor job event log, /tmp/<Cluster>_<Idx>.log on the submit node (the 'log =' of
    embed.sub), for the clusters recorded in <sample>/submitted and <sample>/resubmitted,
  - the job's stdout/stderr (condor_out/, condor_err/ next to embed.sub),
  - the four output DSTs in BaseDir/<sample>/OutDir<idx>,
into one state:
  done        the embedding macro printed "All done" and DST_CALO_, DST_GLOBAL_, DST_TRUTH_JET_ and
              DST_TRUTH_G4HIT_ are in OutDir<idx> (non-empty)
  idle / running / held / suspended   from the job's event log
  failed      a known error in stdout/stderr, "All done" without all outputs, or the event log says
              the job ended without "All done"
  removed     the newest event log on this node says condor_rm and the stdout hasn't been written
              since (by mistake, or moved to another node and not started there yet; once the moved
              job writes its stdout it is followed from its files). Not put in redo.txt.
  stalled     stdout not updated for --stale-hours (and the event log does not say running/idle)
  active      stdout exists, job not finished (no event log: sample followed from its files only)
  waiting     no stdout yet
The event logs are only on the node the sample was submitted from: run the monitor there.
Elsewhere (or once /tmp was cleaned) a sample is followed from its files only.

Logs of jobs that may still be running are never read (on GPFS a read waits until the writing
execute node lets go, which can take minutes): a job's stdout/stderr are read only once its event log
says it ended or, without an event log, once its stdout has been quiet for --quiet-minutes.

Resubmit failed jobs so that the monitor learns the new cluster:
  cd <sample dir> && condor_submit IdxList=redo.txt embed.sub | tee -a resubmitted
Of several event logs for one index (resubmitted or moved jobs) the newest by file time is used.

Examples:
  # one look at everything in the production, exit 0 if all done
  monitor_embed.py /sphenix/user/anarde/embed_2027_prod/embed2027_jets --run-once
  # follow Jet20 on its submit node, mail when it ends and when jobs go on hold
  nohup monitor_embed.py /sphenix/user/anarde/embed_2027_prod/embed2027_jets -s Jet20 -i 30m -e you@example.org \\
      > monitor_Jet20.log 2>&1 &
  # write <sample>/redo.txt with the failed and stalled indices
  monitor_embed.py /sphenix/user/anarde/embed_2027_prod/embed2027_jets -s Jet20 --run-once --write-redo
  # stop a running monitor
  monitor_embed.py /sphenix/user/anarde/embed_2027_prod/embed2027_jets --stop
"""

import argparse
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from email.mime.text import MIMEText
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

OUTPUT_PREFIXES = ("DST_CALO_", "DST_GLOBAL_", "DST_TRUTH_JET_", "DST_TRUTH_G4HIT_")
# Fun4All_G4_Embed_data.C ends with "All done"; Fun4All_PrepDataFitting.C with "All done!"
DONE_RE = re.compile(rb"^All done\s*$", re.MULTILINE)
# stdout of run.sh and the macros; the last match is reported
OUT_ERROR_RE = re.compile(
    r"(bad centrality.*"
    r"|no DST_TRIGGERED_EVENT .* found.*"
    r"|segment \d+ of run \d+ has \d+ .* files, not 20, stopping"
    r"|prepared data file not found.*"
    r"|invalid jettrigger.*"
    r"|DataCalibUrl: no .*"
    r"|MakeJewelCard: cannot open.*"
    r"|\*\*\* Break \*\*\*.*"
    r"|.*[Ss]egmentation (fault|violation).*"
    r"|.*std::bad_alloc.*"
    r"|Fatal in <.*"
    r"|.*Bus error.*)"
)
ERR_ERROR_RE = re.compile(
    r"(\*\*\* Break \*\*\*.*"
    r"|.*[Ss]egmentation (fault|violation).*"
    r"|.*std::bad_alloc.*"
    r"|Fatal in <.*"
    r"|.*Bus error.*"
    r"|.*Killed.*"
    r"|.*No such file or directory.*"
    r"|.*Permission denied.*"
    r"|.*Disk quota exceeded.*)"
)
TAIL_BYTES = 65536
STATES = ("done", "running", "idle", "held", "suspended", "active", "waiting", "removed", "stalled", "failed")
STOP_FILE = ".stop_monitor"

# condor user (event) log: "005 (789190.000.000) 2026-12-18 14:02:11 Job terminated." (or MM/DD date)
EVENT_RE = re.compile(rb"^(\d{3}) \((\d+)\.(\d+)\.\d+\) (\S+ \S+) ([^\n]*)\n((?:(?!\.\.\.\n)[^\n]*\n)*?)\.\.\.$", re.MULTILINE)
RETVAL_RE = re.compile(rb"return value (-?\d+)")
SIGNAL_RE = re.compile(rb"signal (\d+)")
# event code -> job state after it (codes not listed do not change the state)
EVENT_STATE = {b"000": "idle", b"001": "running", b"004": "idle", b"007": "idle", b"009": "removed",
               b"005": "ended", b"010": "suspended", b"011": "running", b"012": "held", b"013": "idle"}


# ---------------------------------------------------------------- sample description

class Sample:
    """One sample of the production, from its embed.sub and submitted/resubmitted files."""

    def __init__(self, subdir: Path):
        self.dir = subdir
        self.name = subdir.name
        text = (subdir / "embed.sub").read_text(errors="ignore")
        var = {}
        for line in text.splitlines():
            m = re.match(r"^\s*(\w+)\s*=\s*(.*?)\s*$", line)
            if m and m.group(1) not in var:
                var[m.group(1)] = m.group(2)
        self.trigger = var.get("JetTrigger", self.name)
        self.cmin = int(var.get("CentMin", "0"))
        self.cmax = int(var.get("CentMax", "100"))
        self.base = Path(var["BaseDir"])
        m = re.match(r"seq\s+(\d+)\s+(\d+)", var.get("IdxList", ""))
        if not m:
            raise ValueError(f"{subdir}/embed.sub: cannot read the job indices from IdxList")
        self.indices = list(range(int(m.group(1)), int(m.group(2)) + 1))
        # same naming as run_embed.sh
        self.outname = self.trigger
        if self.cmin > 0 or self.cmax < 100:
            self.outname = f"{self.trigger}_cent{self.cmin}to{self.cmax}"
        subst = dict(var, JetTrigger=self.trigger, CentMin=str(self.cmin), CentMax=str(self.cmax))
        self.out_tmpl = self._template(var.get("output", "condor_out/$(JetTrigger)_cent$(CentMin)to$(CentMax)_$(Idx).out"), subst)
        self.err_tmpl = self._template(var.get("error", "condor_err/$(JetTrigger)_cent$(CentMin)to$(CentMax)_$(Idx).err"), subst)
        self.log_tmpl = self._template(var.get("log", "/tmp/$(Cluster)_$(Idx).log"), subst, keep=("Cluster",))
        self.submitted = (subdir / "submitted").is_file()
        self.clusters = []
        for f in ("submitted", "resubmitted"):
            p = subdir / f
            if p.is_file():
                self.clusters += [int(c) for c in re.findall(r"submitted to cluster (\d+)", p.read_text(errors="ignore"))]
        self.clusters = sorted(set(self.clusters))

    @staticmethod
    def _template(tmpl: str, subst: dict, keep=()) -> str:
        def rep(m):
            if m.group(1) == "Idx":
                return "{idx}"
            if m.group(1) in keep:
                return "{" + m.group(1).lower() + "}"
            return subst.get(m.group(1), m.group(0))
        return re.sub(r"\$\((\w+)\)", rep, tmpl)

    def out_path(self, idx: int) -> Path:
        return self.dir / self.out_tmpl.format(idx=idx)

    def err_path(self, idx: int) -> Path:
        return self.dir / self.err_tmpl.format(idx=idx)

    def log_paths(self, idx: int):
        """Event logs of this index, newest cluster first."""
        return [Path(self.log_tmpl.format(idx=idx, cluster=c)) for c in reversed(self.clusters)]

    def outdir(self, idx: int) -> Path:
        return self.base / self.outname / f"OutDir{idx}"


# ---------------------------------------------------------------- condor event logs

def read_event_log(path: Path):
    """(state, detail, event time) from a job event log, or None if there is no log.
    state: idle, running, held, suspended, ended, removed."""
    try:
        data = path.read_bytes()
    except OSError:
        return None
    state, detail, when = None, "", ""
    for m in EVENT_RE.finditer(data):
        new = EVENT_STATE.get(m.group(1))
        if new is None:
            continue
        state, when, body = new, m.group(4).decode(errors="ignore"), m.group(6)
        if new == "held":
            lines = [ln.strip() for ln in body.decode(errors="ignore").splitlines() if ln.strip()]
            detail = lines[0][:160] if lines else "held"
        elif new == "ended":
            r, s = RETVAL_RE.search(body), SIGNAL_RE.search(body)
            detail = f"exit code {r.group(1).decode()}" if r else (f"killed by signal {s.group(1).decode()}" if s else "ended")
        elif new == "removed":
            detail = "removed from the queue"
        else:
            detail = ""
    if state is None:
        return None
    return state, detail, when


# ---------------------------------------------------------------- per-job files

def tail(path: Path, nbytes: int = TAIL_BYTES):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - nbytes))
            return f.read()
    except OSError:
        return None


def last_match(regex: re.Pattern, data: bytes | None):
    if not data:
        return None
    text = data.decode("utf-8", errors="ignore")
    hits = [m.group(0).strip() for m in regex.finditer(text)]
    hits = [h for h in hits if "Minuit2" not in h]
    return hits[-1][:160] if hits else None


def missing_outputs(sample: Sample, idx: int):
    """Output prefixes absent or empty in OutDir<idx> (one directory listing on the output disk)."""
    d = sample.outdir(idx)
    try:
        names = os.listdir(d)
    except OSError:
        return list(OUTPUT_PREFIXES)
    missing = []
    for p in OUTPUT_PREFIXES:
        hit = [n for n in names if n.startswith(p + sample.outname + "-") and n.endswith(".root")]
        if not hit or all(os.path.getsize(d / n) == 0 for n in hit):
            missing.append(p)
    return missing


class JobCache:
    """Per (sample, idx): the event log and the stdout/stderr verdict, re-read only when they change."""

    def __init__(self):
        self.ev_key, self.ev = {}, {}
        self.f_key, self.f = {}, {}

    def event(self, sample: Sample, idx: int):
        """(state, detail, event time, log mtime) from the newest of this index's event logs on this node.
        Newest by file time: cluster numbers come from per-schedd counters, so they don't order
        submissions made from different nodes."""
        best = None
        for p in sample.log_paths(idx):
            try:
                st = p.stat()
            except OSError:
                continue
            if st.st_uid != os.getuid():
                continue  # someone else's job with the same cluster number on this node
            if best is None or st.st_mtime_ns > best[1].st_mtime_ns:
                best = (p, st)
        if best is None:
            return None
        p, st = best
        k = (sample.name, idx)
        key = (str(p), st.st_size, st.st_mtime_ns)
        if self.ev_key.get(k) != key:
            ev = read_event_log(p)
            self.ev[k] = ev + (st.st_mtime,) if ev else None
            self.ev_key[k] = key
        return self.ev[k]

    def files(self, sample: Sample, idx: int, read: bool, quiet_s: float):
        """(state, detail, stdout mtime) from stdout/stderr and the outputs; state done/failed/active/waiting.
        The logs are read only if read (job known to have ended) or they have been quiet for quiet_s."""
        op, ep = sample.out_path(idx), sample.err_path(idx)
        try:
            ost = op.stat()
        except OSError:
            return ("waiting", "", 0)
        try:
            est = ep.stat()
            ekey = (est.st_size, est.st_mtime_ns)
        except OSError:
            est, ekey = None, (0, 0)
        key = (ost.st_size, ost.st_mtime_ns) + ekey
        k = (sample.name, idx)
        if self.f_key.get(k) == key:
            return self.f[k]
        if not read and time.time() - max(ost.st_mtime, est.st_mtime if est else 0) < quiet_s:
            return ("active", "", ost.st_mtime)
        data = tail(op)
        if data and DONE_RE.search(data):
            miss = missing_outputs(sample, idx)
            st = ("done", "", ost.st_mtime) if not miss else ("failed", "'All done' but missing " + ", ".join(miss), ost.st_mtime)
        else:
            err = last_match(OUT_ERROR_RE, data)
            if err is None and ekey[0] > 0:
                err = last_match(ERR_ERROR_RE, tail(ep))
            st = ("failed", err, ost.st_mtime) if err else ("active", "", ost.st_mtime)
        self.f_key[k] = key
        self.f[k] = st
        return st


# ---------------------------------------------------------------- combining

def classify_one(sample: Sample, cache: JobCache, idx: int, stale_s: float, quiet_s: float):
    ev = cache.event(sample, idx)
    if ev and ev[0] in ("idle", "running", "held", "suspended"):
        # still in condor: no need to touch the (possibly open) stdout/stderr
        return idx, (ev[0], ev[1] if ev[0] == "held" else ""), True
    if ev and ev[0] == "removed":
        # condor_rm here: a mistake, or the job was moved to another schedd. Once its stdout is
        # written after the removal it runs elsewhere: follow it from its files (without reading open logs).
        try:
            out_mtime = sample.out_path(idx).stat().st_mtime
        except OSError:
            out_mtime = 0
        if out_mtime <= ev[3]:
            return idx, ("removed", f"removed at {ev[2]} (condor_rm or moved to another node)"), True
        ev = None
    ended = ev is not None  # ended
    fstate, detail, mtime = cache.files(sample, idx, ended, quiet_s)
    if fstate in ("done", "failed"):
        return idx, (fstate, detail), ev is not None
    if ended:
        return idx, ("failed", f"condor: {ev[1]} at {ev[2]}, no 'All done'"), True
    if fstate == "active" and time.time() - mtime > stale_s:
        return idx, ("stalled", f"stdout unchanged for {(time.time() - mtime) / 3600:.1f} h"), False
    return idx, (fstate, ""), False


def classify(sample: Sample, cache: JobCache, stale_s: float, quiet_s: float, pool):
    """({idx: (state, detail)}, number of indices with an event log)."""
    res, nlogs = {}, 0
    for idx, st, has_log in pool.map(lambda i: classify_one(sample, cache, i, stale_s, quiet_s), sample.indices, chunksize=64):
        res[idx] = st
        nlogs += has_log
    return res, nlogs


def counts(res: dict):
    c = {s: 0 for s in STATES}
    for st, _ in res.values():
        c[st] += 1
    return c


def summary_line(sample: Sample, c: dict, nlogs: int):
    n = len(sample.indices)
    parts = [f"done {c['done']}/{n} ({100.0 * c['done'] / n:.1f}%)"]
    for st in STATES[1:]:
        if c[st]:
            parts.append(f"{st} {c[st]}")
    where = f"event logs for {nlogs}" if nlogs else "files only, no event logs on this node"
    return f"{sample.name} [{where}]: " + ", ".join(parts)


def details(sample: Sample, res: dict, limit: int):
    lines = []
    for st in ("failed", "held", "stalled", "removed"):
        items = sorted((i, d) for i, (s, d) in res.items() if s == st)
        if not items:
            continue
        lines.append(f"  {sample.name} {st} ({len(items)}):")
        reasons = {}
        for i, d in items:
            # group "condor: exit code 1 at <time>, ..." by everything but the time
            reasons.setdefault(re.sub(r" at \S+ \S+,", ",", d or "-"), []).append(i)
        for d, ids in sorted(reasons.items(), key=lambda x: -len(x[1]))[:limit]:
            shown = ", ".join(str(i) for i in ids[:12]) + (" ..." if len(ids) > 12 else "")
            lines.append(f"    {len(ids):5d} x {d}   [idx {shown}]")
    return lines


# ---------------------------------------------------------------- mail

def send_email(to: str, subject: str, body: str):
    host = socket.gethostname()
    msg = MIMEText(body)
    msg["Subject"], msg["To"] = subject, to
    msg["From"] = f"{os.environ.get('USER', 'condor')}@{host}"
    for tool in ("mailx", "mail"):
        path = shutil.which(tool)
        if path:
            p = subprocess.run([path, "-s", subject, to], input=body, text=True, capture_output=True, timeout=30, check=False)
            if p.returncode == 0:
                return True, tool
    for path in (shutil.which("sendmail"), "/usr/sbin/sendmail"):
        if path and os.path.exists(path):
            p = subprocess.run([path, "-t", "-oi"], input=msg.as_string(), text=True, capture_output=True, timeout=30, check=False)
            if p.returncode == 0:
                return True, "sendmail"
    return False, "no working mailx/mail/sendmail"


# ---------------------------------------------------------------- main

def parse_interval(v: str) -> float:
    m = re.match(r"^(\d+(?:\.\d+)?)\s*([smhd]?)$", v.strip().lower())
    if not m:
        raise argparse.ArgumentTypeError(f"bad interval {v!r}, use e.g. 300, 30m, 1h")
    return float(m.group(1)) * {"": 1, "s": 1, "m": 60, "h": 3600, "d": 86400}[m.group(2)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prod", help="production directory PRODROOT/<TAG>")
    ap.add_argument("-s", "--sample", action="append", default=[], help="sample(s) to follow (default: all submitted)")
    ap.add_argument("-i", "--interval", type=parse_interval, default=parse_interval("30m"), help="time between checks (default 30m)")
    ap.add_argument("-e", "--email", help="mail the summary here when all followed samples end and when new jobs go on hold")
    ap.add_argument("--stale-hours", type=float, default=4.0,
                    help="stdout silent this long and not running/idle per the event log -> stalled (default 4)")
    ap.add_argument("--quiet-minutes", type=float, default=60.0,
                    help="without an event log, read a job's stdout/stderr only after they have been quiet this long "
                         "(reading logs of running jobs can block for minutes on GPFS; default 60)")
    ap.add_argument("--run-once", action="store_true", help="check once, print, exit 0 if all done")
    ap.add_argument("--write-redo", action="store_true",
                    help="with --run-once: write <sample>/redo.txt with the failed and stalled indices")
    ap.add_argument("--stop", action="store_true", help="ask a running monitor on this production to stop")
    ap.add_argument("--details", type=int, default=8, help="reasons listed per state and sample (default 8)")
    ap.add_argument("-j", "--threads", type=int, default=16, help="threads for reading job files (default 16)")
    args = ap.parse_args()

    prod = Path(args.prod)
    if args.stop:
        (prod / STOP_FILE).touch()
        print(f"asked the monitor to stop ({prod / STOP_FILE})")
        return 0
    if args.write_redo and not args.run_once:
        ap.error("--write-redo goes with --run-once")

    subs = sorted(p.parent for p in prod.glob("*/embed.sub"))
    if args.sample:
        subs = [p for p in subs if p.name in args.sample]
        unknown = set(args.sample) - {p.name for p in subs}
        if unknown:
            ap.error(f"no embed.sub for {', '.join(sorted(unknown))} in {prod}")
    samples = [s for s in (Sample(p) for p in subs) if s.submitted]
    if not samples:
        print(f"no submitted samples in {prod}")
        return 1

    host = socket.gethostname().split(".")[0]
    cache = JobCache()
    pool = ThreadPoolExecutor(max_workers=max(1, args.threads))
    stale_s, quiet_s = args.stale_hours * 3600, args.quiet_minutes * 60
    seen_held = {s.name: set() for s in samples}
    check = 0
    start = datetime.now()

    if not args.run_once:
        print(f"monitoring {', '.join(s.name for s in samples)} in {prod} from {host}, every {args.interval / 60:g} min"
              + (f", mail to {args.email}" if args.email else ""))
    try:
        while True:
            if (prod / STOP_FILE).exists():
                (prod / STOP_FILE).unlink(missing_ok=True)
                print("stop requested, exiting")
                return 0
            check += 1
            t0 = time.time()
            report, new_held, all_over, all_done = [], [], True, True
            for s in samples:
                res, nlogs = classify(s, cache, stale_s, quiet_s, pool)
                c = counts(res)
                report.append(summary_line(s, c, nlogs))
                report += details(s, res, args.details)
                held = {i for i, (st, _) in res.items() if st == "held"}
                if held - seen_held[s.name]:
                    new_held.append(f"{s.name}: {len(held - seen_held[s.name])} new held")
                seen_held[s.name] = held
                if c["done"] + c["failed"] + c["stalled"] < len(s.indices):
                    all_over = False
                if c["done"] < len(s.indices):
                    all_done = False
                if args.write_redo:
                    redo = sorted(i for i, (st, _) in res.items() if st in ("failed", "stalled"))
                    if redo:
                        (s.dir / "redo.txt").write_text("".join(f"{i}\n" for i in redo))
                        report.append(f"  wrote {len(redo)} indices to {s.dir / 'redo.txt'}; resubmit with:")
                        report.append(f"    cd {s.dir} && condor_submit IdxList=redo.txt embed.sub | tee -a resubmitted")
            print(f"[{datetime.now():%Y-%m-%d %H:%M}] check {check} ({time.time() - t0:.0f} s)")
            for line in report:
                print(line if line.startswith("  ") else "  " + line)

            if args.run_once:
                return 0 if all_done else 1

            if args.email and new_held:
                ok, how = send_email(args.email, f"[embed {prod.name}] jobs on hold ({host}): " + "; ".join(new_held),
                                     "\n".join(report))
                print(f"  held-job mail {'sent via ' + how if ok else 'NOT sent: ' + how}")
            if all_over:
                print("all followed samples have ended")
                if args.email:
                    ok, how = send_email(args.email, f"[embed {prod.name}] finished ({host})",
                                         f"monitoring since {start:%Y-%m-%d %H:%M}, {check} checks\n\n" + "\n".join(report))
                    print(f"  mail {'sent via ' + how if ok else 'NOT sent: ' + how}")
                return 0
            time.sleep(args.interval)
    except KeyboardInterrupt:
        print("interrupted")
        return 130
    finally:
        pool.shutdown(wait=False, cancel_futures=True)


if __name__ == "__main__":
    sys.exit(main())
