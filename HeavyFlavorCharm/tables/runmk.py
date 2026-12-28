#!/usr/bin/env python3
# HeavyFlavorCharm/tables/runmk.py <script> <list file>: runs a table script unchanged and appends the path of every file it opens to <list file>
# (scripts/tables.sh uses the list to say which log files the numbers were read from).
import builtins, runpy, sys

script, listfile = sys.argv[1], sys.argv[2]
_open = builtins.open
_seen = _open(listfile, "a")


def _logged(f, *a, **k):
    _seen.write("%s\n" % f)
    return _open(f, *a, **k)


builtins.open = _logged
sys.argv = [script]
runpy.run_path(script, run_name="__main__")
