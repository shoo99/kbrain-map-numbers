#!/usr/bin/env python3
"""Run every card script and print its output under the card's value and claim, for checking by eye.

Usage (from any folder):  python run_all.py [cache_dir]
Python 3, standard library only. The first run downloads about 12 MB of public tables into ./cache
(or cache_dir) and the fly tag files; later runs reuse them.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
cards = {c["id"]: c for c in json.load(open(os.path.join(HERE, "..", "data", "numbers.json"), encoding="utf-8"))}
extra = sys.argv[1:]
names = sorted(f[:-3] for f in os.listdir(HERE) if f.endswith(".py") and not f.startswith("_") and f != "run_all.py")
ok = 0
for n in names:
    c = cards.get(n, {})
    print("=" * 78)
    print("CARD  %s   value on the card: %s" % (n, c.get("value", "?")))
    print("CLAIM %s" % c.get("claim", "?"))
    print("-" * 78)
    r = subprocess.run([sys.executable, os.path.join(HERE, n + ".py")] + extra, cwd=HERE,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    print(r.stdout.strip() or "(no output)")
    if r.returncode == 0:
        ok += 1
    else:
        print("ERROR (exit %d): %s" % (r.returncode, r.stderr.strip()[-400:]))
print("=" * 78)
print("%d of %d scripts ran without error. Compare each output with the value on its card." % (ok, len(names)))
