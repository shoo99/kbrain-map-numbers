#!/usr/bin/env python3
"""Run every card script and print its output under the card's value and claim, for checking by eye.

Usage (from any folder):  python run_all.py [cache_dir]
Python 3. All scripts use the standard library only, except the four H01 mesh scripts
(neurons-near-vessels, inhibition-near-soma, glia-on-neuron, whorled-axon), which need  pip install DracoPy numpy
and two-way-connections, friend-of-a-friend, fly-six-steps, fly-eye-to-leg, fly-wiring-switched-on and fly-left-right-wiring (pip install numpy pyarrow; 3.5 GB of downloads, 0.5 GB for the fly alone). They are
reported as SKIPPED without these packages. Downloads are cached in ./cache (or cache_dir) and checked
against checksums.json; later runs reuse them.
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
    elif "No module named 'DracoPy'" in r.stderr or "No module named 'numpy'" in r.stderr:
        print("SKIPPED: missing packages. H01 mesh scripts need  pip install DracoPy numpy ; two-way-connections, friend-of-a-friend, fly-six-steps, fly-eye-to-leg, fly-wiring-switched-on and fly-left-right-wiring need  pip install numpy pyarrow")
    else:
        print("ERROR (exit %d): %s" % (r.returncode, r.stderr.strip()[-400:]))
print("=" * 78)
print("%d of %d scripts ran without error. Compare each output with the value on its card." % (ok, len(names)))
