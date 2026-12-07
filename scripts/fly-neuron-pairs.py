#!/usr/bin/env python3
"""Card: fly-neuron-pairs (Janelia FlyEM Male CNS v1.0, CC BY).

How many neurons each cell type has in the male fruit-fly central nervous system.
Neuron = body with a non-empty superclass; type = the non-empty `type` string;
side = `somaSide`, all from the public body-annotation table
v1.0/connectome-data/flat-connectome/body-annotations-male-cns-v1.0-minconf-0.5.feather.
Uses the Feather reader and downloader in ../repro/malecns (standard library only).
Usage: python fly-neuron-pairs.py
"""
import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "repro", "malecns"))
from mcns_common import annotations  # noqa: E402

rows = annotations("v1.0", ["superclass", "type", "somaSide"])
neurons = [r for r in rows if r["superclass"]]
typed = [r for r in neurons if r["type"]]
sides = collections.defaultdict(list)
for r in typed:
    sides[r["type"]].append(str(r["somaSide"]))
n_types = len(sides)
print("neurons (superclass non-empty): %d; with a type: %d; types: %d" % (len(neurons), len(typed), n_types))

bins = collections.Counter()
for s in sides.values():
    n = len(s)
    if n == 2 and sorted(s) == ["L", "R"]:
        bins["exactly one left + one right neuron"] += 1
    elif n <= 2:
        bins["1 or 2 neurons, not a left-right pair"] += 1
    elif n <= 9:
        bins["3 to 9 neurons"] += 1
    elif n <= 99:
        bins["10 to 99 neurons"] += 1
    else:
        bins["100 or more neurons"] += 1
for k in ["exactly one left + one right neuron", "3 to 9 neurons", "10 to 99 neurons",
          "100 or more neurons", "1 or 2 neurons, not a left-right pair"]:
    print("  %-40s %6d  %4.1f%%" % (k, bins[k], 100 * bins[k] / n_types))
lr = bins["exactly one left + one right neuron"]
print("neurons in those left-right pair types: %d of %d typed neurons = %.1f%%" % (2 * lr, len(typed), 100 * 2 * lr / len(typed)))
two = [s for s in sides.values() if len(s) == 2]
print("types with exactly 2 neurons: %d, of which one left + one right: %d" % (len(two), bins["exactly one left + one right neuron"]))
print("largest types:", ", ".join("%s %d" % (t, len(s)) for t, s in sorted(sides.items(), key=lambda x: -len(x[1]))[:3]))
