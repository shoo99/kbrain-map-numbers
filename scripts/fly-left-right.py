#!/usr/bin/env python3
"""Card: fly-left-right (Janelia FlyEM Male CNS v1.0, CC BY).

Neurons on the left and on the right side of the male fruit-fly central nervous system.

Usage:  python fly-left-right.py [cache_dir]

Segment properties under gs://flyem-male-cns/v1.0/segmentation/: tags_property (superclass,
somaSide = side of the cell body: L, R or M for midline) and type_property (cell type).
Neurons = bodies with a superclass tag. Second check: the same count type by type.

Python 3 standard library only.
"""
from collections import Counter, defaultdict

from _tables import mcns_load

tags = mcns_load("tags_property")
tg = tags["properties"][0]
ty = mcns_load("type_property")
typ = dict(zip(ty["ids"], ty["properties"][0]["values"]))
neurons = {}
for i, v in zip(tags["ids"], tg["values"]):
    t = [tg["tags"][k] for k in v]
    sup = next((x.split(":", 1)[1] for x in t if x.startswith("superclass:")), None)
    if sup:
        neurons[i] = (sup, next((x.split(":", 1)[1] for x in t if x.startswith("somaSide:")), None))
side = Counter(s for _, s in neurons.values())
L, R = side["L"], side["R"]
print("Neurons with a superclass tag: %d; somaSide L %d, R %d, M (midline) %d, no side tag %d"
      % (len(neurons), L, R, side["M"], side[None]))
print("Right minus left: %d neurons, %.2f%% of the left count" % (R - L, 100 * (R - L) / L))
nos = Counter(sup for sup, s in neurons.values() if s is None)
print("Superclasses of the neurons with no side tag:", ", ".join("%s %d" % x for x in nos.most_common(4)))
by = defaultdict(Counter)
for i, (sup, s) in neurons.items():
    if s in ("L", "R") and typ.get(i):
        by[typ[i]][s] += 1
same = sum(1 for c in by.values() if c["L"] == c["R"])
print("Types with a left or right neuron: %d; exactly equal on both sides: %d (%.1f%%)"
      % (len(by), same, 100 * same / len(by)))
print("Most lopsided types (left, right):")
for t, c in sorted(by.items(), key=lambda x: -abs(x[1]["L"] - x[1]["R"]))[:5]:
    print("  %-12s %5d %5d" % (t, c["L"], c["R"]))
kc = [t for t in by if t.startswith("KCab-")]
print("KCab subtypes %s together: left %d, right %d"
      % ("/".join(sorted(kc)), sum(by[t]["L"] for t in kc), sum(by[t]["R"] for t in kc)))
