#!/usr/bin/env python3
"""Card: c-shaped-cells-hug-neurons

The H01 cell table has a small class of its own: 166 cells labelled C_SHAPED ("C-shaped
microglia/oligodendrocyte precursor cells" in Table S5 of the paper). How far is each of them
from the nearest neuron, and which neurons are they next to?

Usage:  python c-shaped-cells-hug-neurons.py [cache_dir]

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release), celltype,
  layer, x, y, z in voxels of 8 x 8 x 33 nm. Neurons = PYRAMIDAL, SPINY_ATYPICAL, SPINY_STELLATE,
  INTERNEURON, UNCLASSIFIED_NEURON. Distances are centre to centre.

Compared with, in the same layers and the same numbers per layer, 1,000 random draws of:
  (1) ordinary microglia and OPCs (MG_OPC, one class in this table);
  (2) any cell of the layer (a neuron does not count as its own neighbour).
Second checks:
  (3) the farthest C-shaped cell, against how often 166 drawn cells all stay that close to a neuron;
  (4) depth steps: 99.4% of the z values are multiples of 128 slices (4.2 um); every z is moved at
      random by up to half a step and the shares are recounted;
  (5) the type of the nearest neuron, against the types of all neurons in the same layers.

Python 3 standard library only; random seed fixed.
"""
import collections
import math
import random
import statistics

from _tables import H01_NEURONS, h01_somas

BOX = 25.0
LIMITS = (10, 12, 16, 20)
ROUNDS = 1000
EXCITATORY = {"PYRAMIDAL", "SPINY_ATYPICAL", "SPINY_STELLATE"}


def nearest(points, others):
    """(distance, index in others) of the nearest of others that is not the point itself."""
    g = collections.defaultdict(list)
    for j, q in enumerate(others):
        g[tuple(int(v // BOX) for v in q)].append(j)
    out = []
    for p in points:
        k = [int(v // BOX) for v in p]
        best, r = (math.inf, None), 0
        while r < 2 or best[0] > (r - 1) * BOX:
            for a in range(-r, r + 1):
                for b in range(-r, r + 1):
                    for c in range(-r, r + 1):
                        if max(abs(a), abs(b), abs(c)) == r:
                            for j in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                                if others[j] is not p:
                                    d = math.dist(p, others[j])
                                    if d < best[0]:
                                        best = (d, j)
            r += 1
        out.append(best)
    return out


def share(d, limit):
    return 100 * sum(x < limit for x in d) / len(d)


rows = h01_somas()
pos = [(float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033) for r in rows]
kind = [r["celltype"] for r in rows]
layer = [r["layer"] for r in rows]
cs = [i for i, t in enumerate(kind) if t == "C_SHAPED"]
neu = [i for i, t in enumerate(kind) if t in H01_NEURONS]
need = collections.Counter(layer[i] for i in cs)
print("C-shaped cells: %d; by layer: %s" % (len(cs), dict(sorted(need.items()))))

near = nearest([pos[i] for i in cs], [pos[i] for i in neu])
d = [x for x, _ in near]
print("nearest neuron: median %.1f um, farthest %.1f um" % (statistics.median(d), max(d)))
random.seed(1)
in_layer = [i for i, l in enumerate(layer) if l in need]
dist = dict(zip(in_layer, (x for x, _ in nearest([pos[i] for i in in_layer], [pos[i] for i in neu]))))
for name, ok in (("ordinary microglia and OPCs", lambda t: t == "MG_OPC"), ("any cell", lambda t: True)):
    pool = collections.defaultdict(list)
    for i in in_layer:
        if ok(kind[i]):
            pool[layer[i]].append(dist[i])
    draws = [[x for l, n in need.items() for x in random.sample(pool[l], n)] for _ in range(ROUNDS)]
    print("%s of the same layers, %d draws of %d: median %.1f um; farthest within %.1f um in %d draws"
          % (name, ROUNDS, len(cs), statistics.mean(statistics.median(s) for s in draws), max(d), sum(max(s) <= max(d) for s in draws)))
    for lim in LIMITS:
        s = [share(x, lim) for x in draws]
        print("  neuron within %d um: C-shaped %.1f%%, drawn %.1f%% (%.1f%% to %.1f%%)" % (lim, share(d, lim), statistics.mean(s), min(s), max(s)))

random.seed(2)
shaken = [(p[0], p[1], p[2] + random.uniform(-64, 64) * 0.033) for p in pos]
e = [x for x, _ in nearest([shaken[i] for i in cs], [shaken[i] for i in neu])]
print("every z moved at random by up to 64 slices: median %.1f um, farthest %.1f um, within 12 um %.1f%%" % (statistics.median(e), max(e), share(e, 12)))

who = collections.Counter(kind[neu[j]] for _, j in near)
every = collections.Counter()
for l, n in need.items():
    c = collections.Counter(kind[i] for i in neu if layer[i] == l)
    for t, m in c.items():
        every[t] += n * m / sum(c.values())
typed = sum(n for t, n in who.items() if t != "UNCLASSIFIED_NEURON")
exc = sum(n for t, n in who.items() if t in EXCITATORY)
exp = sum(n for t, n in every.items() if t in EXCITATORY) / sum(n for t, n in every.items() if t != "UNCLASSIFIED_NEURON")
print("type of the nearest neuron:", dict(who.most_common()))
print("  excitatory: %d of %d typed neurons = %.1f%%; among all typed neurons of the same layers: %.1f%%" % (exc, typed, 100 * exc / typed, 100 * exp))
