#!/usr/bin/env python3
"""Card: layer1-astrocytes-huddle

How close astrocytes sit to each other, layer by layer, in the H01 human cortex sample.

Usage:  python layer1-astrocytes-huddle.py [cache_dir]

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release),
  celltype ASTROCYTE, layer label as given; x, y, z in voxels of 8 x 8 x 33 nm.
For every astrocyte: distance to the nearest other astrocyte (in any layer), centre to centre,
in the coordinates of the electron-microscopy volume.

Second checks:
  (1) chance: in layer 1, as many positions as there are astrocytes are drawn at random from all
      layer 1 cells, 100 times;
  (2) double entries: pairs whose two entries lie on the same segment (c3_rep_strict) are left
      out, in case one cell was listed twice or has two nuclei;
  (3) the mouse: astrocytes of the MICrONS map (aibs_cell_info v1300) above the first
      layer 2/3 pyramidal cells (y above the 1st percentile of cell_type 23P).
Groups: astrocytes linked whenever two are less than 12 um apart.

Python 3 standard library only; random seed fixed.
"""
import math
import random
import statistics
import struct

from _tables import H01_LAYERS, h01_somas, microns_cells

CELL = 20.0


def nearest(points, others=None, skip=None):
    """For each point, distance to the nearest entry of others (default points) that is not itself."""
    others = points if others is None else others
    g = {}
    for j, p in enumerate(others):
        g.setdefault(tuple(int(v // CELL) for v in p), []).append(j)
    out = []
    for i, p in enumerate(points):
        k = [int(v // CELL) for v in p]
        best, r = float("inf"), 0
        while best > (r - 1) * CELL if r else True:
            for a in range(-r, r + 1):
                for b in range(-r, r + 1):
                    edge = abs(a) == r or abs(b) == r
                    for c in (range(-r, r + 1) if edge else ((-r, r) if r else (0,))):
                        for j in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                            q = others[j]
                            if q is not p and not (skip and skip(i, j)):
                                best = min(best, math.dist(p, q))
            r += 1
        out.append(best)
    return out


def line(name, d):
    print("  %-14s %5d  median %5.1f um  another within 10 um: %4.1f%%"
          % (name, len(d), statistics.median(d), 100 * sum(x < 10 for x in d) / len(d)))
    return statistics.median(d)


rows = h01_somas()
pos = [(float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033) for r in rows]
ast = [i for i, r in enumerate(rows) if r["celltype"] == "ASTROCYTE"]
P = [pos[i] for i in ast]
lay = [rows[i]["layer"] for i in ast]
seg = [rows[i]["c3_rep_strict"] for i in ast]

print("H01 human astrocytes: nearest other astrocyte, by layer")
d = nearest(P)
for name in H01_LAYERS + ["White matter"]:
    line(name, [x for x, l in zip(d, lay) if l == name])

print("Same, pairs on one segment left out")
d2 = nearest(P, skip=lambda i, j: seg[i] == seg[j] and seg[i] != "NULL")
line("Layer 1", [x for x, l in zip(d2, lay) if l == "Layer 1"])

random.seed(1)
pool = [p for p, r in zip(pos, rows) if r["layer"] == "Layer 1"]
n = lay.count("Layer 1")
real = nearest([p for p, l in zip(P, lay) if l == "Layer 1"])
sim = [nearest(random.sample(pool, n)) for _ in range(100)]
med = [statistics.median(s) for s in sim]
near = [100 * sum(x < 10 for x in s) / n for s in sim]
print("Layer 1 only, real vs chance (%d of the %d layer 1 cells, 100 rounds)" % (n, len(pool)))
line("real", real)
print("  chance: median %.1f um (rounds %.1f to %.1f), another within 10 um: %.1f%% (%.1f to %.1f)"
      % (statistics.mean(med), min(med), max(med), statistics.mean(near), min(near), max(near)))

print("Other layer 1 cells: nearest cell of the same class in layer 1")
for t in ("OLIGO", "MG_OPC", "INTERNEURON"):
    line(t, nearest([p for p, r in zip(pos, rows) if r["celltype"] == t and r["layer"] == "Layer 1"]))

# groups: link astrocytes closer than 12 um
g = {}
for i, p in enumerate(P):
    g.setdefault(tuple(int(v // 12) for v in p), []).append(i)
parent = list(range(len(P)))


def root(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


for i, p in enumerate(P):
    k = [int(v // 12) for v in p]
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            for c in (-1, 0, 1):
                for j in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                    if j > i and math.dist(p, P[j]) < 12:
                        parent[root(i)] = root(j)
size = {}
for i in range(len(P)):
    size.setdefault(root(i), []).append(i)
for name in ("Layer 1", "Layer 5"):
    m = [len(size[root(i)]) for i in range(len(P)) if lay[i] == name]
    print("%s: in a group of 2 or more (links under 12 um) %.0f%%, of 5 or more %.0f%%, largest group %d"
          % (name, 100 * sum(x >= 2 for x in m) / len(m), 100 * sum(x >= 5 for x in m) / len(m), max(m)))

mouse = []
for r in microns_cells():
    x, y, z = struct.unpack("<3d", bytes.fromhex(r["pt_position"])[-24:])
    mouse.append((r, (x * 0.004, y * 0.004, z * 0.040)))
top = statistics.quantiles([p[1] for r, p in mouse if r["cell_type"] == "23P"], n=100)[0]
mp = [p for r, p in mouse if r["broad_type"] == "nonneuron" and r["cell_type"] == "astrocyte"]
md = nearest(mp)
print("MICrONS mouse astrocytes: nearest other astrocyte")
line("whole map", md)
line("above layer 2/3", [x for x, p in zip(md, mp) if p[1] < top])
