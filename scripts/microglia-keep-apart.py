#!/usr/bin/env python3
"""Card: microglia-keep-apart

Do microglia sit farther from each other than chance predicts? For every microglia in the
MICrONS mouse map: distance to its nearest other microglia, and the share with another one
within 30 um, compared with the same number of cells drawn at random from the positions of
all cells in the map.

Usage:  python microglia-keep-apart.py [cache_dir]

MICrONS (MICrONS Consortium 2025, Nature 640:435): aibs_cell_info, materialization v1300,
  broad_type nonneuron, cell_type microglia or astrocyte; pt_position is a WKB point in voxels
  of 4 x 4 x 40 nm. y is roughly cortical depth.
H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release),
  celltype MG_OPC (microglia and OPCs are one class in this table), x, y, z in voxels of
  8 x 8 x 33 nm.

Chance: the labels are shuffled. Within each 50 um depth step (mouse) or each layer label
(human), as many positions as the class really has there are drawn at random from all cells of
the table (neurons, glia and unlabelled cells), 100 times. Two cells can therefore never be
closer by chance than real cell bodies are, and density changes with depth are kept.
Second version of chance (mouse): drawn only inside 100 um cubes, and only from cells that have
a label, to rule out local density or unlabelled cells as the reason.

Second checks: the same test for mouse astrocytes, and for the human MG_OPC class.
Distances are centre to centre, in the coordinates of each electron-microscopy volume, not
corrected for tissue shrinkage.

Python 3 standard library only; random seed fixed.
"""
import math
import random
import statistics
import struct

from _tables import h01_somas, microns_cells

NEAR = 30.0      # um
CELL = 30.0      # grid box, um
ROUNDS = 100


def nearest(points):
    """Distance from each point to its nearest other point."""
    g = {}
    for p in points:
        g.setdefault((int(p[0] // CELL), int(p[1] // CELL), int(p[2] // CELL)), []).append(p)
    out = []
    for p in points:
        k = (int(p[0] // CELL), int(p[1] // CELL), int(p[2] // CELL))
        best, r = float("inf"), 0
        while best > (r - 1) * CELL if r else True:
            for a in range(-r, r + 1):
                for b in range(-r, r + 1):
                    edge = abs(a) == r or abs(b) == r
                    for c in (range(-r, r + 1) if edge else ((-r, r) if r else (0,))):
                        for q in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                            if q is not p:
                                d = math.dist(p, q)
                                if d < best:
                                    best = d
            r += 1
        out.append(best)
    return out


def stats(points):
    d = nearest(points)
    return statistics.median(d), 100 * sum(x < NEAR for x in d) / len(d)


def test(name, cells, label, group):
    """cells: list of (point, label, group key)."""
    random.seed(1)
    pool, count = {}, {}
    for p, lab, key in cells:
        k = group(p, key)
        pool.setdefault(k, []).append(p)
        if lab == label:
            count[k] = count.get(k, 0) + 1
    real = stats([p for p, lab, key in cells if lab == label])
    sim = [stats([p for k, n in count.items() for p in random.sample(pool[k], n)])
           for _ in range(ROUNDS)]
    med, near = [s[0] for s in sim], [s[1] for s in sim]
    print("%s: %d cells" % (name, sum(count.values())))
    print("  nearest other one, median: real %.1f um, chance %.1f um (100 rounds: %.1f to %.1f)"
          % (real[0], statistics.mean(med), min(med), max(med)))
    print("  another one within 30 um:  real %.1f%%, chance %.1f%% (100 rounds: %.1f%% to %.1f%%)"
          % (real[1], statistics.mean(near), min(near), max(near)))


mouse = []
sources = {}                      # who gave the mouse microglia their label
for r in microns_cells():
    if r["broad_type"] == "nonneuron" and r["cell_type"] == "microglia":
        sources[r["cell_type_source"]] = sources.get(r["cell_type_source"], 0) + 1
    x, y, z = struct.unpack("<3d", bytes.fromhex(r["pt_position"])[-24:])
    lab = r["cell_type"] if r["broad_type"] == "nonneuron" else ("neuron" if r["broad_type"] else "")
    mouse.append(((x * 0.004, y * 0.004, z * 0.040), lab, None))
human = [((float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033),
          r["celltype"], r["layer"]) for r in h01_somas()]


def depth(p, key):
    return int(p[1] // 50)


def cube(p, key):
    return tuple(int(v // 100) for v in p)


print("Mouse microglia, label source:", ", ".join("%s %d" % kv for kv in sorted(sources.items())))
test("Mouse microglia", mouse, "microglia", depth)
test("Mouse microglia, chance drawn in 100 um cubes from labelled cells only",
     [c for c in mouse if c[1]], "microglia", cube)
test("Mouse astrocytes", mouse, "astrocyte", depth)
test("Human microglia + OPCs (one class)", human, "MG_OPC", lambda p, key: key)
