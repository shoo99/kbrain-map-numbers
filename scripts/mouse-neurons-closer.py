#!/usr/bin/env python3
"""Card: mouse-neurons-closer

How far each neuron is from its nearest neighbouring neuron (centre to centre), in the H01
human cortex sample and in the MICrONS mouse visual cortex map.

Usage:  python mouse-neurons-closer.py [cache_dir]

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release),
  neurons = celltype PYRAMIDAL, SPINY_ATYPICAL, SPINY_STELLATE, INTERNEURON or
  UNCLASSIFIED_NEURON; position x, y, z in voxels of 8 x 8 x 33 nm.
MICrONS (MICrONS Consortium 2025, Nature 640:435): aibs_cell_info, materialization v1300,
  neurons = broad_type excitatory or inhibitory; pt_position is a WKB point in voxels of
  4 x 4 x 40 nm.

Distances are in the coordinates of the electron-microscopy volumes, not corrected for tissue
shrinkage or compression. The nearest neighbour of a neuron near the edge of a volume may lie
outside it, so the distances are also given for neurons at least 50 um inside the box that
holds all neurons of that volume.

Last part: neurons within 50 um of each such inner neuron, divided by the volume of a 50 um
sphere, gives a local count per mm3 (median over neurons).

Python 3 standard library only.
"""
import math
import statistics
import struct

from _tables import H01_NEURONS, h01_somas, microns_cells

CELL = 50.0  # grid box, um


def grid(points):
    g = {}
    for i, p in enumerate(points):
        g.setdefault(tuple(int(math.floor(v / CELL)) for v in p), []).append(i)
    return g


def nearest(points, g):
    """Distance from each point to its nearest other point (exact: widens the search until sure)."""
    out = []
    for i, p in enumerate(points):
        k = [int(math.floor(v / CELL)) for v in p]
        best, r = float("inf"), 0
        while best > (r - 1) * CELL if r else True:
            for a in range(-r, r + 1):
                for b in range(-r, r + 1):
                    for c in range(-r, r + 1):
                        if max(abs(a), abs(b), abs(c)) != r:
                            continue
                        for j in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                            if j != i:
                                d = math.dist(p, points[j])
                                if d < best:
                                    best = d
            r += 1
        out.append(best)
    return out


def within(points, g, idx, radius):
    """Number of other points within radius (<= CELL) of each point in idx."""
    out = []
    for i in idx:
        p = points[i]
        k = [int(math.floor(v / CELL)) for v in p]
        n = 0
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for c in (-1, 0, 1):
                    for j in g.get((k[0] + a, k[1] + b, k[2] + c), ()):
                        if j != i and math.dist(p, points[j]) <= radius:
                            n += 1
        out.append(n)
    return out


def inner(points, margin):
    lo = [min(p[d] for p in points) + margin for d in range(3)]
    hi = [max(p[d] for p in points) - margin for d in range(3)]
    return [i for i, p in enumerate(points) if all(lo[d] <= p[d] <= hi[d] for d in range(3))]


def report(name, points, labels=None, show=()):
    g = grid(points)
    d = nearest(points, g)
    print("%s: %d neurons, median distance to nearest neuron %.1f um (quartiles %.1f to %.1f)"
          % (name, len(points), statistics.median(d), *statistics.quantiles(d, n=4)[0::2]))
    idx = inner(points, 50.0)
    print("  at least 50 um inside the volume: %d neurons, median %.1f um"
          % (len(idx), statistics.median(d[i] for i in idx)))
    for lab in show:
        sel = [x for x, l in zip(d, labels) if l == lab]
        print("  %s: %d neurons, median %.1f um" % (lab, len(sel), statistics.median(sel)))
    n = within(points, g, idx, 50.0)
    sphere_mm3 = 4 / 3 * math.pi * 50.0 ** 3 / 1e9
    print("  neurons within 50 um of an inner neuron: median %d, i.e. about %s per mm3"
          % (statistics.median(n), format(round(statistics.median(n) / sphere_mm3, -3), ",.0f")))
    return statistics.median(d)


human = [r for r in h01_somas() if r["celltype"] in H01_NEURONS]
hp = [(float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033) for r in human]
h = report("H01 human", hp, [r["layer"] for r in human], ("Layer 2", "Layer 3", "Layer 5"))

mouse = [r for r in microns_cells() if r["broad_type"] in ("excitatory", "inhibitory")]
mp = []
for r in mouse:
    x, y, z = struct.unpack("<3d", bytes.fromhex(r["pt_position"])[-24:])
    mp.append((x * 0.004, y * 0.004, z * 0.040))
m = report("MICrONS mouse", mp, [r["visual_area"] for r in mouse], ("V1",))

print("Human / mouse median distance: %.2f" % (h / m))
