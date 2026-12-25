#!/usr/bin/env python3
"""Card: neurons-in-columns

Do cortical neurons stand on top of each other in vertical columns? For every pyramidal
(human) or excitatory (mouse) neuron, look 15 to 50 um above and below it along the depth
axis of the cortex and count the others that sit
  "in line"  : less than 10 um to the side, and
  "off line" : 25 to 50 um to the side (what chance would give nearby),
each per unit area. In-line density / off-line density = 1.0 means no columns.

Usage:  python neurons-in-columns.py [cache_dir]

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release),
  celltype PYRAMIDAL, layer Layer 2 to Layer 6; x, y, z in voxels of 8 x 8 x 33 nm.
MICrONS (MICrONS Consortium 2025, Nature 640:435): aibs_cell_info, materialization v1300,
  broad_type excitatory; pt_position is a WKB point in voxels of 4 x 4 x 40 nm.

Depth axis: the layer number of each labelled cell is fitted as a smooth function of its
position; the direction in which it grows fastest is "straight down" there (for a pair, the
mean of the two cells' directions). H01: quadratic in x and y, because the sample is a thin
slab (173 um in z) that cannot fix a tilt along z. MICrONS: quadratic in x and y, linear in
z. The axis is NOT tuned to the result. The human value depends on this choice, so it is
also printed for three other fits, and with the axis tilted on purpose.
Edges: a pair with offset d is weighted by 1 / (share of the volume where such a pair fits
inside), using the box around the cells (for H01 only its thickness, 173 um in z).
Range: 95% interval from resampling 200 um blocks of tissue 1,000 times.

Python 3 standard library only. Takes about a minute.
"""
import math
import random
import struct

from _tables import H01_NEURONS, h01_somas, microns_cells

BOX = 25.0
NEAR, FAR = 15.0, 50.0        # um along the depth axis
IN, OUT0, OUT1 = 10.0, 25.0, 50.0  # um to the side
AREA = (OUT1 ** 2 - OUT0 ** 2) / IN ** 2
MOUSE_LAYER = {"23P": 2.5, "4P": 4, "5P-IT": 5, "5P-ET": 5, "5P-NP": 5, "6P-IT": 6, "6P-CT": 6}


def solve(a, b):
    n = len(b)
    m = [row[:] + [v] for row, v in zip(a, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[p] = m[p], m[i]
        for r in range(n):
            if r != i:
                f = m[r][i] / m[i][i]
                m[r] = [u - f * v for u, v in zip(m[r], m[i])]
    return [m[i][n] / m[i][i] for i in range(n)]


def depth_axis(points, layers, z_terms=""):
    """Least-squares fit of the layer number: 1, x, y, x2, y2, xy, plus z ("z") or z, z2, xz, yz
    ("zz"). Returns a function point -> unit vector pointing down."""
    c = [sum(p[k] for p in points) / len(points) for k in range(3)]
    s = 300.0

    def f(p):
        x, y, z = ((p[k] - c[k]) / s for k in range(3))
        v = [1.0, x, y, x * x, y * y, x * y]
        if z_terms:
            v.append(z)
        if z_terms == "zz":
            v += [z * z, x * z, y * z]
        return v
    n = len(f(points[0]))
    ata = [[0.0] * n for _ in range(n)]
    atb = [0.0] * n
    for p, l in zip(points, layers):
        v = f(p)
        for i in range(n):
            vi = v[i]
            atb[i] += vi * l
            row = ata[i]
            for j in range(n):
                row[j] += vi * v[j]
    w = solve(ata, atb) + [0.0] * (10 - n)

    def axis(p):
        x, y, z = ((p[k] - c[k]) / s for k in range(3))
        g = (w[1] + 2 * w[3] * x + w[5] * y + w[8] * z,
             w[2] + 2 * w[4] * y + w[5] * x + w[9] * z,
             w[6] + 2 * w[7] * z + w[8] * x + w[9] * y)
        n = math.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2)
        return (g[0] / n, g[1] / n, g[2] / n)
    return axis


def tilted(v, degrees):
    """v turned by some degrees inside the x-y plane of the volume."""
    t = math.radians(degrees)
    return (v[0] * math.cos(t) - v[1] * math.sin(t), v[0] * math.sin(t) + v[1] * math.cos(t), v[2])


def count(points, axes, window, near=NEAR, far=FAR, inside=IN, off0=OUT0, off1=OUT1):
    """Per 200 um block: [in-line pairs, in-line weight, off-line weight]."""
    grid = {}
    for i, p in enumerate(points):
        grid.setdefault((int(p[0] // BOX), int(p[1] // BOX), int(p[2] // BOX)), []).append(i)
    reach = math.hypot(far, off1)
    k = int(reach // BOX) + 1
    half = [(a, b, c) for a in range(-k, k + 1) for b in range(-k, k + 1) for c in range(-k, k + 1)
            if (a, b, c) >= (0, 0, 0)
            and sum(max(abs(v) - 1, 0) ** 2 for v in (a, b, c)) * BOX * BOX < reach * reach]
    wx, wy, wz = window
    out0, out1, in2 = off0 ** 2, off1 ** 2, inside ** 2
    lo, hi = near ** 2, far ** 2
    blocks = {}
    for (gx, gy, gz), members in grid.items():
        for a, b, c in half:
            others = grid.get((gx + a, gy + b, gz + c))
            if not others:
                continue
            same = (a, b, c) == (0, 0, 0)
            for i in members:
                x, y, z = points[i]
                ux, uy, uz = axes[i]
                for j in others:
                    if same and j <= i:
                        continue
                    q = points[j]
                    dx = q[0] - x
                    dy = q[1] - y
                    dz = q[2] - z
                    v = axes[j]
                    ax, ay, az = ux + v[0], uy + v[1], uz + v[2]
                    h2 = (dx * ax + dy * ay + dz * az) ** 2 / (ax * ax + ay * ay + az * az)
                    if h2 <= lo or h2 >= hi:
                        continue
                    r2 = dx * dx + dy * dy + dz * dz - h2
                    if r2 >= out1 or in2 <= r2 <= out0:
                        continue
                    w = 1 / ((1 - abs(dx) / wx) * (1 - abs(dy) / wy) * (1 - abs(dz) / wz))
                    t = blocks.setdefault((int(x // 200), int(y // 200)), [0, 0.0, 0.0])
                    if r2 < in2:
                        t[0] += 1
                        t[1] += w
                    else:
                        t[2] += w
    return list(blocks.values())


def ratio(blocks):
    return sum(b[1] for b in blocks) / sum(b[2] for b in blocks) * AREA


def report(name, points, axis, window):
    b = count(points, [axis(p) for p in points], window)
    rng = random.Random(1)
    boot = sorted(ratio(rng.choices(b, k=len(b))) for _ in range(1000))
    print("  %-33s %6d neurons, %6d in-line pairs: %.2f x chance (95%% range %.2f to %.2f)"
          % (name, len(points), sum(x[0] for x in b), ratio(b), boot[25], boot[974]))
    return ratio(b)


def size(points):
    return [max(p[k] for p in points) - min(p[k] for p in points) for k in range(3)]


rows = [r for r in h01_somas() if r["layer"] in ["Layer %d" % i for i in range(1, 7)]]
pos = [(float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033) for r in rows]
neu = [i for i, r in enumerate(rows) if r["celltype"] in H01_NEURONS]
fit = ([pos[i] for i in neu], [float(rows[i]["layer"][-1]) for i in neu])
h_axis = depth_axis(*fit)
h_win = (1e9, 1e9, size(pos)[2])
pyr = [i for i in neu if rows[i]["celltype"] == "PYRAMIDAL" and rows[i]["layer"] != "Layer 1"]
P = [pos[i] for i in pyr]
print("H01 human")
human = report("pyramidal neurons, layers 2 to 6", P, h_axis, h_win)
for n in range(2, 7):
    report("  layer %d" % n, [pos[i] for i in pyr if rows[i]["layer"] == "Layer %d" % n], h_axis, h_win)
report("all neurons, layers 2 to 6", [pos[i] for i in neu if rows[i]["layer"] != "Layer 1"], h_axis, h_win)
print("  pyramidal, other fits of the depth axis:")
report("  + linear in z", P, depth_axis(*fit, "z"), h_win)
report("  + quadratic in z", P, depth_axis(*fit, "zz"), h_win)

exc, types = [], []
for r in microns_cells():
    if r["broad_type"] == "excitatory":
        x, y, z = struct.unpack("<3d", bytes.fromhex(r["pt_position"])[-24:])
        exc.append((x * 0.004, y * 0.004, z * 0.040))
        types.append(r["cell_type"])
lab = [i for i, t in enumerate(types) if t in MOUSE_LAYER]
m_axis = depth_axis([exc[i] for i in lab], [MOUSE_LAYER[types[i]] for i in lab], "z")
m_win = size(exc)
print("MICrONS mouse")
mouse = report("excitatory neurons, all layers", exc, m_axis, m_win)
for t in ("23P", "4P", "5P-IT", "5P-ET", "5P-NP", "6P-IT", "6P-CT"):
    report("  cell_type " + t, [p for p, u in zip(exc, types) if u == t], m_axis, m_win)
print("Other windows (um along the axis; in line; off line): x chance")
# mouse neurons sit about half as far apart (card mouse-neurons-closer), so narrower windows too
m_axes, h_axes = [m_axis(p) for p in exc], [h_axis(p) for p in P]
for near, far, inside, off0, off1 in ((10, 25, 6, 12.5, 25), (15, 30, 6, 15, 30)):
    k = (off1 ** 2 - off0 ** 2) / inside ** 2 / AREA
    print("  %g to %g; under %g; %g to %g: human pyramidal %.2f, mouse excitatory %.2f" % (
        near, far, inside, off0, off1,
        k * ratio(count(P, h_axes, h_win, near, far, inside, off0, off1)),
        k * ratio(count(exc, m_axes, m_win, near, far, inside, off0, off1))))
inline = sum(b[0] for b in count(P, h_axes, h_win))
print("Human pyramidal neurons in line with each one, 15 to 50 um above or below: %.2f on average (2 x %d / %d)"
      % (2 * inline / len(P), inline, len(P)))

print("Direction check, axis tilted on purpose in the x-y plane (degrees: x chance)")
print("  human pyramidal ", "  ".join(
    "%+d: %.2f" % (d, ratio(count(P, [tilted(h_axis(p), d) for p in P], h_win)))
    for d in (-60, -40, -20, 0, 20, 40, 60)))
print("Human %.2f x chance, mouse %.2f x chance" % (human, mouse))
