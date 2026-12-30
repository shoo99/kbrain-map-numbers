#!/usr/bin/env python3
"""Card: glia-next-to-neurons

Do glial cells sit right next to the cell bodies of neurons ("satellite" cells) more often than
chance predicts? For every glial cell in layers 1 to 6 of the H01 human cortex sample: is the
centre of a neuron's cell body within 12 um of its own centre?

Usage:  python glia-next-to-neurons.py [cache_dir]

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0): somas.csv (c3 release), celltype
  OLIGO, ASTROCYTE, MG_OPC (microglia and OPCs are one class in this table); neurons = PYRAMIDAL,
  SPINY_ATYPICAL, SPINY_STELLATE, INTERNEURON, UNCLASSIFIED_NEURON; layer label as given;
  x, y, z in voxels of 8 x 8 x 33 nm.

Chance: within each layer, as many positions as the class really has there are drawn at random from
all cells of that layer (neurons, glia and unlabelled cells; a neuron does not count as its own
neighbour), 100 times. Cells drawn this way are never closer than real cell bodies are, and
differences between layers are kept.

Second checks:
  (1) other limits than 12 um (10, 14, 16 um);
  (2) a second version of chance, drawn from the three glial classes only;
  (3) the mouse: MICrONS (MICrONS Consortium 2025, Nature 640:435), aibs_cell_info v1300, broad_type
      and cell_type; pt_position in voxels of 4 x 4 x 40 nm; chance drawn inside 50 um depth steps.
      About a third of the mouse nuclei have no label: chance is given with and without them.
  (4) depth steps: 99.4% of the z values in somas.csv are multiples of 128 slices (4.2 um), so a true
      distance can differ from ours; every z is moved at random by up to half a step and all is recounted.
Then: how many neurons have such a neighbour. Distances are centre to centre, in the coordinates of
each electron-microscopy volume; "next to" here means close, not that the two membranes touch.

Python 3 standard library only; random seed fixed.
"""
import collections
import math
import random
import statistics
import struct

from _tables import H01_LAYERS, H01_NEURONS, h01_somas, microns_cells

LIMITS = (10, 12, 14, 16)
BOX = max(LIMITS)
ROUNDS = 100


def to_nearest(points, others, same=False):
    """Distance from each point to the nearest of others, or 99 if none is within BOX um.
    same=True: a point that is itself in others does not count."""
    g = collections.defaultdict(list)
    for q in others:
        g[tuple(int(v // BOX) for v in q)].append(q)
    out = []
    for p in points:
        a, b, c = (int(v // BOX) for v in p)
        best = 99.0
        for i in (a - 1, a, a + 1):
            for j in (b - 1, b, b + 1):
                for k in (c - 1, c, c + 1):
                    for q in g.get((i, j, k), ()):
                        d = math.dist(p, q)
                        if d < best and not (same and q is p):
                            best = d
        out.append(best if best <= BOX else 99.0)
    return out


def share(d, limit):
    return 100 * sum(x < limit for x in d) / len(d)


def test(name, cells, classes, limits, pools):
    """cells: list of (point, label, group); label 'neuron' for neurons."""
    neurons = [p for p, lab, _ in cells if lab == "neuron"]
    dist = to_nearest([p for p, _, _ in cells], neurons, same=True)
    print("%s: %d neurons" % (name, len(neurons)))
    for cl in classes:
        real = [d for d, c in zip(dist, cells) if c[1] == cl]
        need = collections.Counter(c[2] for c in cells if c[1] == cl)
        print("  %s: %d cells" % (cl, len(real)))
        for pool_name, ok in pools:
            pool = collections.defaultdict(list)
            for d, c in zip(dist, cells):
                if ok(c[1]):
                    pool[c[2]].append(d)
            random.seed(1)
            rounds = [[d for g, n in need.items() for d in random.sample(pool[g], n)] for _ in range(ROUNDS)]
            for lim in limits if pool_name == pools[0][0] else (12,):
                s = [share(r, lim) for r in rounds]
                m = statistics.mean(s)
                print("    neuron within %d um: real %.1f%%, chance (%s) %.1f%% (100 rounds: %.1f%% to %.1f%%), %.2f times"
                      % (lim, share(real, lim), pool_name, m, min(s), max(s), share(real, lim) / m))
    near = collections.Counter(c[1] for d, c in zip(dist, cells) if c[1] in classes and d < 12)
    every = collections.Counter(c[1] for c in cells if c[1] in classes)
    print("  glia with a neuron within 12 um: %d: %s" % (sum(near.values()), ", ".join(
        "%s %.0f%% (of all these glia: %.0f%%)" % (c, 100 * near[c] / sum(near.values()), 100 * every[c] / sum(every.values())) for c in classes)))


GLIA = ("OLIGO", "ASTROCYTE", "MG_OPC")
human, kinds = [], []
for r in h01_somas():
    if r["layer"] in H01_LAYERS:
        lab = "neuron" if r["celltype"] in H01_NEURONS else r["celltype"]
        human.append(((float(r["x"]) * 0.008, float(r["y"]) * 0.008, float(r["z"]) * 0.033), lab, r["layer"]))
        kinds.append(r["celltype"])
test("Human, layers 1 to 6", human, GLIA, LIMITS, [("all cells of the layer", lambda t: True), ("glia only", lambda t: t in GLIA)])

random.seed(2)
shaken = [((p[0], p[1], p[2] + random.uniform(-64, 64) * 0.033), lab, layer) for p, lab, layer in human]
test("Human, every z moved at random by up to 64 slices (2.1 um)", shaken, GLIA, (12,), [("all cells of the layer", lambda t: True)])

print("Human, neuron within 12 um, by layer:")
neurons = [p for p, lab, _ in human if lab == "neuron"]
for layer in H01_LAYERS:
    print("  %s: %s" % (layer, ", ".join("%s %.0f%%" % (cl, share(to_nearest([p for p, lab, k in human if lab == cl and k == layer], neurons), 12)) for cl in GLIA)))
for cl in GLIA:
    d = to_nearest(neurons, [p for p, lab, _ in human if lab == cl])
    print("  neurons with a %s within 12 um: %d of %d = %.1f%%" % (cl, sum(x < 12 for x in d), len(d), share(d, 12)))

mouse = []
for r in microns_cells():
    x, y, z = struct.unpack("<3d", bytes.fromhex(r["pt_position"])[-24:])
    lab = "neuron" if r["broad_type"] in ("excitatory", "inhibitory") else (r["cell_type"] or "other") if r["broad_type"] else ""
    mouse.append(((x * 0.004, y * 0.004, z * 0.040), lab, int(y * 0.004 // 50)))
test("Mouse", mouse, ("oligo", "astrocyte", "microglia", "OPC"), (12,), [("all cells at that depth", lambda t: True), ("labelled cells only", lambda t: t != "")])
