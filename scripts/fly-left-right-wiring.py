#!/usr/bin/env python3
"""Card: fly-left-right-wiring

Is the left side of a fly's nervous system wired like the right side? If a neuron connects to
another one, do their twins on the other side connect, too? (Janelia Male CNS v1.0, CC BY)

Usage:  pip install "numpy>=2" pyarrow
        python fly-left-right-wiring.py [cache_dir]      downloads 0.5 GB, then under a minute

Files (Berg et al. 2026, Cell): flat-connectome connectome-weights (traced-only; body_pre, body_post,
  weight = number of synapses) and body-annotations (type, somaSide, superclass, class, somaLocation).
Twins: the neuron types with exactly one neuron whose cell body is on the left (somaSide L) and one
  on the right (R), the same 5,246 types as in fly-neuron-pairs.py.
Counted: every connection of 5 or more synapses between two of these neurons, except a neuron and its
  own twin. The mirror connection = from the twin of the sender to the twin of the receiver (left to
  left becomes right to right; left to right becomes right to left).
Chance: the probability of that mirror connection if the two twins only kept how many partners they
  have, and connections were as likely as they really are at that distance between cell bodies and
  between those two kinds of cell (superclass + class). Ranges: 95% interval from resampling the
  sending neuron types 1,000 times.
"""
import collections
import sys

try:
    import numpy as np
    import pyarrow.feather as feather
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

from _tables import fetch

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"
UM = [25, 50, 100, 150, 200, 300, 500]

rows = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"),
                          columns=["bodyId", "type", "somaSide", "superclass", "class", "somaLocation"]).to_pylist()
types = collections.defaultdict(list)
for r in rows:
    if r["superclass"] and r["type"]:
        types[r["type"]].append(r)
pairs = [sorted(v, key=lambda r: r["somaSide"]) for v in types.values()
         if len(v) == 2 and sorted(str(r["somaSide"]) for r in v) == ["L", "R"]]
n = len(pairs)
cells = [p[0] for p in pairs] + [p[1] for p in pairs]                   # 0..n-1 left, n..2n-1 right
twin = np.r_[np.arange(n, 2 * n), np.arange(n)]
ids = np.array([r["bodyId"] for r in cells])
print("neuron types: %d; exactly one left and one right neuron: %d types, %d neurons" % (len(types), n, 2 * n))

w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"),
                       columns=["body_pre", "body_post", "weight"])
pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
order = np.argsort(ids)


def index(x):
    k = np.minimum(np.searchsorted(ids[order], x), 2 * n - 1)
    return np.where(ids[order][k] == x, order[k], -1)


i, j = index(pre), index(post)
k = (i >= 0) & (j >= 0) & (i != j)
i, j, syn = i[k], j[k], syn[k]
k = twin[i] != j                                                        # leave out a neuron and its own twin
i, j, syn = i[k], j[k], syn[k]
M = np.zeros((2 * n, 2 * n), np.int32)
M[i, j] = syn
mirror = M[twin[i], twin[j]]                                            # synapses of the mirror connection

five = syn >= 5
N = int(five.sum())
print("connections of 5 or more synapses between these neurons: %d" % N)
xyz = np.array([r["somaLocation"] or [np.nan] * 3 for r in cells], np.float32) * 0.008     # 8 nm voxels to um
kind = np.unique(["%s/%s" % (r["superclass"], r["class"]) for r in cells], return_inverse=True)[1]
ng, nb = int(kind.max()) + 1, len(UM) + 2


def bins(a, b):
    d = np.sqrt(((xyz[a] - xyz[b]) ** 2).sum(-1))
    return np.where(np.isnan(d), nb - 1, np.digitize(np.nan_to_num(d), UM))


def chance(least):
    k = syn >= least
    out = np.bincount(i[k], minlength=2 * n).astype(np.float32)
    inp = np.bincount(j[k], minlength=2 * n).astype(np.float32)
    size, m, expected = ng * ng * nb, int(k.sum()), 0
    for s in range(0, 2 * n, 500):
        a = np.arange(s, min(2 * n, s + 500))
        p = out[a][:, None] * inp[None] / m
        p[a - s, a] = p[a - s, twin[a]] = 0
        b = (kind[a][:, None] * ng + kind[None]) * nb + bins(a[:, None], np.arange(2 * n)[None])
        expected = expected + np.bincount(b.ravel(), p.ravel(), size)
    seen = np.bincount((kind[i[k]] * ng + kind[j[k]]) * nb + bins(i[k], j[k]), minlength=size)
    scale = np.where(expected >= 5, seen / np.maximum(expected, 1e-9), 1)
    a, b = twin[i[five]], twin[j[five]]
    p = out[a] * inp[b] / m
    return np.minimum(1, p), np.minimum(1, p * scale[(kind[a] * ng + kind[b]) * nb + bins(a, b)])


rng = np.random.default_rng(1)
sender = i[five] % n
draws = [np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(1000)]


def interval(hit, base=None):
    x = np.bincount(sender, hit, n)
    y = np.bincount(sender, base, n) if base is not None else np.bincount(sender, minlength=n)
    return np.percentile([(d @ x) / (d @ y) for d in draws], [2.5, 97.5])


for least in (1, 5):
    hit = (mirror[five] >= least).astype(float)
    p1, p2 = chance(least)
    print("mirror connection has %d or more synapses: %d of %d = %.1f%% (95%% range %.1f to %.1f)"
          % (least, hit.sum(), N, 100 * hit.mean(), *(100 * interval(hit))))
    print("  chance: partners kept %.1f%%; + distance and kind of cell %.1f%%, so %.1f times chance (%.1f to %.1f)"
          % (100 * p1.mean(), 100 * p2.mean(), hit.sum() / p2.sum(), *interval(hit, p2)))

print("by strength of the connection: mirror has 1+ synapses, 5+ synapses")
for lo, hi in ((5, 9), (10, 19), (20, 49), (50, 10 ** 9)):
    k = (syn >= lo) & (syn <= hi)
    print("  %-9s synapses: %6d connections  %.1f%%  %.1f%%" % ("%d to %d" % (lo, hi) if hi < 10 ** 9 else "%d+" % lo, k.sum(),
                                                               100 * (mirror[k] >= 1).mean(), 100 * (mirror[k] >= 5).mean()))
print("by route:")
same = (i < n) == (j < n)
for name, k in (("stays on its side", five & same), ("crosses the midline", five & ~same)):
    print("  %-20s %6d connections  %.1f%%  %.1f%%" % (name, k.sum(), 100 * (mirror[k] >= 1).mean(), 100 * (mirror[k] >= 5).mean()))

k = five & (mirror >= 5)
a, b = syn[k], mirror[k]
ratio = np.maximum(a, b) / np.minimum(a, b)
mean = (a + b) / 2
print("both have 5+ synapses: %d; exactly the same number: %.1f%%; typical (median) ratio of larger to smaller: %.2f; more than 2 times apart: %.1f%%"
      % (k.sum(), 100 * (a == b).mean(), np.median(ratio), 100 * (ratio > 2).mean()))
p, q = rng.poisson(mean), rng.poisson(mean)
print("  for comparison, two random (Poisson) counts around the same average: same number %.1f%%, median ratio %.2f"
      % (100 * (p == q).mean(), np.median(np.maximum(p, q) / np.maximum(1, np.minimum(p, q)))))
