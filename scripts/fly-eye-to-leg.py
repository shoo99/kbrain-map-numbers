#!/usr/bin/env python3
"""Card: fly-eye-to-leg (Janelia FlyEM Male CNS v1.0, CC BY)

How few neurons link the eye of the male fruit fly to the motor neurons of its legs?

Usage:  pip install "numpy>=2" pyarrow
        python fly-eye-to-leg.py [cache_dir]         under a minute after the download
Downloads 0.5 GB (gs://flyem-male-cns/v1.0/connectome-data/flat-connectome/):
  connectome-weights ... traced-only.feather  body_pre, body_post, weight (synapses per pair)
  body-annotations ....feather                superclass, class, subclass, type, instance, exitNerve

Eye cells = photoreceptors: superclass ol_sensory, class visual.
Leg motor neurons = superclass vnc_motor, subclass fl, ml or hl (front, middle, hind leg).
A step = a connection of 5 or more synapses, followed only in the direction the synapses point.
Shortest path for every pair (eye cell, leg motor neuron), by breadth-first search backwards from
the motor neurons (exact; the motor neurons are the bits of a few numbers).
h steps = h - 1 neurons in between. Then the same with 1+, 3+, 10+ and 20+ synapses.
A short path in the wiring does not mean that a signal takes it. Electrical synapses are not in the map.
"""
import collections
import sys
from concurrent.futures import ThreadPoolExecutor

try:
    import numpy as np
    import pyarrow.feather as feather
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

from _tables import fetch  # noqa: E402

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"
COLS = ["superclass", "class", "subclass", "type", "instance", "exitNerve"]
ann = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"), columns=["bodyId"] + COLS).to_pydict()
rows = sorted((b, i) for i, (b, s) in enumerate(zip(ann["bodyId"], ann["superclass"])) if s)
ids = np.array([b for b, _ in rows])
sup, cls, sub, typ, ins, nerve = (np.array([str(ann[c][i]) for _, i in rows]) for c in COLS)
N = len(ids)
w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"), columns=["body_pre", "body_post", "weight"])
pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
k = np.isin(pre, ids) & np.isin(post, ids) & (pre != post)
pre, post, syn = np.searchsorted(ids, pre[k]), np.searchsorted(ids, post[k]), syn[k]
order = np.argsort(pre, kind="stable")
pre, post, syn = pre[order], post[order], syn[order]

eye = np.flatnonzero((sup == "ol_sensory") & (cls == "visual"))
leg = np.flatnonzero((sup == "vnc_motor") & np.isin(sub, ["fl", "ml", "hl"]))
kind = np.where(np.char.startswith(typ[eye], "R1-R6"), "R1-R6", "R7/R8")


def steps_to_leg(least):
    """D[neuron, leg motor neuron] = steps along connections of `least` or more synapses; -1 = no path."""
    k = syn >= least
    a, b, n = pre[k], post[k], len(leg)
    senders, first = np.unique(a, return_index=True)
    bit = np.arange(n)
    seen = np.zeros((N, (n + 63) // 64), np.uint64)
    np.bitwise_or.at(seen, (leg, bit // 64), np.uint64(1) << (bit % 64).astype(np.uint64))
    front, D, h = seen.copy(), np.full((N, n), -1, np.int8), 0
    D[leg, bit] = 0
    while True:
        h += 1
        new = np.zeros_like(seen)
        new[senders] = np.bitwise_or.reduceat(front[b], first, axis=0)
        new &= ~seen
        if not new.any():
            return D
        seen |= new
        front = new
        D[np.unpackbits(new.view(np.uint8), axis=1, bitorder="little")[:, :n].astype(bool)] = h


def nearest(x):
    """Smallest number of steps in each row (0 = no path)."""
    y = np.where(x > 0, x, 99).min(axis=1)
    return np.where(y == 99, 0, y)


def tally(v):
    c = collections.Counter(v.tolist())
    return ", ".join("%s: %d" % ("no path" if h == 0 else "%d steps" % h, c[h]) for h in sorted(c, key=lambda h: h or 99))


def show(name, x):
    r = x[x > 0]
    c = np.bincount(r)
    print("%s: %d pairs, a path for %d (%.1f%%), median %d steps" % (name, x.size, len(r), 100 * len(r) / x.size, np.median(r)))
    print("  pairs at exactly h steps:", "  ".join("%d: %d" % (h, c[h]) for h in range(1, len(c)) if c[h]))


print("neurons %d; eye cells %d (%s); leg motor neurons %d (%s)" % (
    N, len(eye), dict(collections.Counter(kind.tolist())), len(leg), dict(collections.Counter(sub[leg].tolist()))))
print("nerve through which the leg motor neurons leave:", {g: dict(collections.Counter(nerve[leg[sub[leg] == g]].tolist())) for g in ("fl", "ml", "hl")})

LEAST = (5, 1, 3, 10, 20)
with ThreadPoolExecutor(len(LEAST)) as pool:                # the five rules do not depend on each other
    dist = dict(zip(LEAST, pool.map(steps_to_leg, LEAST)))
D = dist[5]
X = D[eye]
show("5+ synapses", X)
print("  nearest eye cell, for each leg motor neuron:", tally(nearest(X.T)))
print("  nearest leg motor neuron, for each eye cell:", tally(nearest(X)))
strong = np.isin(eye, pre[syn >= 5])
print("  eye cells without any output of 5+ synapses: %d of %d; for the other %d: a path for %.1f%% of pairs"
      % ((~strong).sum(), len(eye), strong.sum(), 100 * (X[strong] > 0).mean()))
for t in ("R1-R6", "R7/R8"):
    show("5+ synapses, from " + t, X[kind == t])
for g in ("fl", "ml", "hl"):
    show("5+ synapses, to " + g, X[:, sub[leg] == g])
for least in LEAST[1:]:
    Y = dist[least][eye]
    show("%d+ synapses" % least, Y)
    print("  nearest eye cell, for each leg motor neuron:", tally(nearest(Y.T)))
    for t in ("R1-R6", "R7/R8"):
        v = Y[kind == t]
        print("  shortest from %s: %d steps, %d pairs" % (t, v[v > 0].min(), (v == v[v > 0].min()).sum()))

# the 3-step paths: eye cell -> x -> y -> leg motor neuron, ranked by their weakest connection
k = syn >= 5
a, b, s = pre[k], post[k], syn[k]
is_eye, is_leg = np.isin(np.arange(N), eye), np.isin(np.arange(N), leg)
into, out = collections.defaultdict(list), collections.defaultdict(list)
for i in np.flatnonzero(is_eye[a]):
    into[b[i]].append((s[i], a[i]))
for i in np.flatnonzero(is_leg[b]):
    out[a[i]].append((s[i], b[i]))
mid = [i for i in np.flatnonzero(np.isin(a, list(into)) & np.isin(b, list(out))) if not is_eye[a[i]] and not is_leg[b[i]] and a[i] not in out]
print("3-step paths: %d connections x -> y between %d first and %d second neurons" % (len(mid), len({a[i] for i in mid}), len({b[i] for i in mid})))
print("  first neurons:", dict(collections.Counter(str(sup[j]) for j in {a[i] for i in mid})), " second:", dict(collections.Counter(str(sup[j]) for j in {b[i] for i in mid})))
paths = [(min(p, s[i], q), p + s[i] + q, e, a[i], b[i], m, p, s[i], q) for i in mid for p, e in into[a[i]] for q, m in out[b[i]]]
paths.sort(key=lambda t: (-t[0], -t[1]))
print("  %d paths; with every connection 10+ synapses: %d. Strongest by weakest connection:" % (len(paths), sum(t[0] >= 10 for t in paths)))
for low, _, e, x, y, m, p, r, q in paths[:6]:
    print("   ", " ".join(["%d %s" % (ids[e], ins[e]), "-%d->" % p, "%d %s" % (ids[x], ins[x]), "-%d->" % r, "%d %s" % (ids[y], ins[y]), "-%d->" % q, "%d %s (%s)" % (ids[m], ins[m], sub[m])]))
