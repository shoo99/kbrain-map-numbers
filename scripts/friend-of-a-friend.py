#!/usr/bin/env python3
"""Card: friend-of-a-friend

If neuron A connects to B, and B connects to C, does A also connect to C? And does C connect back
to A, closing a circle? Fruit fly (Janelia Male CNS v1.0) and mouse visual cortex (MICrONS).

Usage:  pip install "numpy>=2" pyarrow
        python friend-of-a-friend.py [cache_dir]      downloads 3.5 GB, then about 3 minutes

Fly (Berg et al. 2026, Cell, CC BY), flat-connectome files connectome-weights (traced-only) and
  body-annotations: neurons = superclass cb_intrinsic (central brain) with a cell-body position; a
  connection = 5 or more synapses (1 or more is printed too).
Mouse (MICrONS Consortium 2025, Nature 640:435), materialization v1300, connections_with_nuclei and
  aibs_cell_info: neurons = excitatory or inhibitory, axon_cleaned true (the axon was checked by
  hand), one nucleus on the segment; a connection = 1 or more synapses between two such neurons.

Counted: every chain A to B to C of three different neurons. "Shortcut" = A to C is there too.
"Circle" = C to A is there too.
Chance, for the same chains: the probability of the closing connection given (1) how many partners
its sender and its receiver have, (2) also the distance between their cell bodies, (3) also the kinds
of the two cells (fly: class; mouse: cell_type). The range is the 95% interval from resampling the
first neurons of the chains 1,000 times. Same method as two-way-connections.py.
"""
import sys
from concurrent.futures import ThreadPoolExecutor

try:
    import numpy as np
    import pyarrow as pa
    import pyarrow.csv as pacsv
    import pyarrow.feather as feather
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

from _tables import MICRONS, fetch, microns_cells

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"
BLOCK = 400


def chains(name, ids, xyz, kinds, pre, post, edges):
    order = np.argsort(ids)
    ids, xyz = ids[order], xyz[order].astype(np.float32)
    g = np.unique(kinds[order], return_inverse=True)[1].astype(np.int64)
    n, nb, ng = len(ids), len(edges) + 1, int(g.max()) + 1
    keep = np.isin(pre, ids) & np.isin(post, ids) & (pre != post)
    i, j = np.searchsorted(ids, pre[keep]), np.searchsorted(ids, post[keep])
    o = np.argsort(i, kind="stable")
    i, j, m = i[o], j[o], len(i)
    ptr = np.r_[0, np.cumsum(np.bincount(i, minlength=n))]
    out, inp = np.bincount(i, minlength=n).astype(np.float32), np.bincount(j, minlength=n).astype(np.float32)
    back = np.zeros((n, n), bool)                                     # back[a, c]: c sends to a
    back[j, i] = True

    def bins(r):                                                      # distance bin of every pair, for a block of neurons
        d2 = (xyz[r] ** 2).sum(1)[:, None] + (xyz ** 2).sum(1)[None] - 2 * xyz[r] @ xyz.T
        return np.digitize(np.sqrt(np.maximum(d2, 0)), edges)

    blocks = [np.arange(s, min(n, s + BLOCK)) for s in range(0, n, BLOCK)]

    def table(r):                                                     # expected and real links per pair of kinds and distance
        b = (g[r][:, None] * ng + g[None]) * nb + bins(r)
        w = out[r][:, None] * inp[None] / m
        w[r - r[0], r] = 0
        here = slice(ptr[r[0]], ptr[r[-1] + 1])
        return (np.bincount(b.ravel(), w.ravel(), ng * ng * nb),
                np.bincount(b[i[here] - r[0], j[here]], minlength=ng * ng * nb))

    with ThreadPoolExecutor(8) as pool:
        t = list(pool.map(table, blocks))
        e, seen = (sum(x[k] for x in t).reshape(-1, nb).astype(float) for k in (0, 1))
        by_distance = seen.sum(0) / np.maximum(e.sum(0), 1e-9)
        pair = seen.sum(1) / np.maximum(e.sum(1), 1e-9)              # kinds only, where a distance bin is too thin
        scale = np.where(e >= 5, seen / np.maximum(e, 1e-9), pair[:, None])

        def count(r):
            two = np.zeros((len(r), n), np.float32)                   # number of chains a -> b -> c
            real = np.zeros((len(r), n), bool)
            for k, a in enumerate(r):
                b = j[ptr[a]:ptr[a + 1]]
                if len(b):
                    two[k] = np.bincount(np.concatenate([j[ptr[x]:ptr[x + 1]] for x in b]), minlength=n)
                    real[k, b] = True
            two[r - r[0], r] = 0                                      # a -> b -> a is not a chain of three
            d = bins(r)
            res = [two.sum(1), (two * real).sum(1), (two * back[r]).sum(1)]
            for w, kind in ((out[r][:, None] * inp[None] / m, g[r][:, None] * ng + g[None]),       # shortcut a -> c
                            (inp[r][:, None] * out[None] / m, g[None] * ng + g[r][:, None])):      # circle c -> a
                res += [(two * np.minimum(1, w)).sum(1), (two * np.minimum(1, w * by_distance[d])).sum(1),
                        (two * np.minimum(1, w * scale[kind, d])).sum(1)]
            return np.array(res, float)

        total = np.concatenate(list(pool.map(count, blocks)), axis=1)
    s = total.sum(1)
    print("%s: %d neurons, %d links, %d chains of three" % (name, n, m, s[0]))
    print("  link between any two neurons, no matter which: %.2f%%" % (100 * m / (n * (n - 1))))
    rng = np.random.default_rng(1)
    draws = [rng.integers(0, n, n) for _ in range(1000)]
    for label, real, k in (("shortcut A to C", 1, 3), ("circle C to A", 2, 6)):
        boot = [total[real, c].sum() / total[k + 2, c].sum() for c in draws]
        print("  %-16s %6.2f%% of the chains | chance: partners %.2f%% (%.2f x), + distance %.2f%% (%.2f x), + kind of cell %.2f%% (%.2f x, 95%% range %.2f to %.2f)"
              % (label, 100 * s[real] / s[0], 100 * s[k] / s[0], s[real] / s[k], 100 * s[k + 1] / s[0], s[real] / s[k + 1],
                 100 * s[k + 2] / s[0], s[real] / s[k + 2], *np.percentile(boot, [2.5, 97.5])))
    return ids, i, j


# fly
ann = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"),
                         columns=["bodyId", "superclass", "class", "somaLocation"]).to_pylist()
cells = [r for r in ann if r["superclass"] == "cb_intrinsic" and r["somaLocation"] is not None]
ids = np.array([r["bodyId"] for r in cells])
xyz = np.array([r["somaLocation"] for r in cells], float) * 0.008        # voxels of 8 nm to um
kinds = np.array([str(r["class"]) for r in cells])
w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"),
                       columns=["body_pre", "body_post", "weight"])
pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
inside = np.isin(pre, ids) & np.isin(post, ids)
pre, post, syn = pre[inside], post[inside], syn[inside]
UM = [25, 50, 100, 150, 200, 300]
for least in (5, 1):
    k = syn >= least
    chains("Fly central brain, links of %d or more synapses" % least, ids, xyz, kinds, pre[k], post[k], UM)

# mouse
table = microns_cells()
count = {}
for r in table:
    count[r["pt_root_id"]] = count.get(r["pt_root_id"], 0) + 1
cells = [r for r in table if r["broad_type"] in ("excitatory", "inhibitory") and r["axon_cleaned"] == "t"
         and count[r["pt_root_id"]] == 1]
ids = np.array([int(r["pt_root_id"]) for r in cells])
xyz = np.array([np.frombuffer(bytes.fromhex(r["pt_position"])[-24:], "<f8") for r in cells]) * [0.004, 0.004, 0.040]
broad = np.array([r["broad_type"] for r in cells])
kinds = np.array([r["cell_type"] or "none" for r in cells])
cols = ["pre", "post", "n", "size", "pre_nuc", "post_nuc"]
reader = pacsv.open_csv(fetch(MICRONS + "connections_with_nuclei.csv.gz"),
                        read_options=pacsv.ReadOptions(column_names=cols, block_size=1 << 26),
                        convert_options=pacsv.ConvertOptions(include_columns=cols[:2], column_types={c: pa.int64() for c in cols[:2]}))
parts = []
for batch in reader:
    a, b = batch["pre"].to_numpy(), batch["post"].to_numpy()
    k = np.isin(a, ids)
    k[k] = np.isin(b[k], ids)
    parts.append((a[k], b[k]))
pre, post = (np.concatenate([p[x] for p in parts]) for x in (0, 1))
UM = [50, 100, 150, 200, 300, 500]
chains("Mouse, axons checked by hand", ids, xyz, kinds, pre, post, UM)
for t in ("excitatory", "inhibitory"):
    k = broad == t
    chains("Mouse, %s only" % t, ids[k], xyz[k], kinds[k], pre, post, UM)
