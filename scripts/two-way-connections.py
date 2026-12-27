#!/usr/bin/env python3
"""Card: two-way-connections

If neuron A sends synapses to neuron B, how often does B send some back to A, and is that more
than chance? Fruit fly (Janelia Male CNS v1.0) and mouse visual cortex (MICrONS).

Usage:  pip install numpy pyarrow
        python two-way-connections.py [cache_dir]      downloads 3.5 GB, runs about 3 minutes

Fly (Berg et al. 2026, Cell, CC BY), gs://flyem-male-cns/v1.0/connectome-data/flat-connectome/:
  connectome-weights ... traced-only.feather  body_pre, body_post, weight (synapses per pair)
  body-annotations ....feather                superclass, class, itoleeHl (birth lineage), somaLocation
  Neurons = superclass cb_intrinsic (central brain) with a cell-body position; a connection = 5 or
  more synapses (the 1 or more count is printed too).
Mouse (MICrONS Consortium 2025, Nature 640:435), materialization v1300:
  connections_with_nuclei.csv.gz  pre_pt_root_id, post_pt_root_id, n_syn
  aibs_cell_info.csv.gz           broad_type, cell_type, axon_cleaned, pt_position
  Neurons = excitatory or inhibitory, axon_cleaned true (the axon was checked by hand), one nucleus
  on the segment; a connection = 1 or more synapses. Only links between two such neurons count.

Chance: for every link A to B, the probability of a link B to A given
  (1) how many partners B sends to and A hears from (both kept as they are),
  (2) also the distance between the two cell bodies (nearby neurons connect more),
  (3) also the kinds of the two cells (fly: class, or lineage; mouse: cell_type).
Observed / expected is printed for each step. The range is the 95% interval from resampling the
sending neurons 1,000 times. A neuron's connections to itself are left out.
"""
import sys

try:
    import numpy as np
    import pyarrow.csv as pacsv
    import pyarrow.feather as feather
    import pyarrow as pa
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

from _tables import MICRONS, fetch, microns_cells

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"


def chance(name, ids, xyz, groups, pre, post, edges):
    """Observed share of returned links and the expected share under the three kinds of chance."""
    order = np.argsort(ids)
    ids, xyz = ids[order], xyz[order].astype(np.float32)
    groups = {k: np.unique(v[order], return_inverse=True)[1].astype(np.int64) for k, v in groups.items()}
    n, nb = len(ids), len(edges) + 1
    keep = np.isin(pre, ids) & np.isin(post, ids) & (pre != post)
    i, j = np.searchsorted(ids, pre[keep]), np.searchsorted(ids, post[keep])
    m = len(i)
    out = np.bincount(i, minlength=n).astype(np.float32)
    inp = np.bincount(j, minlength=n).astype(np.float32)
    forward = np.sort(i.astype(np.int64) * n + j)
    back = j.astype(np.int64) * n + i
    at = np.searchsorted(forward, back)
    at[at == m] = 0
    hit = forward[at] == back
    print("%s: %d neurons, %d links, %.2f%% returned (%d two-way pairs)" % (name, n, m, 100 * hit.mean(), hit.sum() // 2))
    base = out[j].astype(float) * inp[i] / m
    p = np.minimum(1, base)
    print("  chance, partner counts kept             %5.2f%%  observed is %.1f x" % (100 * p.mean(), hit.sum() / p.sum()))
    bin_ = np.digitize(np.sqrt(((xyz[i] - xyz[j]) ** 2).sum(1)), edges)
    expect = {k: np.zeros((g.max() + 1) ** 2 * nb) for k, g in groups.items()}
    for s in range(0, n, 800):                               # every ordered pair of neurons, in blocks
        r = np.arange(s, min(n, s + 800))
        d2 = (xyz[r] ** 2).sum(1)[:, None] + (xyz ** 2).sum(1)[None] - 2 * xyz[r] @ xyz.T
        b = np.digitize(np.sqrt(np.maximum(d2, 0)), edges)
        w = out[r][:, None] * inp[None] / m
        w[r - s, r] = 0
        for k, g in groups.items():
            ng = g.max() + 1
            expect[k] += np.bincount(((g[r][:, None] * ng + g[None]) * nb + b).ravel(), w.ravel(), ng * ng * nb)
    first = True
    for k, g in groups.items():
        ng = g.max() + 1
        e = expect[k].reshape(-1, nb)
        seen = np.bincount((g[i] * ng + g[j]) * nb + bin_, minlength=ng * ng * nb).reshape(-1, nb).astype(float)
        if first:
            first = False
            by_distance = seen.sum(0) / np.maximum(e.sum(0), 1e-9)
            p = np.minimum(1, base * by_distance[bin_])
            print("  + distance between the cell bodies      %5.2f%%  observed is %.2f x" % (100 * p.mean(), hit.sum() / p.sum()))
        pair = seen.sum(1) / np.maximum(e.sum(1), 1e-9)      # group pair only, where a distance bin is too thin
        scale = np.where(e >= 5, seen / np.maximum(e, 1e-9), pair[:, None]).ravel()
        p = np.minimum(1, base * scale[(g[j] * ng + g[i]) * nb + bin_])
        a, b = np.bincount(i, hit, n), np.bincount(i, p, n)
        rng = np.random.default_rng(1)
        boot = [a[c].sum() / b[c].sum() for c in (rng.integers(0, n, n) for _ in range(1000))]
        print("  + kind of cell (%-9s %3d groups)     %5.2f%%  observed is %.2f x (95%% range %.2f to %.2f)"
              % (k, ng, 100 * p.mean(), hit.sum() / p.sum(), *np.percentile(boot, [2.5, 97.5])))


# fly
ann = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"),
                         columns=["bodyId", "superclass", "class", "itoleeHl", "somaLocation", "type"]).to_pylist()
cells = [r for r in ann if r["superclass"] == "cb_intrinsic" and r["somaLocation"] is not None]
ids = np.array([r["bodyId"] for r in cells])
xyz = np.array([r["somaLocation"] for r in cells], float) * 0.008        # voxels of 8 nm to um
lineage = np.array([str(r["itoleeHl"]) for r in cells])
names, sizes = np.unique(lineage, return_counts=True)
large = set(names[np.argsort(-sizes)[:100]])                               # the 100 largest, the rest as one group
groups = {"class": np.array([str(r["class"]) for r in cells]),
          "lineage": np.array([x if x in large else "other" for x in lineage])}
w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"),
                       columns=["body_pre", "body_post", "weight"])
pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
inside = np.isin(pre, ids) & np.isin(post, ids)
pre, post, syn = pre[inside], post[inside], syn[inside]
UM = [25, 50, 100, 150, 200, 300]
s = syn >= 5
chance("Fly central brain, links of 5 or more synapses", ids, xyz, groups, pre[s], post[s], UM)
chance("Fly central brain, links of 1 or more synapses", ids, xyz, {"class": groups["class"]}, pre, post, UM)
both = {(a, b): c for a, b, c in zip(pre[syn >= 300].tolist(), post[syn >= 300].tolist(), syn[syn >= 300].tolist()) if a != b}
top = max((min(c, both[(b, a)]), a, b) for (a, b), c in both.items() if (b, a) in both)
kind = {r["bodyId"]: r["type"] for r in cells}
print("  strongest two-way pair (by its weaker direction): body %d (%s) sends %d synapses to body %d (%s) and gets %d back"
      % (top[1], kind[top[1]], both[(top[1], top[2])], top[2], kind[top[2]], both[(top[2], top[1])]))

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
                        convert_options=pacsv.ConvertOptions(include_columns=cols[:3], column_types={c: pa.int64() for c in cols[:3]}))
parts = []
for batch in reader:
    a, b = batch["pre"].to_numpy(), batch["post"].to_numpy()
    k = np.isin(a, ids)
    k[k] = np.isin(b[k], ids)
    parts.append((a[k], b[k]))
pre, post = (np.concatenate([p[x] for p in parts]) for x in (0, 1))
UM = [50, 100, 150, 200, 300, 500]
chance("Mouse, axons checked by hand", ids, xyz, {"cell_type": kinds}, pre, post, UM)
for t in ("excitatory", "inhibitory"):
    k = broad == t
    chance("Mouse, %s only" % t, ids[k], xyz[k], {"cell_type": kinds[k]}, pre, post, UM)
