#!/usr/bin/env python3
"""Card: fly-six-steps (Janelia FlyEM Male CNS v1.0, CC BY)

"Six degrees of separation", tested on a brain: how many steps along the wiring lead from one
neuron of the male fruit fly to another?

Usage:  pip install "numpy>=2" pyarrow
        python fly-six-steps.py [cache_dir]          2,048 random starting neurons, a few minutes
        python fly-six-steps.py [cache_dir] --all    every neuron as a start, about 15 minutes with 8 threads;
                                                     output kept in ../repro/malecns/fly-six-steps_all.txt
Downloads 0.5 GB (gs://flyem-male-cns/v1.0/connectome-data/flat-connectome/):
  connectome-weights ... traced-only.feather  body_pre, body_post, weight (synapses per pair)
  body-annotations ....feather                superclass

Neurons = bodies with a superclass. A step = a connection of 5 or more synapses, followed only in
the direction the synapses point. For every ordered pair of different neurons the shortest path is
found by breadth-first search (exact; 64 starting neurons at a time as the bits of one number).
Then, with the random starting neurons, the same with other rules: 1+ and 10+ synapses, the
busiest 1% of neurons removed, and the receivers shuffled (each neuron keeps its numbers of
connections). A short path in the wiring does not mean that a signal takes it.
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor

try:
    import numpy as np
    import pyarrow.feather as feather
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

FULL = "--all" in sys.argv
sys.argv = [a for a in sys.argv if a != "--all"]
from _tables import fetch  # noqa: E402  (reads the cache folder from sys.argv)

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"
CHUNK = 512


def search(n, src, dst, starts):
    """Counts of ordered pairs at each distance, and how often each neuron is reached / reaches."""
    order = np.argsort(dst, kind="stable")
    i, targets = src[order], dst[order]
    targets, first = np.unique(targets, return_index=True)
    last = np.r_[first[1:], len(i)]

    def one(block):
        words = (len(block) + 63) // 64
        k = np.arange(len(block))
        seen = np.zeros((n, words), np.uint64)
        np.bitwise_or.at(seen, (block, k // 64), np.uint64(1) << (k % 64).astype(np.uint64))
        front, counts = seen.copy(), []
        while True:
            active = front.any(axis=1)
            new = np.zeros_like(seen)
            if active.mean() > 0.3:
                new[targets] = np.bitwise_or.reduceat(front[i], first, axis=0)
            else:                                            # few neurons in front: use only their links
                keep = active[i]
                m = np.concatenate([[0], np.cumsum(keep)])
                size = m[last] - m[first]
                t = size > 0
                if t.any():
                    new[targets[t]] = np.bitwise_or.reduceat(front[i[keep]], m[first][t], axis=0)
            new &= ~seen
            found = int(np.bitwise_count(new).sum())
            if not found:
                break
            counts.append(found)
            seen |= new
            front = new
        reached = np.bitwise_count(seen).sum(axis=1).astype(np.int64)
        return counts, reached

    blocks = [starts[k:k + CHUNK] for k in range(0, len(starts), CHUNK)]
    total, reached = np.zeros(64, np.int64), np.zeros(n, np.int64)
    with ThreadPoolExecutor(8) as pool:
        for counts, r in pool.map(one, blocks):
            total[1:len(counts) + 1] += counts
            reached += r
    reached[starts] -= 1                                     # a neuron reaches itself in 0 steps
    return total[:np.flatnonzero(total).max() + 1], reached


def show(name, n, src, dst, starts):
    t = time.time()
    c, reached = search(n, src, dst, starts)
    pairs = len(starts) * (n - 1)
    share = np.cumsum(c) / pairs
    steps = np.arange(len(c))
    linked = c.sum()
    print("%s: %d neurons, %d links, %d starts, %d ordered pairs" % (name, n, len(src), len(starts), pairs))
    print("  a path exists for %.1f%%; median %d steps, mean %.2f, longest %d; within 6 steps: %.1f%% of all pairs, %.2f%% of pairs with a path"
          % (100 * linked / pairs, np.searchsorted(np.cumsum(c), linked / 2), (c * steps).sum() / linked, len(c) - 1,
             100 * share[min(6, len(c) - 1)], 100 * c[:7].sum() / linked))
    print("  exactly h steps:", "  ".join("%d: %d (%.2f%%)" % (h, c[h], 100 * c[h] / pairs) for h in range(1, len(c))), " [%.0f s]" % (time.time() - t), flush=True)
    return c, reached


ann = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"), columns=["bodyId", "superclass"])
ids = np.array(sorted(b for b, s in zip(ann["bodyId"].to_pylist(), ann["superclass"].to_pylist()) if s))
w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"), columns=["body_pre", "body_post", "weight"])
pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
k = np.isin(pre, ids) & np.isin(post, ids) & (pre != post)
pre, post, syn = np.searchsorted(ids, pre[k]).astype(np.int32), np.searchsorted(ids, post[k]).astype(np.int32), syn[k]
N = len(ids)
rng = np.random.default_rng(1)
some = np.sort(rng.choice(N, 2048, replace=False))
five = syn >= 5
a, b = pre[five], post[five]

c, reached = show("5+ synapses" + (", EVERY pair" if FULL else ", random starts"), N, a, b, np.arange(N) if FULL else some)
no_out, no_in = np.bincount(a, minlength=N) == 0, np.bincount(b, minlength=N) == 0
starts = np.arange(N) if FULL else some
pairs = len(starts) * (N - 1)
dead = pairs - ((~no_out[starts]).sum() * (~no_in).sum() - (~no_out[starts] & ~no_in[starts]).sum())
print("  no path: %d pairs (%.1f%%); of these %.1f%% because the first neuron has no output or the last no input of 5+ synapses (%d and %d neurons)"
      % (pairs - c.sum(), 100 * (1 - c.sum() / pairs), 100 * dead / (pairs - c.sum()), no_out.sum(), no_in.sum()))
show("1+ synapses", N, pre, post, some)
ten = syn >= 10
show("10+ synapses", N, pre[ten], post[ten], some)
degree = np.bincount(a, minlength=N) + np.bincount(b, minlength=N)
hub = np.zeros(N, bool)
hub[np.argsort(-degree)[:N // 100]] = True
new = np.cumsum(~hub) - 1
keep = ~hub[a] & ~hub[b]
print("busiest 1%%: %d neurons, in %.1f%% of the links" % (hub.sum(), 100 * (1 - keep.mean())))
show("5+ synapses, busiest 1% removed", int((~hub).sum()), new[a[keep]].astype(np.int32), new[b[keep]].astype(np.int32), new[some[~hub[some]]])
show("5+ synapses, receivers shuffled", N, a, b[rng.permutation(len(b))], some)
