#!/usr/bin/env python3
"""Card: fly-wiring-switched-on (Janelia FlyEM Male CNS v1.0, CC BY)

What does the wiring of a whole fly do if you "switch it on"? Every one of the 166,700 neurons of the
male fruit fly map becomes the same simple spiking unit; the map supplies who connects to whom, with
how many synapses, and the predicted transmitter. Then a few sensory cells are made to fire.

Usage:  pip install "numpy>=2" pyarrow
        python fly-wiring-switched-on.py [cache_dir]            20 runs per test, some minutes with 12 processes
        python fly-wiring-switched-on.py [cache_dir] --quick    3 runs per test
        output of the full run kept in ../repro/malecns/fly-wiring-switched-on.txt
Downloads 0.5 GB (connectome-weights ... traced-only, body-annotations, segment tags of Male CNS v1.0).

The rules and constants are those of Shiu et al. 2024, Nature 634:210 (doi:10.1038/s41586-024-07763-9),
who did this for a female fly brain (FlyWire):
  dv/dt = (v_rest - v + g) / 20 ms;  dg/dt = -g / 5 ms;  rest and reset -52 mV, threshold -45 mV,
  refractory 2.2 ms (v and g stand still), delay 1.8 ms; a spike adds (synapses x WSYN) to g;
  GABA and glutamate neurons inhibit, the others excite; no neuron fires on its own.
  Stimulated cells fire at random times at a set rate (Poisson).
What we changed: the male map, brain and nerve cord together; histamine neurons (photoreceptors)
  inhibit too; WSYN = 0.15 mV instead of 0.275 mV, because this map finds more synapses per connection
  and 0.275 mV sets off thousands of neurons at once. WSYN is our choice, tuned by hand.

Tests (cell types as annotated in the map):
  sweet   34 taste cells LB3b, LB3c at 200 Hz -> MN9, a motor neuron that lifts the proboscis
  bitter  38 taste cells LB1a-d at 0 to 100 Hz, together with sweet
  loom    311 visual cells LC4, LPLC2 ("something is coming") at 100 Hz -> giant fibre (DNp01)
          -> TTMn, the motor neuron of the jump muscle; also with the giant fibre silenced
  light   all 6,098 eye cells at 100 Hz
Controls: as many other taste / other visual projection cells; the wiring scrambled (every connection
  keeps its sender, strength and sign, receivers are shuffled), at the same WSYN and at a higher WSYN
  that makes the scrambled network at least as active as the real one.
Not in the model: electrical synapses, neuromodulation, cell shape, spontaneous activity. Times are model times.
"""
import collections
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

try:
    import numpy as np
    import pyarrow.feather as feather
except ImportError as e:
    sys.exit("No module named 'numpy' or 'pyarrow': pip install numpy pyarrow (%s)" % e)

QUICK = "--quick" in sys.argv
sys.argv = [a for a in sys.argv if a != "--quick"]
from _tables import fetch, mcns_load  # noqa: E402

FLAT = "https://storage.googleapis.com/flyem-male-cns/v1.0/connectome-data/flat-connectome/"
WSYN = 0.15
MS = 400
RUNS = 3 if QUICK else 20
INHIBIT = ("gaba", "glutamate", "histamine")


class Fly:
    def __init__(self):
        cols = ["superclass", "class", "type"]
        ann = feather.read_table(fetch(FLAT + "body-annotations-male-cns-v1.0-minconf-0.5.feather"), columns=["bodyId"] + cols).to_pydict()
        rows = sorted((b, i) for i, (b, s) in enumerate(zip(ann["bodyId"], ann["superclass"])) if s)
        ids = np.array([b for b, _ in rows])
        self.sup, self.cls, self.typ = (np.array([str(ann[c][i]) for _, i in rows]) for c in cols)
        self.n = n = len(ids)
        w = feather.read_table(fetch(FLAT + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather"), columns=["body_pre", "body_post", "weight"])
        pre, post, syn = (w[c].to_numpy() for c in ("body_pre", "body_post", "weight"))
        k = np.isin(pre, ids) & np.isin(post, ids) & (pre != post)
        pre, post, syn = np.searchsorted(ids, pre[k]), np.searchsorted(ids, post[k]), syn[k]
        order = np.argsort(pre, kind="stable")
        pre, post, syn = pre[order], post[order], syn[order]
        tags = mcns_load("tags_property")
        names = tags["properties"][0]["tags"]
        nt = {int(i): next((names[z].split(":")[1] for z in v if names[z].startswith("consensusNt:")), "") for i, v in zip(tags["ids"], tags["properties"][0]["values"])}
        sign = np.array([-1.0 if nt.get(int(i)) in INHIBIT else 1.0 for i in ids], np.float32)
        self.ptr = np.r_[0, np.cumsum(np.bincount(pre, minlength=n))]
        self.real = post.astype(np.int64)
        self.post = self.real
        self.w = syn.astype(np.float32) * sign[pre]
        self.scrambled = 0
        self.synapses = int(syn.sum())

    def scramble(self, seed):
        """0 = the real wiring; otherwise the receivers of all connections are shuffled."""
        if seed != self.scrambled:
            self.post = self.real if not seed else self.real[np.random.default_rng(seed).permutation(len(self.real))]
            self.scrambled = seed

    def pick(self, *types):
        return np.flatnonzero(np.isin(self.typ, types))

    def run(self, stim, seed, ms=MS, wsyn=WSYN, silent=None, stop=None, record=False):
        """stim: list of (cells, Hz). Returns spike counts, first spike times (ms, nan = never) and, if asked, all spikes."""
        dt, n = 0.1, self.n
        rng = np.random.default_rng(seed)
        eg, ev = np.float32(np.exp(-dt / 5)), np.float32(np.exp(-dt / 20))
        gain = np.float32(5 / (5 - 20) * (np.exp(-dt / 5) - np.exp(-dt / 20)))      # exact solution of the two equations
        x, g = np.zeros(n, np.float32), np.zeros(n, np.float32)                       # x = v - v_rest
        count, first = np.zeros(n, np.int32), np.full(n, np.nan)
        barred = np.zeros(n, bool)                                                    # never fire through their input
        for cells, _ in stim:
            barred[cells] = True
        if silent is not None:
            barred[silent] = True
        late, held, spikes = [None] * 18, [], []                                      # 18 steps = 1.8 ms; held = refractory cells
        for t in range(int(round(ms / dt))):
            slot = t % 18
            f = late[slot]
            if f is not None:
                size = self.ptr[f + 1] - self.ptr[f]
                m = int(size.sum())
                if m:
                    e = np.repeat(self.ptr[f] - np.r_[0, np.cumsum(size)[:-1]], size) + np.arange(m)
                    if m > 20000:
                        g += np.bincount(self.post[e], weights=self.w[e], minlength=n).astype(np.float32) * np.float32(wsyn)
                    else:
                        np.add.at(g, self.post[e], self.w[e] * np.float32(wsyn))
            held = [(c, u) for c, u in held if u > t]
            h = np.concatenate([c for c, _ in held]) if held else None
            if h is not None:
                xh, gh = x[h], g[h]
            x *= ev
            x += g * gain
            g *= eg
            if h is not None:
                x[h], g[h] = xh, gh
            fire = x > 7
            if h is not None:
                fire[h] = False
            fire[barred] = False
            for cells, hz in stim:
                if hz and (stop is None or t * dt < stop):
                    fire[cells] = rng.random(len(cells)) < hz * dt / 1000
            f = np.flatnonzero(fire)
            late[slot] = f if len(f) else None
            if len(f):
                x[f] = 0
                g[f] = 0
                held.append((f, t + 23))
                count[f] += 1
                first[f] = np.where(np.isnan(first[f]), t * dt, first[f])
                if record:
                    spikes.append((t * dt, f))
        return count, first, spikes


def cells(fly, test, seed):
    sweet, bitter, loom = fly.pick("LB3b", "LB3c"), fly.pick("LB1a", "LB1b", "LB1c", "LB1d"), fly.pick("LC4", "LPLC2")
    rng = np.random.default_rng(900 + seed)
    if test.startswith("sweet"):
        return [(sweet, 200)] + ([(bitter, float(test.split("+")[1]))] if "+" in test else [])
    if test == "other taste":
        taste = np.flatnonzero((fly.sup == "cb_sensory") & (fly.cls == "gustatory"))
        return [(rng.choice(np.setdiff1d(taste, np.r_[sweet, bitter]), len(sweet), False), 200)]
    if test == "loom":
        return [(loom, 100)]
    if test == "other visual":
        return [(rng.choice(np.setdiff1d(np.flatnonzero(fly.sup == "visual_projection"), loom), len(loom), False), 100)]
    return [(np.flatnonzero(fly.sup == "ol_sensory"), 100)]


FLY = None


def job(a):
    global FLY
    if FLY is None:
        FLY = Fly()
    test, seed, scr, wsyn, silent = a
    FLY.scramble(scr)
    stim = cells(FLY, test, seed)
    count, first, _ = FLY.run(stim, seed, wsyn=wsyn, silent=FLY.pick("DNp01") if silent else None)
    used = np.concatenate([c for c, _ in stim])
    on = np.setdiff1d(np.flatnonzero(count), used)
    out = {"n": len(used), "active": len(on)}
    for name, t in (("MN9", "MN9"), ("GF", "DNp01"), ("TTMn", "TTMn")):
        i = FLY.pick(t)
        out[name] = (count[i] / MS * 1000).tolist()
        out[name + "_first"] = float(np.nanmin(first[i])) if count[i].any() else None
    return a, out


def main():
    t0 = time.time()
    fly = Fly()
    print("neurons %d, connections %d, synapses %d; WSYN %.2f mV; %d ms per run" % (fly.n, len(fly.w), fly.synapses, WSYN, MS), flush=True)
    r, few = range(RUNS), range(min(RUNS, 10))
    plan = [("sweet", s, 0, WSYN, 0) for s in r] + [("sweet+%d" % hz, s, 0, WSYN, 0) for hz in (20, 40, 100) for s in few]
    plan += [("other taste", s, 0, WSYN, 0) for s in r] + [("sweet", s, s + 1, WSYN, 0) for s in r] + [("sweet", s, s + 1, 0.3, 0) for s in few]
    plan += [("loom", s, 0, WSYN, 0) for s in r] + [("loom", s, 0, WSYN, 1) for s in few] + [("other visual", s, 0, WSYN, 0) for s in r]
    plan += [("loom", s, s + 1, WSYN, 0) for s in r] + [("loom", s, s + 1, 0.22, 0) for s in few] + [("light", 0, 0, WSYN, 0)]
    plan += [(t, s, 0, w, 0) for w in (0.13, 0.17, 0.2, 0.275) for t in ("sweet", "loom") for s in range(3)]
    plan.sort(key=lambda a: a[2])
    groups = collections.OrderedDict()
    with ProcessPoolExecutor(12) as pool:
        for (test, seed, scr, w, silent), o in pool.map(job, plan):
            groups.setdefault((test, bool(scr), w, silent), []).append(o)
    order = {t: i for i, t in enumerate(("sweet", "sweet+20", "sweet+40", "sweet+100", "other taste", "loom", "other visual", "light"))}
    for (test, scr, w, silent), v in sorted(groups.items(), key=lambda q: (order[q[0][0]], q[0][2] != WSYN, q[0][1], q[0][3], q[0][2])):
        act = sorted(o["active"] for o in v)
        line = "%-12s %-9s WSYN %.3f%s: %2d runs, %d cells; other neurons on: median %d (%d to %d), above 5,000 in %d runs" % (
            test, "SCRAMBLED" if scr else "real", w, ", giant fibre off" if silent else "", len(v), v[0]["n"], act[len(act) // 2], act[0], act[-1], sum(x > 5000 for x in act))
        print(line)
        for name in ("MN9", "GF", "TTMn"):
            best = [max(o[name]) for o in v]
            f = [o[name + "_first"] for o in v if o[name + "_first"] is not None]
            if any(best):
                print("    %-4s fires in %d of %d runs; stronger side: mean %.0f Hz (%.0f to %.0f); first spike %.1f ms on average (%.1f to %.1f)"
                      % (name, sum(b > 0 for b in best), len(v), np.mean(best), min(best), max(best), np.mean(f), min(f), max(f)))
            else:
                print("    %-4s silent in all %d runs" % (name, len(v)))
    print("[%.0f s]" % (time.time() - t0))


if __name__ == "__main__":
    main()
