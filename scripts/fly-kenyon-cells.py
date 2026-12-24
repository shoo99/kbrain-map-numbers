#!/usr/bin/env python3
"""Card: fly-kenyon-cells (Janelia FlyEM Male CNS v1.0, CC BY).

How many Kenyon cells, the intrinsic neurons of the mushroom body (the fly's learning centre),
the male fruit-fly brain has on each side, counted by the class tag Kenyon_Cell and the
somaSide tag in the public segment-properties file
gs://flyem-male-cns/v1.0/segmentation/tags_property/info; types from type_property.

Second check: how many mushroom-body output neurons (class MBON) the Kenyon cells converge on,
and the Kenyon cells per output neuron; also the three Kenyon cell families by side.

Usage: python fly-kenyon-cells.py [cache_dir]
"""
import collections
from _tables import mcns_load as load

tags = load("tags_property")
P = tags["properties"][0]
names = P["tags"]
T = {i: [names[k] for k in v] for i, v in zip(tags["ids"], P["values"])}
ty = load("type_property")
Y = dict(zip(ty["ids"], ty["properties"][0]["values"]))


def side(i):
    return next((t[len("somaSide:"):] for t in T[i] if t.startswith("somaSide:")), "none")


def family(t):
    if t.startswith("KCa'b'"):
        return "alpha'beta'"
    if t.startswith("KCab"):
        return "alphabeta"
    if t.startswith("KCg"):
        return "gamma"
    return "other"


neurons = [i for i, v in T.items() if any(t.startswith("superclass:") for t in v)]
kc = [i for i, v in T.items() if "class:Kenyon_Cell" in v]
mbon = [i for i, v in T.items() if "class:MBON" in v]
ks, ms = collections.Counter(side(i) for i in kc), collections.Counter(side(i) for i in mbon)
print("Kenyon cells (class:Kenyon_Cell): %d = %.1f%% of %d neurons with a superclass tag"
      % (len(kc), 100 * len(kc) / len(neurons), len(neurons)))
print("  by side: left %d, right %d, other %d" % (ks["L"], ks["R"], len(kc) - ks["L"] - ks["R"]))
fam = collections.Counter((family(Y.get(i, "")), side(i)) for i in kc)
for f in ("gamma", "alphabeta", "alpha'beta'", "other"):
    print("  %-12s left %4d, right %4d" % (f, fam[(f, "L")], fam[(f, "R")]))
print("Mushroom-body output neurons (class:MBON): %d (left %d, right %d) in %d types"
      % (len(mbon), ms["L"], ms["R"], len(set(Y.get(i, "") for i in mbon))))
print("Kenyon cells per output neuron: %d / %d = %.1f" % (len(kc), len(mbon), len(kc) / len(mbon)))
