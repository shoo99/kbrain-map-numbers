#!/usr/bin/env python3
"""Card: fly-80-20 (Janelia FlyEM Male CNS v1.0, CC BY).

Does the 80/20 rule hold for a brain's wiring? The share of all synaptic connections that the
busiest 20% of neurons hold, in the male fruit-fly central nervous system.

Usage:  python fly-80-20.py [cache_dir]

Segment properties under gs://flyem-male-cns/v1.0/segmentation/:
  numeric_properties  syn_post (receiving sites on the neuron = inputs), syn_downstream
                      (receiving sites its release sites feed = outputs) and syn_connections
                      (= inputs + outputs; checked here)
  tags_property       superclass; neurons = bodies with a superclass tag and synapse counts
Neurons are ranked by the same number that is summed. A connection between two neurons counts
once for each of them (as an output of one and an input of the other).

Python 3 standard library only.
"""
import statistics

from _tables import mcns_load

num = mcns_load("numeric_properties")
prop = {p["id"]: dict(zip(num["ids"], p["values"])) for p in num["properties"]}
conn, inp, out = prop["syn_connections"], prop["syn_post"], prop["syn_downstream"]
tags = mcns_load("tags_property")
names = tags["properties"][0]["tags"]
cls = {}
for i, v in zip(tags["ids"], tags["properties"][0]["values"]):
    for t in v:
        if names[t].startswith("superclass:") and i in conn:
            cls[i] = names[t][len("superclass:"):]
VISUAL = {"ol_intrinsic", "ol_sensory", "visual_projection", "visual_centrifugal"}


def share(values, percent):
    """Percent of the total held by the top `percent` of the values."""
    v = sorted(values, reverse=True)
    return 100 * sum(v[:round(len(v) * percent / 100)]) / sum(v)


def needed(values, goal):
    """Smallest percent of the values (largest first) that together reach `goal` percent."""
    v, run, total = sorted(values, reverse=True), 0, sum(values)
    for k, x in enumerate(v, 1):
        run += x
        if 100 * run >= goal * total:
            return 100 * k / len(v)


def line(name, values):
    print("  %-40s %6d neurons: top 20%% hold %.1f%%; 80%% takes the top %.1f%%"
          % (name, len(values), share(values, 20), needed(values, 80)))


ids = list(cls)
bad = sum(conn[i] != inp[i] + out[i] for i in ids)
allc = [conn[i] for i in ids]
print("Neurons with a superclass tag and synapse counts: %d; syn_connections != inputs + outputs: %d" % (len(ids), bad))
print("Connections (inputs + outputs), summed over neurons: %d" % sum(allc))
line("inputs + outputs", allc)
print("Other ways to slice it:")
line("inputs only", [inp[i] for i in ids])
line("outputs only", [out[i] for i in ids])
line("central brain (cb_intrinsic)", [conn[i] for i in ids if cls[i] == "cb_intrinsic"])
line("optic lobes (ol_intrinsic)", [conn[i] for i in ids if cls[i] == "ol_intrinsic"])
line("nerve cord (vnc_intrinsic)", [conn[i] for i in ids if cls[i] == "vnc_intrinsic"])
line("all without the visual system", [conn[i] for i in ids if cls[i] not in VISUAL])
line("only neurons with 100+ connections", [c for c in allc if c >= 100])
print("Share of all connections by the busiest 1%%: %.1f%%; 5%%: %.1f%%; 10%%: %.1f%%; the less busy half: %.1f%%"
      % (share(allc, 1), share(allc, 5), share(allc, 10), 100 - share(allc, 50)))
cut = sorted(allc, reverse=True)[round(len(allc) * 0.2) - 1]
print("Median neuron: %d connections; a neuron needs %d to be in the busiest 20%%" % (statistics.median(allc), cut))
top = {i for i in ids if conn[i] >= cut}
for c in ("ol_intrinsic", "cb_intrinsic", "vnc_intrinsic", "descending_neuron"):
    n = sum(cls[i] == c for i in ids)
    print("  %-18s %5d of %5d in the busiest 20%% (%.0f%%)" % (c, sum(cls[i] == c for i in top), n, 100 * sum(cls[i] == c for i in top) / n))
