#!/usr/bin/env python3
"""Card: fly-synapse-fanout (Janelia FlyEM Male CNS v1.0, CC BY).

How many receiving sites one release site (a "T-bar") feeds in the male fruit-fly central
nervous system: fly synapses are polyadic.

Usage:  python fly-synapse-fanout.py [cache_dir]

1. Whole nervous system: segment properties under gs://flyem-male-cns/v1.0/segmentation/:
   numeric_properties (syn_pre = release sites on the body, syn_downstream = receiving sites
   those release sites connect to) and tags_property (superclass). Neurons = bodies with a
   superclass tag.
2. Single neurons read from the raw synapse annotations (MBON06; and CAPA_a, body 818725, an endocrine neuron) (male-cns-v1.0-synapses-precomputed,
   relationship body_pre): each record is one connection, release site -> receiving site.
   Grouping the records by release-site position counts the receiving sites per site, and the
   release's own per-record field tbar_fanout gives the same number. This also shows that
   syn_pre and syn_downstream mean what part 1 assumes.

Python 3 standard library only.
"""
import statistics
import struct
from collections import Counter, defaultdict

from _h01 import fetch_json, shard_read
from _tables import mcns_load

NEURON = 10079  # MBON06, a mushroom-body output neuron (type from type_property)

num = mcns_load("numeric_properties")
tags = mcns_load("tags_property")
prop = {p["id"]: dict(zip(num["ids"], p["values"])) for p in num["properties"]}
tg = tags["properties"][0]
sup = {}
for i, vals in zip(tags["ids"], tg["values"]):
    for t in vals:
        name = tg["tags"][t]
        if name.startswith("superclass:"):
            sup[i] = name.split(":", 1)[1]
ids = [i for i in sup if i in prop["syn_pre"]]
pre = sum(prop["syn_pre"][i] for i in ids)
down = sum(prop["syn_downstream"][i] for i in ids)
print("Neurons with a superclass tag: %d (%d with synapse counts)" % (len(sup), len(ids)))
print("Release sites (syn_pre): %d; receiving sites they connect to (syn_downstream): %d; %.2f per site"
      % (pre, down, down / pre))
ratio = [prop["syn_downstream"][i] / prop["syn_pre"][i] for i in ids if prop["syn_pre"][i] >= 100]
q = statistics.quantiles(ratio, n=4)
print("Per neuron, neurons with at least 100 release sites: %d, median %.2f per site (quartiles %.2f to %.2f)"
      % (len(ratio), statistics.median(ratio), q[0], q[2]))
by = defaultdict(lambda: [0, 0, 0])
for i in ids:
    g = by[sup[i]]
    g[0] += 1; g[1] += prop["syn_pre"][i]; g[2] += prop["syn_downstream"][i]
print("By superclass (neurons, release sites, receiving sites per site):")
for s, (n, a, b) in sorted(by.items(), key=lambda x: -x[1][1]):
    print("  %-20s %7d %10d  %.2f" % (s, n, a, b / a))

# 2. Single neurons from the raw synapse annotations
SYN = "https://storage.googleapis.com/flyem-male-cns/v1.0/male-cns-v1.0-synapses-precomputed"
info = fetch_json(SYN + "/info", "mcns_synapses_info.json")
rel = next(r for r in info["relationships"] if r["id"] == "body_pre")
REC = 64  # 6 float32 (line ends, 8 nm units) + 4 float32 + 2 uint32 + int16 + uint16 + 9 uint8, padded to 64


def raw(neuron, name):
    buf, _, _ = shard_read(SYN + "/" + rel["key"], rel["sharding"], neuron)
    count = struct.unpack_from("<Q", buf, 0)[0]
    sites, fanout, partners = Counter(), {}, defaultdict(set)
    for k in range(count):
        o = 8 + k * REC
        a = struct.unpack_from("<3f", buf, o)
        if struct.unpack_from("<I", buf, o + 40)[0] != neuron:  # body_pre
            continue
        key = tuple(round(v) for v in a)
        sites[key] += 1
        fanout[key] = buf[o + 59]  # tbar_fanout, the 8th of the nine uint8 properties
        partners[key].add(struct.unpack_from("<I", buf, o + 44)[0])  # body_post
    records = sum(sites.values())
    sizes = sorted(sites.values())
    print("Neuron %d (%s): %d connection records from %d release sites = %.2f per site; median %d"
          % (neuron, name, records, len(sites), records / len(sites), statistics.median(sizes)))
    print("  same neuron in numeric_properties: syn_pre %d, syn_downstream %d"
          % (prop["syn_pre"][str(neuron)], prop["syn_downstream"][str(neuron)]))
    print("  release sites with exactly 1 receiving site: %d of %d" % (sizes.count(1), len(sizes)))
    print("  release sites whose tbar_fanout equals our grouped count: %d of %d"
          % (sum(fanout[k] == n for k, n in sites.items()), len(sites)))
    print("  distinct receiving bodies per release site: mean %.2f, median %d"
          % (sum(len(v) for v in partners.values()) / len(partners), statistics.median(len(v) for v in partners.values())))


raw(NEURON, "MBON06")
raw(818725, "CAPA_a, an endocrine neuron of the nerve cord (vnc_endocrine)")
