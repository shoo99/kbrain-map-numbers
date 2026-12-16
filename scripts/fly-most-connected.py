#!/usr/bin/env python3
"""Card: fly-most-connected (Janelia FlyEM Male CNS v1.0, CC BY).

The most connected neuron of the male fruit-fly central nervous system: CT1.

Usage:  python fly-most-connected.py [cache_dir]

1. Segment properties under gs://flyem-male-cns/v1.0/segmentation/: numeric_properties
   (syn_post = receiving sites on the body, i.e. inputs; syn_downstream = receiving sites its
   release sites feed, i.e. outputs; syn_connections), type_property (cell type) and
   tags_property (superclass). Neurons = bodies with a superclass tag. We check that
   syn_connections = syn_post + syn_downstream and rank neurons by it.
2. The raw synapse annotations (male-cns-v1.0-synapses-precomputed, relationships body_pre and
   body_post) of the two CT1 neurons and, for comparison, three Mi1 neurons: the release's own
   per-record fields primary_roi (brain region) and optic_column (optic-lobe column; 0 = none).

Python 3 standard library only (the sharded-index reader is in _h01.py).
"""
import statistics
import struct
from collections import Counter

from _h01 import fetch_json, shard_read
from _tables import mcns_load

num = mcns_load("numeric_properties")
prop = {p["id"]: dict(zip(num["ids"], p["values"])) for p in num["properties"]}
ty = mcns_load("type_property")
typ = dict(zip(ty["ids"], ty["properties"][0]["values"]))
tags = mcns_load("tags_property")
tg = tags["properties"][0]
neurons = [i for i, v in zip(tags["ids"], tg["values"])
           if any(tg["tags"][t].startswith("superclass:") for t in v) and i in prop["syn_connections"]]
bad = sum(prop["syn_connections"][i] != prop["syn_post"][i] + prop["syn_downstream"][i] for i in neurons)
print("Neurons with a superclass tag and synapse counts: %d; syn_connections != syn_post + syn_downstream: %d"
      % (len(neurons), bad))
conn = sorted(neurons, key=lambda i: -prop["syn_connections"][i])
print("Most connected (connections = inputs + outputs):")
for i in conn[:5]:
    print("  body %-6s %-8s %7d = %6d in + %6d out" % (i, typ.get(i), prop["syn_connections"][i],
                                                    prop["syn_post"][i], prop["syn_downstream"][i]))
med = statistics.median(prop["syn_connections"][i] for i in neurons)
print("Median neuron: %d connections; the top neuron has %.0f times as many" % (med, prop["syn_connections"][conn[0]] / med))
top_in = max(neurons, key=lambda i: prop["syn_post"][i])
print("Most inputs: body %s %s, %d" % (top_in, typ.get(top_in), prop["syn_post"][top_in]))

SYN = "https://storage.googleapis.com/flyem-male-cns/v1.0/male-cns-v1.0-synapses-precomputed"
info = fetch_json(SYN + "/info", "mcns_synapses_info.json")
rels = {r["id"]: r for r in info["relationships"]}
regions = next(p for p in info["properties"] if p["id"] == "primary_roi")["enum_labels"]


def records(body, rel):
    """(primary_roi, optic_column) of each record where body is on the given side."""
    got = shard_read(SYN + "/" + rels[rel]["key"], rels[rel]["sharding"], body)
    if not got:
        return []
    buf = got[0]
    out = []
    for k in range(struct.unpack_from("<Q", buf, 0)[0]):
        o = 8 + k * 64  # 6 float32 + 4 float32 + 2 uint32 + int16 primary_roi + uint16 optic_column + 9 uint8, padded
        pre, post = struct.unpack_from("<II", buf, o + 40)
        if (pre if rel == "body_pre" else post) == body:
            out.append((struct.unpack_from("<h", buf, o + 48)[0], struct.unpack_from("<H", buf, o + 50)[0]))
    return out


for body in (10009, 10157):
    out, inp = records(body, "body_pre"), records(body, "body_post")
    cols = {c for _, c in out + inp if c}
    reg = Counter(regions[r] for r, _ in out + inp).most_common(2)
    print("CT1 body %d raw records: %d out + %d in; optic columns touched: %d; top regions %s"
          % (body, len(out), len(inp), len(cols), ", ".join("%s %d" % x for x in reg)))
for body in sorted(int(i) for i, t in typ.items() if t == "Mi1")[:3]:
    out, inp = records(body, "body_pre"), records(body, "body_post")
    print("Mi1 body %d raw records: %d out + %d in; optic columns touched: %d"
          % (body, len(out), len(inp), len({c for _, c in out + inp if c})))
