#!/usr/bin/env python3
"""Card: fly-descending-few (Janelia FlyEM Male CNS v1.0, CC BY).

How many neurons of the male fruit-fly central nervous system carry signals
from the brain down to the nerve cord (descending neurons), counted by their
superclass tag in the public segment-properties file
gs://flyem-male-cns/v1.0/segmentation/tags_property/info.
Bodies without a superclass tag are left out of the total.
Usage: python fly-descending-few.py [cache_dir]
"""
import collections
import json
import os
import sys
import urllib.request
from _tables import cache_dir

BASE = "https://storage.googleapis.com/flyem-male-cns/v1.0/segmentation/"


def load(name):
    """Download <name>/info once (cached as mcns_<name>.json) and return its inline block."""
    path = os.path.join(cache_dir(), "mcns_" + name + ".json")
    if not os.path.exists(path):
        print("downloading", BASE + name + "/info", file=sys.stderr)
        urllib.request.urlretrieve(BASE + name + "/info", path + ".part")
        os.replace(path + ".part", path)
    with open(path, encoding="utf-8") as f:
        return json.load(f)["inline"]


tags = load("tags_property")
P = tags["properties"][0]
names = P["tags"]
by_super = collections.Counter()
for v in P["values"]:
    sup = next((names[z] for z in v if names[z].startswith("superclass:")), None)
    if sup is not None:
        by_super[sup[len("superclass:"):]] += 1

total = sum(by_super.values())
dn = by_super["descending_neuron"]
print("Bodies with a superclass tag: %d" % total)
print("descending_neuron: %d = %.2f%% (about 1 in %d)" % (dn, 100 * dn / total, round(total / dn)))
down = {s: n for s, n in by_super.items() if "descending" in s}
up = {s: n for s, n in by_super.items() if "ascending" in s}
print("All superclasses with 'descending': %s = %d (%.2f%%)" % (down, sum(down.values()), 100 * sum(down.values()) / total))
print("All superclasses with 'ascending':  %s = %d (%.2f%%)" % (up, sum(up.values()), 100 * sum(up.values()) / total))
print("ascending_neuron vs descending_neuron: %d vs %d" % (by_super["ascending_neuron"], dn))
