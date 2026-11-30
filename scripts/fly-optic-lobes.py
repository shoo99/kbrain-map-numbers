#!/usr/bin/env python3
"""Card: fly-optic-lobes (Janelia FlyEM Male CNS v1.0, CC BY).

Neurons of the male fruit-fly central nervous system counted by their
superclass tag in the public segment-properties file
gs://flyem-male-cns/v1.0/segmentation/tags_property/info.
Bodies without a superclass tag are left out of the total.
Usage: python fly-optic-lobes.py [cache_dir]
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
untagged = 0
for v in P["values"]:
    sup = next((names[z] for z in v if names[z].startswith("superclass:")), None)
    if sup is None:
        untagged += 1
    else:
        by_super[sup[len("superclass:"):]] += 1

total = sum(by_super.values())
print("Bodies with a superclass tag: %d (without: %d)" % (total, untagged))
for s, n in by_super.most_common():
    print("  %-22s %6d  %5.1f%%" % (s, n, 100 * n / total))
print("Optic-lobe intrinsic (ol_intrinsic): %.1f%%" % (100 * by_super["ol_intrinsic"] / total))
print("Central-brain intrinsic (cb_intrinsic): %.1f%%" % (100 * by_super["cb_intrinsic"] / total))
