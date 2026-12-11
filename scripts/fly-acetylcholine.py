#!/usr/bin/env python3
"""Card: fly-acetylcholine (Janelia FlyEM Male CNS v1.0, CC BY).

Predicted neurotransmitter of the neurons of the male fruit-fly central nervous
system, counted from the consensusNt tag in the public segment-properties file
gs://flyem-male-cns/v1.0/segmentation/tags_property/info.
Neurons = bodies with a superclass tag. These are machine predictions, not
chemical measurements.
Usage: python fly-acetylcholine.py [cache_dir]
"""
import collections
import json
import os
import sys
import urllib.request
from _tables import mcns_load as load


P = load("tags_property")["properties"][0]
names = P["tags"]
nt = collections.Counter()
total = 0
for v in P["values"]:
    tags = [names[z] for z in v]
    if not any(t.startswith("superclass:") for t in tags):
        continue
    total += 1
    nt[next((t[len("consensusNt:"):] for t in tags if t.startswith("consensusNt:")), "(no tag)")] += 1
print("Neurons with a superclass tag: %d" % total)
for k, n in nt.most_common():
    print("  %-14s %7d  %5.1f%%" % (k, n, 100 * n / total))
print("acetylcholine: %d of %d = %.1f%%" % (nt["acetylcholine"], total, 100 * nt["acetylcholine"] / total))
