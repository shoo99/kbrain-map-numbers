#!/usr/bin/env python3
"""Card: fly-nerve-cord (Janelia FlyEM Male CNS v1.0, CC BY).

Neurons of the male fruit fly wired into the ventral nerve cord, counted from the
superclass tags in the public segment-properties file
gs://flyem-male-cns/v1.0/segmentation/tags_property/info.
Nerve-cord neurons = superclass vnc_* (intrinsic, sensory, motor, efferent,
endocrine, tbc) plus ascending_neuron (cell body in the nerve cord, axon to the brain).
Neurons = bodies with any superclass tag.
Usage: python fly-nerve-cord.py [cache_dir]
"""
import collections
from _tables import mcns_load

tags = mcns_load("tags_property")
names = tags["properties"][0]["tags"]
sc = collections.Counter()
for v in tags["properties"][0]["values"]:
    s = next((names[z] for z in v if names[z].startswith("superclass:")), None)
    if s:
        sc[s[len("superclass:"):]] += 1
total = sum(sc.values())
vnc = {k: n for k, n in sc.items() if k.startswith("vnc_")}
cord = sum(vnc.values()) + sc["ascending_neuron"]
for k, n in sorted(vnc.items(), key=lambda x: -x[1]):
    print("  %-20s %6d" % (k, n))
print("  %-20s %6d" % ("ascending_neuron", sc["ascending_neuron"]))
print("nerve-cord neurons: vnc_* %d + ascending %d = %d of %d = %.1f%% (about 1 in %.0f)"
      % (sum(vnc.values()), sc["ascending_neuron"], cord, total, 100 * cord / total, total / cord))
