#!/usr/bin/env python3
"""Card: fly-motor-neurons (Janelia FlyEM Male CNS v1.0, CC BY).

How many neurons of the male fruit-fly central nervous system are motor neurons, counted by
their superclass tag (vnc_motor: nerve cord; cb_motor: brain) in the public segment-properties
files gs://flyem-male-cns/v1.0/segmentation/{tags_property,numeric_properties}/info.
Bodies without a superclass tag are left out of the total.

Second check, a different denominator: the share of all receiving sites (syn_post, the
synapses a neuron receives) that land on motor neurons, and the median per neuron.
Motor neurons send their output to muscles, outside the map, so their syn_pre is shown too.
Also: the other efferent classes (cells that leave the nervous system but are not tagged motor).

Usage: python fly-motor-neurons.py [cache_dir]
"""
import collections
import statistics
from _tables import mcns_load as load

tags = load("tags_property")
P = tags["properties"][0]
names = P["tags"]
sup = {}
for i, v in zip(tags["ids"], P["values"]):
    s = next((names[z] for z in v if names[z].startswith("superclass:")), None)
    if s is not None:
        sup[i] = s[len("superclass:"):]
num = load("numeric_properties")
cols = {p["id"]: p["values"] for p in num["properties"]}
post = dict(zip(num["ids"], cols["syn_post"]))
pre = dict(zip(num["ids"], cols["syn_pre"]))

c = collections.Counter(sup.values())
total = sum(c.values())
motor = c["vnc_motor"] + c["cb_motor"]
print("Bodies with a superclass tag: %d" % total)
print("Motor neurons: vnc_motor %d + cb_motor %d = %d = %.2f%% (about 1 in %d)"
      % (c["vnc_motor"], c["cb_motor"], motor, 100 * motor / total, round(total / motor)))
eff = {s: n for s, n in c.items() if "efferent" in s}
print("Other efferent superclasses: %s = %d; with the motor neurons: %d"
      % (dict(sorted(eff.items())), sum(eff.values()), motor + sum(eff.values())))

isM = lambda i: sup[i] in ("vnc_motor", "cb_motor")
have = [i for i in sup if i in post]
allpost = sum(post[i] for i in have)
mpost = [post[i] for i in have if isM(i)]
opost = [post[i] for i in have if not isM(i)]
print("Receiving sites (syn_post) on motor neurons: %d of %d = %.2f%%"
      % (sum(mpost), allpost, 100 * sum(mpost) / allpost))
print("Median syn_post per neuron: motor %d vs all other neurons %d (%.1f times)"
      % (statistics.median(mpost), statistics.median(opost), statistics.median(mpost) / statistics.median(opost)))
print("Median syn_pre (release sites inside the map) per motor neuron: %d"
      % statistics.median(pre[i] for i in have if isM(i)))
