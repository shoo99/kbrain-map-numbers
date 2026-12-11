#!/usr/bin/env python3
"""Card: fly-male-specific (Janelia FlyEM Male CNS v1.0, CC BY).

Neuron types and neurons labelled male-specific in the public segment properties
of the male fruit-fly central nervous system: the dimorphism tag in
gs://flyem-male-cns/v1.0/segmentation/tags_property/info, cell types from
type_property. Neurons = bodies with a superclass tag.
Second check: how many of those neurons also carry a fruDsx tag (the release's
label for fruitless / doublesex expression, the two sex-determination genes).
The Cell 2026 abstract (Berg et al.) reports "289 male-specific ... types".
Usage: python fly-male-specific.py [cache_dir]
"""
import collections
from _tables import mcns_load

tags = mcns_load("tags_property")
names = tags["properties"][0]["tags"]
types_ = mcns_load("type_property")
cell_type = dict(zip(types_["ids"], types_["properties"][0]["values"]))

neurons = 0
dim = collections.Counter()
types = collections.defaultdict(set)
fru = collections.Counter()
fru_all = 0
for i, v in zip(tags["ids"], tags["properties"][0]["values"]):
    t = [names[z] for z in v]
    if not any(x.startswith("superclass:") for x in t):
        continue
    neurons += 1
    fru_all += any(x.startswith("fruDsx:") for x in t)
    d = next((x[len("dimorphism:"):] for x in t if x.startswith("dimorphism:")), None)
    if d is None:
        continue
    dim[d] += 1
    types[d].add(cell_type.get(i, ""))
    if any(x.startswith("fruDsx:") for x in t):
        fru[d] += 1

print("neurons with a superclass tag: %d" % neurons)
for d in ("male-specific", "potentially_male-specific", "sexually_dimorphic", "potentially_sexually_dimorphic"):
    print("  %-32s neurons %5d  types %4d  with a fruDsx tag %5d" % (d, dim[d], len(types[d] - {""}), fru[d]))
ms, pms = "male-specific", "potentially_male-specific"
print("male-specific: %d types (%d with 'potentially'); paper abstract: 289"
      % (len(types[ms] - {""}), len((types[ms] | types[pms]) - {""})))
print("male-specific neurons: %d of %d = %.2f%% (%d = %.2f%% with 'potentially')"
      % (dim[ms], neurons, 100 * dim[ms] / neurons, dim[ms] + dim[pms], 100 * (dim[ms] + dim[pms]) / neurons))
print("of the male-specific neurons, %d carry a fruDsx tag = %.1f%%" % (fru[ms], 100 * fru[ms] / dim[ms]))
print("for comparison, all neurons with a fruDsx tag: %d of %d = %.1f%%" % (fru_all, neurons, 100 * fru_all / neurons))
