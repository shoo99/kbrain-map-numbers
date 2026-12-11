#!/usr/bin/env python3
"""Card: fly-dopamine-neurons (Janelia FlyEM Male CNS v1.0, CC BY).

Predicted dopamine neurons of the male fruit-fly central nervous system, from the
consensusNt tag in the public segment-properties file tags_property, with cell
types from type_property and output synapses (syn_downstream: pre-to-post
connections counted on the receiving side) from numeric_properties, all under
gs://flyem-male-cns/v1.0/segmentation/.
The two DPM neurons are tagged dopamine but are left out, because experiments tie
them to other transmitters (serotonin: Lee et al. 2011 PNAS; GABA: Haynes et al.
2015 eLife). Transmitters are machine predictions, not chemical measurements.
Usage: python fly-dopamine-neurons.py [cache_dir]
"""
from _tables import mcns_load

tags = mcns_load("tags_property")
names = tags["properties"][0]["tags"]
types_ = mcns_load("type_property")
cell_type = dict(zip(types_["ids"], types_["properties"][0]["values"]))
num = mcns_load("numeric_properties")
downstream = dict(zip(num["ids"], next(p for p in num["properties"] if p["id"] == "syn_downstream")["values"]))

da = [i for i, v in zip(tags["ids"], tags["properties"][0]["values"]) if "consensusNt:dopamine" in [names[z] for z in v]]
dpm = [i for i in da if cell_type.get(i) == "DPM"]
kept = [i for i in da if cell_type.get(i) != "DPM"]
unnamed = [i for i in kept if cell_type.get(i) in (None, "", "~")]
print("tagged consensusNt:dopamine: %d (of which DPM: %d)" % (len(da), len(dpm)))
print("predicted dopamine neurons, DPM left out: %d (without a cell type: %d)" % (len(kept), len(unnamed)))
print("their output synapses (syn_downstream): %d (with DPM: %d)" % (sum(downstream[i] for i in kept), sum(downstream[i] for i in da)))
