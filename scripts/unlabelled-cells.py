#!/usr/bin/env python3
"""Card: unlabelled-cells (H01 somas.csv and MICrONS aibs_cell_info v1300, both CC BY).

How many cells in each public cell table carry no class label.
Human (H01): column celltype = UNKNOWN. Mouse (MICrONS): column broad_type empty.
Also prints where the mouse labels come from (broad_type_source) and the median
nucleus volume (nuc_volume) of each mouse group.
Usage: python unlabelled-cells.py [cache_dir]
"""
import collections
import statistics
from _tables import h01_somas, microns_cells

S = h01_somas()
hc = collections.Counter(r["celltype"] for r in S)
print("H01 somas.csv: %d cells" % len(S))
print("  celltype UNKNOWN: %d = %.1f%%" % (hc["UNKNOWN"], 100 * hc["UNKNOWN"] / len(S)))
print("  UNCLASSIFIED_NEURON (a neuron, type not given): %d = %.1f%%" % (hc["UNCLASSIFIED_NEURON"], 100 * hc["UNCLASSIFIED_NEURON"] / len(S)))

M = microns_cells()
mc = collections.Counter(r["broad_type"] for r in M)
print("MICrONS aibs_cell_info v1300: %d nuclei" % len(M))
print("  broad_type empty: %d = %.1f%%" % (mc[""], 100 * mc[""] / len(M)))
for k in ("excitatory", "inhibitory", "nonneuron"):
    print("  broad_type %s: %d" % (k, mc[k]))
src = collections.Counter(r["broad_type_source"] for r in M if r["broad_type"] != "")
print("  label sources (broad_type_source) of the %d labelled nuclei:" % sum(src.values()))
for s, n in src.most_common():
    print("    %-45s %6d  %5.1f%%" % (s, n, 100 * n / sum(src.values())))


def med(k):
    v = [float(r["nuc_volume"]) for r in M if r["broad_type"] == k and r["nuc_volume"] not in ("", "nan")]
    return statistics.median(v)


print("  median nuc_volume: empty %.1f, excitatory %.1f, inhibitory %.1f, nonneuron %.1f"
      % (med(""), med("excitatory"), med("inhibitory"), med("nonneuron")))
