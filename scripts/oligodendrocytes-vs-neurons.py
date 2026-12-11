#!/usr/bin/env python3
"""Card: oligodendrocytes-vs-neurons (H01 human temporal cortex, CC BY 4.0).

Counts the cell types of the public H01 cell table somas.csv (c3 release),
whole volume (all layers and white matter). Neurons = PYRAMIDAL, SPINY_ATYPICAL,
SPINY_STELLATE, INTERNEURON and UNCLASSIFIED_NEURON. The paper's Table S5
(Shapson-Coe et al. 2024, Science) gives the same totals.
Usage: python oligodendrocytes-vs-neurons.py [cache_dir]
"""
import collections
from _tables import H01_NEURONS, h01_somas

rows = h01_somas()
types = collections.Counter(r["celltype"] for r in rows)
print("H01 somas.csv: %d rows" % len(rows))
for k, n in types.most_common():
    print("  %-20s %6d%s" % (k, n, "  (neuron)" if k in H01_NEURONS else ""))
neurons = sum(n for k, n in types.items() if k in H01_NEURONS)
oligo = types["OLIGO"]
print("oligodendrocytes %d vs neurons %d (ratio %.2f)" % (oligo, neurons, oligo / neurons))
