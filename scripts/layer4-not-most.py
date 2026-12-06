#!/usr/bin/env python3
"""Card: layer4-not-most (MICrONS aibs_cell_info v1300 and H01 somas.csv, both CC BY).

Excitatory cells by layer label.
Mouse (MICrONS): neurons (broad_type excitatory or inhibitory) by cell_type 23P, 4P,
5P-IT/5P-ET/5P-NP and 6P-IT/6P-CT/6P-U ("Layer 2/3 cells", "Layer 4 cells", ... in the
MICrONS release notes, version 795).
Human (H01): PYRAMIDAL, SPINY_ATYPICAL and SPINY_STELLATE cells by column layer.
Usage: python layer4-not-most.py [cache_dir]
"""
import collections
from _tables import h01_somas, microns_cells

M = microns_cells()
c = collections.Counter(r["cell_type"] for r in M if r["broad_type"] in ("excitatory", "inhibitory"))
groups = [("layer 2/3 (23P)", ["23P"]), ("layer 4 (4P)", ["4P"]),
          ("layer 5 (5P-IT, 5P-ET, 5P-NP)", ["5P-IT", "5P-ET", "5P-NP"]),
          ("layer 6 (6P-IT, 6P-CT, 6P-U)", ["6P-IT", "6P-CT", "6P-U"])]
tot = {g: sum(c[t] for t in ts) for g, ts in groups}
s = sum(tot.values())
print("MICrONS aibs_cell_info v1300, neurons by cell_type (excitatory layer labels): %d" % s)
for rank, (g, n) in enumerate(sorted(tot.items(), key=lambda x: -x[1]), 1):
    print("  %d. %-32s %6d  %4.1f%%" % (rank, g, n, 100 * n / s))

S = h01_somas()
EX = {"PYRAMIDAL", "SPINY_ATYPICAL", "SPINY_STELLATE"}
h = collections.Counter(r["layer"] for r in S if r["celltype"] in EX)
print("H01 somas.csv, excitatory cells (PYRAMIDAL, SPINY_ATYPICAL, SPINY_STELLATE) by layer:")
for k in ["Layer 1", "Layer 2", "Layer 3", "Layer 4", "Layer 5", "Layer 6", "White matter"]:
    print("  %-13s %5d" % (k, h[k]))
print("  layers 2 + 3: %d vs layer 4: %d" % (h["Layer 2"] + h["Layer 3"], h["Layer 4"]))
