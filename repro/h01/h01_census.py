#!/usr/bin/env python3
"""Reproducibility check, H01: cell census of the paper against the public cell table somas.csv.

Paper: Shapson-Coe et al. (2024) Science 384:eadk4858, published version (PDF marked "Corrected 16 May 2024")
and its Supplementary Materials: Table S5 (manual counts of all cells), Table S6 (cells per mm3 by layer),
main text (cell census paragraph) and Fig. 4 legend.
Public file: gs://h01-release/data/20210601/c3/tables/somas.csv (columns celltype, layer).
Usage: python h01_census.py [cache_dir]
"""
import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
from _tables import h01_somas  # noqa: E402

rows = list(h01_somas())
ct = collections.Counter(r["celltype"] for r in rows)
NEU = ["PYRAMIDAL", "SPINY_ATYPICAL", "SPINY_STELLATE", "INTERNEURON", "UNCLASSIFIED_NEURON"]
GLIA = ["ASTROCYTE", "OLIGO", "MG_OPC", "C_SHAPED"]

print("== Table S5 (manual counts of all cells) vs somas.csv celltype ==")
S5 = [("Pyramidal cells", 8803, ct["PYRAMIDAL"]), ("Spiny cells", 1535, ct["SPINY_ATYPICAL"]),
      ("Spiny stellate", 193, ct["SPINY_STELLATE"]), ("Interneurons", 4688, ct["INTERNEURON"]),
      ("Unclassified neurons", 868, ct["UNCLASSIFIED_NEURON"]), ("Astrocytes", 5474, ct["ASTROCYTE"]),
      ("Oligodendrocytes", 20139, ct["OLIGO"]), ("Microglia/OPC", 6536, ct["MG_OPC"]),
      ("C-shaped microglia/OPC", 166, ct["C_SHAPED"]), ("Unclassified cells", 678, ct["UNKNOWN"]),
      ("Blood vessel cells in cells", 285, ct["BLOOD_VESSEL_CELL"]),
      ("All neurons", 16087, sum(ct[k] for k in NEU)), ("All glia", 32315, sum(ct[k] for k in GLIA)),
      ("All excitatory neurons", 10531, ct["PYRAMIDAL"] + ct["SPINY_ATYPICAL"] + ct["SPINY_STELLATE"])]
for name, paper, ours in S5:
    print("%-30s paper %6d  somas.csv %6d  %s" % (name, paper, ours, "MATCH" if paper == ours else "DIFFERS (%+d)" % (ours - paper)))
print("somas.csv rows: %d (Table S5: 'All cells without blood vessel related cells' 49,080 + 285 blood vessel cells in cells = 49,365)" % len(rows))

print("\n== Table S5 internal sums ==")
print("Blood vessel sub-rows 285 + 4604 + 3549 + 46 = %d; without the 285: %d; table total 8136" % (285 + 4604 + 3549 + 46, 4604 + 3549 + 46))
print("Fig. 4G legend n = 6702 cell bodies of microglia and OPCs; Table S5 6536 + 166 C-shaped = %d" % (6536 + 166))
print("Main text: 'SegCLR ... 2517 microglia, 1626 OPCs, 2102 unclassified' sum = %d" % (2517 + 1626 + 2102))
print("Main text: 49,080 neurons and glia + 8100 blood vessel-related = 57,180; Table S5 all cells 57,216 = 49,080 + 8,136")

print("\n== Table S6 (cells per mm3 by layer) vs somas.csv counts by layer: glia per neuron and interneuron share ==")
S6 = {  # spiny, interneurons, unclassified neurons, astrocytes, oligodendrocytes, microglia/OPC  (Table S6)
    "Layer 1": (0.0, 5145.9, 125.5, 12210.2, 5647.9, 6329.2),
    "Layer 2": (21466.6, 11655.3, 622.7, 3592.4, 3871.8, 6490.3),
    "Layer 3": (8927.3, 5118.9, 267.7, 4488.8, 8927.3, 6518.5),
    "Layer 4": (23201.8, 5502.3, 758.9, 4743.4, 14731.5, 5922.4),
    "Layer 5": (10297.6, 3249.9, 570.4, 3925.4, 16264.5, 5854.3),
    "Layer 6": (9823.0, 1427.2, 205.7, 3651.5, 19581.7, 6004.4),
    "White matter": (2763.7, 832.9, 577.3, 3918.4, 54034.1, 7600.2),
}
by = collections.defaultdict(collections.Counter)
for r in rows:
    by[r["layer"]][r["celltype"]] += 1
print("%-13s %14s %14s %16s %16s" % ("layer", "glia/neuron S6", "somas.csv", "interneuron% S6", "somas.csv"))
for L, (sp, inn, un, a, o, m) in S6.items():
    c = by[L]
    n_s6, g_s6 = sp + inn + un, a + o + m
    n_ct = sum(c[k] for k in NEU)
    g_ct = sum(c[k] for k in GLIA)
    print("%-13s %14.2f %14.2f %15.1f%% %15.1f%%" % (L, g_s6 / n_s6, g_ct / n_ct, 100 * inn / n_s6, 100 * c["INTERNEURON"] / n_ct))

print("\n== Table S6, layer 3: the spiny-neuron and oligodendrocyte rows give the same value (8927.3) ==")
print("%-13s %18s %18s %20s %20s" % ("layer", "spiny/oligo S6", "somas.csv", "spiny/interneur. S6", "somas.csv"))
for L, (sp, inn, un, a, o, m) in S6.items():
    c = by[L]
    s_ct = c["PYRAMIDAL"] + c["SPINY_ATYPICAL"] + c["SPINY_STELLATE"]
    print("%-13s %18s %18.2f %20s %20.2f" % (L, "%.2f" % (sp / o), s_ct / c["OLIGO"], "%.2f" % (sp / inn) if inn else "-", s_ct / c["INTERNEURON"]))
c3 = by["Layer 3"]
est = 8927.3 * c3["OLIGO"] / (c3["PYRAMIDAL"] + c3["SPINY_ATYPICAL"] + c3["SPINY_STELLATE"])
print("If the layer 3 spiny value is right, somas.csv proportions imply about %.0f oligodendrocytes per mm3 in layer 3, not 8927.3." % est)
