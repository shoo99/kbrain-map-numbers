#!/usr/bin/env python3
"""Card: layer6-ct-minority (MICrONS aibs_cell_info v1300, columns broad_type, cell_type, cell_type_source).

Layer 6 pyramidal neurons (broad_type excitatory or inhibitory; cell_type 6P-IT, 6P-CT or 6P-U):
how many are labelled corticothalamic (6P-CT) vs intratelencephalic (6P-IT).
All labels, then hand-typed cells only (cell_type_source allen_v1_column_types_slanted_ref).
Most labels are predictions of the AIBS soma-nucleus model (aibs_metamodel_celltypes_v661),
which reads the cell body and nucleus, not the axon.
Usage: python layer6-ct-minority.py [cache_dir]
"""
from collections import Counter
from _tables import microns_cells

L6 = ("6P-IT", "6P-CT", "6P-U")
alltypes, hand, src = Counter(), Counter(), Counter()
for c in microns_cells():
    if c["broad_type"] not in ("excitatory", "inhibitory") or c["cell_type"] not in L6:
        continue
    alltypes[c["cell_type"]] += 1
    src[c["cell_type_source"]] += 1
    if c["cell_type_source"] == "allen_v1_column_types_slanted_ref":
        hand[c["cell_type"]] += 1

for name, n in (("all labels", alltypes), ("hand-typed only", hand)):
    tot = sum(n.values())
    print("%s: layer 6 pyramidal %d = 6P-IT %d (%.1f%%), 6P-CT %d (%.1f%%), 6P-U %d; IT / CT = %.2f"
          % (name, tot, n["6P-IT"], 100 * n["6P-IT"] / tot, n["6P-CT"], 100 * n["6P-CT"] / tot, n["6P-U"], n["6P-IT"] / n["6P-CT"]))
print("label sources:", dict(src))
