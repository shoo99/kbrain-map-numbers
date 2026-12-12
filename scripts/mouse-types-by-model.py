#!/usr/bin/env python3
"""Card: mouse-types-by-model (MICrONS mouse visual cortex, CC BY 4.0).

Where the cell-type labels of the neurons in the public MICrONS cell table come from:
column cell_type_source of aibs_cell_info (materialization v1300; column names from
aibs_cell_info_header.csv). Neurons = broad_type excitatory or inhibitory.
Second check: the same table has a second label column, mtype, with its own source.
For excitatory neurons we compare the layer named by cell_type (23P, 4P, 5P-*, 6P-*) with
the layer in mtype (L2*/L3*, L4*, L5*, L6*); for inhibitory neurons the pairs BC-PTC,
MC-DTC, BPC-ITC and NGC-STC. The two columns describe different things (cell type and
morphological type), so a different layer is a different label, not proof of an error.
Usage: python mouse-types-by-model.py [cache_dir]
"""
import collections
from _tables import microns_cells, pct

rows = microns_cells()
neurons = [r for r in rows if r["broad_type"] in ("excitatory", "inhibitory")]
n = len(neurons)
src = collections.Counter(r["cell_type_source"] or "(no cell_type)" for r in neurons)
print("MICrONS aibs_cell_info v1300, neurons: %d" % n)
for k, c in src.most_common():
    print("  cell_type_source %-44s %6d  %5.1f%%" % (k, c, 100 * c / n))
model = src["aibs_metamodel_celltypes_v661"]
print("labels straight from the model: " + pct(model, n))
print("hand-typed reference column (allen_v1_column_types_slanted_ref): " + pct(src["allen_v1_column_types_slanted_ref"], n))


def layer_ct(c):
    if c == "23P":
        return "2/3"
    if c == "4P":
        return "4"
    if c.startswith("5P"):
        return "5"
    if c.startswith("6P"):
        return "6"
    return None


def layer_mt(m):
    for pre, lay in (("L2", "2/3"), ("L3", "2/3"), ("L4", "4"), ("L5", "5"), ("L6", "6")):
        if m.startswith(pre):
            return lay
    return None


exc = [r for r in neurons if layer_ct(r["cell_type"]) and layer_mt(r["mtype"])]
same = sum(layer_ct(r["cell_type"]) == layer_mt(r["mtype"]) for r in exc)
print("second check, excitatory neurons with both labels: same layer in cell_type and mtype: " + pct(same, len(exc)))
diff = collections.Counter((layer_ct(r["cell_type"]), layer_mt(r["mtype"])) for r in exc if layer_ct(r["cell_type"]) != layer_mt(r["mtype"]))
for (a, b), c in diff.most_common(4):
    print("  cell_type layer %s, mtype layer %s: %d" % (a, b, c))
pairs = {"BC": "PTC", "MC": "DTC", "BPC": "ITC", "NGC": "STC"}
inh = [r for r in neurons if r["cell_type"] in pairs and r["mtype"] in pairs.values()]
match = sum(pairs[r["cell_type"]] == r["mtype"] for r in inh)
print("inhibitory neurons with both labels, matching pair: " + pct(match, len(inh)))
print("mtype sources:", dict(collections.Counter(r["mtype_source"] or "(none)" for r in neurons)))
