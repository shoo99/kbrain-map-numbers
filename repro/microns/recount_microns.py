"""Recount MICrONS (minnie65) census numbers from public materialization tables.

Paper: MICrONS Consortium (2025) Nature 640:435-447, doi:10.1038/s41586-025-08790-w.
Python 3 standard library only. Run with:

    python -I recount_microns.py DATA_DIR CELL_INFO_V1300_GZ

DATA_DIR holds v1181/ and v1078/ subfolders with files downloaded unchanged from
https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/<version>/
CELL_INFO_V1300_GZ is v1300/aibs_cell_info.csv.gz (no header row; column order
from aibs_cell_info_header.csv).

The public CSVs have no header row. Column order comes from the matching
*_header.csv file (one "name,dtype" line per column); the script reads it.
"""
import csv
import gzip
import io
import os
import statistics
import sys
from collections import Counter, defaultdict

DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
CELL_INFO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(DATA, "v1300", "aibs_cell_info.csv.gz")
CELL_INFO_HDR = os.path.join(os.path.dirname(CELL_INFO), "aibs_cell_info_header.csv")


def header(path):
    with open(path, encoding="utf-8") as f:
        return [ln.split(",")[0] for ln in f.read().splitlines() if ln.strip()]


def table(version, name):
    gz = os.path.join(DATA, version, name + ".csv.gz")
    names = header(os.path.join(DATA, version, name + "_header.csv"))
    with gzip.open(gz, "rb") as g:
        for row in csv.reader(io.TextIOWrapper(g, encoding="utf-8", newline="")):
            if len(row) != len(names):
                sys.exit("%s: row has %d columns, header has %d" % (name, len(row), len(names)))
            yield dict(zip(names, row))


def say(key, value, note=""):
    print("%-58s %s%s" % (key, value, ("   # " + note) if note else ""))


# ---------------------------------------------------------------- v1181 ----
V = "v1181"
print("=== materialization", V, "===")

nuc = list(table(V, "nucleus_detection_v0_merged"))
say("nucleus_detection_v0 rows", len(nuc))
say("nucleus_detection_v0 distinct id", len({r["id"] for r in nuc}))
say("nucleus_detection_v0 rows with pt_root_id != 0", sum(r["pt_root_id"] != "0" for r in nuc))

svm = Counter(r["cell_type"] for r in table(V, "nucleus_ref_neuron_svm_merged"))
say("nucleus_ref_neuron_svm cell_type counts", dict(svm))

meta = list(table(V, "aibs_metamodel_celltypes_v661_merged"))
say("aibs_metamodel_celltypes_v661 rows", len(meta))
say("aibs_metamodel_celltypes_v661 classification_system", dict(Counter(r["classification_system"] for r in meta)))
say("aibs_metamodel_celltypes_v661 nonneuron cell_type",
    dict(Counter(r["cell_type"] for r in meta if r["classification_system"] == "nonneuron")))

area = Counter(r["tag"] for r in table(V, "nucleus_functional_area_assignment_merged"))
say("nucleus_functional_area_assignment tag counts", dict(area))
say("number of distinct area tags", len(area))

# multi-soma objects (state at v1181, i.e. after the split proofreading)
sc = list(table(V, "soma_counts_merged"))
by_root = {}
for r in sc:
    if r["pt_root_id"] != "0":
        by_root[r["pt_root_id"]] = int(r["neuron_count"])
multi = {k: v for k, v in by_root.items() if v >= 2}
say("soma_counts: root ids with neuron_count >= 2", len(multi))
say("soma_counts: neurons inside those root ids", sum(multi.values()))
say("soma_counts: max neuron_count on one root id", max(by_root.values()))
say("soma_counts: root ids with neuron_count == 1", sum(v == 1 for v in by_root.values()))

single = list(table(V, "single_neurons_merged"))
say("single_neurons rows", len(single))
say("single_neurons distinct pt_root_id", len({r["pt_root_id"] for r in single}))

# proofreading
pr = list(table(V, "proofreading_status_and_strategy_merged"))
say("proofreading_status_and_strategy rows", len(pr))
say("  distinct valid_id", len({r["valid_id"] for r in pr}))
ax = [r for r in pr if r["status_axon"] == "t"]
say("  rows status_axon == t", len(ax))
say("  distinct valid_id with status_axon == t", len({r["valid_id"] for r in ax}))
say("  rows status_dendrite == t", sum(r["status_dendrite"] == "t" for r in pr))
say("  strategy_axon counts", dict(Counter(r["strategy_axon"] for r in pr)))
say("  strategy_dendrite counts", dict(Counter(r["strategy_dendrite"] for r in pr)))
say("  axon_fully_extended AND dendrite_extended",
    sum(r["strategy_axon"] == "axon_fully_extended" and r["strategy_dendrite"] == "dendrite_extended" for r in pr))

# column reference tables
col = Counter(r["classification_system"] for r in table(V, "allen_v1_column_types_slanted_ref_merged"))
say("allen_v1_column_types_slanted_ref classification_system", dict(col))
colnn = Counter(r["cell_type"] for r in table(V, "aibs_column_nonneuronal_ref_merged"))
say("aibs_column_nonneuronal_ref cell_type", dict(colnn))
say("  column tables combined rows", sum(col.values()) + sum(colnn.values()))

# co-registration tables: functional ROIs = distinct (session, scan_idx, unit_id); EM neurons = distinct target_id
for t in ["coregistration_manual_v4_merged", "coregistration_auto_phase3_fwd_merged",
          "apl_functional_coreg_vess_fwd_merged", "coregistration_auto_phase3_fwd_apl_vess_combined_merged"]:
    rows = list(table(V, t))
    rois = {(r["session"], r["scan_idx"], r["unit_id"]) for r in rows}
    say(t + " rows", len(rows))
    say("  distinct functional ROIs (session,scan,unit)", len(rois))
    say("  distinct EM nuclei (target_id)", len({r["target_id"] for r in rows}))
    say("  distinct scans (session,scan_idx)", len({(r["session"], r["scan_idx"]) for r in rows}))

# synapse in/out degree (aggregate of the synapse table, 52 MB)
deg = {}
tot_in = tot_out = 0
for r in table(V, "synapses_pni_2_in_out_degree"):
    i, o = int(r["n_input"]), int(r["n_output"])
    tot_in += i
    tot_out += o
    deg[r["root_id"]] = (i, o)
say("synapses_pni_2_in_out_degree root ids", len(deg))
say("  sum n_input", tot_in)
say("  sum n_output", tot_out)
say("  root_id 0 present?", "0" in deg, "0 = unassigned segment" if "0" in deg else "")
if "0" in deg:
    say("  root_id 0 (n_input, n_output)", deg["0"])

# example cell of Fig. 6g (segment id given in the paper; may have changed after later edits)
ex = "864691135701676411"
say("Fig 6g root 864691135701676411 (n_input, n_output)", deg.get(ex, "root id not present at " + V))
exn = [r["pt_root_id"] for r in nuc if r["id"] == "294657"]
say("nucleus 294657 -> pt_root_id at " + V, exn)
if exn and exn[0] in deg:
    say("  (n_input, n_output) of that root", deg[exn[0]])

# outputs of proofread axons, split by class from aibs_metamodel_celltypes_v661
cls = {}
for r in meta:
    cls.setdefault(r["pt_root_id"], set()).add(r["classification_system"])
outs = defaultdict(list)
for r in ax:
    rid = r["pt_root_id"]
    c = cls.get(rid, {"(no class)"})
    c = "/".join(sorted(c))
    outs[c].append(deg.get(rid, (0, 0))[1])
for c, v in sorted(outs.items()):
    say("proofread-axon cells, class %s: n" % c, len(v))
    if v:
        say("  n_output mean / min / max", "%.0f / %d / %d" % (statistics.mean(v), min(v), max(v)))
say("sum n_output over all proofread-axon root ids", sum(sum(v) for v in outs.values()))

# --------------------------------------------------------------- v1078 ----
V = "v1078"
print("=== materialization", V, "===")
svm2 = Counter(r["cell_type"] for r in table(V, "nucleus_neuron_svm_merged"))
say("nucleus_neuron_svm cell_type counts", dict(svm2))

# ------------------------------------------------------- v1300 cell info ----
print("=== materialization v1300 aibs_cell_info ===")
names = header(CELL_INFO_HDR)
ci = []
with gzip.open(CELL_INFO, "rb") as g:
    for row in csv.reader(io.TextIOWrapper(g, encoding="utf-8", newline="")):
        ci.append(dict(zip(names, row)))
say("aibs_cell_info rows", len(ci))
say("  distinct id", len({r["id"] for r in ci}))
say("  rows with pt_root_id != 0", sum(r["pt_root_id"] != "0" for r in ci))
say("  broad_type", dict(Counter(r["broad_type"] for r in ci)))
say("  broad_type_source", dict(Counter(r["broad_type_source"] for r in ci)))
say("  cell_type_source", dict(Counter(r["cell_type_source"] for r in ci)))
say("  non-neuronal cell_type",
    dict(Counter(r["cell_type"] for r in ci if r["broad_type"] == "nonneuron")))
say("  visual_area", dict(Counter(r["visual_area"] for r in ci)))
say("  axon_cleaned == t", sum(r["axon_cleaned"] == "t" for r in ci))
say("  dendrite_cleaned == t", sum(r["dendrite_cleaned"] == "t" for r in ci))
say("  axon_strategy", dict(Counter(r["axon_strategy"] for r in ci)))
say("  distinct pt_root_id with axon_cleaned == t",
    len({r["pt_root_id"] for r in ci if r["axon_cleaned"] == "t"}))
