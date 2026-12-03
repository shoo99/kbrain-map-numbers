"""Follow-up recounts for the MICrONS audit (Python 3 standard library only).

    python -I recount_microns_extra.py DATA_DIR CELL_INFO_V1300_GZ

1. Co-registration: fiducial-vessel agreement table rebuilt from the two public
   automatch tables (merge keys stated in the paper's Methods), and the
   "bottom 30% of separation scores" filter.
2. Scans present in the manual co-registration table.
3. Variants of the SVM neuron count (paper: 82,247).
4. Proofread-axon inhibitory cells under different class sources (paper: mean 2,754).
5. Fully extended axons by class (paper: 85 / 78).
6. Single-neuron and proofread-axon counts across neighbouring versions.
"""
import csv
import gzip
import io
import os
import statistics
import sys
from collections import Counter

DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
CELL_INFO = sys.argv[2] if len(sys.argv) > 2 else os.path.join(DATA, "v1300", "aibs_cell_info.csv.gz")


def header(path):
    with open(path, encoding="utf-8") as f:
        return [ln.split(",")[0] for ln in f.read().splitlines() if ln.strip()]


def table(version, name):
    names = header(os.path.join(DATA, version, name + "_header.csv"))
    with gzip.open(os.path.join(DATA, version, name + ".csv.gz"), "rb") as g:
        for row in csv.reader(io.TextIOWrapper(g, encoding="utf-8", newline="")):
            yield dict(zip(names, row))


def say(key, value):
    print("%-62s %s" % (key, value))


V = "v1181"
key5 = ("session", "scan_idx", "field", "unit_id", "target_id")
fid = list(table(V, "coregistration_auto_phase3_fwd_merged"))
ves = list(table(V, "apl_functional_coreg_vess_fwd_merged"))
comb = list(table(V, "coregistration_auto_phase3_fwd_apl_vess_combined_merged"))


def k(r, keys=key5):
    return tuple(r[x] for x in keys)


agree = {k(r) for r in fid} & {k(r) for r in ves}
say("1. fiducial & vessel rows agreeing on 5 keys", len(agree))
say("   distinct functional ROIs (session,scan,field,unit)", len({a[:4] for a in agree}))
say("   distinct EM nuclei (target_id)", len({a[4] for a in agree}))
say("   combined table rows that are in the agreement set", sum(k(r) in agree for r in comb))


def keep_top70(rows):
    """Drop rows whose separation score is in the bottom 30% (strictly below the 30th percentile)."""
    s = sorted(float(r["score"]) for r in rows)
    cut = s[int(0.3 * len(s))]
    kept = [r for r in rows if float(r["score"]) >= cut]
    return kept, cut


for name, rows in (("fiducial", fid), ("vessel", ves)):
    kept, cut = keep_top70(rows)
    say("1. %s: rows with score >= 30th percentile (%.4f)" % (name, cut), len(kept))
    say("   distinct EM nuclei", len({r["target_id"] for r in kept}))

man = list(table(V, "coregistration_manual_v4_merged"))
sc = Counter((r["session"], r["scan_idx"]) for r in man)
say("2. manual_v4 scans (session,scan_idx): rows", sorted(sc.items(), key=lambda x: (int(x[0][0]), int(x[0][1]))))
ED_TABLE1 = {("4", "7"), ("5", "6"), ("5", "7"), ("6", "2"), ("6", "4"), ("6", "6"), ("6", "7"),
             ("7", "3"), ("7", "4"), ("7", "5"), ("8", "5"), ("9", "3"), ("9", "4"), ("9", "6")}  # Extended Data Table 1
in14 = [r for r in man if (r["session"], r["scan_idx"]) in ED_TABLE1]
say("   manual_v4 rows from the 14 scans of Extended Data Table 1", len(in14))
say("   distinct EM nuclei among those rows", len({r["target_id"] for r in in14}))
say("   manual_v4 scans not in Extended Data Table 1", sorted(set(sc) - ED_TABLE1))
sf = Counter((r["session"], r["scan_idx"]) for r in fid)
say("   fiducial automatch scans: rows", sorted(sf.items(), key=lambda x: (int(x[0][0]), int(x[0][1]))))

svm = list(table(V, "nucleus_ref_neuron_svm_merged"))
neu = [r for r in svm if r["cell_type"] == "neuron"]
say("3. ref_svm neurons (v1181)", len(neu))
say("   ref_svm neurons with pt_root_id != 0", sum(r["pt_root_id"] != "0" for r in neu))
say("   ref_svm neurons, distinct pt_root_id != 0", len({r["pt_root_id"] for r in neu if r["pt_root_id"] != "0"}))
svm2 = [r for r in table("v1078", "nucleus_neuron_svm_merged") if r["cell_type"] == "neuron"]
say("   nucleus_neuron_svm neurons (v1078)", len(svm2))
say("   nucleus_neuron_svm neurons, distinct id (v1078)", len({r["id"] for r in svm2}))
say("   nucleus_neuron_svm neurons with pt_root_id != 0 (v1078)", sum(r["pt_root_id"] != "0" for r in svm2))

# 4. inhibitory proofread axons under different class sources
deg = {}
for r in table(V, "synapses_pni_2_in_out_degree"):
    deg[r["root_id"]] = int(r["n_output"])
pr = [r for r in table(V, "proofreading_status_and_strategy_merged") if r["status_axon"] == "t"]
root2nuc = {}
for r in table(V, "nucleus_detection_v0_merged"):
    if r["pt_root_id"] != "0":
        root2nuc.setdefault(r["pt_root_id"], []).append(r["id"])
sources = {}
for r in table(V, "aibs_metamodel_celltypes_v661_merged"):
    sources.setdefault("metamodel_v661", {})[r["target_id"]] = r["classification_system"].replace("_neuron", "")
for r in table(V, "baylor_log_reg_cell_type_coarse_v1_merged"):
    sources.setdefault("baylor_coarse", {})[r["target_id"]] = r["cell_type"]
names = header(os.path.join(os.path.dirname(CELL_INFO), "aibs_cell_info_header.csv"))
with gzip.open(CELL_INFO, "rb") as g:
    for row in csv.reader(io.TextIOWrapper(g, encoding="utf-8", newline="")):
        d = dict(zip(names, row))
        sources.setdefault("v1300_broad_type", {})[d["id"]] = d["broad_type"]
for src, m in sources.items():
    vals = []
    for r in pr:
        nucs = root2nuc.get(r["pt_root_id"], [])
        if len(nucs) == 1 and m.get(nucs[0]) == "inhibitory":
            vals.append(deg.get(r["pt_root_id"], 0))
    if vals:
        say("4. inhibitory proofread axons via %s: n, mean, min, max" % src,
            "%d, %.1f, %d, %d" % (len(vals), statistics.mean(vals), min(vals), max(vals)))
say("   proofread-axon root ids with != 1 nucleus at v1181",
    sum(len(root2nuc.get(r["pt_root_id"], [])) != 1 for r in pr))

# 5. fully extended axons by class (metamodel via nucleus)
allpr = list(table(V, "proofreading_status_and_strategy_merged"))
m = sources["metamodel_v661"]
c = Counter()
for r in allpr:
    nucs = root2nuc.get(r["pt_root_id"], [])
    cls = m.get(nucs[0], "?") if len(nucs) == 1 else "?"
    c[(r["strategy_axon"], r["strategy_dendrite"], cls)] += 1
for kk, v in sorted(c.items()):
    if kk[0] == "axon_fully_extended":
        say("5. %s / %s / %s" % kk, v)

# 6. neighbouring versions
for v in ("v1078", "v1181", "v1412"):
    say("6. %s single_neurons rows" % v, sum(1 for _ in table(v, "single_neurons_merged")))
    p = list(table(v, "proofreading_status_and_strategy_merged"))
    say("   %s proofreading rows / status_axon==t" % v, "%d / %d" % (len(p), sum(r["status_axon"] == "t" for r in p)))
