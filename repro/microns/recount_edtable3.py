"""Row counts of the CAVE tables listed in Extended Data Table 3 of
MICrONS Consortium (2025) Nature 640:435, compared across public versions.

    python -I recount_edtable3.py DATA_DIR

The "# of Annotations" values below were typed by hand from the Extended Data
Table 3 image (41586_2025_8790_Tab3_ESM.jpg, nature.com). Public files are named
<table>_merged.csv.gz (or <table>.csv.gz) under DATA_DIR/<version>/.
"""
import gzip
import os
import sys

DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
PAPER = [  # (table name in paper, paper count)
    ("pni_synapses_v2", 337312429),
    ("nucleus_detection_v0", 144120),
    ("nucleus_alternative_points", 8388),
    ("nucleus_ref_neuron_svm", 144120),
    ("coregistration_manual_v4", 19181),
    ("coregistration_auto_phase3_fwd", 84198),
    ("apl_functional_coreg_vess_fwd", 75856),
    ("proofreading_status_and_strategy", 1621),
    ("aibs_column_nonneuronal_ref", 542),
    ("allen_v1_column_types_slanted_ref", 1357),
    ("allen_column_mtypes_v2", 1351),
    ("aibs_metamodel_mtypes_v661_v2", 72158),
    ("aibs_metamodel_celltypes_v661", 94014),
    ("baylor_log_reg_cell_type_coarse_v1", 55063),
    ("baylor_gnn_cell_type_fine_model_v2", 49051),
    ("pt_synapse_targets", 4528),
    ("l5et_column", 39),
    ("bodor_pt_target_proofread", 56),
    ("bodor_pt_cells", 12),
    ("nucleus_functional_area_assignment", 144120),
    ("functional_properties_v3_bcm", 12094),
    ("vortex_compartment_targets", 116282),
    ("vortex_manual_nodes_of_ranvier", 32),
    ("vortex_astrocyte_proofreading_status", 26),
    ("vortex_manual_myelination_v0", 53517),
]
VERSIONS = ["v1078", "v1181", "v1412"]


def rows(version, name):
    for fn in (name + "_merged.csv.gz", name + ".csv.gz"):
        p = os.path.join(DATA, version, fn)
        if os.path.exists(p):
            with gzip.open(p, "rb") as g:
                return sum(1 for _ in g)   # no header row in these files; no embedded newlines seen
    return None


print("%-38s %12s" % ("table", "paper") + "".join("%12s" % v for v in VERSIONS))
for name, n in PAPER:
    got = [rows(v, name) for v in VERSIONS]
    cells = "".join("%12s" % ("-" if g is None else ("%d%s" % (g, "*" if g == n else ""))) for g in got)
    print("%-38s %12d%s" % (name, n, cells))
print("* = equals the paper value; - = file not fetched (absent from bucket or too large)")
