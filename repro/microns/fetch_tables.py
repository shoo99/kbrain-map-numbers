"""Download the small public MICrONS tables used in this audit (standard library only).

    python -I fetch_tables.py DATA_DIR

Files land in DATA_DIR/<version>/ unchanged. Tables missing from a version are
reported and skipped. Nothing over 200 MB is fetched (size checked first via the
GCS JSON API).
"""
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

DATA = sys.argv[1] if len(sys.argv) > 1 else "data"
BUCKET = "https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/"
API = "https://storage.googleapis.com/storage/v1/b/mat_dbs/o?"
LIMIT = 200 * 1024 * 1024

TABLES = """nucleus_detection_v0_merged nucleus_ref_neuron_svm_merged nucleus_neuron_svm_merged
coregistration_manual_v4_merged coregistration_auto_phase3_fwd_merged apl_functional_coreg_vess_fwd_merged
coregistration_auto_phase3_fwd_apl_vess_combined_merged proofreading_status_and_strategy_merged
proofreading_status_public_release_merged aibs_column_nonneuronal_ref_merged
allen_v1_column_types_slanted_ref_merged allen_column_mtypes_v2_merged aibs_metamodel_mtypes_v661_v2_merged
aibs_metamodel_celltypes_v661_merged baylor_log_reg_cell_type_coarse_v1_merged
baylor_gnn_cell_type_fine_model_v2_merged pt_synapse_targets l5et_column_merged
bodor_pt_target_proofread_merged bodor_pt_cells_merged nucleus_functional_area_assignment_merged
functional_properties_v3_bcm_merged vortex_compartment_targets vortex_manual_nodes_of_ranvier_merged
vortex_astrocyte_proofreading_status_merged vortex_manual_myelination_v0_merged soma_counts_merged
single_neurons_merged nucleus_detection_lookup_v1_merged synapses_pni_2_in_out_degree""".split()
VERSIONS = ["v1078", "v1181", "v1412"]


def listing(version):
    q = urllib.parse.urlencode({"prefix": "public/minnie65_phase3_v1/%s/" % version,
                                "maxResults": 1000, "fields": "items(name,size)"})
    with urllib.request.urlopen(API + q) as r:
        items = json.load(r).get("items", [])
    return {i["name"].rsplit("/", 1)[1]: int(i["size"]) for i in items}


for v in VERSIONS:
    sizes = listing(v)
    os.makedirs(os.path.join(DATA, v), exist_ok=True)
    for t in TABLES:
        for fn in (t + ".csv.gz", t + "_header.csv"):
            dst = os.path.join(DATA, v, fn)
            if os.path.exists(dst):
                continue
            if fn not in sizes:
                print("not in bucket:", v, fn)
                continue
            if sizes[fn] > LIMIT:
                print("skipped (size %d MB):" % (sizes[fn] // 2**20), v, fn)
                continue
            urllib.request.urlretrieve(BUCKET + v + "/" + fn, dst + ".part")
            os.replace(dst + ".part", dst)
            print("fetched", v, fn, sizes[fn])
