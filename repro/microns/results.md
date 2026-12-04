# MICrONS reproducibility audit: census counts vs public tables

Paper: MICrONS Consortium (2025) "Functional connectomics spanning multiple areas of mouse visual cortex", Nature 640:435-447, doi:10.1038/s41586-025-08790-w (PMC11981939). Full text from Europe PMC JATS XML (`src/main_PMC11981939.xml`, plain text `src/main.txt`). Extended Data Tables 1 and 3 are images in the XML; read from nature.com (`src/Tab1.jpg`, `src/Tab3.jpg`). Supplementary files are only the Reporting Summary and Peer Review File (no counts). Companion papers were not checked.

Audit date: 2026-12-04. Public data: `gs://mat_dbs/public/minnie65_phase3_v1/<version>/` (versions present: v117, v343, v661, v795, v943, v1078, v1181, v1300, v1412, v1484, v1507, v1718).

## Which release?

The paper names no materialization version. It says edits are included "as of 16 September 2024". Two facts point to v1181 (inference, not stated by the paper): the v1181 synapse export is timestamped 2024-09-16, and `proofreading_status_and_strategy` has exactly the paper's 1,621 rows at v1181 only (1,375 at v1078, 2,020 at v1412). v1300 (the version our cached cell table uses) is later, so proofreading counts legitimately grow there. Only `aibs_cell_info` and two synapse files (2.9 GB, 19.6 GB) exist in the v1300 folder, so most recounts use v1181 small tables.

## Scripts and outputs

- `fetch_tables.py` downloads the small tables (size-checked, nothing over 200 MB) into `data/<version>/`.
- `recount_microns.py` main recount (v1181 tables, v1078 SVM table, v1300 `aibs_cell_info`). Output: `recount_output.txt`.
- `recount_microns_extra.py` co-registration rebuild, scan check, SVM and class-source variants. Output: `recount_extra_output.txt`.
- `recount_edtable3.py` row counts of every table in Extended Data Table 3 at v1078, v1181, v1412. Output: `recount_edtable3_output.txt`.

Run: `python -I <script> data <path to aibs_cell_info.csv.gz>` (the cached copy made by `scripts/_tables.py`, or the v1300 file from the MICrONS bucket)

Not recomputed (size): `synapses_pni_2_v1_filtered_view` (19.6 GB), `connections_with_nuclei` (2.9 GB), `synapse_target_structure` (0.96 GB).

## Results

All quotes were checked verbatim against `src/main.txt` (thin spaces in "n = ..." written as normal spaces; "..." marks omitted text).

| # | Paper number (quote + location) | Public file / column | Our recount | Verdict | Note |
|---|---|---|---|---|---|
| 1 | "more than 200,000 cells and 0.5 billion synapses" (Abstract) | nucleus tables cover subvolume 65 only | 144,120 nuclei in subvolume 65 | CANNOT CHECK | Paper: "the only table available for Minnie35 contains synapses". No public cell table for subvolume 35. |
| 2 | "Nuclei were also automatically segmented (n = 144,120) within subvolume 65" (Results, Automated reconstruction); ED Table 3 | `nucleus_detection_v0` rows; v1300 `aibs_cell_info` rows | 144,120 (v1078, v1181, v1412); 144,120 (v1300 cell info) | MATCH | |
| 3 | "This model predicted 82,247 neurons detected within the larger subvolume." (Methods, Cell classification) | `nucleus_ref_neuron_svm.cell_type == neuron` (v1181); `nucleus_neuron_svm` (v1078) | 89,059 (ref, v1181); 89,062 (v1078). Neurons with pt_root_id != 0: 82,246 in both | DIFFERS | Off by one if nuclei without a segment are dropped; off by 6,812 otherwise. |
| 4 | "well-segmented somatic regions (n = 69,957) ... (n = 12,290)" (Methods) | none | n/a | CANNOT CHECK | No public column flags this split. 69,957 + 12,290 = 82,247, consistent with #3. |
| 5 | "524 million synaptic clefts ... (subvolume 35: 186 million, subvolume 65: 337 million)" (Results) | Minnie35 synapse table not in this bucket; Minnie65 table 19.6 GB | not recomputed | CANNOT CHECK | size / not public here |
| 6 | "contains all 337.3 million synapses" (Results); ED Table 3 `pni_synapses_v2` 337,312,429 | `synapses_pni_2_v1_filtered_view` | not recomputed (size) | CANNOT CHECK | `synapses_pni_2_in_out_degree` sums to 249,422,099 inputs and 133,786,856 outputs, so it is not a whole-table count; its filter is undocumented. |
| 7 | "the released dataset includes 1,433 neurons that have proofread axons" (Results, Proofreading) | `proofreading_status_and_strategy.status_axon == t`; v1300 `aibs_cell_info.axon_cleaned` | 1,436 (v1181, 1,436 distinct ids); 1,162 (v1078); 1,982 (v1412); 1,711 (v1300) | DIFFERS | v1181 is 3 higher; v1300 difference is expected from later proofreading. |
| 8 | "only the dendrites of 1,188 excitatory neurons were proofread" (Results, Proofreading) | `allen_v1_column_types_slanted_ref`, classification_system `aibs_coarse_excitatory` | 1,188 | MATCH | Assumes this column reference table is the "broad columnar sample". |
| 9 | "we proofread the full extent of axonal and dendritic arbors of 85 excitatory neurons" (Results); "78 proofread pyramidal cells" (Fig. 5c); "78 excitatory cells that with proofreading status ‘comprehensive extension’" (Methods) | `strategy_axon == axon_fully_extended` + class via `aibs_metamodel_celltypes_v661` | v1181: 80 fully extended (62 excitatory, 18 inhibitory); 58 excitatory with dendrite_extended. v1300: 127 `fully_extended` | CANNOT CHECK | No public label equals "comprehensive extension"; numbers come from companion studies. |
| 10 | "bringing the total number of individually segmented neurons to 84,035" (Results) | `single_neurons` rows; `soma_counts.neuron_count == 1` | 84,031 (v1181, both ways); 84,033 (v1078, v1412) | DIFFERS | Small gap at every public version. |
| 11 | "7,050 segmented objects consisting of a total of 17,753 neurons that were merged together" (Results) | `soma_counts` (only current state) | v1181: 69 objects, 227 neurons still multi-soma | CANNOT CHECK | Pre-proofreading state not published as a table. Consistent with "split almost all". |
| 12 | "one large multi-soma object contained 172 neuronal nuclei" (Methods) | `soma_counts` | max 44 at v1181 | CANNOT CHECK | Historical state. |
| 13 | "a portion of VISp and three higher visual areas—VISlm, VISrl and VISal" (Fig. 1 legend) | `nucleus_functional_area_assignment.tag`; v1300 `aibs_cell_info.visual_area` | 4 tags: V1 90,765; RL 31,622; AL 20,859; LM 874 (same in v1181 and v1300) | MATCH | |
| 14 | "manually match 19,181 functional ROIs from 14 scans to 15,439 individual EM neurons" (Results, co-registration) | `coregistration_manual_v4` | 19,181 ROIs, 15,439 nuclei, but 16 scans | MATCH (counts) / DIFFERS (scans) | Scans (5,3) with 413 rows and (8,7) with 3 rows are not in ED Table 1. The 14 listed scans give 18,765 ROIs and 15,118 nuclei. |
| 15 | "84,198 functional ROIs matched to 37,364 EM neurons" (fiducial automatch) | `coregistration_auto_phase3_fwd` | 84,198 / 37,364 | MATCH | |
| 16 | "filtering out matches in the bottom 30% of separation scores ... 59,934 functional ROIs and 31,042 EM neurons" | same, `score` column | 58,939 / 30,742 | DIFFERS | Our rule: keep score >= 30th percentile of the whole table. The paper's percentile definition may differ (per scan, tie handling). |
| 17 | "75,856 functional ROIs matched to 34,712 EM neurons" (vessel automatch) | `apl_functional_coreg_vess_fwd` | 75,856 / 34,712 | MATCH | |
| 18 | "Filtering out matches in the bottom 30% ... 53,248 functional ROIs and 28,233 EM neurons" | same, `score` | 53,100 / 28,189 | DIFFERS | Same caveat as #16. |
| 19 | "yielding 60,091 functional ROIs and 29,620 EM neurons" (fiducial-vessel agreement) | merge of #15 and #17 on session, scan_idx, field, unit_id, target_id (Methods) | 60,091 / 29,620 | MATCH | The public `coregistration_auto_phase3_fwd_apl_vess_combined` file has 84,233 rows; 60,091 of them are the agreement set. |
| 20 | "a subset of the 2,751 nuclei in a 100-µm-square column" (Results) | column reference tables | 1,357 neuronal + 542 non-neuronal labelled rows | CANNOT CHECK | Column boundary not given in a table, so the 2,751 total cannot be recounted. |
| 21 | "inhibitory axons ... with a mean of 2,754 synaptic outputs (range 99–14,019)" (Results) | `proofreading_status_and_strategy` (axon t) + `synapses_pni_2_in_out_degree.n_output` + class table, v1181 | range 99 to 14,019 (metamodel class, n = 187); mean 2,822. Other class sources: baylor coarse n = 171, mean 2,283, min 13; v1300 broad_type n = 213, mean 2,637, min 13 | MATCH (range) / DIFFERS (mean) | Degree table filter undocumented (see #6). |
| 22 | "74.5% (1,053 out of 1,412 synapses)" for nucleus 294657 / segment 864691135701676411 (Results, Fig. 6g,h) | needs synapse table | `in_out_degree` n_output = 1,407 for that segment at v1181 | CANNOT CHECK | Same segment id still current at v1181. Exact split needs the 19.6 GB table. |
| 23 | "the output of proofread neurons, which includes more than 900,000 synaptic connections between neurons" (Results, Cell types) | `connections_with_nuclei` (2.9 GB) | not recomputed. Upper bound: proofread-axon outputs sum to 1,084,671 at v1181 (all targets) | CANNOT CHECK | size |
| 24 | ED Table 3: 18 tables (`nucleus_ref_neuron_svm` 144,120; `coregistration_*`; `aibs_column_nonneuronal_ref` 542; `allen_v1_column_types_slanted_ref` 1,357; `allen_column_mtypes_v2` 1,351; `aibs_metamodel_mtypes_v661_v2` 72,158; `aibs_metamodel_celltypes_v661` 94,014; `baylor_log_reg_cell_type_coarse_v1` 55,063; `l5et_column` 39; `bodor_pt_cells` 12; `nucleus_functional_area_assignment` 144,120; `functional_properties_v3_bcm` 12,094; `vortex_manual_nodes_of_ranvier` 32) | row counts | identical at v1078, v1181, v1412 | MATCH | `proofreading_status_and_strategy` 1,621 and `vortex_manual_myelination_v0` 53,517 match at v1181 (myelination also v1078); `baylor_gnn_cell_type_fine_model_v2` 49,051 matches at v1412 (absent earlier). |
| 25 | ED Table 3 `pt_synapse_targets` 4,528 | row count | 4,251 (v1078); 4,329 (v1181, v1412); ids run 1 to 4,533 | DIFFERS | |
| 26 | ED Table 3 `bodor_pt_target_proofread` 56 | row count | 53 (all three versions); ids run 1 to 56 | DIFFERS | Paper value equals the max id. |
| 27 | ED Table 3 `vortex_astrocyte_proofreading_status` 26 | row count | 12 (v1078, v1181); 127 (v1412); v1181 ids run 13 to 26 | DIFFERS | Paper value equals the max id at v1181. |
| 28 | ED Table 3 `vortex_compartment_targets` 116,282 | row count | 73,237 (v1078); 97,125 (v1181); 124,767 (v1412) | EXPLAINED (version, probable) | Growing VORTEX table; value lies between v1181 and v1412. No public version equals it. |
| 29 | ED Table 3 `nucleus_alternative_points` 8,388 | not in public bucket | n/a | CANNOT CHECK | |
| 30 | "an estimated 75,909 excitatory neurons" (Results, functional data) | functional data (DataJoint/DANDI), not in mat_dbs | n/a | CANNOT CHECK | |
| 31 | "2,934 expert-matched fiducials ... (1,994 somata and 942 blood vessels" (Results) | not in mat_dbs | n/a | DIFFERS (internal) | The stated parts sum to 2,936, not 2,934. |
| 32 | "in vivo dimensions 1.3 × 0.87 × 0.82 mm3" (Introduction) | none | n/a | CANNOT CHECK | No table gives volume bounds. |

Glia by class: the paper states no glia counts (Fig. 6a only plots them), so there is nothing to check. For context, v1181 `aibs_metamodel_celltypes_v661` non-neuronal rows: astrocyte 7,850; oligo 7,020; pericyte 2,645; microglia 2,638; OPC 1,703. v1300 `aibs_cell_info` (broad_type nonneuron): astrocyte 7,851; oligo 7,035; pericyte 2,780; microglia 2,635; OPC 1,663; error 10; blank 2.

## Questions for the dataset team (one per DIFFERS)

**#3 (82,247 neurons).** The Methods state that the SVM "predicted 82,247 neurons detected within the larger subvolume". In the public `nucleus_ref_neuron_svm` table (v1181) we count 89,059 nuclei labelled `neuron`, and 82,246 of them have a non-zero pt_root_id; `nucleus_neuron_svm` (v1078) gives the same two numbers. Could you tell us which table, version and filter produce 82,247, and whether excluding nuclei without a segment is the intended definition?

**#7 (1,433 proofread axons).** The paper reports 1,433 neurons with proofread axons. In `proofreading_status_and_strategy` at v1181 (the version whose row count, 1,621, matches Extended Data Table 3) we find 1,436 rows with `status_axon = t`, all with distinct ids. Could you clarify which three rows are excluded from the paper's count, or which snapshot the 1,433 comes from?

**#10 (84,035 single-soma neurons).** The paper reports 84,035 individually segmented neurons. The public `single_neurons` table has 84,031 rows at v1181 and 84,033 at v1078 and v1412, and `soma_counts` (v1181) gives 84,031 objects with exactly one neuronal nucleus. Could you tell us which table or version gives 84,035?

**#14 (14 scans).** The text says 19,181 functional ROIs "from 14 scans" were manually matched, and Extended Data Table 1 lists 14 scans. `coregistration_manual_v4` contains 19,181 rows but spans 16 (session, scan_idx) pairs; (5,3) with 413 rows and (8,7) with 3 rows are not in Extended Data Table 1. Should those two scans be in the manual table, and is "14 scans" meant to describe the manual matches?

**#16 and #18 (30% separation filter).** Filtering out the bottom 30% of separation scores gives 59,934 ROIs / 31,042 neurons (fiducial) and 53,248 / 28,233 (vessel) in the paper. Keeping rows with `score` at or above the 30th percentile of each whole table, we get 58,939 / 30,742 and 53,100 / 28,189. Could you share the exact percentile definition (per scan or global, rank method, tie handling) so the filtered counts can be reproduced?

**#21 (inhibitory axon outputs).** The paper gives a mean of 2,754 outputs (range 99 to 14,019) for inhibitory proofread axons. Using v1181 `proofreading_status_and_strategy` (status_axon = t), `synapses_pni_2_in_out_degree.n_output` and `aibs_metamodel_celltypes_v661` classes, we reproduce the range exactly but get a mean of 2,822 over 187 cells; other class sources give 2,283 (n = 171) or 2,637 (n = 213). Which cell set, class source and synapse filter underlie the 2,754 mean?

**#25 to #27 (Extended Data Table 3 counts).** For `pt_synapse_targets` (paper 4,528, public 4,329 at v1181), `bodor_pt_target_proofread` (56 vs 53) and `vortex_astrocyte_proofreading_status` (26 vs 12 at v1181), the public exports have fewer rows than the table lists, while the largest annotation id equals the paper value in two cases (56 and 26). Do the Extended Data Table 3 counts include deleted or superseded annotations, or annotations dropped when the `_merged` exports were built?
