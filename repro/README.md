# Reproducibility check: do the public releases reproduce their papers' counts?

For three public connectomes, every count in the paper that a public file could reproduce was recounted from the public files. Each count gets one verdict: MATCH, DIFFERS, EXPLAINED (for example by release version) or CANNOT CHECK. Work in progress (December 2026); see `results.md` in each folder.

| Folder | Paper | Public files | Scripts |
|---|---|---|---|
| `h01/` | Shapson-Coe et al. (2024) Science 384:eadk4858, published version and Supplementary Materials | `gs://h01-release/data/20210601/c3/tables/` (`somas.csv`, per-segment counts) | `h01_census.py`, `h01_synapse_counts.py` (streams 3.7 GB) |
| `microns/` | MICrONS Consortium (2025) Nature 640:435–447 (open access, PMC11981939) | `mat_dbs/public/minnie65_phase3_v1/` tables, materializations v1078, v1181, v1300, v1412 | `fetch_tables.py` (skips files over 200 MB), `recount_microns.py`, `recount_microns_extra.py`, `recount_edtable3.py` |
| `malecns/` | Berg et al. (2026) Cell 189:5504 (abstract only; full text not open) and the bioRxiv preprint abstract (doi:10.1101/2025.10.09.680999) | `gs://flyem-male-cns/` releases v0.9 and v1.0 (body annotations) | `mcns_common.py`, `arrow_lite.py` (Feather reader, standard library), `recount_neurons_types.py`, `recount_dimorphism.py` |

Python 3, standard library only. The lists of counts and the scripts were drafted with an AI agent (Claude, Anthropic) under the author's direction; numbers come only from the cited papers and public files.
